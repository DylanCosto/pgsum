//! Evidence batches of many models in one run (`pgsum rows --runs`).
//!
//! `rows::build` makes the batches of one model from one task: every process opens the genotype table and
//! decompresses the blocks its terms lie in, and every row is assembled as a tree of JSON values before it is
//! written. For a library of models that share most of their positions that is the same work over and over. This
//! module makes the same batches (the same document digests and checkpoint deltas, byte for byte) for many
//! models in one process:
//!
//! - worker threads take runs of batches from one queue and share the table, so a block is decompressed once;
//! - a gVCF record and a call are written as JSON once and copied into every row that uses them. They come from the
//!   functions `rows::build` uses (`evidence::record_value`, `evidence::call_value`);
//! - the other fields of a row are written straight to text, and a batch document is digested as it is written.
//!
//! `rows::build` stays the reference; the tests compare the two. A run of batches that holds a source line with
//! non-ASCII text is reported as `unsupported` and left to the caller, as `rows::build` does with exit status 3.

use std::io::Write;
use std::path::PathBuf;
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::sync::{Arc, Mutex, OnceLock};

use serde::Deserialize;
use serde_json::{Map, Value, json};
use sha2::{Digest, Sha256};

use crate::decimal::Decimal;
use crate::evidence::{call_value, record_value};
use crate::genotype::State;
use crate::genotypes::{Block, GenotypeTable, position_key, unpack_key};
use crate::pack::Pack;
use crate::reference::Reference;
use crate::rows::{self, Fasta, write_str, write_value};
use crate::score::{Coefficient, Contribution, ExactSum, Options, Plan, called, plan};
use crate::term::CONTIGS;
use crate::{Error, Result, invalid};

/// What the caller asks for: the fields every model shares (as in `rows::Task`), and the models.
#[derive(Deserialize)]
pub struct Runs {
    pub batch_size: usize,
    pub row_bytes_bound: usize,
    pub term_page: usize,
    pub page_bytes: usize,
    pub identity: Map<String, Value>,
    #[serde(rename = "static")]
    pub static_fields: Map<String, Value>,
    pub call_policy: String,
    pub passing: Vec<String>,
    pub frequency_policy: Value,
    pub models: Vec<Model>,
}

#[derive(Deserialize)]
pub struct Model {
    pub pack: PathBuf,
    /// The model's catalog pack directory (`manifest.json`, `score.sqlite`).
    pub catalog: PathBuf,
    pub inputs_sha256: String,
    pub pack_sha256: String,
    /// `[first batch, number of batches]` of each run.
    pub runs: Vec<(usize, usize)>,
}

impl Runs {
    /// As `rows::Task::parse`: every number must read back exactly.
    pub fn parse(text: &str) -> Result<Runs> {
        rows::numbers_read_back(text)?;
        serde_json::from_str(text).map_err(|e| Error::Invalid(format!("runs: {e}")))
    }
}

// ---------------------------------------------------------------------------------------------------------------
// The records and calls of the genotype table, as JSON text.

struct RecordText {
    json: Box<[u8]>,
    /// The record line's SHA-256 (`query_record_sha256`), as bytes.
    digest: [u8; 32],
}

struct CallText {
    json: Box<[u8]>,
    alt_dosage: Option<u8>,
}

/// The texts of one table block, each made when a row first needs it.
struct BlockText {
    records: Vec<OnceLock<RecordText>>,
    calls: Vec<OnceLock<CallText>>,
}

struct Texts<'a> {
    table: &'a GenotypeTable,
    reference: &'a Reference,
    policy: &'a str,
    blocks: Vec<OnceLock<BlockText>>,
}

fn unhex(text: &str) -> Option<[u8; 32]> {
    let text = text.as_bytes();
    let digit = |b: u8| (b as char).to_digit(16).map(|d| d as u8);
    let mut out = [0u8; 32];
    if text.len() != 64 {
        return None;
    }
    for (o, pair) in out.iter_mut().zip(text.as_chunks::<2>().0) {
        *o = digit(pair[0])? << 4 | digit(pair[1])?;
    }
    Some(out)
}

fn push_hex(out: &mut Vec<u8>, bytes: &[u8]) {
    const DIGITS: &[u8; 16] = b"0123456789abcdef";
    for b in bytes {
        out.extend_from_slice(&[DIGITS[(b >> 4) as usize], DIGITS[(b & 15) as usize]]);
    }
}

impl<'a> Texts<'a> {
    fn new(table: &'a GenotypeTable, reference: &'a Reference, policy: &'a str) -> Texts<'a> {
        Texts {
            table,
            reference,
            policy,
            blocks: (0..table.block_count()).map(|_| OnceLock::new()).collect(),
        }
    }

    fn block(&self, i: usize) -> Result<(&Block, &BlockText)> {
        let block = self.table.block(i)?;
        let text = self.blocks[i].get_or_init(|| BlockText {
            records: (0..block.record_count()).map(|_| OnceLock::new()).collect(),
            calls: (0..block.entry_count()).map(|_| OnceLock::new()).collect(),
        });
        Ok((block, text))
    }

    fn value(&self, line: &str) -> Result<Value> {
        let sample = &self.table.header.sample;
        record_value(line, sample.refcall_defined, sample.deepvariant_version.as_deref())
    }

    /// The text of record `id` of a block.
    fn record<'b>(&self, block: &Block, text: &'b BlockText, id: u32) -> Result<&'b RecordText> {
        let slot = &text.records[id as usize];
        if let Some(r) = slot.get() {
            return Ok(r);
        }
        let value = self.value(block.record(id))?;
        let digest = value["query_record_sha256"]
            .as_str()
            .and_then(|d| unhex(d.strip_prefix("sha256:")?))
            .ok_or_else(|| Error::Invalid("a record has no digest".into()))?;
        let mut json = Vec::with_capacity(640);
        write_value(&mut json, &value)?;
        Ok(slot.get_or_init(|| RecordText {
            json: json.into_boxed_slice(),
            digest,
        }))
    }

    /// The call of the SNV target at entry `at` of a block, from the records `ids` at its position.
    fn call<'b>(&self, text: &'b BlockText, at: usize, key: u64, state: State, lines: &[&str]) -> Result<&'b CallText> {
        let slot = &text.calls[at];
        if let Some(c) = slot.get() {
            return Ok(c);
        }
        let records = lines.iter().map(|l| self.value(l)).collect::<Result<Vec<Value>>>()?;
        let (contig, pos, r, a) = unpack_key(key);
        let (r, a) = ((r as char).to_string(), (a as char).to_string());
        let contig = CONTIGS[contig as usize - 1];
        let (rebuilt, call) = call_value(&records, contig, pos as u64, &r, &a, self.reference, self.policy);
        if rebuilt != state.as_str() {
            return invalid!(
                "{contig}:{pos}: the rebuilt call is {rebuilt}, pgsum's call is {}",
                state.as_str()
            );
        }
        // `early` calls carry their state only; a row needs the whole call.
        if call.get("policy").is_none() {
            return invalid!("{contig}:{pos}: a {rebuilt} call has no fields to compare with its term");
        }
        let alt_dosage = call["dosages"].get(0).and_then(Value::as_u64).map(|d| d as u8);
        let mut json = Vec::with_capacity(384);
        write_value(&mut json, &call)?;
        Ok(slot.get_or_init(|| CallText {
            json: json.into_boxed_slice(),
            alt_dosage,
        }))
    }
}

// ---------------------------------------------------------------------------------------------------------------
// A model's source terms.

/// Where the fields that `rows::describe` and `rows::orientation` read are in a source line.
struct Fields {
    /// Column names in JSON key order, each as `"name":`, with the column's index.
    sorted: Vec<(Vec<u8>, usize)>,
    index: Named<Option<usize>>,
}

/// The source columns a term is described from.
struct Named<T> {
    effect_allele: T,
    other_allele: T,
    effect_weight: T,
    hm_chr: T,
    hm_pos: T,
    hm_match_chr: T,
    hm_match_pos: T,
    /// Columns that are almost always empty or absent: any text in one sends the term through `rows::describe`.
    rare: [T; 11],
}

const RARE: [&str; 11] = [
    "is_haplotype",
    "is_diplotype",
    "is_interaction",
    "is_dominant",
    "is_recessive",
    "inclusion_criteria",
    "variant_description",
    "imputation_method",
    "dosage_0_weight",
    "dosage_1_weight",
    "dosage_2_weight",
];

impl Fields {
    fn new(columns: &[String]) -> Result<Fields> {
        let mut sorted: Vec<(&String, usize)> = columns.iter().zip(0..).collect();
        sorted.sort();
        if sorted.windows(2).any(|w| w[0].0 == w[1].0) {
            return Err(unsupported("a source column is named twice"));
        }
        let at = |name: &str| columns.iter().position(|c| c == name);
        Ok(Fields {
            sorted: sorted
                .iter()
                .map(|(name, i)| {
                    let mut key = Vec::new();
                    write_str(&mut key, name);
                    key.push(b':');
                    (key, *i)
                })
                .collect(),
            index: Named {
                effect_allele: at("effect_allele"),
                other_allele: at("other_allele"),
                effect_weight: at("effect_weight"),
                hm_chr: at("hm_chr"),
                hm_pos: at("hm_pos"),
                hm_match_chr: at("hm_match_chr"),
                hm_match_pos: at("hm_match_pos"),
                rare: RARE.map(at),
            },
        })
    }
}

fn unsupported(what: &str) -> Error {
    Error::Invalid(format!("unsupported: {what}"))
}

/// One model: its pack, its catalog pack's manifest facts and the constant parts of its documents.
struct Opened {
    pack: Pack,
    pgs_id: String,
    total: u64,
    columns: Vec<String>,
    fields: Fields,
    database: String,
    /// The digest state of a term's source-row document up to its source line.
    source_row: Sha256,
}

impl Opened {
    fn new(model: &Model, table: &GenotypeTable) -> Result<Opened> {
        let pack = Pack::open(&model.pack)?;
        let extracted = |p: &crate::genotypes::PackRef| {
            p.pgs_id == pack.header.pgs_id && p.records_sha256 == pack.header.records_sha256
        };
        if !table.header.packs.iter().any(extracted) {
            return invalid!(
                "the genotype table was not extracted with this {} pack",
                pack.header.pgs_id
            );
        }
        let path = model.catalog.join("manifest.json");
        let manifest: Value = serde_json::from_slice(&std::fs::read(&path).map_err(Error::io(&path))?)
            .map_err(|e| Error::Invalid(format!("{}: {e}", path.display())))?;
        let pgs_id = manifest["pgs_id"].as_str().unwrap_or("").to_owned();
        let Some(total) = manifest["counts"]["terms"].as_u64() else {
            return invalid!("{pgs_id}: manifest has no term count");
        };
        if total != pack.columns.len() as u64 {
            return invalid!("{pgs_id}: the pack and the catalog pack differ in their number of terms");
        }
        let columns: Vec<String> = manifest["source_header"]["columns"]
            .as_array()
            .map(|c| c.iter().filter_map(|v| v.as_str().map(String::from)).collect())
            .unwrap_or_default();
        let mut prefix = b"{\"columns\":".to_vec();
        write_value(&mut prefix, &json!(columns))?;
        prefix.extend_from_slice(b",\"raw_line\":");
        Ok(Opened {
            pack,
            pgs_id,
            total,
            fields: Fields::new(&columns)?,
            columns,
            database: rows::database_uri(&model.catalog),
            source_row: Sha256::new_with_prefix(&prefix),
        })
    }
}

/// A term's description (`rows::describe`) and orientation (`rows::orientation`), as text and as the values the
/// row is checked against.
#[derive(Default)]
struct Described {
    /// `"description":{...}` and `"orientation":{...}` values.
    description: Vec<u8>,
    orientation: Vec<u8>,
    contig: Option<u8>,
    pos: Option<u64>,
    review: bool,
    resolved: bool,
    ref_base: u8,
    alt_base: u8,
    effect_is_alt: bool,
    /// The model of a term without review reasons.
    model: &'static str,
}

fn single(allele: &str) -> Option<u8> {
    match allele.as_bytes() {
        [b @ (b'A' | b'C' | b'G' | b'T')] => Some(*b),
        _ => None,
    }
}

fn complement(b: u8) -> u8 {
    match b {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        _ => b'A',
    }
}

/// `chr1`…`chr22`, `chrX`, `chrY`, `chrM` codes from `hm_chr`, as `rows::describe` names them.
fn contig_code(hm_chr: &str) -> Option<u8> {
    match hm_chr {
        "X" => Some(23),
        "Y" => Some(24),
        "MT" | "M" => Some(25),
        _ => match hm_chr.as_bytes() {
            [d @ b'1'..=b'9'] => Some(d - b'0'),
            [t @ b'1'..=b'2', u @ b'0'..=b'9'] => {
                let n = (t - b'0') * 10 + (u - b'0');
                (n <= 22).then_some(n)
            }
            _ => None,
        },
    }
}

fn position(text: &str) -> Option<u64> {
    let b = text.as_bytes();
    if !(1..=10).contains(&b.len()) || b[0] == b'0' || !b.iter().all(u8::is_ascii_digit) {
        return None;
    }
    let n = b.iter().fold(0u64, |n, d| n * 10 + u64::from(d - b'0'));
    (n < 1 << 31).then_some(n)
}

fn push_number(out: &mut Vec<u8>, mut n: u64) {
    let mut digits = [0u8; 20];
    let mut at = 20;
    loop {
        at -= 1;
        digits[at] = b'0' + (n % 10) as u8;
        n /= 10;
        if n == 0 {
            break;
        }
    }
    out.extend_from_slice(&digits[at..]);
}

/// The texts of `rows::support` for the two outcomes possible without frequency evidence.
struct Support {
    not_applicable: Vec<u8>,
    not_installed: Vec<u8>,
}

struct Shared<'a> {
    texts: Texts<'a>,
    fasta: &'a Fasta,
    runs: &'a Runs,
    support: Support,
    passing: Vec<&'static str>,
}

fn plain_flag(text: &str) -> bool {
    matches!(text, "" | "." | "NA") || text.eq_ignore_ascii_case("false")
}

impl Shared<'_> {
    /// Describe a term. The usual term, an additive SNV with two literal bases and a valid weight, is written
    /// directly; any other goes through `rows::describe` and `rows::orientation`.
    fn describe(&self, m: &Opened, values: &[&str], duplicate: bool, out: &mut Described) -> Result<()> {
        out.description.clear();
        out.orientation.clear();
        let get = |i: Option<usize>| i.and_then(|i| values.get(i).copied()).unwrap_or("");
        let ix = &m.fields.index;
        let (effect, other) = (get(ix.effect_allele), get(ix.other_allele));
        let flags_plain = ix.rare[..5].iter().all(|&i| plain_flag(get(i)));
        let rest_empty = ix.rare[5..].iter().all(|&i| get(i).is_empty());
        let matches_true = |i: Option<usize>| {
            matches!(get(i), "" | ".") || ["true", "na"].iter().any(|t| get(i).eq_ignore_ascii_case(t))
        };
        let usual = !duplicate
            && flags_plain
            && rest_empty
            && matches_true(ix.hm_match_chr)
            && matches_true(ix.hm_match_pos)
            && weight_of(get(ix.effect_weight)).is_some();
        if usual
            && let (Some(e), Some(o)) = (single(effect), single(other))
            && e != o
            && let (Some(contig), Some(pos)) = (contig_code(get(ix.hm_chr)), position(get(ix.hm_pos)))
            && self
                .fasta
                .length(CONTIGS[contig as usize - 1])
                .is_some_and(|l| pos <= l)
        {
            return self.describe_usual(contig, pos, e, o, out);
        }
        let mut raw = Map::new();
        for (column, field) in m.columns.iter().zip(values) {
            raw.insert(column.clone(), Value::from(*field));
        }
        let mut d = rows::describe(&raw);
        if duplicate && let Some(Value::Array(reasons)) = d.get_mut("review_reasons") {
            reasons.push("exact_duplicate_source_term".into());
        }
        let o = rows::orientation_with_support(&raw, &d, self.fasta, &self.runs.frequency_policy)?;
        write_value(&mut out.description, &Value::Object(d.clone()))?;
        write_value(&mut out.orientation, &Value::Object(o.clone()))?;
        out.contig = d["contig"]
            .as_str()
            .and_then(|c| CONTIGS.iter().position(|n| *n == c))
            .map(|i| i as u8 + 1);
        out.pos = d["pos1"].as_u64();
        out.review = d["review_reasons"].as_array().is_some_and(|r| !r.is_empty());
        out.resolved = o["status"] == "resolved";
        let base = |key: &str| o[key].as_str().and_then(single).unwrap_or(0);
        out.ref_base = base("ref");
        out.alt_base = base("alt");
        out.effect_is_alt = o["effect_allele"] == o["alt"];
        out.model = ["additive", "dominant", "recessive", "dosage_weights"]
            .into_iter()
            .find(|n| d["model"] == *n)
            .unwrap_or("");
        Ok(())
    }

    fn describe_usual(&self, contig: u8, pos: u64, e: u8, o: u8, out: &mut Described) -> Result<()> {
        let palindromic = e == complement(o);
        let name = CONTIGS[contig as usize - 1];
        let d = &mut out.description;
        d.extend_from_slice(b"{\"allele_kind\":\"literal_snv\",\"contig\":\"");
        d.extend_from_slice(name.as_bytes());
        d.extend_from_slice(b"\",\"model\":\"additive\",\"palindromic\":");
        d.extend_from_slice(if palindromic { b"true" } else { b"false" });
        d.extend_from_slice(b",\"pos1\":");
        push_number(d, pos);
        d.extend_from_slice(b",\"review_reasons\":[]}");
        let r = self.fasta.base(name, pos)?;
        // (method, effect, other) of the orientations with the reference base among their alleles.
        let direct = r == e || r == o;
        let (ce, co) = (complement(e), complement(o));
        let complemented = r == ce || r == co;
        let candidate = |out: &mut Vec<u8>, method: &str, e: u8, o: u8| {
            let alt = if e == r { o } else { e };
            out.extend_from_slice(b"{\"alt\":\"");
            out.push(alt);
            out.extend_from_slice(b"\",\"effect_allele\":\"");
            out.push(e);
            out.extend_from_slice(b"\",\"method\":\"");
            out.extend_from_slice(method.as_bytes());
            out.extend_from_slice(b"\",\"other_allele\":\"");
            out.push(o);
            out.extend_from_slice(b"\",\"ref\":\"");
            out.push(r);
            out.extend_from_slice(b"\"}");
            alt
        };
        let w = &mut out.orientation;
        if direct != complemented {
            let (method, e, o) = if direct {
                ("direct", e, o)
            } else {
                ("complement", ce, co)
            };
            let alt = if e == r { o } else { e };
            w.extend_from_slice(b"{\"alt\":\"");
            w.push(alt);
            w.extend_from_slice(b"\",\"candidates\":[");
            candidate(w, method, e, o);
            w.extend_from_slice(b"],\"effect_allele\":\"");
            w.push(e);
            w.extend_from_slice(b"\",\"method\":\"");
            w.extend_from_slice(method.as_bytes());
            w.extend_from_slice(b"\",\"other_allele\":\"");
            w.push(o);
            w.extend_from_slice(b"\",\"ref\":\"");
            w.push(r);
            w.extend_from_slice(b"\",\"status\":\"resolved\"}");
            (out.ref_base, out.alt_base, out.effect_is_alt) = (r, alt, e == alt);
        } else {
            w.extend_from_slice(b"{\"alt\":null,\"candidates\":[");
            if direct {
                candidate(w, "direct", e, o);
                w.push(b',');
                candidate(w, "complement", ce, co);
            }
            w.extend_from_slice(b"],\"effect_allele\":null");
            if palindromic {
                w.extend_from_slice(b",\"frequency_support\":");
                w.extend_from_slice(if direct {
                    &self.support.not_installed
                } else {
                    &self.support.not_applicable
                });
            }
            w.extend_from_slice(b",\"method\":null,\"other_allele\":null,\"ref\":null,\"status\":\"");
            w.extend_from_slice(if palindromic {
                b"palindromic_orientation_unresolved".as_slice()
            } else {
                b"allele_representation_unresolved"
            });
            w.extend_from_slice(b"\"}");
            (out.ref_base, out.alt_base, out.effect_is_alt) = (0, 0, false);
        }
        out.contig = Some(contig);
        out.pos = Some(pos);
        out.review = false;
        out.resolved = direct != complemented;
        out.model = "additive";
        Ok(())
    }
}

/// A weight text as a contribution at dosage 1 (`Decimal::parse`'s rules).
fn weight_of(text: &str) -> Option<Contribution> {
    // Digits, one point, no exponent, few enough digits for 64 bits: most weights.
    let b = text.as_bytes();
    let (negative, digits) = match b.first() {
        Some(b'-') => (true, &b[1..]),
        _ => (false, b),
    };
    if (1..=19).contains(&digits.len()) {
        let (mut value, mut point, mut count, mut plain) = (0u64, None, 0, true);
        for (i, &c) in digits.iter().enumerate() {
            match c {
                b'0'..=b'9' => {
                    value = value * 10 + u64::from(c - b'0');
                    count += 1;
                }
                b'.' if point.is_none() => point = Some(i),
                _ => plain = false,
            }
        }
        if plain && count > 0 {
            return Some(Contribution {
                negative,
                coefficient: Coefficient::Small(value.into()),
                exponent: point.map_or(0, |p| -((digits.len() - p - 1) as i64)),
            });
        }
    }
    let d = Decimal::parse(text)?;
    Some(Contribution {
        negative: d.negative,
        coefficient: match d.coefficient.parse::<u64>() {
            Ok(c) => Coefficient::Small(c.into()),
            Err(_) => Coefficient::Big(d.coefficient.parse().ok()?),
        },
        exponent: d.exponent,
    })
}

/// The contribution the source line gives at an effect dosage (`rows::weight`), of a term without review reasons.
fn expected(m: &Opened, values: &[&str], model: &str, dose: u8) -> Result<Option<Contribution>> {
    let get = |i: Option<usize>| i.and_then(|i| values.get(i).copied());
    if dose > 2 {
        return invalid!("Invalid PGS effect dosage");
    }
    let (text, factor) = match model {
        "dosage_weights" => match get(m.fields.index.rare[8 + dose as usize]) {
            Some(text) => (text, 1),
            None => return invalid!("source row has no dosage_{dose}_weight"),
        },
        "additive" => (get(m.fields.index.effect_weight).unwrap_or(""), dose),
        "dominant" => (get(m.fields.index.effect_weight).unwrap_or(""), u8::from(dose > 0)),
        _ => (get(m.fields.index.effect_weight).unwrap_or(""), u8::from(dose == 2)),
    };
    Ok(weight_of(text).map(|w| Contribution {
        coefficient: match w.coefficient {
            Coefficient::Small(c) => Coefficient::Small(c * u128::from(factor)),
            Coefficient::Big(c) => Coefficient::Big(c * factor),
        },
        ..w
    }))
}

fn same(a: &Contribution, b: &Contribution) -> bool {
    a.negative == b.negative
        && a.exponent == b.exponent
        && match (&a.coefficient, &b.coefficient) {
            (Coefficient::Small(x), Coefficient::Small(y)) => x == y,
            _ => a.to_decimal() == b.to_decimal(),
        }
}

/// `str(Decimal)` of a contribution, appended to `out`.
fn push_contribution(out: &mut Vec<u8>, c: &Contribution) {
    if let Coefficient::Small(v) = c.coefficient
        && let Ok(v) = u64::try_from(v)
        && c.exponent <= 0
    {
        let start = out.len();
        if c.negative {
            out.push(b'-');
        }
        let first = out.len();
        push_number(out, v);
        let places = -c.exponent as usize;
        let length = out.len() - first;
        if places == 0 {
            return;
        }
        // `Decimal` writes a plain number while its leading digit is at 1e-6 or above.
        if length as i64 + c.exponent > -6 {
            if places >= length {
                let zeros = places - length;
                out.splice(first..first, std::iter::repeat_n(b'0', zeros + 1));
                out.insert(first + 1, b'.');
            } else {
                out.insert(first + length - places, b'.');
            }
            return;
        }
        out.truncate(start);
    }
    out.extend_from_slice(c.to_decimal().to_python_string().as_bytes());
}

// ---------------------------------------------------------------------------------------------------------------
// Batches.

/// What one batch gathers while its rows are written.
struct Batch {
    digest: Sha256,
    buffer: Vec<u8>,
    bytes: usize,
    rows: u64,
    first_ordinal: u64,
    states: Vec<(&'static str, u64)>,
    sum: ExactSum,
    targets: Vec<(u8, u64)>,
    records: Vec<[u8; 32]>,
}

const FLUSH: usize = 48 * 1024;

impl Batch {
    fn new() -> Batch {
        Batch {
            digest: Sha256::new(),
            buffer: Vec::with_capacity(FLUSH + 64 * 1024),
            bytes: 0,
            rows: 0,
            first_ordinal: 0,
            states: Vec::new(),
            sum: ExactSum::default(),
            targets: Vec::with_capacity(2048),
            records: Vec::with_capacity(2048),
        }
    }

    fn flush(&mut self) {
        self.digest.update(&self.buffer);
        self.buffer.clear();
    }

    fn start(&mut self, prefix: &[u8], ordinal: u64) {
        self.digest = Sha256::new();
        self.buffer.clear();
        self.buffer.extend_from_slice(prefix);
        self.bytes = 0;
        self.rows = 0;
        self.first_ordinal = ordinal;
        self.states.clear();
        self.sum = ExactSum::default();
        self.targets.clear();
        self.records.clear();
    }
}

/// The parts of a batch document before its rows and after them (its keys in order; `rows` between them).
fn document(shared: &Shared, model: &Model, pgs_id: &str, batch: u64, source: Value) -> Result<(Vec<u8>, Vec<u8>)> {
    let mut value = shared.runs.identity.clone();
    value.insert("inputs_sha256".into(), model.inputs_sha256.clone().into());
    value.insert("pgs_id".into(), pgs_id.into());
    value.insert("pack_sha256".into(), model.pack_sha256.clone().into());
    value.insert("batch".into(), batch.into());
    value.insert("rows".into(), Value::Null);
    value.insert("source_query".into(), source);
    value.insert("assembly_projection".into(), Value::Null);
    let (mut before, mut after) = (vec![b'{'], vec![b']']);
    let mut seen = false;
    for (i, (key, item)) in value.iter().enumerate() {
        let out = if seen { &mut after } else { &mut before };
        if i > 0 {
            out.push(b',');
        }
        write_str(out, key);
        out.push(b':');
        if key == "rows" {
            out.push(b'[');
            seen = true;
        } else {
            write_value(out, item)?;
        }
    }
    after.extend_from_slice(b"}\n");
    Ok((before, after))
}

/// `targets_sha256` and `source_records_sha256` of a batch.
fn sources(batch: &mut Batch) -> Result<Option<(String, String)>> {
    if batch.targets.is_empty() {
        return Ok(None);
    }
    batch.targets.sort_unstable();
    batch.targets.dedup();
    if batch.targets.len() > rows::MAX_TARGETS {
        return invalid!("Module targets exceed the bounded query limit");
    }
    let mut text = vec![b'['];
    for (i, (contig, pos)) in batch.targets.iter().enumerate() {
        if i > 0 {
            text.push(b',');
        }
        text.extend_from_slice(b"[\"");
        text.extend_from_slice(CONTIGS[*contig as usize - 1].as_bytes());
        text.extend_from_slice(b"\",");
        push_number(&mut text, *pos);
        text.push(b']');
    }
    text.extend_from_slice(b"]\n");
    let targets = digest_text(Sha256::new_with_prefix(&text));
    batch.records.sort_unstable();
    batch.records.dedup();
    text.clear();
    for r in &batch.records {
        text.extend_from_slice(b"sha256:");
        push_hex(&mut text, r);
        text.push(b'\n');
    }
    Ok(Some((targets, digest_text(Sha256::new_with_prefix(&text)))))
}

fn digest_text(state: Sha256) -> String {
    let mut out = b"sha256:".to_vec();
    push_hex(&mut out, &state.finalize());
    String::from_utf8(out).expect("hex digits")
}

fn sql_error(e: rusqlite::Error) -> Error {
    Error::Invalid(e.to_string())
}

/// Build one run of batches; returns their lines.
fn build(shared: &Shared, m: &Opened, model: &Model, index: usize, run: (usize, usize)) -> Result<Vec<u8>> {
    let size = shared.runs.batch_size as u64;
    let first = run.0 as u64;
    let last = (first + run.1 as u64).min(m.total.div_ceil(size));
    let after = first * size;
    let end = m.total.min(last * size);
    let db = rusqlite::Connection::open_with_flags(
        &m.database,
        rusqlite::OpenFlags::SQLITE_OPEN_READ_ONLY
            | rusqlite::OpenFlags::SQLITE_OPEN_URI
            | rusqlite::OpenFlags::SQLITE_OPEN_NO_MUTEX,
    )
    .map_err(|e| Error::Invalid(format!("{}: {e}", model.catalog.display())))?;
    let mut statement = db.prepare(rows::TERMS_SQL).map_err(sql_error)?;
    let mut lines = Vec::new();
    let mut open = Batch::new();
    let mut described = Described::default();
    let mut batch = first;
    let mut before = document(shared, model, &m.pgs_id, batch, Value::Null)?.0;
    let mut ordinal = after;
    let mut hint = (0usize, 0usize);
    while ordinal < end {
        let limit = (shared.runs.term_page as u64).min(end - ordinal);
        let mut page = statement.query((ordinal as i64, limit as i64)).map_err(sql_error)?;
        let (mut page_bytes, start) = (0usize, ordinal);
        while let Some(term) = page.next().map_err(sql_error)? {
            let found: i64 = term.get(0).map_err(sql_error)?;
            let line = term
                .get_ref(1)
                .map_err(sql_error)?
                .as_str()
                .map_err(|e| Error::Invalid(e.to_string()))?;
            let duplicate = term
                .get::<_, Option<i64>>(2)
                .map_err(sql_error)?
                .is_some_and(|c| c != 0);
            page_bytes += line.len();
            if page_bytes > shared.runs.page_bytes {
                return invalid!("PGS term page exceeds byte bound; request fewer terms");
            }
            if found as u64 != ordinal + 1 {
                return invalid!("PGS terms are missing, duplicated or out of order");
            }
            ordinal += 1;
            if !line.is_ascii() {
                return Err(unsupported(&format!("non-ASCII source line at term {ordinal}")));
            }
            if open.rows == 0 {
                open.start(&before, ordinal);
            } else {
                open.buffer.push(b',');
            }
            let from = open.buffer.len();
            row(
                shared,
                m,
                ordinal,
                line,
                duplicate,
                &mut described,
                &mut open,
                &mut hint,
            )?;
            // The bound counts each row as a document of its own, with its newline.
            open.bytes += open.buffer.len() - from + 1;
            if open.bytes > shared.runs.row_bytes_bound {
                return invalid!("PGS batch evidence exceeds byte bound");
            }
            open.rows += 1;
            if open.buffer.len() >= FLUSH {
                open.flush();
            }
            if open.rows == size || ordinal == m.total {
                if open.first_ordinal != batch * size + 1 {
                    return invalid!("PGS batch terms are out of order");
                }
                let source = match sources(&mut open)? {
                    None => Value::Null,
                    Some((targets, records)) => rows::source_query(&shared.runs.static_fields, targets, records),
                };
                let tail = document(shared, model, &m.pgs_id, batch, source)?.1;
                open.buffer.extend_from_slice(&tail);
                open.flush();
                let result = digest_text(std::mem::take(&mut open.digest));
                write!(
                    lines,
                    "{{\"model\":{index},\"batch\":{batch},\"result_sha256\":\"{result}\",\"delta\":"
                )
                .expect("writing to memory");
                lines.extend_from_slice(&rows::delta_json(ordinal, &open.states, &open.sum.finish()));
                lines.extend_from_slice(b"}\n");
                batch += 1;
                open.rows = 0;
                before = document(shared, model, &m.pgs_id, batch, Value::Null)?.0;
            }
        }
        if ordinal == start {
            return invalid!("{}: the catalog pack has fewer terms than its manifest", m.pgs_id);
        }
    }
    if batch != last {
        return invalid!("{}: built {} of {} batches", m.pgs_id, batch - first, last - first);
    }
    Ok(lines)
}

/// Append one term's evidence row to the open batch, checked as `rows::build_row` and its reducer check it.
#[allow(clippy::too_many_arguments)]
fn row(
    shared: &Shared,
    m: &Opened,
    ordinal: u64,
    line: &str,
    duplicate: bool,
    d: &mut Described,
    batch: &mut Batch,
    hint: &mut (usize, usize),
) -> Result<()> {
    let mut store = [""; 64];
    let mut many = Vec::new();
    let values: &[&str] = {
        let mut n = 0;
        for field in line.split('\t') {
            if n < store.len() {
                store[n] = field;
            }
            n += 1;
        }
        if n <= store.len() {
            &store[..n]
        } else {
            many.extend(line.split('\t'));
            &many
        }
    };
    let values = &values[..values.len().min(m.columns.len())];
    shared.describe(m, values, duplicate, d)?;
    if let (Some(contig), Some(pos)) = (d.contig, d.pos) {
        batch.targets.push((contig, pos));
    }
    let disagree = || {
        Error::Invalid(format!(
            "PGS term {ordinal}: the pack's term does not agree with the source term"
        ))
    };
    let term = m.pack.columns.get(ordinal as usize - 1)?;
    let table = shared.texts.table;
    // The records at the pack's position.
    let position = match term.contig {
        0 => None,
        _ => table.locate(position_key(term.contig, term.pos), hint)?,
    };
    let mut call_text = None;
    let mut observed = false;
    let (status, effect_dosage, contribution) = match plan(&term, &Options::default()).0 {
        Plan::Unscorable(status) => {
            let wanted = if d.review {
                "model_term_requires_review"
            } else {
                "unresolved_orientation"
            };
            if status != wanted || (!d.review && d.resolved) {
                return Err(disagree());
            }
            (status, None, None)
        }
        Plan::Sequence { .. } => return Err(disagree()),
        Plan::Snv { key, effect_is_alt } => {
            let (contig, pos, r, a) = unpack_key(key);
            if d.review
                || !d.resolved
                || Some(contig) != d.contig
                || Some(u64::from(pos)) != d.pos
                || (r, a, effect_is_alt) != (d.ref_base, d.alt_base, d.effect_is_alt)
            {
                return Err(disagree());
            }
            let Some((block_index, at)) = table.locate(key, hint)? else {
                return invalid!("the genotype table has no call for term {ordinal}; extract with this pack");
            };
            let (block, text) = shared.texts.block(block_index)?;
            let entry = block.entry(at);
            let mine = called(&term, Some(entry), effect_is_alt, None)?;
            let call = match text.calls[at].get() {
                Some(call) => call,
                None => {
                    let mut lines: Vec<&str> = Vec::new();
                    if let Some((b, p)) = position {
                        let (block, _) = shared.texts.block(b)?;
                        for &id in block.record_ids(p) {
                            if !lines.contains(&block.record(id)) {
                                lines.push(block.record(id));
                            }
                        }
                    }
                    shared.texts.call(text, at, key, entry.state, &lines)?
                }
            };
            let state = entry.state.as_str();
            let agrees = if shared.passing.contains(&state) {
                let Some(alt) = call.alt_dosage else {
                    return invalid!("PGS term {ordinal}: pgsum call has no dosage");
                };
                let dose = if d.effect_is_alt {
                    alt
                } else {
                    2u8.checked_sub(alt).unwrap_or(u8::MAX)
                };
                match (expected(m, values, d.model, dose)?, &mine.contribution) {
                    (None, _) => mine.status == "model_term_requires_review" && mine.effect_dosage.is_none(),
                    (Some(want), Some(have)) => {
                        mine.status == "scorable_observation" && mine.effect_dosage == Some(dose) && same(&want, have)
                    }
                    (Some(_), None) => false,
                }
            } else {
                mine.status == state && mine.effect_dosage.is_none() && mine.contribution.is_none()
            };
            if !agrees {
                return Err(disagree());
            }
            call_text = Some(call);
            observed = matches!(entry.state, State::ObservedReference | State::ObservedVariant);
            (mine.status, mine.effect_dosage, mine.contribution)
        }
    };
    match batch.states.iter_mut().find(|(s, _)| *s == status) {
        Some((_, n)) => *n += 1,
        None => batch.states.push((status, 1)),
    }
    if status == "scorable_observation" {
        let Some(c) = contribution.as_ref().filter(|_| observed) else {
            return invalid!("Invalid PGS contribution evidence");
        };
        batch.sum.add(c);
    }

    let out = &mut batch.buffer;
    out.extend_from_slice(b"{\"call\":");
    match call_text {
        Some(c) => out.extend_from_slice(&c.json),
        None => out.extend_from_slice(b"null"),
    }
    out.extend_from_slice(b",\"clinical_use\":false,\"contribution\":");
    match &contribution {
        Some(c) => {
            out.push(b'"');
            push_contribution(out, c);
            out.push(b'"');
        }
        None => out.extend_from_slice(b"null"),
    }
    out.extend_from_slice(b",\"description\":");
    out.extend_from_slice(&d.description);
    out.extend_from_slice(b",\"effect_dosage\":");
    match effect_dosage {
        Some(dose) => out.push(b'0' + dose),
        None => out.extend_from_slice(b"null"),
    }
    out.extend_from_slice(b",\"ordinal\":");
    push_number(out, ordinal);
    out.extend_from_slice(b",\"orientation\":");
    out.extend_from_slice(&d.orientation);
    out.extend_from_slice(b",\"source_records\":[");
    if let Some((b, p)) = position {
        let (block, text) = shared.texts.block(b)?;
        let ids = block.record_ids(p);
        let mut written = 0;
        for (i, &id) in ids.iter().enumerate() {
            // Equal lines are the same record, kept once.
            if ids[..i].iter().any(|&j| j == id || block.record(j) == block.record(id)) {
                continue;
            }
            if written > 0 {
                out.push(b',');
            }
            let record = shared.texts.record(block, text, id)?;
            out.extend_from_slice(&record.json);
            batch.records.push(record.digest);
            written += 1;
        }
    }
    out.extend_from_slice(b"],\"source_row_sha256\":\"sha256:");
    let mut quoted = Vec::with_capacity(line.len() + 32);
    write_str(&mut quoted, line);
    quoted.extend_from_slice(b"}\n");
    let mut source_row = m.source_row.clone();
    source_row.update(&quoted);
    push_hex(out, &source_row.finalize());
    out.extend_from_slice(b"\",\"source_term\":{");
    let mut comma = false;
    for (key, i) in &m.fields.sorted {
        if let Some(value) = values.get(*i) {
            if comma {
                out.push(b',');
            }
            comma = true;
            out.extend_from_slice(key);
            write_str(out, value);
        }
    }
    out.extend_from_slice(b"},\"status\":\"");
    out.extend_from_slice(status.as_bytes());
    out.extend_from_slice(b"\"}");
    Ok(())
}

// ---------------------------------------------------------------------------------------------------------------
// The queue.

/// A model that is opened when its first run is taken and dropped after its last.
struct Slot {
    opened: Mutex<Option<std::result::Result<Arc<Opened>, String>>>,
    left: AtomicUsize,
}

/// Build every run of `runs` with `threads` workers. Writes one JSON line per batch, `{"model", "batch",
/// "result_sha256", "delta"}`, a run's lines together and in order, runs in any order; `model` is the index in
/// `runs.models`. A run left to the caller is one line `{"model", "first", "batches", "unsupported"}`. Returns the
/// number of batches built. The first error stops the workers.
pub fn build_all(
    table: &GenotypeTable,
    reference: &Reference,
    fasta: &Fasta,
    runs: &Runs,
    threads: usize,
    out: &mut (impl Write + Send),
) -> Result<u64> {
    if !table.header.states.contains_key(State::RecordsAtPosition.as_str()) {
        return invalid!("the genotype table was not extracted with --term-positions");
    }
    if table.header.policy.dosage_field != crate::dosage::Field::Gt {
        return invalid!("evidence rows need a genotype table of GT calls");
    }
    if runs.batch_size == 0 || runs.term_page == 0 {
        return invalid!("the batch size and the term page must be positive");
    }
    let support = |candidates| -> Result<Vec<u8>> {
        let mut text = Vec::new();
        write_value(&mut text, &rows::support(true, candidates, &runs.frequency_policy))?;
        Ok(text)
    };
    let shared = Shared {
        texts: Texts::new(table, reference, &runs.call_policy),
        fasta,
        runs,
        support: Support {
            not_applicable: support(0)?,
            not_installed: support(2)?,
        },
        passing: State::ALL
            .into_iter()
            .map(State::as_str)
            .filter(|s| runs.passing.iter().any(|p| p == s))
            .collect(),
    };
    let slots: Vec<Slot> = runs
        .models
        .iter()
        .map(|m| Slot {
            opened: Mutex::new(None),
            left: AtomicUsize::new(m.runs.len()),
        })
        .collect();
    let queue: Vec<(usize, (usize, usize))> = runs
        .models
        .iter()
        .enumerate()
        .flat_map(|(i, m)| m.runs.iter().map(move |r| (i, *r)))
        .collect();
    let (next, stop) = (AtomicUsize::new(0), AtomicBool::new(false));
    let output = Mutex::new((out, 0u64));
    let failed: OnceLock<Error> = OnceLock::new();
    let one = |index: usize, run: (usize, usize)| -> Result<()> {
        let (model, slot) = (&runs.models[index], &slots[index]);
        let opened = slot
            .opened
            .lock()
            .expect("no worker panics")
            .get_or_insert_with(|| Opened::new(model, table).map(Arc::new).map_err(|e| e.to_string()))
            .clone();
        let built = opened
            .map_err(Error::Invalid)
            .and_then(|m| build(&shared, &m, model, index, run));
        if slot.left.fetch_sub(1, Ordering::AcqRel) == 1 {
            *slot.opened.lock().expect("no worker panics") = None;
        }
        let (lines, batches) = match built {
            Ok(lines) => {
                let n = memchr::memchr_iter(b'\n', &lines).count() as u64;
                (lines, n)
            }
            Err(Error::Invalid(m)) if m.starts_with("unsupported:") => {
                let mut line = json!({"model": index, "first": run.0, "batches": run.1, "unsupported": m})
                    .to_string()
                    .into_bytes();
                line.push(b'\n');
                (line, 0)
            }
            Err(e) => return Err(e),
        };
        let mut output = output.lock().expect("no worker panics");
        output.0.write_all(&lines).map_err(Error::io("<rows>"))?;
        output.1 += batches;
        Ok(())
    };
    std::thread::scope(|scope| {
        for _ in 0..threads.clamp(1, queue.len().max(1)) {
            scope.spawn(|| {
                while !stop.load(Ordering::Relaxed)
                    && let Some(&(index, run)) = queue.get(next.fetch_add(1, Ordering::Relaxed))
                {
                    if let Err(e) = one(index, run) {
                        stop.store(true, Ordering::Relaxed);
                        let _ = failed.set(e);
                    }
                }
            });
        }
    });
    match failed.into_inner() {
        Some(e) => Err(e),
        None => Ok(output.into_inner().expect("no worker panics").1),
    }
}
