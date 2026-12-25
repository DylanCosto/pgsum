//! `row_sets::build_all` (many models, one shared table) against `rows::build` (one model, one task): the same
//! batch digests and checkpoint deltas for every synthetic score and for one generated score that combines
//! alleles, weights, weight models and review reasons at every position of the synthetic gVCF.

use std::fmt::Write as _;
use std::io::{Read, Write as _};
use std::path::{Path, PathBuf};

use pgsum::compile::{compile_file, reference_identity};
use pgsum::extract::{Options, ScanMode, extract};
use pgsum::genotypes::GenotypeTable;
use pgsum::pack::Pack;
use pgsum::reference::Reference;
use pgsum::row_sets::{self, Runs};
use pgsum::rows::{self, Fasta, Task};
use serde_json::{Value, json};

const GENERATED: &str = "PGS999990";

/// A scoring file with every pair of bases at every position, cycling through weights and models, then odd lines.
fn generated() -> String {
    let weights = [
        "0.1",
        "-0.1",
        "0",
        "-0",
        "0.000",
        "1E-7",
        "-1.0066E-7",
        "0.0000001",
        "0.000001",
        "12",
        "+3",
        "1E+2",
        ".5",
        "5.",
        "123456789012345678901234567890.5",
        "18446744073709551616",
        "-9999999999999999999",
        "",
        "NA",
        "1e-400",
        "0.12345678901234567890123",
    ];
    let flags = [
        ["", "", "", "", ""],
        ["True", "", "", "", ""],
        ["", "TRUE", "", "", ""],
        ["", "", "", "", "."],
        ["False", "false", "", "", ""],
        ["", "", "0", "0.25", "-1E-9"],
    ];
    let mut lines = Vec::new();
    let mut push = |chrom: &str, pos: &str, effect: &str, other: &str, i: usize| {
        let (w, f) = (weights[i % weights.len()], flags[(i / 5) % flags.len()]);
        let weight = if f[3].is_empty() { w } else { "" };
        lines.push(format!(
            "rs{i}\t1\t{effect}\t{other}\t{weight}\t{}\t{}\t{}\t{}\t{}\t{}\tENSEMBL\t{chrom}\t{pos}\t{}",
            f[2],
            f[3],
            f[4].trim_matches('.'),
            f[0],
            f[1],
            if i.is_multiple_of(41) {
                "a \"quoted\" \\ note"
            } else {
                ""
            },
            if i.is_multiple_of(37) { "False" } else { "True" },
        ));
    };
    let mut i = 0;
    for pos in 1..=30 {
        for effect in ["A", "C", "G", "T"] {
            for other in ["A", "C", "G", "T"] {
                push("1", &pos.to_string(), effect, other, i);
                i += 1;
            }
        }
    }
    for (chrom, pos, effect, other) in [
        ("X", "2", "A", "C"),
        ("X", "2", "C", "A"),
        ("Y", "2", "C", "A"),
        ("", "", "A", "C"),
        ("1", "", "A", "C"),
        ("1", "007", "T", "C"),
        ("1", "5000", "T", "C"),
        ("1", "4", "c", "t"),
        ("1", "4", "C", ""),
        ("1", "18", "GC", "G"),
        ("1", "18", "G", "GC"),
        ("1", "4", "*01:01", "T"),
        ("23", "4", "C", "T"),
        ("1", "4", "C/T", "T"),
    ] {
        for _ in 0..3 {
            push(chrom, pos, effect, other, i);
            i += 1;
        }
    }
    // A repeated source line.
    let copy = lines[20].clone();
    lines.push(copy);
    let mut text = format!(
        "###PGS CATALOG SCORING FILE - synthetic test fixture\n#format_version=2.0\n#pgs_id={GENERATED}\n\
         #variants_number={}\n#weight_type=beta\n#HmPOS_build=GRCh38\n",
        lines.len()
    );
    text.push_str(
        "rsID\tchr_name\teffect_allele\tother_allele\teffect_weight\tdosage_0_weight\tdosage_1_weight\t\
         dosage_2_weight\tis_dominant\tis_recessive\tvariant_description\thm_source\thm_chr\thm_pos\thm_match_pos\n",
    );
    for line in &lines {
        writeln!(text, "{line}").unwrap();
    }
    text
}

fn gunzip(path: &Path) -> String {
    let mut text = String::new();
    flate2::read::MultiGzDecoder::new(std::fs::File::open(path).unwrap())
        .read_to_string(&mut text)
        .unwrap();
    text
}

/// A catalog pack directory for a scoring file: its terms in order, its repeated lines, and the manifest fields
/// the builders read. Returns the number of terms.
fn catalog(dir: &Path, pgs_id: &str, text: &str, change: impl Fn(usize, &str) -> String) -> usize {
    std::fs::create_dir_all(dir).unwrap();
    let mut lines = text.lines().filter(|l| !l.starts_with('#'));
    let columns: Vec<&str> = lines.next().unwrap().split('\t').collect();
    let terms: Vec<String> = lines.enumerate().map(|(i, l)| change(i + 1, l)).collect();
    let db = rusqlite::Connection::open(dir.join("score.sqlite")).unwrap();
    db.execute_batch(
        "CREATE TABLE terms(ordinal INTEGER PRIMARY KEY, raw_line TEXT NOT NULL);
         CREATE TABLE duplicates(raw_line TEXT PRIMARY KEY, copies INTEGER NOT NULL);",
    )
    .unwrap();
    for (i, line) in terms.iter().enumerate() {
        db.execute("INSERT INTO terms VALUES(?,?)", (i as i64 + 1, line))
            .unwrap();
    }
    db.execute_batch("INSERT INTO duplicates SELECT raw_line,count(*) FROM terms GROUP BY raw_line HAVING count(*)>1")
        .unwrap();
    let manifest = json!({
        "pgs_id": pgs_id, "counts": {"terms": terms.len()}, "source_header": {"columns": columns},
    });
    std::fs::write(dir.join("manifest.json"), manifest.to_string()).unwrap();
    terms.len()
}

struct Fixture {
    out: PathBuf,
    table: GenotypeTable,
    reference: Reference,
    fasta: Fasta,
    /// (id, pack path, catalog directory, terms)
    models: Vec<(String, PathBuf, PathBuf, usize)>,
}

/// The scoring file without its terms at these positions of chr1.
fn without(text: &str, skip: &[&str]) -> String {
    let columns: Vec<&str> = text
        .lines()
        .find(|l| !l.starts_with('#'))
        .unwrap()
        .split('\t')
        .collect();
    let at = |name| columns.iter().position(|c| *c == name).unwrap();
    let (chrom, pos) = (at("hm_chr"), at("hm_pos"));
    text.lines()
        .filter(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            l.starts_with('#') || !(f[chrom] == "1" && skip.contains(&f[pos]))
        })
        .fold(String::new(), |out, l| out + l + "\n")
}

fn fixture(name: &str, skip: &[&str]) -> Fixture {
    let fixtures = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures");
    let out = std::env::temp_dir().join(format!("pgsum-row-sets-{name}-{}", std::process::id()));
    std::fs::create_dir_all(&out).unwrap();
    let reference_path = fixtures.join("synthetic.fa");
    let reference = Reference::open(&reference_path).unwrap();
    let identity = reference_identity(&reference).unwrap();
    let mut models = Vec::new();
    for id in [
        GENERATED,
        "PGS999994",
        "PGS999995",
        "PGS999996",
        "PGS999997",
        "PGS999998",
        "PGS999999",
    ] {
        let file = format!("{id}_hmPOS_GRCh38.txt.gz");
        let text = if id == GENERATED {
            generated()
        } else {
            gunzip(&fixtures.join(&file))
        };
        let text = without(&text, skip);
        let source = out.join(&file);
        let mut gz =
            flate2::write::GzEncoder::new(std::fs::File::create(&source).unwrap(), flate2::Compression::fast());
        gz.write_all(text.as_bytes()).unwrap();
        gz.finish().unwrap();
        let dir = out.join(format!("catalog-{id}"));
        let terms = catalog(&dir, id, &text, |_, l| l.to_owned());
        let metadata = out.join(format!("{id}.metadata.json"));
        let record = json!({
            "id": id, "name": "synthetic", "variants_number": terms, "weight_type": "beta",
            "matches_publication": true, "license": "CC0 1.0 (synthetic test fixture)",
        });
        std::fs::write(&metadata, record.to_string()).unwrap();
        compile_file(&source, Some(&metadata), &reference, &identity, None, &out).unwrap();
        models.push((id.to_owned(), out.join(format!("{id}.pgsp")), dir, terms));
    }
    let options = Options {
        dosage_field: pgsum::dosage::Field::Gt,
        targets_cache: None,
        haploid_xy_as_homozygous: false,
        accept_missing_quality: false,
        skip_structural_alleles: false,
        merge_split_records: false,
        term_positions: true,
        sample: None,
        scan: ScanMode::Full,
        threads: 2,
    };
    let packs: Vec<PathBuf> = models.iter().map(|m| m.1.clone()).collect();
    let (table, _) = extract(
        &fixtures.join("synthetic.g.vcf.gz"),
        &reference,
        &identity,
        &packs,
        &options,
    )
    .unwrap();
    let path = out.join("synthetic.pgsg");
    table.write(&path).unwrap();
    Fixture {
        table: GenotypeTable::open(&path).unwrap(),
        fasta: Fasta::open(&reference_path).unwrap(),
        reference,
        models,
        out,
    }
}

fn common(batch_size: usize) -> Value {
    json!({
        "batch_size": batch_size, "row_bytes_bound": 1 << 24, "term_page": 5, "page_bytes": 1 << 20,
        "identity": {"schema": "test-v1", "zeta": 1.5, "assembly": "GRCh38"},
        "static": {"sample_id": "SYNTH", "loci": []},
        "call_policy": "caller-policy-v1", "passing": ["observed_reference", "observed_variant"],
        "frequency_policy": {"id": "p", "z": 1.959963984540054},
    })
}

type Batch = (u64, String, Value);

/// Batches of one model by the reference builder, as (batch, digest, delta).
fn one_by_one(f: &Fixture, m: usize, batch_size: usize, run: (usize, usize)) -> pgsum::Result<Vec<Batch>> {
    let (_, pack, dir, _) = &f.models[m];
    let mut task = common(batch_size);
    for (k, v) in [
        ("first", json!(run.0)),
        ("batches", json!(run.1)),
        ("inputs_sha256", json!(format!("inputs-{m}"))),
        ("pack_sha256", json!(format!("pack-{m}"))),
        ("keep", json!(false)),
    ] {
        task[k] = v;
    }
    let task = Task::parse(&task.to_string()).unwrap();
    let mut out = Vec::new();
    rows::build(
        &Pack::open(pack).unwrap(),
        &f.table,
        &f.reference,
        &f.fasta,
        dir,
        &task,
        &mut out,
    )?;
    Ok(batches(&lines(&out)))
}

fn batches(built: &[Value]) -> Vec<Batch> {
    let mut out: Vec<Batch> = built
        .iter()
        .map(|v| {
            (
                v["batch"].as_u64().unwrap(),
                v["result_sha256"].as_str().unwrap().to_owned(),
                v["delta"].clone(),
            )
        })
        .collect();
    out.sort_by_key(|b| b.0);
    out
}

fn lines(out: &[u8]) -> Vec<Value> {
    std::str::from_utf8(out)
        .unwrap()
        .lines()
        .map(|l| serde_json::from_str(l).unwrap())
        .collect()
}

fn runs(f: &Fixture, batch_size: usize, run: usize) -> Value {
    let mut runs = common(batch_size);
    runs["models"] = f
        .models
        .iter()
        .enumerate()
        .map(|(m, (_, pack, dir, terms))| {
            let batches = terms.div_ceil(batch_size);
            json!({
                "pack": pack, "catalog": dir, "inputs_sha256": format!("inputs-{m}"), "pack_sha256": format!("pack-{m}"),
                "runs": (0..batches).step_by(run).map(|b| [b, run.min(batches - b)]).collect::<Vec<_>>(),
            })
        })
        .collect();
    runs
}

fn all(f: &Fixture, runs: &Value, threads: usize) -> pgsum::Result<Vec<Value>> {
    let mut out = Vec::new();
    row_sets::build_all(
        &f.table,
        &f.reference,
        &f.fasta,
        &Runs::parse(&runs.to_string())?,
        threads,
        &mut out,
    )?;
    Ok(lines(&out))
}

/// Terms at these positions of chr1 have a call without the fields a row is checked against (a sample filter, a
/// reference block that starts at another base): both builders refuse them.
const REFUSED: [&str; 2] = ["7", "23"];

#[test]
fn every_term_alone_equals_the_one_model_builder() {
    let f = fixture("alone", &[]);
    let mut statuses = std::collections::BTreeSet::new();
    let mut refused = 0;
    for m in 0..f.models.len() {
        for batch in 0..f.models[m].3 {
            let mut one = runs(&f, 1, 1);
            one["models"] = json!([one["models"][m]]);
            one["models"][0]["runs"] = json!([[batch, 1]]);
            match (one_by_one(&f, m, 1, (batch, 1)), all(&f, &one, 1)) {
                (Ok(want), Ok(built)) => {
                    assert_eq!(batches(&built), want, "{} term {}", f.models[m].0, batch + 1);
                    statuses.extend(want[0].2["states"].as_object().unwrap().keys().cloned());
                }
                (Err(_), Err(_)) => refused += 1,
                (want, built) => panic!("{} term {}: {want:?} against {built:?}", f.models[m].0, batch + 1),
            }
        }
    }
    assert!(refused > 0);
    // The generated score meets every kind of outcome.
    for status in [
        "scorable_observation",
        "model_term_requires_review",
        "unresolved_orientation",
        "low_quality",
        "unknown_no_record",
    ] {
        assert!(statuses.contains(status), "{status} is not covered: {statuses:?}");
    }
    std::fs::remove_dir_all(&f.out).unwrap();
}

#[test]
fn batches_equal_the_one_model_builder() {
    let f = fixture("equal", &REFUSED);
    for (batch_size, run, threads) in [(3, 2, 3), (64, 1, 1), (2000, 25, 2)] {
        let built = all(&f, &runs(&f, batch_size, run), threads).unwrap();
        for m in 0..f.models.len() {
            let mine: Vec<Value> = built.iter().filter(|v| v["model"] == m).cloned().collect();
            let want = one_by_one(&f, m, batch_size, (0, 100_000)).unwrap();
            assert_eq!(want.len(), f.models[m].3.div_ceil(batch_size));
            assert_eq!(batches(&mine), want, "{} in batches of {batch_size}", f.models[m].0);
        }
    }
    std::fs::remove_dir_all(&f.out).unwrap();
}

#[test]
fn a_run_with_non_ascii_text_is_left_to_the_caller() {
    let mut f = fixture("text", &REFUSED);
    let fixtures = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures");
    let dir = f.out.join("catalog-text");
    let source = without(&gunzip(&fixtures.join("PGS999998_hmPOS_GRCh38.txt.gz")), &REFUSED);
    catalog(&dir, "PGS999998", &source, |ordinal, l| {
        if ordinal == 8 {
            l.replace("ENSEMBL", "\u{c9}NSEMBL")
        } else {
            l.to_owned()
        }
    });
    f.models.retain(|m| m.0 == "PGS999998");
    f.models[0].2 = dir;
    let built = all(&f, &runs(&f, 3, 2), 2).unwrap();
    let left: Vec<&Value> = built.iter().filter(|v| v.get("unsupported").is_some()).collect();
    assert_eq!(left.len(), 1);
    // Term 8 is in batch 2, the first of the second run of two batches.
    assert_eq!(
        (&left[0]["model"], &left[0]["first"], &left[0]["batches"]),
        (&json!(0), &json!(2), &json!(2))
    );
    assert_eq!(built.len(), 1 + f.models[0].3.div_ceil(3) - 2);
    std::fs::remove_dir_all(&f.out).unwrap();
}

/// A catalog pack that is not the one the pack was compiled from is refused, whichever field differs.
#[test]
fn a_source_term_that_differs_from_the_pack_is_refused() {
    let mut f = fixture("differs", &REFUSED);
    let fixtures = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures");
    let source = without(&gunzip(&fixtures.join("PGS999998_hmPOS_GRCh38.txt.gz")), &REFUSED);
    f.models.retain(|m| m.0 == "PGS999998");
    for (name, from, to) in [
        ("weight", "\t0.4\t", "\t0.41\t"),
        ("weight-digits", "\t0.4\t", "\t0.40\t"),
        ("alleles", "\tC\tT\t0.4", "\tT\tC\t0.4"),
        ("position", "ENSEMBL\t1\t4", "ENSEMBL\t1\t5"),
        ("palindrome", "\tC\tT\t0.4", "\tA\tT\t0.4"),
    ] {
        let dir = f.out.join(format!("catalog-{name}"));
        let changed = std::cell::Cell::new(0);
        catalog(&dir, "PGS999998", &source, |_, l| {
            let new = l.replacen(from, to, 1);
            changed.set(changed.get() + usize::from(new != l));
            new
        });
        assert_eq!(changed.get(), 1, "{name}");
        f.models[0].2 = dir;
        let e = all(&f, &runs(&f, 3, 2), 2).expect_err(name).to_string();
        assert!(e.contains("PGS term 4"), "{name}: {e}");
    }
    std::fs::remove_dir_all(&f.out).unwrap();
}
