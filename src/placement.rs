//! Placing a score within one reference group of a PLINK panel (`score --reference-panel <panel>.bed`).
//!
//! The panel is a PLINK 1 fileset (`.bed`, `.bim`, `.fam`) with biallelic lines, `A1` the ALT and `A2` the REF
//! allele, multi-allelic sites split into one line per ALT (as `plink2 --make-bed` writes them). A groups file
//! names each sample's group; every listed panel sample is scored, and the sample is placed among one group.
//!
//! The term set is the sample's own:
//! * each term scorable for the sample is matched to the panel line at its position with the same allele pair.
//!   An effect allele equal to the line's ALT adds `w × ALT dosage`; one equal to its REF adds
//!   `2w − w × (ALT dosage of every single-base line there with that REF)`, exact on split multi-allelic sites.
//!   A missing panel genotype takes the dosage `2 × f`, `f` the ALT frequency among the group's called samples.
//! * a scorable term with no panel line gets, for everyone, the expected value `w × 2 × f` from the frequency
//!   table (`--fill-frequencies`), replacing the sample's own contribution; one that cannot be filled is left
//!   out for everyone and reported, with a sensitivity result that gives it a homozygous-reference dosage in
//!   every panel sample instead.
//! * the sample's filled terms (`fill`) add the same amount to everyone, and its omitted terms nothing.
//!
//! Panel scores are exact sums. The placement uses their nearest floating-point values: the mid-rank
//! percentile `100 × (#{ref < x} + ½ #{ref = x}) / n`, the mean, the sample SD (`n − 1`), and
//! `Z = (x − mean) / SD`, with sums as Python's `math.fsum` computes them.

use std::collections::{BTreeMap, HashMap};
use std::fs::File;
use std::io::Write;
use std::path::{Path, PathBuf};

use num_bigint::BigInt;
use num_traits::{Signed, ToPrimitive, Zero};
use rayon::prelude::*;
use serde::{Deserialize, Serialize};

use crate::decimal::Decimal;
use crate::fill::Outcome as FillOutcome;
use crate::frequencies::FrequencyTable;
use crate::genotypes::{GenotypeTable, unpack_key};
use crate::pack::Pack;
use crate::score::{Coefficient, Contribution, ExactSum, Options, Plan};
use crate::term::{CONTIGS, contig_code_of_name};
use crate::{Error, Result, invalid};

/// A panel line. An allele that is not one letter is 0: placement reads single-base alleles only.
#[derive(Clone, Copy)]
struct PanelLine {
    contig: u8,
    pos: u32,
    reference: u8,
    alt: u8,
}

fn position_key(contig: u8, pos: u32) -> u64 {
    (contig as u64) << 32 | pos as u64
}

/// The lines of a piece of a bim, or its first invalid line and, when that is what is wrong, its position field.
type BimPiece = std::result::Result<Vec<PanelLine>, (usize, Option<String>)>;

/// The bytes of a bim read at a time by one thread.
const BIM_CHUNK: usize = 4 << 20;

/// A PLINK 1 panel, memory-mapped.
pub struct PlinkPanel {
    pub path: PathBuf,
    pub samples: Vec<String>,
    /// Per line: contig code, position, REF (`A2`), ALT (`A1`).
    lines: Vec<PanelLine>,
    /// The lines' `(position_key, line)`, in that order.
    by_position: Vec<(u64, u32)>,
    bed: memmap2::Mmap,
    bytes_per_line: usize,
}

impl PlinkPanel {
    pub fn open(bed: &Path) -> Result<PlinkPanel> {
        let with = |ext: &str| bed.with_extension(ext);
        let fam = std::fs::read_to_string(with("fam")).map_err(Error::io(with("fam")))?;
        let samples: Vec<String> = fam
            .lines()
            .filter(|l| !l.trim().is_empty())
            .map(|l| l.split_whitespace().nth(1).unwrap_or_default().to_owned())
            .collect();
        let bim = std::fs::read_to_string(with("bim")).map_err(Error::io(with("bim")))?;
        // Pieces that end at a line end, read in parallel. A piece's error is its first invalid line, counted from
        // the start of the piece.
        let mut pieces = Vec::new();
        let mut rest = bim.as_str();
        while !rest.is_empty() {
            let end = match rest.as_bytes().get(BIM_CHUNK..) {
                Some(tail) => tail
                    .iter()
                    .position(|&b| b == b'\n')
                    .map_or(rest.len(), |i| BIM_CHUNK + i + 1),
                None => rest.len(),
            };
            let (piece, after) = rest.split_at(end);
            pieces.push(piece);
            rest = after;
        }
        let read: Vec<BimPiece> = pieces
            .par_iter()
            .map(|piece| {
                piece
                    .lines()
                    .filter(|l| !l.trim().is_empty())
                    .enumerate()
                    .map(|(i, line)| {
                        let mut fields = line.split_whitespace();
                        let mut next = || fields.next().ok_or((i, None));
                        let (chrom, _id, _cm, pos, a1, a2) = (next()?, next()?, next()?, next()?, next()?, next()?);
                        if fields.next().is_some() {
                            return Err((i, None));
                        }
                        let contig = match chrom {
                            "PAR1" | "PAR2" => 23,
                            _ => contig_code_of_name(chrom).unwrap_or(0),
                        };
                        let letter = |a: &str| if let [b] = a.as_bytes() { *b } else { 0 };
                        Ok(PanelLine {
                            contig,
                            pos: pos.parse().map_err(|_| (i, Some(pos.to_owned())))?,
                            reference: letter(a2),
                            alt: letter(a1),
                        })
                    })
                    .collect()
            })
            .collect();
        let mut lines = Vec::new();
        for piece in read {
            match piece {
                Ok(more) => lines.extend(more),
                Err((_, Some(pos))) => return invalid!("{}: invalid position {pos}", with("bim").display()),
                Err((i, None)) => {
                    return invalid!(
                        "{}: line {} does not have six fields",
                        with("bim").display(),
                        lines.len() + i + 1
                    );
                }
            }
        }
        let mut by_position: Vec<(u64, u32)> = lines
            .par_iter()
            .enumerate()
            .map(|(i, l)| (position_key(l.contig, l.pos), i as u32))
            .collect();
        by_position.par_sort_unstable();
        let file = File::open(bed).map_err(Error::io(bed))?;
        // SAFETY: the panel is read-only while it is used.
        let map = unsafe { memmap2::Mmap::map(&file) }.map_err(Error::io(bed))?;
        let bytes_per_line = samples.len().div_ceil(4);
        if map.get(..3) != Some([0x6c, 0x1b, 0x01].as_slice()) || map.len() != 3 + bytes_per_line * lines.len() {
            return invalid!(
                "{}: not a SNP-major PLINK 1 .bed of {} samples × {} lines",
                bed.display(),
                samples.len(),
                lines.len()
            );
        }
        Ok(PlinkPanel {
            path: bed.to_owned(),
            samples,
            lines,
            by_position,
            bed: map,
            bytes_per_line,
        })
    }

    /// The lines at a position. Terms mostly come in position order, so the search starts at `hint` (the end of
    /// the previous one) and widens from there.
    fn lines_at(&self, contig: u8, pos: u32, hint: &mut usize) -> &[(u64, u32)] {
        let key = position_key(contig, pos);
        let index = &self.by_position;
        let mut low = (*hint).min(index.len());
        if low > 0 && index[low - 1].0 >= key {
            low = 0;
        }
        let mut step = 16;
        while index.get(low + step).is_some_and(|(k, _)| *k < key) {
            low += step;
            step *= 2;
        }
        let high = (low + step).min(index.len());
        let start = low + index[low..high].partition_point(|(k, _)| *k < key);
        let count = index[start..].iter().take_while(|(k, _)| *k == key).count();
        *hint = start + count;
        &index[start..start + count]
    }

    /// The packed genotypes of `line`.
    fn row(&self, line: u32) -> &[u8] {
        let start = 3 + line as usize * self.bytes_per_line;
        &self.bed[start..start + self.bytes_per_line]
    }

    /// ALT dosage of every sample at `line` (`None` when missing).
    fn dosages(&self, line: u32) -> impl Iterator<Item = Option<u8>> + '_ {
        let bytes = self.row(line);
        (0..self.samples.len()).map(move |s| match (bytes[s / 4] >> (2 * (s % 4))) & 3 {
            0 => Some(2),
            2 => Some(1),
            3 => Some(0),
            _ => None,
        })
    }
}

/// Each panel sample's group, from a TSV with a `sample` column and the group column.
pub fn read_groups(path: &Path, column: &str) -> Result<HashMap<String, String>> {
    let text = std::fs::read_to_string(path).map_err(Error::io(path))?;
    let mut lines = text.lines();
    let header: Vec<&str> = lines.next().unwrap_or_default().split('\t').map(str::trim).collect();
    let (Some(s), Some(g)) = (
        header.iter().position(|h| *h == "sample"),
        header.iter().position(|h| *h == column),
    ) else {
        return invalid!(
            "{}: needs a header with `sample` and `{column}` columns",
            path.display()
        );
    };
    Ok(lines
        .filter(|l| !l.trim().is_empty())
        .filter_map(|l| {
            let f: Vec<&str> = l.split('\t').map(str::trim).collect();
            Some(((*f.get(s)?).to_owned(), (*f.get(g)?).to_owned()))
        })
        .collect())
}

/// Python's `math.fsum`: the correctly rounded sum (Shewchuk's partials).
pub fn fsum(values: impl IntoIterator<Item = f64>) -> f64 {
    let mut partials: Vec<f64> = Vec::new();
    for mut x in values {
        let mut i = 0;
        for j in 0..partials.len() {
            let mut y = partials[j];
            if x.abs() < y.abs() {
                std::mem::swap(&mut x, &mut y);
            }
            let hi = x + y;
            let lo = y - (hi - x);
            if lo != 0.0 {
                partials[i] = lo;
                i += 1;
            }
            x = hi;
        }
        partials.truncate(i);
        partials.push(x);
    }
    // Round the partials' exact sum, as CPython does.
    let mut n = partials.len();
    if n == 0 {
        return 0.0;
    }
    n -= 1;
    let mut hi = partials[n];
    let mut lo = 0.0;
    while n > 0 {
        n -= 1;
        let x = hi;
        let y = partials[n];
        hi = x + y;
        let yr = hi - x;
        lo = y - yr;
        if lo != 0.0 {
            break;
        }
    }
    if n > 0 && ((lo < 0.0 && partials[n - 1] < 0.0) || (lo > 0.0 && partials[n - 1] > 0.0)) {
        let y = lo * 2.0;
        let x = hi + y;
        let yr = x - hi;
        if y == yr {
            hi = x;
        }
    }
    hi
}

#[derive(Clone, Debug, Serialize, Deserialize, PartialEq)]
pub struct Distribution {
    pub n: u64,
    pub mean: f64,
    pub sd: f64,
    pub min: f64,
    pub max: f64,
    pub n_below: u64,
    pub n_equal: u64,
    pub n_above: u64,
    pub percentile: f64,
    /// Undefined (JSON null) for fewer than two reference samples or zero score variance.
    pub z: Option<f64>,
}

/// The sample's place among `reference`.
pub fn distribution(x: f64, reference: &[f64]) -> Distribution {
    let n = reference.len();
    let below = reference.iter().filter(|v| **v < x).count();
    let equal = reference.iter().filter(|v| **v == x).count();
    let mean = fsum(reference.iter().copied()) / n as f64;
    let sd = (fsum(reference.iter().map(|v| (v - mean) * (v - mean))) / (n as f64 - 1.0)).sqrt();
    Distribution {
        n: n as u64,
        mean,
        sd,
        min: reference.iter().copied().fold(f64::INFINITY, f64::min),
        max: reference.iter().copied().fold(f64::NEG_INFINITY, f64::max),
        n_below: below as u64,
        n_equal: equal as u64,
        n_above: (n - below - equal) as u64,
        percentile: 100.0 * (below as f64 + 0.5 * equal as f64) / n as f64,
        z: (n >= 2 && sd > 0.0).then_some((x - mean) / sd),
    }
}

/// An omitted term: its ordinal, position, alleles, weight, the sample's contribution and the reason.
#[derive(Clone, Debug, Serialize, Deserialize, PartialEq)]
pub struct OmittedTerm {
    pub ordinal: u64,
    pub contig: String,
    pub pos: u32,
    pub ref_allele: String,
    pub alt: String,
    pub effect_allele: String,
    pub weight: String,
    pub sample_contribution: String,
    pub reason: String,
}

#[derive(Clone, Debug, Serialize, Deserialize, PartialEq)]
pub struct PlacementTerms {
    /// Terms scorable for the sample.
    pub observed: u64,
    pub matched_in_panel: u64,
    pub absent_from_panel: u64,
    pub absent_filled: u64,
    pub absent_omitted: u64,
    /// Matched terms by how they were expressed on panel lines.
    pub matched_by: BTreeMap<String, u64>,
    /// Panel lines with a non-zero coefficient.
    pub panel_lines_scored: u64,
}

#[derive(Clone, Debug, Serialize, Deserialize, PartialEq)]
pub struct GroupPlacement {
    pub panel: String,
    pub group_column: String,
    pub group: String,
    /// Panel samples scored (listed in the groups file).
    pub samples_scored: u64,
    /// The sample's score over the placement's term set, and what it is made of.
    pub sample_score: String,
    pub raw_score: String,
    pub sample_fill_sum: String,
    pub absent_fill: String,
    pub absent_filled_sample_contribution: String,
    pub terms: PlacementTerms,
    /// `2w` summed over matched terms whose effect allele is the panel line's REF.
    pub effect_is_ref_constant: String,
    pub reference: Distribution,
    pub omitted: Vec<OmittedTerm>,
    pub omitted_abs_weight: String,
    pub omitted_sample_contribution: String,
    /// The omitted terms kept for the sample and given a homozygous-reference dosage in every panel sample.
    pub sensitivity_absent_as_homozygous_reference: SensitivityResult,
    pub missing_genotypes: MissingGenotypes,
    /// Where the sample's deviation from the group mean comes from.
    pub contributions: Contributions,
    /// Each scored panel sample's exact score (see `write_scores`).
    #[serde(skip)]
    pub scores: Vec<(String, String, Decimal)>,
}

/// A named interval (BED: 0-based start, end).
#[derive(Clone, Debug, PartialEq)]
pub struct Region {
    pub name: String,
    pub contig: u8,
    pub start0: u64,
    pub end: u64,
}

/// Regions from a BED file (plain or gzip); each named by its fourth column, else the file's name.
pub fn read_regions(path: &Path) -> Result<Vec<Region>> {
    let bytes = std::fs::read(path).map_err(Error::io(path))?;
    let text = if bytes.starts_with(&[0x1f, 0x8b]) {
        let mut s = String::new();
        std::io::Read::read_to_string(&mut flate2::read::MultiGzDecoder::new(&bytes[..]), &mut s)
            .map_err(Error::io(path))?;
        s
    } else {
        String::from_utf8(bytes).map_err(|_| Error::Invalid(format!("{}: not text", path.display())))?
    };
    let stem = path
        .file_name()
        .map(|n| {
            n.to_string_lossy()
                .trim_end_matches(".gz")
                .trim_end_matches(".bed")
                .to_owned()
        })
        .unwrap_or_default();
    text.lines()
        .filter(|l| !l.trim().is_empty() && !l.starts_with('#') && !l.starts_with("track"))
        .map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            let bad = || Error::Invalid(format!("{}: invalid line {l:?}", path.display()));
            Ok(Region {
                name: f.get(3).map_or(stem.clone(), |n| (*n).to_owned()),
                contig: contig_code_of_name(f.first().ok_or_else(bad)?).ok_or_else(bad)?,
                start0: f.get(1).and_then(|v| v.parse().ok()).ok_or_else(bad)?,
                end: f.get(2).and_then(|v| v.parse().ok()).ok_or_else(bad)?,
            })
        })
        .collect()
}

/// Window size for `Contributions::top_window` (fixed windows aligned to the contig start).
pub const WINDOW: u32 = 1_000_000;

#[derive(Clone, Debug, Serialize, Deserialize, PartialEq)]
pub struct RegionContribution {
    pub name: String,
    pub contig: String,
    pub start0: u64,
    pub end: u64,
    pub contribution: f64,
    /// `contribution / deviation`.
    pub share: Option<f64>,
    pub lines: u64,
}

#[derive(Clone, Debug, Serialize, Deserialize, PartialEq)]
pub struct Contributions {
    /// The sample's deviation from the group mean, summed over panel lines.
    pub deviation: f64,
    pub lines: u64,
    /// The 1 Mb window contributing most in the deviation's direction.
    pub top_window: Option<RegionContribution>,
    /// Each region given with `--contribution-region`.
    pub regions: Vec<RegionContribution>,
}

#[derive(Clone, Debug, Serialize, Deserialize, PartialEq)]
pub struct SensitivityResult {
    pub reference_shift: String,
    pub percentile: f64,
    /// Undefined (JSON null) for fewer than two reference samples or zero score variance.
    pub z: Option<f64>,
    pub mean: f64,
    pub sd: f64,
}

#[derive(Clone, Debug, Serialize, Deserialize, PartialEq)]
pub struct MissingGenotypes {
    pub samples_with_missing: u64,
    pub max_per_sample: u64,
    pub total: u64,
}

fn to_big(c: &Contribution) -> BigInt {
    let m = match &c.coefficient {
        Coefficient::Small(v) => BigInt::from(*v),
        Coefficient::Big(v) => v.clone(),
    };
    if c.negative { -m } else { m }
}

fn scaled(c: &Contribution, exponent: i64) -> BigInt {
    to_big(c) * BigInt::from(10u8).pow((c.exponent - exponent) as u32)
}

fn decimal_of(value: &BigInt, exponent: i64) -> Decimal {
    Decimal {
        negative: value.is_negative(),
        coefficient: value.abs().to_string(),
        exponent,
    }
}

fn contribution_of(d: &Decimal) -> Contribution {
    Contribution {
        negative: d.negative,
        coefficient: Coefficient::Big(d.coefficient.parse().expect("digits")),
        exponent: d.exponent,
    }
}

fn to_f64(d: &Decimal) -> f64 {
    d.to_python_string().parse().unwrap_or(f64::NAN)
}

/// A term scorable for the sample.
struct Observed {
    ordinal: u64,
    contig: u8,
    pos: u32,
    ref_allele: u8,
    alt: u8,
    effect: u8,
    /// The sample's effect-allele dosage.
    dosage: f64,
    /// `w` (multiplier 1) and the sample's contribution.
    weight: Contribution,
    contribution: Contribution,
}

/// Positions of the terms scorable for the sample (the lines a panel needs for `place`).
pub fn scorable_positions(
    pack: &Pack,
    genotypes: &GenotypeTable,
    options: &Options,
    _sex: Option<crate::score::Sex>,
) -> Result<Vec<(u8, u32)>> {
    let mut out = Vec::new();
    for term in pack.terms_from(0) {
        let term = term?;
        if crate::score::outcome(&term, genotypes, options)?.contribution.is_some() && term.contig != 0 {
            out.push((term.contig, term.pos));
        }
    }
    Ok(out)
}

/// Samples as a mask over the packed genotypes of a panel line: `01` at each sample's two bits.
struct GenotypeMask(Vec<u8>);

impl GenotypeMask {
    fn new(samples: &[bool]) -> GenotypeMask {
        let mut mask = vec![0u8; samples.len().div_ceil(4)];
        for (s, _) in samples.iter().enumerate().filter(|(_, on)| **on) {
            mask[s / 4] |= 1 << (2 * (s % 4));
        }
        GenotypeMask(mask)
    }

    /// The ALT alleles and the called samples among the mask's samples.
    fn alt_and_called(&self, row: &[u8]) -> (u64, u64) {
        let (mut alt, mut called) = (0u64, 0u64);
        for (w, m) in row.chunks(8).zip(self.0.chunks(8)) {
            // PLINK codes: 00 two ALT, 01 missing, 10 one ALT, 11 none.
            let (w, m) = (word(w), word(m));
            let (low, high) = (w & m, (w >> 1) & m);
            called += (m & !(low & !high)).count_ones() as u64;
            alt += 2 * (m & !low & !high).count_ones() as u64 + (high & !low).count_ones() as u64;
        }
        (alt, called)
    }

    /// The mask's samples whose genotype is missing, in order.
    fn missing<'a>(&'a self, row: &'a [u8]) -> impl Iterator<Item = usize> + 'a {
        row.chunks(8).zip(self.0.chunks(8)).enumerate().flat_map(|(i, (w, m))| {
            let (w, m) = (word(w), word(m));
            let mut bits = w & !(w >> 1) & m;
            std::iter::from_fn(move || {
                let bit = (bits != 0).then(|| bits.trailing_zeros() as usize)?;
                bits &= bits - 1;
                Some(32 * i + bit / 2)
            })
        })
    }
}

fn word(bytes: &[u8]) -> u64 {
    let mut b = [0u8; 8];
    b[..bytes.len()].copy_from_slice(bytes);
    u64::from_le_bytes(b)
}

/// The ALT frequency for a count of ALT alleles among called samples.
fn frequency((alt, called): (u64, u64)) -> f64 {
    if called == 0 {
        f64::NAN
    } else {
        alt as f64 / (2 * called) as f64
    }
}

/// A scored line whose coefficient fits 128-bit sums.
struct IntegerLine {
    /// Its place among the scored lines.
    index: usize,
    line: u32,
    value: i128,
    /// The place of its exponent among the exponents used.
    bucket: usize,
}

/// The lines one thread sums at a time.
const LINE_CHUNK: usize = 4096;

/// A chunk's sums, per sample.
struct LineSums {
    /// Per exponent, then per sample.
    sums: Vec<i128>,
    imputed: Vec<f64>,
    missing: Vec<u64>,
    /// Per line of the chunk: the group's ALT alleles and called samples.
    group_counts: Vec<(u64, u64)>,
}

/// Coefficients below this are summed in 64 bits: `LINE_CHUNK` lines × 2 alleles × 2^49 < 2^63.
const NARROW: u128 = 1 << 49;

fn sum_lines(panel: &PlinkPanel, chunk: &[IntegerLine], exponents: &[i64], group: &GenotypeMask) -> LineSums {
    let n = panel.samples.len();
    let everyone = GenotypeMask::new(&vec![true; n]);
    let (mut sums, mut imputed, mut missing) = (vec![0i128; exponents.len() * n], vec![0f64; n], vec![0u64; n]);
    let mut group_counts = Vec::with_capacity(chunk.len());
    let mut narrow: Vec<Vec<(i64, &[u8])>> = vec![Vec::new(); exponents.len()];
    for l in chunk {
        let row = panel.row(l.line);
        let counts = group.alt_and_called(row);
        group_counts.push(counts);
        for s in everyone.missing(row) {
            imputed[s] += l.value as f64 * 10f64.powi(exponents[l.bucket] as i32) * 2.0 * frequency(counts);
            missing[s] += 1;
        }
        if l.value.unsigned_abs() < NARROW {
            narrow[l.bucket].push((l.value as i64, row));
        } else {
            let sums = &mut sums[l.bucket * n..(l.bucket + 1) * n];
            for (sum, d) in sums.iter_mut().zip(panel.dosages(l.line)) {
                *sum += l.value * d.unwrap_or(0) as i128;
            }
        }
    }
    let mut here = vec![[0i64; 4]; panel.bytes_per_line];
    for (rows, sums) in narrow.iter().zip(sums.chunks_mut(n)) {
        if rows.is_empty() {
            continue;
        }
        here.fill([0; 4]);
        for four in rows.chunks(4) {
            add_four(four, &mut here);
        }
        for (sum, x) in sums.iter_mut().zip(here.as_flattened()) {
            *sum += *x as i128;
        }
    }
    LineSums {
        sums,
        imputed,
        missing,
        group_counts,
    }
}

/// Add up to four lines' `coefficient × ALT dosage` to every sample's sum (a missing genotype adds nothing). The
/// four genotypes of a sample index a table of their 256 possible sums.
fn add_four(lines: &[(i64, &[u8])], sums: &mut [[i64; 4]]) {
    let empty = vec![0u8; if lines.len() < 4 { sums.len() } else { 0 }];
    let line = |i: usize| lines.get(i).copied().unwrap_or((0, &empty));
    let [(c0, a), (c1, b), (c2, c), (c3, d)] = [line(0), line(1), line(2), line(3)];
    // PLINK codes: 0 two ALT, 1 missing, 2 one, 3 none.
    let add = |c: i64, code: usize| [2 * c, 0, c, 0][code & 3];
    let mut table = [0i64; 256];
    for (x, sum) in table.iter_mut().enumerate() {
        *sum = add(c0, x) + add(c1, x >> 2) + add(c2, x >> 4) + add(c3, x >> 6);
    }
    for ((((sums, &a), &b), &c), &d) in sums.iter_mut().zip(a).zip(b).zip(c).zip(d) {
        let genotypes = u32::from_le_bytes([a, b, c, d]);
        for (k, sum) in sums.iter_mut().enumerate() {
            // One sample's two bits of each line, brought together in the top byte.
            let two = (genotypes >> (2 * k)) & 0x0303_0303;
            *sum += table[(two.wrapping_mul(0x0104_1040) >> 24) as usize];
        }
    }
}

/// The terms one thread reads at a time.
const TERM_CHUNK: usize = 1 << 16;

/// A term's weight, added to the coefficient of a panel line (with the opposite sign for `negate`).
struct Added<'a> {
    line: u32,
    negate: bool,
    /// The sample's ALT dosage on the line, as this term reads it.
    sample_alt: f64,
    weight: &'a Contribution,
}

/// How a run of terms matched the panel.
#[derive(Default)]
struct Matched<'a> {
    added: Vec<Added<'a>>,
    constant: ExactSum,
    matched_by: BTreeMap<&'static str, u64>,
    absent_fill: ExactSum,
    absent_actual: ExactSum,
    omitted_abs: ExactSum,
    omitted_sample: ExactSum,
    homref_shift: ExactSum,
    matched: u64,
    absent: u64,
    filled: u64,
    omitted: Vec<OmittedTerm>,
}

impl Matched<'_> {
    /// Append the result of the terms that follow.
    fn merge(&mut self, next: Self) {
        self.added.extend(next.added);
        self.constant.merge(next.constant);
        for (kind, n) in next.matched_by {
            *self.matched_by.entry(kind).or_default() += n;
        }
        self.absent_fill.merge(next.absent_fill);
        self.absent_actual.merge(next.absent_actual);
        self.omitted_abs.merge(next.omitted_abs);
        self.omitted_sample.merge(next.omitted_sample);
        self.homref_shift.merge(next.homref_shift);
        self.matched += next.matched;
        self.absent += next.absent;
        self.filled += next.filled;
        self.omitted.extend(next.omitted);
    }
}

/// A panel line with its coefficient `value × 10^exponent`.
struct ScoredLine {
    line: u32,
    value: BigInt,
    /// The smallest exponent of the weights added.
    exponent: i64,
    /// The sample's ALT dosage, as the first term on the line reads it.
    sample_alt: f64,
}

impl ScoredLine {
    /// The line's coefficient, unless its weights cancel.
    fn of(added: &[Added]) -> Option<ScoredLine> {
        let first = added.first()?;
        let exponent = added.iter().map(|a| a.weight.exponent).min()?;
        let mut value = BigInt::zero();
        for a in added {
            let v = scaled(a.weight, exponent);
            if a.negate { value -= v } else { value += v }
        }
        (!value.is_zero()).then_some(ScoredLine {
            line: first.line,
            value,
            exponent,
            sample_alt: first.sample_alt,
        })
    }
}

fn match_terms<'a>(
    pack: &Pack,
    panel: &PlinkPanel,
    frequencies: Option<&FrequencyTable>,
    terms: &'a [Observed],
) -> Result<Matched<'a>> {
    let mut m = Matched::default();
    let mut hint = 0;
    let base = |b: u8| (b as char).to_string();
    for t in terms {
        let here = panel.lines_at(t.contig, t.pos, &mut hint);
        let pair = |l: u32| {
            let line = &panel.lines[l as usize];
            (line.reference, line.alt) == (t.ref_allele, t.alt) || (line.reference, line.alt) == (t.alt, t.ref_allele)
        };
        let mut matches = here.iter().map(|&(_, l)| l).filter(|&l| pair(l));
        let found = matches.next();
        if matches.next().is_some() {
            return invalid!("{}: several panel lines match term {}", pack.header.pgs_id, t.ordinal);
        }
        let Some(line) = found else {
            m.absent += 1;
            let effect = base(t.effect);
            let other = if t.effect == t.ref_allele {
                base(t.alt)
            } else {
                base(t.ref_allele)
            };
            let w2 = Contribution {
                coefficient: Coefficient::Big(to_big(&t.weight).abs() * BigInt::from(2u8)),
                ..t.weight.clone()
            };
            let outcome = match frequencies {
                Some(table) => {
                    crate::fill::resolve_alleles(t.contig, t.pos, &effect, &other, "observed", table, Some(w2))?
                }
                None => FillOutcome::Omitted("no_frequency_table"),
            };
            match outcome {
                FillOutcome::Filled { contribution, .. } => {
                    m.filled += 1;
                    m.absent_fill.add(&contribution);
                    m.absent_actual.add(&t.contribution);
                }
                FillOutcome::Omitted(reason) => {
                    m.omitted_sample.add(&t.contribution);
                    m.omitted_abs.add(&Contribution {
                        negative: false,
                        ..t.weight.clone()
                    });
                    if t.effect == t.ref_allele {
                        m.homref_shift.add(&Contribution {
                            coefficient: Coefficient::Big(to_big(&t.weight).abs() * BigInt::from(2u8)),
                            ..t.weight.clone()
                        });
                    }
                    m.omitted.push(OmittedTerm {
                        ordinal: t.ordinal,
                        contig: CONTIGS[t.contig as usize - 1].to_owned(),
                        pos: t.pos,
                        ref_allele: base(t.ref_allele),
                        alt: base(t.alt),
                        effect_allele: effect,
                        weight: t.weight.to_decimal().to_python_string(),
                        sample_contribution: t.contribution.to_decimal().to_python_string(),
                        reason: reason.to_owned(),
                    });
                }
            }
            continue;
        };
        m.matched += 1;
        let on = &panel.lines[line as usize];
        if t.effect == on.alt {
            m.added.push(Added {
                line,
                negate: false,
                sample_alt: t.dosage,
                weight: &t.weight,
            });
            *m.matched_by.entry("effect_is_panel_alt").or_default() += 1;
        } else {
            m.constant.add(&Contribution {
                coefficient: Coefficient::Big(to_big(&t.weight).abs() * BigInt::from(2u8)),
                ..t.weight.clone()
            });
            let other = if t.effect == t.ref_allele { t.alt } else { t.ref_allele };
            let mut others = 0;
            for &(_, l) in here {
                let at = &panel.lines[l as usize];
                if at.reference != on.reference || at.alt == 0 {
                    continue;
                }
                others += 1;
                m.added.push(Added {
                    line: l,
                    negate: true,
                    sample_alt: if at.alt == other { 2.0 - t.dosage } else { 0.0 },
                    weight: &t.weight,
                });
            }
            let kind = if others > 1 {
                "effect_is_panel_ref_multiallelic"
            } else {
                "effect_is_panel_ref"
            };
            *m.matched_by.entry(kind).or_default() += 1;
        }
        if on.reference != t.ref_allele {
            *m.matched_by.entry("panel_ref_differs_from_grch38_ref").or_default() += 1;
        }
    }
    Ok(m)
}

/// Place `pack`'s score for the sample among `group` of `panel`. `fill` is the sample's fill result, if any.
#[allow(clippy::too_many_arguments)]
pub fn place(
    pack: &Pack,
    genotypes: &GenotypeTable,
    options: &Options,
    panel: &PlinkPanel,
    groups: &HashMap<String, String>,
    column: &str,
    group: &str,
    frequencies: Option<&FrequencyTable>,
    raw_score: &Decimal,
    sample_fill_sum: &Decimal,
    regions: &[Region],
    sex: Option<crate::score::Sex>,
) -> Result<GroupPlacement> {
    // The sample's scorable SNV terms.
    let read = |start: usize| -> Result<Vec<Observed>> {
        let mut observed = Vec::new();
        for (i, term) in (start..).zip(pack.terms_from(start).take(TERM_CHUNK)) {
            let term = term?;
            let o = crate::score::outcome(&term, genotypes, options)?;
            let Some(c) = o.contribution else { continue };
            if term.model != crate::term::Model::Additive {
                return invalid!(
                    "{}: term {} is not additive; placement takes additive scores",
                    pack.header.pgs_id,
                    i + 1
                );
            }
            let Plan::Snv { key, effect_is_alt } = crate::score::plan(&term, options).0 else {
                return invalid!(
                    "{}: term {} is a scorable sequence term; placement takes SNVs",
                    pack.header.pgs_id,
                    i + 1
                );
            };
            let (contig, pos, r, a) = unpack_key(key);
            if sex.is_some_and(|s| s.xy) && contig == 23 && !crate::score::in_par(pos) {
                return invalid!(
                    "{}: placing a score with hemizygous chrX terms for an XY sample is not supported yet",
                    pack.header.pgs_id
                );
            }
            let weight = crate::score::contribution(crate::term::Model::Additive, &term.weights, 1)
                .ok_or_else(|| Error::Invalid(format!("{}: term {} has no weight", pack.header.pgs_id, i + 1)))?;
            observed.push(Observed {
                ordinal: i as u64 + 1,
                contig,
                pos,
                ref_allele: r,
                alt: a,
                effect: if effect_is_alt { a } else { r },
                dosage: o
                    .expected_effect_dosage
                    .as_ref()
                    .map(|d| d.to_python_string().parse::<f64>().expect("validated dosage"))
                    .unwrap_or_else(|| o.effect_dosage.unwrap_or(0) as f64),
                weight,
                contribution: c,
            });
        }
        Ok(observed)
    };
    let observed: Vec<Vec<Observed>> = pack
        .chunk_starts(TERM_CHUNK)?
        .into_par_iter()
        .map(|(start, _)| read(start))
        .collect::<Vec<_>>()
        .into_iter()
        .collect::<Result<_>>()?;
    // What each term adds to the coefficients of panel lines, and what matched how.
    let parts: Vec<Matched<'_>> = observed
        .par_iter()
        .map(|terms| match_terms(pack, panel, frequencies, terms))
        .collect::<Vec<_>>()
        .into_iter()
        .collect::<Result<_>>()?;
    let mut all = Matched::default();
    for part in parts {
        all.merge(part);
    }
    let Matched {
        mut added,
        constant,
        matched_by,
        absent_fill,
        absent_actual,
        omitted_abs,
        omitted_sample,
        homref_shift,
        matched,
        absent,
        filled,
        omitted,
    } = all;
    // The sort is stable: the additions to a line stay in term order.
    added.par_sort_by_key(|a| a.line);
    let lines: Vec<ScoredLine> = added
        .par_chunk_by(|a, b| a.line == b.line)
        .filter_map(ScoredLine::of)
        .collect();
    drop(added);

    // Scored samples and the reference group.
    let scored: Vec<usize> = (0..panel.samples.len())
        .filter(|&s| groups.contains_key(&panel.samples[s]))
        .collect();
    let in_group: Vec<bool> = panel
        .samples
        .iter()
        .map(|s| groups.get(s).is_some_and(|g| g == group))
        .collect();
    if !scored.iter().any(|&s| in_group[s]) {
        return invalid!("no panel sample is in group {group}");
    }
    let n = panel.samples.len();
    let group_mask = GenotypeMask::new(&in_group);
    // Per-sample sums, exact: lines are grouped by exponent and summed in integers per group (a coefficient too
    // wide for that is summed in arbitrary precision). A missing genotype adds `coef × 2f` in floating point,
    // reported with `missing_genotypes`.
    let mut exponents: Vec<i64> = lines.iter().map(|l| l.exponent).collect();
    exponents.sort_unstable();
    exponents.dedup();
    let bucket = |e: i64| exponents.binary_search(&e).expect("listed");
    let (mut small, mut wide) = (Vec::new(), Vec::new());
    for (i, l) in lines.iter().enumerate() {
        match l.value.to_i128().filter(|x| x.unsigned_abs() < 1 << 100) {
            Some(value) => small.push(IntegerLine {
                index: i,
                line: l.line,
                value,
                bucket: bucket(l.exponent),
            }),
            None => wide.push(i),
        }
    }
    let parts: Vec<LineSums> = small
        .par_chunks(LINE_CHUNK)
        .map(|chunk| sum_lines(panel, chunk, &exponents, &group_mask))
        .collect();
    let mut acc = vec![0i128; exponents.len() * n];
    let (mut imputed, mut missing) = (vec![0f64; n], vec![0u64; n]);
    // Per scored line: the group's ALT alleles and called samples.
    let mut group_counts = vec![(0u64, 0u64); lines.len()];
    for (chunk, part) in small.chunks(LINE_CHUNK).zip(parts) {
        for (l, counts) in chunk.iter().zip(part.group_counts) {
            group_counts[l.index] = counts;
        }
        for (x, y) in acc.iter_mut().zip(part.sums) {
            *x += y;
        }
        for s in 0..n {
            imputed[s] += part.imputed[s];
            missing[s] += part.missing[s];
        }
    }
    let mut wide_sums = vec![ExactSum::default(); n];
    for &i in &wide {
        let ScoredLine {
            line, value, exponent, ..
        } = &lines[i];
        let counts = group_mask.alt_and_called(panel.row(*line));
        group_counts[i] = counts;
        let f = frequency(counts);
        for (s, d) in panel.dosages(*line).enumerate() {
            match d {
                Some(d) => wide_sums[s].add(&contribution_of(&decimal_of(&(value * d), *exponent))),
                None => {
                    imputed[s] += value.to_f64().unwrap_or(f64::NAN) * 10f64.powi(*exponent as i32) * 2.0 * f;
                    missing[s] += 1;
                }
            }
        }
    }
    // Everyone gets the constants: the effect-is-REF 2w, the absent-term fill and the sample's fill.
    let mut shift = constant.clone();
    shift.merge(absent_fill.clone());
    shift.add(&contribution_of(sample_fill_sum));
    let shift = shift.finish();
    let mut scores = Vec::with_capacity(scored.len());
    let (mut reference, mut reference_sensitivity) = (Vec::new(), Vec::new());
    let homref = homref_shift.finish();
    for &s in &scored {
        let mut exact = wide_sums[s].clone();
        for (b, e) in exponents.iter().enumerate() {
            exact.add(&contribution_of(&decimal_of(&BigInt::from(acc[b * n + s]), *e)));
        }
        exact.add(&contribution_of(&shift));
        let value = exact.finish();
        let float = to_f64(&value) + imputed[s];
        if in_group[s] {
            reference.push(float);
            let mut with = exact.clone();
            with.add(&contribution_of(&homref));
            reference_sensitivity.push(to_f64(&with.finish()) + imputed[s]);
        }
        scores.push((panel.samples[s].clone(), groups[&panel.samples[s]].clone(), value));
    }
    // The sample: its filled score with its own contribution at absent terms replaced by their fill, less its
    // contribution at terms left out for everyone.
    let mut comparison = ExactSum::default();
    comparison.add(&contribution_of(raw_score));
    comparison.add(&contribution_of(&omitted_sample.finish()).negated());
    comparison.add(&contribution_of(&absent_actual.finish()).negated());
    comparison.merge(absent_fill.clone());
    let comparison = comparison.finish();
    let placed = distribution(to_f64(&comparison), &reference);
    let sensitivity = distribution(to_f64(raw_score), &reference_sensitivity);
    let missing_in_scored: Vec<u64> = scored.iter().map(|&s| missing[s]).collect();
    // Each line's share of the sample's deviation from the group mean: `coef × (sample ALT dosage − group mean)`.
    let mut total = Vec::new();
    let mut windows: BTreeMap<(u8, u32), (Vec<f64>, u64)> = BTreeMap::new();
    let mut in_regions: Vec<(Vec<f64>, u64)> = vec![(Vec::new(), 0); regions.len()];
    let deviations: Vec<Option<f64>> = lines
        .par_iter()
        .zip(&group_counts)
        .map(|(l, &(alt, called))| {
            (called > 0)
                .then(|| to_f64(&decimal_of(&l.value, l.exponent)) * (l.sample_alt - alt as f64 / called as f64))
        })
        .collect();
    for (l, d) in lines.iter().zip(deviations) {
        let Some(d) = d else { continue };
        let PanelLine { contig, pos, .. } = &panel.lines[l.line as usize];
        total.push(d);
        let w = windows.entry((*contig, pos / WINDOW)).or_default();
        w.0.push(d);
        w.1 += 1;
        for (r, slot) in regions.iter().zip(in_regions.iter_mut()) {
            if r.contig == *contig && r.start0 < *pos as u64 && *pos as u64 <= r.end {
                slot.0.push(d);
                slot.1 += 1;
            }
        }
    }
    let deviation = fsum(total.iter().copied());
    let sign = if deviation >= 0.0 { 1.0 } else { -1.0 };
    let share = |x: f64| (deviation != 0.0).then_some(x / deviation);
    let top_window = windows
        .iter()
        .map(|((c, k), (parts, lines))| (*c, *k, fsum(parts.iter().copied()), *lines))
        .max_by(|a, b| (sign * a.2).total_cmp(&(sign * b.2)))
        .map(|(c, k, x, lines)| RegionContribution {
            name: format!("{}:{}-{} Mb", CONTIGS[c as usize - 1], k, k + 1),
            contig: CONTIGS[c as usize - 1].to_owned(),
            start0: k as u64 * WINDOW as u64,
            end: (k + 1) as u64 * WINDOW as u64,
            contribution: x,
            share: share(x),
            lines,
        });
    let contributions = Contributions {
        deviation,
        lines: total.len() as u64,
        top_window,
        regions: regions
            .iter()
            .zip(in_regions)
            .map(|(r, (parts, lines))| {
                let x = fsum(parts);
                RegionContribution {
                    name: r.name.clone(),
                    contig: CONTIGS[r.contig as usize - 1].to_owned(),
                    start0: r.start0,
                    end: r.end,
                    contribution: x,
                    share: share(x),
                    lines,
                }
            })
            .collect(),
    };
    Ok(GroupPlacement {
        panel: panel
            .path
            .file_name()
            .map(|n| n.to_string_lossy().into_owned())
            .unwrap_or_default(),
        group_column: column.to_owned(),
        group: group.to_owned(),
        samples_scored: scored.len() as u64,
        sample_score: comparison.to_plain_string(),
        raw_score: raw_score.to_python_string(),
        sample_fill_sum: sample_fill_sum.to_python_string(),
        absent_fill: absent_fill.finish().to_python_string(),
        absent_filled_sample_contribution: absent_actual.finish().to_python_string(),
        terms: PlacementTerms {
            observed: observed.iter().map(|terms| terms.len() as u64).sum(),
            matched_in_panel: matched,
            absent_from_panel: absent,
            absent_filled: filled,
            absent_omitted: absent - filled,
            matched_by: matched_by.into_iter().map(|(kind, n)| (kind.to_owned(), n)).collect(),
            panel_lines_scored: lines.len() as u64,
        },
        effect_is_ref_constant: constant.finish().to_python_string(),
        reference: placed,
        omitted,
        omitted_abs_weight: omitted_abs.finish().to_python_string(),
        omitted_sample_contribution: omitted_sample.finish().to_python_string(),
        sensitivity_absent_as_homozygous_reference: SensitivityResult {
            reference_shift: homref.to_python_string(),
            percentile: sensitivity.percentile,
            z: sensitivity.z,
            mean: sensitivity.mean,
            sd: sensitivity.sd,
        },
        missing_genotypes: MissingGenotypes {
            samples_with_missing: missing_in_scored.iter().filter(|m| **m > 0).count() as u64,
            max_per_sample: missing_in_scored.iter().copied().max().unwrap_or(0),
            total: missing_in_scored.iter().sum(),
        },
        contributions,
        scores,
    })
}

/// Write each scored panel sample's exact score as `sample`, `group`, `score`.
pub fn write_scores(placement: &GroupPlacement, path: &Path) -> Result<()> {
    let mut out = std::io::BufWriter::new(File::create(path).map_err(Error::io(path))?);
    let io = Error::io(path);
    let mut text = String::from("sample\tgroup\tscore\n");
    for (sample, group, score) in &placement.scores {
        text.push_str(&format!("{sample}\t{group}\t{}\n", score.to_plain_string()));
    }
    out.write_all(text.as_bytes()).map_err(io)?;
    out.flush().map_err(Error::io(path))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fsum_is_correctly_rounded() {
        assert_eq!(fsum([0.1; 10]), 1.0);
        assert_eq!(fsum([1e100, 1.0, -1e100, 1e-100, 1e50, -1.0, -1e50]), 1e-100);
        assert_eq!(
            fsum([2.0_f64.powi(53), -0.5, -2.0_f64.powi(-54)]),
            2.0_f64.powi(53) - 1.0
        );
    }

    #[test]
    fn distribution_matches_the_definitions() {
        let d = distribution(2.0, &[1.0, 2.0, 3.0, 4.0]);
        assert_eq!((d.n_below, d.n_equal, d.n_above), (1, 1, 2));
        assert_eq!(d.percentile, 37.5);
        assert_eq!(d.mean, 2.5);
        assert!((d.sd - (5.0f64 / 3.0).sqrt()).abs() < 1e-15);
        assert!((d.z.unwrap() - (-0.5 / d.sd)).abs() < 1e-15);
    }

    /// Deterministic pseudo-random numbers.
    fn random(state: &mut u64) -> u64 {
        *state ^= *state << 13;
        *state ^= *state >> 7;
        *state ^= *state << 17;
        *state >> 8
    }

    /// A panel of random genotypes, one missing in ten; `bim` gives its lines.
    fn random_panel(name: &str, samples: usize, bim: &str) -> PlinkPanel {
        let dir = std::env::temp_dir().join(format!("pgsum-{name}-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let mut state = 0x9e37_79b9_7f4a_7c15;
        let mut bed = vec![0x6c, 0x1b, 0x01];
        for _ in bim.lines().filter(|l| !l.trim().is_empty()) {
            for _ in 0..samples.div_ceil(4) {
                bed.push((0..4).fold(0u8, |byte, k| {
                    let code = [0, 2, 3, 3, 2, 0, 3, 2, 3, 1][random(&mut state) as usize % 10];
                    byte | code << (2 * k)
                }));
            }
        }
        std::fs::write(dir.join("p.bed"), bed).unwrap();
        std::fs::write(dir.join("p.bim"), bim).unwrap();
        let fam: String = (0..samples).map(|s| format!("0 s{s} 0 0 0 -9\n")).collect();
        std::fs::write(dir.join("p.fam"), fam).unwrap();
        let panel = PlinkPanel::open(&dir.join("p.bed"));
        std::fs::remove_dir_all(&dir).unwrap();
        panel.unwrap()
    }

    #[test]
    fn line_sums_equal_one_genotype_at_a_time() {
        let count = 203u32;
        let bim: String = (0..count).map(|i| format!("1\tid{i}\t0\t{}\tA\tG\n", i + 1)).collect();
        for samples in [1, 4, 33, 70] {
            let panel = random_panel(&format!("sums-{samples}"), samples, &bim);
            let exponents = [-12i64, -7, -3];
            let mut state = 77 + samples as u64;
            let chunk: Vec<IntegerLine> = (0..count)
                .map(|i| {
                    // Narrow and wide coefficients on both sides of the 64-bit limit.
                    let value = match random(&mut state) % 4 {
                        0 => (1i128 << 49) - 1,
                        1 => 1i128 << 49,
                        2 => (random(&mut state) as i128) << 44,
                        _ => random(&mut state) as i128 % 1_000_000,
                    };
                    IntegerLine {
                        index: i as usize,
                        line: i,
                        value: if random(&mut state).is_multiple_of(3) {
                            value
                        } else {
                            -value
                        },
                        bucket: random(&mut state) as usize % 3,
                    }
                })
                .collect();
            let in_group: Vec<bool> = (0..samples).map(|s| s % 3 != 1).collect();
            let got = sum_lines(&panel, &chunk, &exponents, &GenotypeMask::new(&in_group));
            let (mut sums, mut imputed, mut missing) =
                (vec![0i128; 3 * samples], vec![0f64; samples], vec![0u64; samples]);
            for (l, counts) in chunk.iter().zip(&got.group_counts) {
                let (mut alt, mut called) = (0u64, 0u64);
                for (s, d) in panel.dosages(l.line).enumerate() {
                    if let (true, Some(d)) = (in_group[s], d) {
                        alt += d as u64;
                        called += 1;
                    }
                }
                assert_eq!(*counts, (alt, called));
                for (s, d) in panel.dosages(l.line).enumerate() {
                    match d {
                        Some(d) => sums[l.bucket * samples + s] += l.value * d as i128,
                        None => {
                            imputed[s] += l.value as f64
                                * 10f64.powi(exponents[l.bucket] as i32)
                                * 2.0
                                * frequency((alt, called));
                            missing[s] += 1;
                        }
                    }
                }
            }
            assert!(missing.iter().sum::<u64>() > 0);
            assert_eq!((got.sums, got.missing), (sums, missing));
            // The same additions in the same order: equal to the last bit (NaN where no group sample is called).
            assert_eq!(
                got.imputed.iter().map(|x| x.to_bits()).collect::<Vec<_>>(),
                imputed.iter().map(|x| x.to_bits()).collect::<Vec<_>>()
            );
        }
    }

    #[test]
    fn panel_lines_are_found_in_any_order() {
        // Repeated positions, a gap, a long allele and lines out of position order.
        let bim = "1\ta\t0\t5\tA\tG\n2\tb\t0\t9\tC\tT\n\n1\tc\t0\t7\tAC\tG\n1\td\t0\t5\tT\tG\nPAR1\te\t0\t9\tC\tT\n";
        let panel = random_panel("index", 5, bim);
        let find = |contig, pos, hint: &mut usize| -> Vec<u32> {
            panel.lines_at(contig, pos, hint).iter().map(|(_, l)| *l).collect()
        };
        let mut hint = 0;
        for (contig, pos, lines) in [
            (1, 5, vec![0, 3]),
            (1, 5, vec![0, 3]),
            (1, 6, vec![]),
            (23, 9, vec![4]),
            (24, 1, vec![]),
            (1, 7, vec![2]),
            (2, 9, vec![1]),
            (1, 1, vec![]),
        ] {
            assert_eq!(find(contig, pos, &mut hint), lines, "{contig}:{pos}");
        }
        assert_eq!((panel.lines[2].reference, panel.lines[2].alt), (b'G', 0));
    }

    #[test]
    fn z_is_undefined_without_reference_variation() {
        for reference in [&[1.0][..], &[1.0, 1.0][..]] {
            let d = distribution(2.0, reference);
            assert_eq!(d.z, None);
            assert!(serde_json::to_value(&d).unwrap()["z"].is_null());
        }
    }
}
