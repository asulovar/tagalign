//! Copies of X and Y: one of each in a man outside the pseudoautosomal regions (PAR), where X and
//! Y share sequence and he has two, and no Y in a woman.
//!
//! The rest of the caller treats every place as two copies. This step rewrites finished records,
//! so the evidence behind a call stays what it was. Rule and scores: `docs/methods/SEX_CHROMOSOMES.md`.

use std::borrow::Cow;
use std::io;
use std::path::Path;

use super::small::SmallVariant;
use super::vcf_out::record_span;
use crate::bam::ContigMeta;

/// Heterozygous share of the SNPs on X outside the PAR: below this there is one X.
const ONE_X_BELOW: f64 = 0.15;
/// Above this there are two.
const TWO_X_ABOVE: f64 = 0.30;
const MIN_SNPS: usize = 200;
/// Half a unit of the whole-number GQ plus half a unit of the last digit of QUAL.
const ROUNDING: f64 = 0.55;

const ONE_COPY_FIELDS: &str = r#"##FILTER=<ID=OneCopyRef,Description="X or Y of a man has one copy here and the evidence favours the reference">
##FORMAT=<ID=OGT,Number=1,Type=String,Description="Genotype before X and Y of a man were reduced to one copy">
##FORMAT=<ID=OGQ,Number=1,Type=Integer,Description="Genotype quality before X and Y of a man were reduced to one copy">
"#;
const UNRELIABLE_Y_FIELDS: &str = r#"##FILTER=<ID=UnreliableY,Description="Ampliconic, satellite or gap-edge sequence of Y on GRCh38, or any of Y on T2T-CHM13v2.0, where calls are not reliable">
"#;
const NO_Y_FIELDS: &str = r#"##FILTER=<ID=AbsentY,Description="Call on Y in a woman, from reads of another chromosome">
"#;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Sex {
    Male,
    Female,
}

impl Sex {
    pub fn as_str(self) -> &'static str {
        match self {
            Sex::Male => "male",
            Sex::Female => "female",
        }
    }
}

/// 0-based half-open.
type Span = (u32, u32);

/// X and Y of one reference and their PAR.
#[derive(Clone, Debug, PartialEq)]
pub struct SexChromosomes {
    pub x: String,
    pub y: String,
    par_x: Vec<Span>,
    par_y: Vec<Span>,
    /// Where calls on Y are not reliable; empty for a reference that is not built in.
    unreliable_y: &'static [Span],
}

struct Reference {
    x_len: u32,
    y_len: u32,
    par_x: [Span; 2],
    par_y: [Span; 2],
    unreliable_y: &'static [Span],
}

/// The PAR are those published by Genome in a Bottle (GRCh38) and the T2T consortium (CHM13).
const KNOWN_REFERENCES: [Reference; 3] = [
    // GRCh38
    Reference {
        x_len: 156_040_895,
        y_len: 57_227_415,
        par_x: [(10_000, 2_781_479), (155_701_382, 156_030_895)],
        par_y: [(10_000, 2_781_479), (56_887_902, 57_217_415)],
        // Ampliconic sequence (Genome in a Bottle), and the satellite blocks and gap edges where
        // father and son disagree. How they were set: docs/methods/SEX_CHROMOSOMES.md.
        unreliable_y: &[
            (6_235_111, 6_532_906),
            (7_574_481, 11_642_902),
            (13_984_473, 14_058_733),
            (15_875_093, 15_905_214),
            (16_159_795, 16_425_965),
            (17_456_266, 18_870_334),
            (20_050_000, 20_350_000),
            (21_000_000, 21_070_000),
            (21_305_953, 56_887_902),
        ],
    },
    // T2T-CHM13v2.0: the pangenome index holds another man's Y under this name.
    Reference {
        x_len: 154_259_566,
        y_len: 62_460_029,
        par_x: [(0, 2_394_410), (153_925_834, 154_259_566)],
        par_y: [(0, 2_458_320), (62_122_809, 62_460_029)],
        unreliable_y: &[(0, 62_460_029)],
    },
    // The T2T-CHM13 index as first released: chr1 to 22, X and M are CHM13v2.0, and the sequence
    // under the name chrY is another man's Y (57,686,750 bp), kept so that Y reads have a place to
    // align. Nothing on it is a T2T-CHM13 coordinate, so all of it is marked unreliable.
    Reference {
        x_len: 154_259_566,
        y_len: 57_686_750,
        par_x: [(0, 2_394_410), (153_925_834, 154_259_566)],
        par_y: [(0, 0), (0, 0)],
        unreliable_y: &[(0, 57_686_750)],
    },
];

fn find<'a>(contigs: &'a [ContigMeta], letter: &str) -> Option<&'a ContigMeta> {
    contigs.iter().find(|c| c.name.strip_prefix("chr").unwrap_or(&c.name) == letter)
}

impl SexChromosomes {
    /// The PAR from a BED file, or the published one when X and Y have the lengths of a known
    /// reference. `None` when the reference has no X and Y, or none that is known.
    pub fn new(contigs: &[ContigMeta], par_bed: Option<&Path>) -> io::Result<Option<Self>> {
        let (Some(x), Some(y)) = (find(contigs, "X"), find(contigs, "Y")) else {
            return Ok(None);
        };
        let known = KNOWN_REFERENCES.iter().find(|r| (r.x_len, r.y_len) == (x.len, y.len));
        if (x.len, y.len) == (154_259_566, 57_686_750) {
            eprintln!(
                "[tagalign call] note: this T2T-CHM13 index does not hold the chrY of T2T-CHM13v2.0 yet. \
                 Reads of Y align to a stand-in sequence, and every call on {} carries the filter \
                 UnreliableY: do not use them. Chromosomes 1 to 22 and X are not affected",
                y.name
            );
        }
        let (par_x, par_y) = if let Some(path) = par_bed {
            let bed = super::load_bed_intervals(path)?;
            let spans = |c: &ContigMeta| bed.get(&c.name).cloned().unwrap_or_default();
            let (par_x, par_y) = (spans(x), spans(y));
            if par_x.is_empty() || par_y.is_empty() {
                return Err(super::all::invalid(format!(
                    "{} must hold pseudoautosomal regions for both {} and {}",
                    path.display(),
                    x.name,
                    y.name
                )));
            }
            (par_x, par_y)
        } else {
            match known {
                Some(r) => (r.par_x.to_vec(), r.par_y.to_vec()),
                None => {
                    eprintln!(
                        "[tagalign call] warning: the pseudoautosomal regions of this reference are \
                         not known; X and Y are called with two copies. Give them with --par"
                    );
                    return Ok(None);
                }
            }
        };
        Ok(Some(Self {
            x: x.name.clone(),
            y: y.name.clone(),
            par_x,
            par_y,
            unreliable_y: known.map_or(&[], |r| r.unreliable_y),
        }))
    }

    /// True when `[start, end)` on Y touches sequence where calls are not reliable.
    fn is_unreliable_y(&self, start: u32, end: u32) -> bool {
        self.unreliable_y.iter().any(|&(a, b)| start < b && end > a)
    }

    /// True when `[start, end)` is on X or Y and no base of it touches the PAR.
    pub fn outside_par(&self, chrom: &str, start: u32, end: u32) -> bool {
        let par = if chrom == self.x {
            &self.par_x
        } else if chrom == self.y {
            &self.par_y
        } else {
            return false;
        };
        par.iter().all(|&(a, b)| end <= a || start >= b)
    }

    /// Heterozygous and all passing SNPs among calls on X outside the PAR.
    pub fn count_x_snps(&self, on_x: &[SmallVariant]) -> (usize, usize) {
        on_x.iter()
            .filter(|v| v.is_pass() && v.is_snp() && self.outside_par(&self.x, v.pos - 1, v.pos))
            .fold((0, 0), |(het, all), v| (het + usize::from(v.is_het()), all + 1))
    }
}

/// Sex by the heterozygous share of the SNPs on X; `None` when there are too few or it is unclear.
pub fn measured_sex(het: usize, all: usize) -> Option<Sex> {
    let share = het as f64 / all.max(1) as f64;
    match all >= MIN_SNPS {
        true if share < ONE_X_BELOW => Some(Sex::Male),
        true if share > TWO_X_ABOVE => Some(Sex::Female),
        _ => None,
    }
}

/// Rewrites the records of X and Y for one sample.
pub struct CopyRule {
    pub chroms: SexChromosomes,
    /// `None` when it is not known: X and Y keep two copies.
    pub sex: Option<Sex>,
}

impl CopyRule {
    /// Header lines for what this rule can write.
    pub fn header_fields(&self) -> String {
        match self.sex {
            Some(Sex::Male) => format!("{ONE_COPY_FIELDS}{UNRELIABLE_Y_FIELDS}"),
            Some(Sex::Female) => NO_Y_FIELDS.to_string(),
            None => UNRELIABLE_Y_FIELDS.to_string(),
        }
    }

    /// True where a man has one copy.
    pub fn is_one_copy(&self, chrom: &str, start: u32, end: u32) -> bool {
        self.sex == Some(Sex::Male) && self.chroms.outside_par(chrom, start, end)
    }

    /// `line` is one record with its line end.
    pub fn apply<'a>(&self, chrom: &str, line: &'a str) -> Cow<'a, str> {
        let on_y = chrom == self.chroms.y;
        if !on_y && chrom != self.chroms.x {
            return Cow::Borrowed(line);
        }
        if on_y && self.sex == Some(Sex::Female) {
            return Cow::Owned(with_filter(line, "AbsentY"));
        }
        let Some((start, end)) = record_span(line) else {
            return Cow::Borrowed(line);
        };
        let mut out = Cow::Borrowed(line);
        if self.is_one_copy(chrom, start, end) {
            out = one_copy(line).map_or(out, Cow::Owned);
        }
        if on_y && self.chroms.is_unreliable_y(start, end) {
            out = Cow::Owned(with_filter(&out, "UnreliableY"));
        }
        out
    }
}

fn with_filter(line: &str, name: &str) -> String {
    let mut cols: Vec<&str> = line.split('\t').collect();
    let filter = add_filter(cols[6], name);
    cols[6] = &filter;
    cols.join("\t")
}

fn add_filter(old: &str, new: &str) -> String {
    if matches!(old, "PASS" | ".") { new.to_string() } else { format!("{old};{new}") }
}

fn phred(p: f64) -> u32 {
    (-10.0 * p.clamp(1e-6, 1.0).log10()).round_ties_even() as u32
}

/// The record with one copy, or `None` when it has no genotype to change.
fn one_copy(line: &str) -> Option<String> {
    let mut cols: Vec<&str> = line.trim_end().split('\t').collect();
    let mut values: Vec<&str> = cols[9].split(':').collect();
    let at = |key: &str| cols[8].split(':').position(|k| k == key);
    let (gt_at, gq_at) = (at("GT")?, at("GQ")?);
    let (gt, gq) = (values[gt_at], values[gq_at]);
    let called: Vec<usize> = gt.split(['/', '|']).map(|a| a.parse().ok()).collect::<Option<_>>()?;
    let ad: Vec<u32> = values[at("AD")?].split(',').map(|n| n.parse().ok()).collect::<Option<_>>()?;
    let is_sv = cols[7].split(';').any(|f| f.starts_with("SVTYPE="));
    let is_het = called.iter().any(|&a| a != called[0]);

    let (allele, new_gq) = if is_sv {
        (if is_het { sv_allele(&called, &ad) } else { called[0] }, None)
    } else {
        let (allele, gq) = small_allele(&called, &ad, cols[5].parse().ok()?, gq.parse().ok()?);
        (allele, Some(gq.to_string()))
    };
    let new_gt = allele.to_string();
    values[gt_at] = &new_gt;
    if let Some(q) = &new_gq {
        values[gq_at] = q;
    }
    values.extend([gt, gq]);
    let sample = values.join(":") + "\n";
    let format = format!("{}:OGT:OGQ", cols[8]);
    let filter = add_filter(cols[6], "OneCopyRef");
    if is_het && allele == 0 {
        cols[6] = &filter;
    }
    cols[8] = &format;
    cols[9] = &sample;
    Some(cols.join("\t"))
}

fn most_reads(alleles: &[usize], ad: &[u32]) -> usize {
    let mut alts: Vec<usize> = alleles.iter().copied().filter(|&a| a > 0).collect();
    alts.sort_unstable();
    // The allele listed first wins a tie.
    alts.into_iter().rev().max_by_key(|&a| ad[a]).unwrap_or(0)
}

fn has_majority(allele: usize, ad: &[u32]) -> bool {
    2 * ad[allele] > ad.iter().sum()
}

/// SV records hold no probabilities, so more than half of the reads must show the variant.
fn sv_allele(called: &[usize], ad: &[u32]) -> usize {
    let best = most_reads(called, ad);
    if has_majority(best, ad) { best } else { 0 }
}

/// Without the two-copy genotypes, "changed" or "not changed" remains and the likelier one wins.
/// QUAL is -10 log10 P(not changed) and GQ is -10 log10 (1 - P(genotype)).
fn small_allele(called: &[usize], ad: &[u32], qual: f64, gq: f64) -> (usize, u32) {
    let p_ref = 10f64.powf(-qual / 10.0);
    let p_other = 10f64.powf(-gq / 10.0);
    if called.iter().all(|&a| a == called[0]) {
        return (called[0], phred(p_ref / (p_ref + (1.0 - p_other)).max(1e-12)));
    }
    let left = p_other.max(p_ref);
    let best = most_reads(called, ad);
    let margin = qual - gq - 10.0 * 2f64.log10();
    let changed = if margin.abs() <= ROUNDING { has_majority(best, ad) } else { margin > 0.0 };
    let p_wrong = if changed { p_ref / left } else { (left - p_ref) / left };
    (if changed { best } else { 0 }, phred(p_wrong))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn grch38() -> SexChromosomes {
        let c = |name: &str, len| ContigMeta { name: name.into(), len };
        SexChromosomes::new(&[c("chrX", 156_040_895), c("chrY", 57_227_415)], None).unwrap().unwrap()
    }

    fn rule(sex: Sex) -> CopyRule {
        CopyRule { chroms: grch38(), sex: Some(sex) }
    }

    fn small(chrom: &str, pos: u32, alt: &str, qual: f64, sample: &str) -> String {
        format!("{chrom}\t{pos}\t.\tA\t{alt}\t{qual}\tPASS\t.\tGT:GQ:DP:AD\t{sample}\n")
    }

    fn sv(filter: &str, sample: &str) -> String {
        format!("chrX\t5000000\tx\tA\t<DEL>\t30\t{filter}\tSVTYPE=DEL;END=5000060\tGT:GQ:DP:AD:PS\t{sample}\n")
    }

    /// (genotype and all that follows, filter)
    fn man(line: &str) -> (String, String) {
        let chrom = line.split('\t').next().unwrap();
        let out = rule(Sex::Male).apply(chrom, line).into_owned();
        let cols: Vec<&str> = out.trim_end().split('\t').collect();
        (cols[9].to_string(), cols[6].to_string())
    }

    #[test]
    fn test_svs_need_a_majority_of_reads() {
        assert_eq!(man(&sv("PASS", "0|1:9:9:3,6:77")), ("1:9:9:3,6:77:0|1:9".into(), "PASS".into()));
        assert_eq!(man(&sv("PASS", "0|1:9:9:6,3:77")).1, "OneCopyRef");
        assert_eq!(man(&sv("PASS", "0|1:9:8:4,4:77")).1, "OneCopyRef", "a tie is no majority");
        assert_eq!(man(&sv("LowSupport", "0|1:9:9:6,3:77")).1, "LowSupport;OneCopyRef");
        assert_eq!(man(&sv("PASS", "1|1:9:9:6,3:77")), ("1:9:9:6,3:77:1|1:9".into(), "PASS".into()));
    }

    #[test]
    fn test_small_variants_use_probabilities() {
        let gt = |alt, qual, sample| {
            let (s, f) = man(&small("chrX", 5_000_000, alt, qual, sample));
            (s.split(':').next().unwrap().to_string(), f == "PASS")
        };
        assert_eq!(gt("C", 30.0, "0/1:5:13:8,5"), ("1".into(), true));
        assert_eq!(gt("C", 20.5, "0/1:20:13:5,8"), ("0".into(), false));
        // Within rounding of the limit the reads decide.
        assert_eq!(gt("C", 20.0, "0/1:17:9:3,6"), ("1".into(), true));
        assert_eq!(gt("C", 20.0, "0/1:17:9:6,3"), ("0".into(), false));
        assert_eq!(gt("C,G", 40.0, "1/2:5:11:1,4,6"), ("2".into(), true));
        assert_eq!(gt("C,G", 40.0, "1/2:5:11:1,5,5"), ("1".into(), true));
    }

    #[test]
    fn test_pseudoautosomal_edges() {
        let r = rule(Sex::Male);
        assert!(!r.is_one_copy("chrX", 2_781_478, 2_781_479));
        assert!(r.is_one_copy("chrX", 2_781_479, 2_781_480));
        assert!(!r.is_one_copy("chrX", 155_701_349, 155_701_410));
        assert!(r.is_one_copy("chrY", 56_887_901, 56_887_902));
        assert!(!r.is_one_copy("chrY", 56_887_902, 56_887_903));
        assert!(!r.is_one_copy("chr7", 5_000_000, 5_000_001));
        let in_par = small("chrX", 2_781_479, "C", 30.0, "0/1:5:13:8,5");
        assert_eq!(r.apply("chrX", &in_par), in_par);
    }

    #[test]
    fn test_woman_has_no_y() {
        let r = rule(Sex::Female);
        let x = small("chrX", 5_000_000, "C", 30.0, "0/1:5:13:8,5");
        assert_eq!(r.apply("chrX", &x), x);
        let y = small("chrY", 5_000_000, "C", 30.0, "0/1:5:13:8,5");
        assert_eq!(r.apply("chrY", &y), y.replace("PASS", "AbsentY"));
    }

    #[test]
    fn test_unreliable_y() {
        let filter = |r: &CopyRule, chrom: &str, pos: u32| {
            let line = small(chrom, pos, "C", 30.0, "0/1:5:13:8,5");
            r.apply(chrom, &line).split('\t').nth(6).unwrap().to_string()
        };
        let man = rule(Sex::Male);
        assert_eq!(filter(&man, "chrY", 7_000_000), "PASS");
        assert_eq!(filter(&man, "chrY", 7_574_481), "PASS");
        assert_eq!(filter(&man, "chrY", 7_574_482), "UnreliableY");
        assert_eq!(filter(&man, "chrX", 8_000_000), "PASS");
        let lost = small("chrY", 8_000_000, "C", 20.5, "0/1:20:13:5,8");
        assert!(man.apply("chrY", &lost).contains("\tOneCopyRef;UnreliableY\t"));
        // The regions do not depend on the sex; the copies do.
        let unknown = CopyRule { chroms: grch38(), sex: None };
        assert_eq!(filter(&unknown, "chrY", 8_000_000), "UnreliableY");
        let kept = small("chrY", 7_000_000, "C", 30.0, "0/1:5:13:8,5");
        assert_eq!(unknown.apply("chrY", &kept), kept);

        let c = |name: &str, len| ContigMeta { name: name.into(), len };
        let first = SexChromosomes::new(&[c("chrX", 154_259_566), c("chrY", 57_686_750)], None);
        let first = CopyRule { chroms: first.unwrap().unwrap(), sex: Some(Sex::Male) };
        assert_eq!(filter(&first, "chrY", 30_000_000), "UnreliableY");
        assert_eq!(filter(&first, "chrY", 100), "UnreliableY");
        let t2t = SexChromosomes::new(&[c("chrX", 154_259_566), c("chrY", 62_460_029)], None);
        let t2t = CopyRule { chroms: t2t.unwrap().unwrap(), sex: Some(Sex::Male) };
        assert_eq!(filter(&t2t, "chrY", 7_000_000), "UnreliableY");
        assert_eq!(filter(&t2t, "chrX", 7_000_000), "PASS");
    }

    #[test]
    fn test_measured_sex() {
        assert_eq!(measured_sex(20, 400), Some(Sex::Male));
        assert_eq!(measured_sex(200, 400), Some(Sex::Female));
        assert_eq!(measured_sex(80, 400), None);
        assert_eq!(measured_sex(0, 199), None);
    }

    #[test]
    fn test_unknown_reference() {
        let c = |name: &str, len| ContigMeta { name: name.into(), len };
        assert!(SexChromosomes::new(&[c("chrX", 10), c("chrY", 5)], None).unwrap().is_none());
        assert!(SexChromosomes::new(&[c("chr1", 10)], None).unwrap().is_none());

        let bed = std::env::temp_dir().join(format!("tagalign_par_{}.bed", std::process::id()));
        std::fs::write(&bed, "X\t0\t3\nY\t0\t2\n").unwrap();
        let own = SexChromosomes::new(&[c("X", 10), c("Y", 5)], Some(&bed)).unwrap().unwrap();
        assert!(!own.outside_par("X", 2, 3) && own.outside_par("X", 3, 4) && own.outside_par("Y", 2, 3));
        assert!(SexChromosomes::new(&[c("chrX", 10), c("chrY", 5)], Some(&bed)).is_err());
        std::fs::remove_file(bed).unwrap();
    }
}
