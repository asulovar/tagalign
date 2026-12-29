//! SNP and small-indel calling for `tagalign call`.
//!
//! Each contig goes through: candidate sites and their column tensors (`pileup`), the column
//! network, the read network at the sites that are hard (`pileup2d`), then VCF records.

use std::collections::{BTreeMap, HashMap};
use std::io;
use std::sync::mpsc::sync_channel;

use super::nets::{Nets, Probs};
use super::pileup::{for_each_candidate_window, PileupConfig, PILEUP_CH, PILEUP_SCALE, PILEUP_WIN};
use super::pileup2d::{for_each_site_window, Pileup2dConfig};
use super::CallConfig;
use crate::bam::RegionFilter;

/// Calls below this quality get the filter `LowQual`.
const MIN_QUAL: f64 = 3.0;
/// Offset of the homopolymer length of the site itself in a column tensor.
const CENTER_HOMOPOLYMER: usize = PILEUP_WIN / 2 * PILEUP_CH + 26;

/// One SNP or indel record.
#[derive(Clone, Debug, PartialEq)]
pub struct SmallVariant {
    /// 1-based VCF position.
    pub pos: u32,
    pub ref_allele: String,
    /// One allele, or two separated by a comma.
    pub alt: String,
    pub qual: f64,
    gt: &'static str,
    gq: u32,
    dp: u32,
    ad: String,
}

impl SmallVariant {
    pub fn is_pass(&self) -> bool {
        self.qual >= MIN_QUAL
    }

    pub fn is_snp(&self) -> bool {
        self.ref_allele.len() == 1 && self.alt.split(',').all(|a| a.len() == 1)
    }

    pub fn is_het(&self) -> bool {
        self.gt != "1/1"
    }

    pub fn to_vcf_line(&self, chrom: &str) -> String {
        let qual = format!("{:.1}", self.qual);
        format!(
            "{}\t{}\t.\t{}\t{}\t{}\t{}\t.\tGT:GQ:DP:AD\t{}:{}:{}:{}\n",
            chrom,
            self.pos,
            self.ref_allele,
            self.alt,
            qual.strip_suffix(".0").unwrap_or(&qual),
            if self.is_pass() { "PASS" } else { "LowQual" },
            self.gt,
            self.gq,
            self.dp,
            self.ad,
        )
    }
}

/// Counts for the progress line.
#[derive(Default)]
pub struct SmallStats {
    pub sites: usize,
    pub hard_sites: usize,
}

/// Run `produce`, which hands windows to its argument in order, and `consume` on each window.
///
/// With `overlap` the windows are consumed on a second thread, so that `produce` reads on while a
/// window is scored; up to `waiting` windows wait in between. Without it, `consume` runs inside
/// `produce` as before. The order of the windows is the same either way.
fn windows_through<W, P, C>(overlap: bool, waiting: usize, produce: P, mut consume: C) -> io::Result<()>
where
    W: Send,
    P: FnOnce(&mut dyn FnMut(W) -> io::Result<()>) -> io::Result<()>,
    C: FnMut(W) -> io::Result<()> + Send,
{
    if !overlap {
        return produce(&mut consume);
    }
    std::thread::scope(|scope| {
        let (tx, rx) = sync_channel::<W>(waiting.max(1));
        let consumer = scope.spawn(move || rx.into_iter().try_for_each(consume));
        // A failed send means the consumer stopped at an error, which is reported below.
        let produced = produce(&mut |w| {
            tx.send(w).map_err(|_| io::Error::other("scoring stopped"))
        });
        drop(tx);
        let consumed = consumer.join().expect("the scoring thread does not panic");
        consumed.and(produced)
    })
}

/// Call the SNPs and indels of one contig (or part of it), sorted by position and alleles.
pub fn call_small_variants(
    cfg: &CallConfig,
    region: &RegionFilter,
    refs: &HashMap<String, Vec<u8>>,
    nets: &Nets,
    stats: &mut SmallStats,
) -> io::Result<Vec<SmallVariant>> {
    let mut pileup = PileupConfig::for_preset(cfg.preset);
    pileup.bam_path = cfg.bam_path.clone();
    pileup.region = Some(region.clone());
    let mut rows: Vec<String> = Vec::new();
    let mut probs: Vec<Probs> = Vec::new();
    let mut hard: Vec<usize> = Vec::new();
    // On a GPU the reads of the next windows are loaded while a window is scored.
    let overlap = nets.on_gpu();
    let waiting = rayon::current_num_threads();
    windows_through(
        overlap,
        waiting,
        |emit| for_each_candidate_window(&pileup, refs, emit),
        |window: Vec<(String, Vec<i16>)>| {
            let tensors: Vec<&[i16]> = window.iter().map(|(_, t)| t.as_slice()).collect();
            let window_probs = nets.score_columns(&tensors)?;
            for ((row, tensor), p) in window.iter().zip(window_probs) {
                let homopolymer = f32::from(tensor[CENTER_HOMOPOLYMER]) / PILEUP_SCALE;
                if is_hard_site(&p, row, homopolymer) {
                    hard.push(rows.len());
                }
                rows.push(row.clone());
                probs.push(p);
            }
            Ok(())
        },
    )?;
    stats.sites += rows.len();
    stats.hard_sites += hard.len();

    if !hard.is_empty() {
        let mut stacks = Pileup2dConfig::for_preset(cfg.preset);
        stacks.bam_path = cfg.bam_path.clone();
        stacks.region = Some(region.clone());
        let hard_rows: Vec<(usize, &str)> = hard.iter().map(|&i| (i, rows[i].as_str())).collect();
        let probs = &mut probs;
        windows_through(
            overlap,
            waiting,
            |emit| for_each_site_window(&stacks, refs, &hard_rows, emit),
            |window: Vec<(usize, Vec<i8>)>| {
                let tensors: Vec<&[i8]> = window.iter().map(|(_, t)| t.as_slice()).collect();
                for ((i, _), p) in window.iter().zip(nets.score_reads(&tensors)?) {
                    probs[*i] = nets.fuse(&probs[*i], &p);
                }
                Ok(())
            },
        )?;
    }

    let mut best: BTreeMap<(u32, String, String), SmallVariant> = BTreeMap::new();
    for v in rows.iter().zip(&probs).filter_map(|(row, p)| genotype(row, p)) {
        let key = (v.pos, v.ref_allele.clone(), v.alt.clone());
        if best.get(&key).is_none_or(|prev| v.qual > prev.qual) {
            best.insert(key, v);
        }
    }
    Ok(best.into_values().collect())
}

/// Sites the read network looks at too: uncertain ones, and likely variants that are indels, sit
/// in a homopolymer of 6 bp or more, or are covered by reads with a low mapping quality.
fn is_hard_site(p: &Probs, row: &str, homopolymer: f32) -> bool {
    let p_var = 1.0 - p[0];
    let p_max = p.iter().copied().fold(f32::MIN, f32::max);
    if p_max < 0.97 || (p_var > 0.04 && p_var < 0.96) {
        return true;
    }
    let p_var = f64::from(p_var);
    if p_var < 0.02 {
        return false;
    }
    let mut cols = row.split('\t').skip(8);
    let is_indel = cols.next() != Some("SNP");
    let low_mapq = cols.next().and_then(|q| q.parse::<f64>().ok()).is_some_and(|q| q < 45.0);
    (p_var >= 0.03 && (is_indel || low_mapq)) || homopolymer >= 0.5
}

fn is_dna(s: &str) -> bool {
    s.bytes().all(|b| b"ACGTNacgtn".contains(&b))
}

/// Drop the bases that both alleles share at their ends, keeping one base each.
fn trim_alleles<'a>(mut r: &'a str, mut a: &'a str) -> (&'a str, &'a str) {
    while r.len() > 1 && a.len() > 1 && r.as_bytes()[r.len() - 1] == a.as_bytes()[a.len() - 1] {
        r = &r[..r.len() - 1];
        a = &a[..a.len() - 1];
    }
    (r, a)
}

/// Length change of a candidate allele: 0 for a SNP, 1 for an insertion, -1 for a deletion.
fn indel_sign(ref_allele: &str, alt: &str) -> i32 {
    alt.len().cmp(&ref_allele.len()) as i32
}

/// Turn a candidate row and its class probabilities into a record; `None` for homozygous reference.
///
/// Classes: 0 reference, 1/2 SNP, 3/4 insertion, 5/6 deletion (heterozygous/homozygous),
/// 7 two different alternate alleles, 8/9 the second alternate allele alone.
fn genotype(row: &str, p: &Probs) -> Option<SmallVariant> {
    let mut class = 0;
    for i in 1..p.len() {
        if p[i] > p[class] {
            class = i;
        }
    }
    if class == 0 {
        return None;
    }
    let cols: Vec<&str> = row.split('\t').collect();
    let (ref_a, alt1, alt2) = (cols[2], cols[3], cols[4]);
    if ref_a.is_empty() || alt1.is_empty() || alt1 == ref_a || !is_dna(ref_a) || !is_dna(alt1) {
        return None;
    }
    let count = |i: usize| cols[i].parse::<u32>().unwrap_or(0);
    let (dp, n1, n2) = (count(5), count(6), count(7));
    let has_alt2 = !alt2.is_empty() && alt2 != alt1 && alt2 != ref_a && is_dna(alt2);
    let phred = |p_wrong: f64| -10.0 * p_wrong.max(1e-6).log10();
    let qual = phred(1.0 - f64::from(1.0 - p[0])).min(60.0);
    let gq = phred(1.0 - f64::from(p[class])).round_ties_even().min(60.0) as u32;

    let (ref_allele, alt, gt, ad);
    if class == 7 && has_alt2 {
        gt = "1/2";
        ref_allele = ref_a;
        alt = format!("{alt1},{alt2}");
        ad = format!("{},{n1},{n2}", dp.saturating_sub(n1 + n2));
    } else {
        let use_alt2 = has_alt2
            && match class {
                8 | 9 => true,
                1..=6 => {
                    let want = [0, 1, -1][(class - 1) / 2];
                    indel_sign(ref_a, alt1) != want && indel_sign(ref_a, alt2) == want
                }
                _ => false,
            };
        let (chosen, n) = if use_alt2 { (alt2, n2) } else { (alt1, n1) };
        let (r, a) = trim_alleles(ref_a, chosen);
        if r == a {
            return None;
        }
        gt = if matches!(class, 2 | 4 | 6 | 9) { "1/1" } else { "0/1" };
        ref_allele = r;
        alt = a.to_string();
        ad = format!("{},{n}", dp.saturating_sub(n));
    }
    Some(SmallVariant {
        pos: cols[1].parse().ok()?,
        ref_allele: ref_allele.to_string(),
        alt,
        qual,
        gt,
        gq,
        dp,
        ad,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn probs(class: usize, p: f32) -> Probs {
        let mut out = [(1.0 - p) / 9.0; 10];
        out[class] = p;
        out
    }

    fn line(row: &str, class: usize, p: f32) -> Option<String> {
        genotype(row, &probs(class, p)).map(|v| v.to_vcf_line("chr1"))
    }

    #[test]
    fn test_genotype_records() {
        let snp = "chr1\t101\tA\tG\t.\t30\t14\t0\tSNP\t60.0\t0\t0\t0";
        assert_eq!(line(snp, 0, 0.99), None);
        assert_eq!(
            line(snp, 1, 0.99).unwrap(),
            "chr1\t101\t.\tA\tG\t29.5\tPASS\t.\tGT:GQ:DP:AD\t0/1:20:30:16,14\n"
        );
        // Certain calls are capped, and a whole number loses its decimal, as bcftools writes it.
        assert!(line(snp, 2, 1.0).unwrap().contains("\t60\tPASS\t.\tGT:GQ:DP:AD\t1/1:60:"));

        // Two alternate alleles in the frame of the longer reference allele.
        let multi = "chr1\t201\tCTT\tCT\tC\t30\t15\t13\tMULTI\t60.0\t0\t0\t0";
        assert!(line(multi, 7, 0.9).unwrap().contains("\tCTT\tCT,C\t"));
        assert!(line(multi, 7, 0.9).unwrap().ends_with("1/2:10:30:2,15,13\n"));
        assert!(line(multi, 5, 0.9).unwrap().contains("\tCT\tC\t"), "shared end is trimmed");
        assert!(line(multi, 9, 0.9).unwrap().contains("\tCTT\tC\t"));

        // A deletion class picks the alternate allele that is a deletion.
        let mixed = "chr1\t301\tCT\tCTT\tC\t30\t15\t13\tMULTI\t60.0\t0\t0\t0";
        assert!(line(mixed, 6, 0.9).unwrap().contains("\tCT\tC\t"));
        assert!(line(mixed, 6, 0.9).unwrap().ends_with("1/1:10:30:17,13\n"));
        assert!(line(mixed, 3, 0.9).unwrap().contains("\tC\tCT\t"));
    }

    #[test]
    fn test_windows_through_keeps_order_and_errors() {
        for overlap in [false, true] {
            let mut seen = Vec::new();
            let all = |emit: &mut dyn FnMut(u32) -> io::Result<()>| (0..50).try_for_each(emit);
            windows_through(overlap, 2, all, |w| {
                seen.push(w);
                Ok(())
            })
            .unwrap();
            assert_eq!(seen, (0..50).collect::<Vec<_>>());

            let stop = |w: u32| if w == 3 { Err(io::Error::other("three")) } else { Ok(()) };
            assert_eq!(windows_through(overlap, 2, all, stop).unwrap_err().to_string(), "three");
            let fail = |_: &mut dyn FnMut(u32) -> io::Result<()>| Err(io::Error::other("no reads"));
            let err = windows_through(overlap, 2, fail, |_: u32| Ok(())).unwrap_err();
            assert_eq!(err.to_string(), "no reads");
        }
    }

    #[test]
    fn test_hard_sites() {
        let row = |kind: &str, mapq: &str| format!("c\t1\tA\tG\t.\t9\t4\t0\t{kind}\t{mapq}\t0\t0\t0");
        let sure = probs(1, 0.999);
        assert!(!is_hard_site(&sure, &row("SNP", "60.0"), 0.1));
        assert!(is_hard_site(&sure, &row("INS", "60.0"), 0.1));
        assert!(is_hard_site(&sure, &row("SNP", "44.9"), 0.1));
        assert!(is_hard_site(&sure, &row("SNP", "60.0"), 0.5));
        assert!(is_hard_site(&probs(1, 0.9), &row("SNP", "60.0"), 0.1));
        assert!(!is_hard_site(&probs(0, 0.999), &row("INS", "10.0"), 0.9));
    }
}
