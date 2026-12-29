//! `tagalign call`: SNPs, indels, tandem repeats and structural variants in one VCF.

use std::collections::HashMap;
use std::io;
use std::time::Instant;

use super::nets::Nets;
use super::small::{call_small_variants, SmallStats, SmallVariant};
use super::vcf_out::VcfWriter;
use super::xy::{measured_sex, CopyRule, SexChromosomes};
use super::{call_svs, vcf_header, vcf_record, write_phase_reads_file, CallConfig, CallKind};
use crate::bam::{has_bai_index, load_fasta, read_bam_contigs, ContigMeta, RegionFilter};

/// Indels shorter than this belong to the small-variant caller where both callers see them.
const SV_LEN: usize = 50;
/// An SV record below `SV_LEN` is dropped if a small indel of the same direction and at least
/// `NEAR_MIN_INDEL` bp lies within `NEAR_BP`: left alignment can move the same event that far.
const NEAR_BP: u32 = 100;
const NEAR_MIN_INDEL: usize = 15;

pub(super) fn invalid(msg: String) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidInput, msg)
}

/// Stop early when the reference is not the one the reads were aligned to.
pub(super) fn check_reference(
    contigs: &[ContigMeta],
    refs: &HashMap<String, Vec<u8>>,
    region: Option<&RegionFilter>,
) -> io::Result<()> {
    if let Some(reg) = region {
        if !contigs.iter().any(|c| c.name == reg.chrom) {
            return Err(invalid(format!("'{}' is not a sequence of this BAM file", reg.chrom)));
        }
    }
    let mut shared = 0;
    for c in contigs {
        let Some(seq) = refs.get(&c.name) else {
            continue;
        };
        if seq.len() != c.len as usize {
            return Err(invalid(format!(
                "'{}' has {} bases in the BAM file but {} in the reference FASTA; \
                 give the reference the reads were aligned to",
                c.name,
                c.len,
                seq.len()
            )));
        }
        shared += 1;
    }
    if shared == 0 {
        return Err(invalid(
            "no sequence of the BAM file is in the reference FASTA; \
             give the reference the reads were aligned to"
                .to_string(),
        ));
    }
    Ok(())
}

/// Chromosomes 1-22, X and Y; every sequence if the reference has none of these names.
fn small_variant_contigs<'a>(
    contigs: &'a [ContigMeta],
    refs: &HashMap<String, Vec<u8>>,
) -> Vec<&'a ContigMeta> {
    let is_primary = |name: &str| {
        let n = name.strip_prefix("chr").unwrap_or(name);
        n == "X" || n == "Y" || (1..=22).any(|i| n == i.to_string())
    };
    let known: Vec<&ContigMeta> = contigs.iter().filter(|c| refs.contains_key(&c.name)).collect();
    let primary: Vec<&ContigMeta> = known.iter().copied().filter(|c| is_primary(&c.name)).collect();
    if primary.is_empty() { known } else { primary }
}

/// `(longest length change, its sign)` over the ALT alleles; `None` for a symbolic allele.
fn length_change(ref_allele: &str, alt: &str) -> Option<(usize, i32)> {
    let mut longest = (0, 0);
    for a in alt.split(',') {
        if a.starts_with('<') || a.contains(['[', ']']) {
            return None;
        }
        let size = a.len().abs_diff(ref_allele.len());
        if size > longest.0 {
            longest = (size, a.len().cmp(&ref_allele.len()) as i32);
        }
    }
    Some(longest)
}

/// An SV record as text, with what merging needs.
struct SvLine {
    pos: u32,
    alleles: (String, String),
    line: String,
}

/// Keep the SV records that no small-variant call describes already.
fn drop_double_calls(svs: Vec<SvLine>, small: &[SmallVariant]) -> Vec<SvLine> {
    let mut indels: [Vec<u32>; 2] = Default::default();
    for v in small.iter().filter(|v| v.is_pass()) {
        if let Some((size, sign)) = length_change(&v.ref_allele, &v.alt) {
            if size >= NEAR_MIN_INDEL && sign != 0 {
                indels[usize::from(sign > 0)].push(v.pos);
            }
        }
    }
    let same_record = |sv: &SvLine| {
        let lo = small.partition_point(|v| v.pos < sv.pos);
        small[lo..]
            .iter()
            .take_while(|v| v.pos == sv.pos)
            .any(|v| v.ref_allele == sv.alleles.0 && v.alt == sv.alleles.1)
    };
    let near_indel = |sv: &SvLine| match length_change(&sv.alleles.0, &sv.alleles.1) {
        Some((size, sign)) if size < SV_LEN && sign != 0 => {
            let near = &indels[usize::from(sign > 0)];
            let i = near.partition_point(|&p| p + NEAR_BP < sv.pos);
            near.get(i).is_some_and(|&p| p <= sv.pos + NEAR_BP)
        }
        _ => false,
    };
    svs.into_iter().filter(|sv| !same_record(sv) && !near_indel(sv)).collect()
}

/// Write one contig's records in position order, small variants first where positions tie.
fn write_contig(
    out: &mut VcfWriter,
    chrom: &str,
    small: &[SmallVariant],
    svs: Vec<SvLine>,
    copies: Option<&CopyRule>,
) -> io::Result<()> {
    let mut write = |line: &str| match copies {
        Some(rule) => out.record(chrom, &rule.apply(chrom, line)),
        None => out.record(chrom, line),
    };
    let mut svs = drop_double_calls(svs, small).into_iter().peekable();
    for v in small {
        while let Some(sv) = svs.next_if(|sv| sv.pos < v.pos) {
            write(&sv.line)?;
        }
        write(&v.to_vcf_line(chrom))?;
    }
    svs.try_for_each(|sv| write(&sv.line))
}

/// How many copies of X and Y the sample has: the sex given, checked against the SNPs on X, or the
/// one these SNPs show. A sex that stays unknown leaves two copies.
fn copy_rule(
    cfg: &CallConfig,
    chroms: Option<SexChromosomes>,
    x_snps: Option<(usize, usize)>,
) -> io::Result<Option<CopyRule>> {
    let Some(chroms) = chroms else {
        if cfg.sex.is_some() {
            return Err(invalid(
                "--sex needs a reference with X and Y whose pseudoautosomal regions are known \
                 (GRCh38 or T2T-CHM13v2.0); give them with --par for another reference"
                    .to_string(),
            ));
        }
        return Ok(None);
    };
    if let Some(r) = &cfg.region {
        if r.chrom != chroms.x && r.chrom != chroms.y {
            return Ok(None);
        }
    }
    let (het, all) = x_snps.unwrap_or((0, 0));
    let seen = format!("{het} of {all} SNPs on {} are heterozygous", chroms.x);
    let measured = measured_sex(het, all);
    let sex = match (cfg.sex, measured) {
        (Some(given), Some(found)) if given != found => {
            return Err(invalid(format!(
                "--sex {} does not fit the reads: {seen}, as in a {}",
                given.as_str(),
                found.as_str()
            )));
        }
        (Some(given), _) => Some(given),
        (None, Some(found)) => {
            eprintln!("[tagalign call] sex: {} ({seen})", found.as_str());
            Some(found)
        }
        (None, None) => {
            eprintln!(
                "[tagalign call] warning: the sex cannot be read from the calls ({seen}); X and Y are \
                 called with two copies. Give --sex male or --sex female"
            );
            None
        }
    };
    Ok(Some(CopyRule { chroms, sex }))
}

/// Entry point of `tagalign call`.
pub fn run_call(cfg: &CallConfig) -> io::Result<()> {
    let t0 = Instant::now();
    let want_small = cfg.kind != CallKind::Sv;
    let want_svs = cfg.kind != CallKind::Small;
    if want_small && !has_bai_index(&cfg.bam_path) {
        return Err(invalid(format!(
            "SNP and indel calling needs a sorted BAM file with an index; \
             run 'samtools index {}' first (or call structural variants alone with --only sv)",
            cfg.bam_path.display()
        )));
    }
    let contigs = read_bam_contigs(&cfg.bam_path)?;
    let refs = load_fasta(&cfg.ref_path, cfg.region.as_ref().map(|r| r.chrom.as_str()))?;
    check_reference(&contigs, &refs, cfg.region.as_ref())?;
    let sex_chroms = SexChromosomes::new(&contigs, cfg.par_bed.as_deref())?;
    let nets = match (&cfg.models_dir, want_small) {
        (_, false) => None,
        (Some(dir), true) => Some(Nets::load_dir(dir, cfg.device)?),
        (None, true) => Some(Nets::load(cfg.preset, cfg.device)?),
    };
    let mut out = VcfWriter::create(cfg.out_path.as_deref())?;
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(cfg.threads.max(1))
        .build()
        .map_err(io::Error::other)?;

    let small_contigs = small_variant_contigs(&contigs, &refs);
    let call_small = |c: &ContigMeta| -> io::Result<Vec<SmallVariant>> {
        let selected = match &cfg.region {
            Some(r) => r.chrom == c.name,
            None => small_contigs.iter().any(|s| s.name == c.name),
        };
        let (Some(nets), true) = (&nets, selected) else {
            return Ok(Vec::new());
        };
        let t = Instant::now();
        let whole = RegionFilter { chrom: c.name.clone(), start: 0, end: c.len };
        let region = cfg.region.clone().unwrap_or(whole);
        let mut stats = SmallStats::default();
        let small = pool.install(|| call_small_variants(cfg, &region, &refs, nets, &mut stats))?;
        if stats.sites > 0 {
            eprintln!(
                "[tagalign call] {}: {} SNP and indel records from {} candidate sites \
                 ({} scored by both networks) in {:.1}s",
                c.name,
                small.len(),
                stats.sites,
                stats.hard_sites,
                t.elapsed().as_secs_f64()
            );
        }
        Ok(small)
    };

    // X comes first: its SNPs tell the sex, and a wrong --sex should stop the run early.
    let mut x_small = None;
    let mut x_snps = None;
    if let Some(chroms) = &sex_chroms {
        if let Some(x) = contigs.iter().find(|c| c.name == chroms.x) {
            let small = call_small(x)?;
            x_snps = Some(chroms.count_x_snps(&small));
            x_small = Some((x.name.clone(), small));
        }
    }
    let copies = copy_rule(cfg, sex_chroms, x_snps)?;

    let mut svs = if want_svs { call_svs(cfg, &refs)? } else { Vec::new() };
    if let Some(rule) = &copies {
        // One copy has nothing to phase.
        for v in svs.iter_mut().filter(|v| rule.is_one_copy(&v.chrom, v.pos, v.end.max(v.pos + 1))) {
            v.phase_reads.clear();
        }
    }
    if let Some(p) = &cfg.phase_reads_path {
        write_phase_reads_file(p, &svs)?;
    }
    let mut svs_of: HashMap<&str, Vec<SvLine>> = HashMap::new();
    for (i, v) in svs.iter().enumerate() {
        svs_of.entry(&v.chrom).or_default().push(SvLine {
            pos: v.pos + 1,
            alleles: v.allele_text(),
            line: vcf_record(i, v),
        });
    }

    out.header(&vcf_header(&contigs, &cfg.sample_name, nets.as_ref(), copies.as_ref()))?;
    for c in &contigs {
        if cfg.region.as_ref().is_some_and(|r| r.chrom != c.name) {
            continue;
        }
        let small = match x_small.take_if(|(x, _)| *x == c.name) {
            Some((_, small)) => small,
            None => call_small(c)?,
        };
        let svs = svs_of.remove(c.name.as_str()).unwrap_or_default();
        pool.install(|| write_contig(&mut out, &c.name, &small, svs, copies.as_ref()))?;
    }
    pool.install(|| out.finish())?;
    eprintln!("[tagalign call] done in {:.1}s", t0.elapsed().as_secs_f64());
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_length_change() {
        assert_eq!(length_change("A", "ACGT"), Some((3, 1)));
        assert_eq!(length_change("ACGT", "A,ACG"), Some((3, -1)));
        assert_eq!(length_change("A", "<INV>"), None);
        assert_eq!(length_change("A", "A[chr2:5["), None);
    }

    #[test]
    fn test_check_reference() {
        let contigs = [ContigMeta { name: "chr1".into(), len: 4 }];
        let refs = |name: &str, seq: &[u8]| HashMap::from([(name.to_string(), seq.to_vec())]);
        assert!(check_reference(&contigs, &refs("chr1", b"ACGT"), None).is_ok());
        assert!(check_reference(&contigs, &refs("1", b"ACGT"), None).is_err());
        assert!(check_reference(&contigs, &refs("chr1", b"ACG"), None).is_err());
        let reg = RegionFilter::parse("chr9").unwrap();
        assert!(check_reference(&contigs, &refs("chr1", b"ACGT"), Some(&reg)).is_err());
    }
}
