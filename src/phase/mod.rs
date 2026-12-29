//! Phasing of a finished call set (`tagalign phase`), from the reads, the parents, or both.
//!
//! 1. Every PASS heterozygous record (SNV, indel or SV) becomes a [`Site`] with two alleles.
//! 2. Each read votes at every site it covers, as a log-odds between the two alleles.
//! 3. The genotypes of the parents vote at each site on which allele is the father's.
//! 4. [`Phaser`] orients the sites so that these votes agree. The votes of the parents hold along
//!    the whole chromosome; the reads settle the sites where the parents do not.
//! 5. Sites that contradict their neighbours stay unphased. A stretch that reads link to sites the
//!    parents settle belongs to one phase set per chromosome, father first. Any other stretch is a
//!    phase set of its own, which ends where the reads do not clearly prefer one orientation.

mod family;
mod reads;
mod solver;
#[cfg(test)]
mod tests;

use std::fs::File;
use std::io::{self, BufRead, BufReader};
use std::path::{Path, PathBuf};
use std::time::Instant;

use rayon::prelude::*;

use crate::bam::{load_fasta, read_bam_contigs, region_is_seekable, RegionFilter};
use crate::call::vcf_out::VcfWriter;
use crate::seed::Preset;
use family::{Family, Parent};
use reads::{collect_votes, genotype, min_link_support, Call, Site};
use solver::{Phaser, VoteTable};

/// Log-odds that the parents must reach over a stretch of linked sites to place it.
const MIN_FAMILY_SUPPORT: f32 = 2.5;
/// Share of the child's SNVs that parents may contradict before a warning.
const MAX_CONTRADICTIONS: f64 = 0.15;

/// The reads to phase with, and the reference they are aligned to.
#[derive(Clone, Debug)]
pub struct ReadsConfig {
    pub bam_path: PathBuf,
    pub ref_path: PathBuf,
    pub preset: Preset,
    pub min_mapq: u8,
}

/// Configuration for `tagalign phase`.
#[derive(Clone, Debug)]
pub struct PhaseConfig {
    pub vcf_path: PathBuf,
    /// Compressed and indexed if the name ends in `.gz`.
    pub out_path: PathBuf,
    pub reads: Option<ReadsConfig>,
    pub father: Option<PathBuf>,
    pub mother: Option<PathBuf>,
    pub region: Option<RegionFilter>,
    pub threads: usize,
}

fn invalid(msg: String) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidInput, msg)
}

/// New genotype of one record.
#[derive(Clone, Copy, PartialEq, Debug)]
enum Phase {
    /// Outside the requested region: the record stays as it is.
    Untouched,
    Unphased,
    /// Whether the first allele is on haplotype 1, the 1-based start of the phase set, and whether
    /// haplotype 1 is the father's.
    Phased { first_on_hap1: bool, set: u32, by_family: bool },
}

#[derive(Default)]
struct Summary {
    hets: usize,
    phased: usize,
    by_family: usize,
    snvs: usize,
    contradictions: usize,
    block_lens: Vec<u64>,
}

impl Summary {
    /// Length such that blocks at least this long hold half of all phased sequence.
    fn n50(&self) -> u64 {
        let mut lens = self.block_lens.clone();
        lens.sort_unstable_by(|a, b| b.cmp(a));
        let total: u64 = lens.iter().sum();
        let mut seen = 0;
        lens.into_iter()
            .find(|len| {
                seen += len;
                2 * seen >= total
            })
            .unwrap_or(0)
    }
}

/// Phase the records of one contig; `reference` is `None` if there are no reads to phase with.
fn phase_contig(
    cfg: &PhaseConfig,
    family: Option<&Family>,
    chrom: &str,
    lines: &[&str],
    reference: Option<&[u8]>,
    summary: &mut Summary,
) -> io::Result<Vec<Phase>> {
    let in_region = |line: &&str| match &cfg.region {
        None => true,
        Some(reg) => {
            let pos: u32 = line.split('\t').nth(1).and_then(|p| p.parse().ok()).unwrap_or(0);
            chrom == reg.chrom && pos > reg.start && pos <= reg.end
        }
    };
    let mut phases: Vec<Phase> = lines
        .par_iter()
        .map(|line| if in_region(line) { Phase::Unphased } else { Phase::Untouched })
        .collect();
    let mut calls: Vec<Call> = lines
        .par_iter()
        .enumerate()
        .filter(|&(i, _)| phases[i] == Phase::Unphased)
        .filter_map(|(i, line)| Call::parse(i, line))
        .collect();
    calls.sort_by_key(|c| c.pos);
    let hets: Vec<usize> = (0..calls.len()).filter(|&i| calls[i].is_het()).collect();
    summary.hets += hets.len();

    let votes = match (&cfg.reads, reference) {
        (Some(reads), Some(ref_seq)) => {
            let sites: Vec<Site> =
                hets.par_iter().map(|&i| Call::site(&calls, i, ref_seq, reads.preset)).collect();
            collect_votes(&reads.bam_path, reads.min_mapq, chrom, &sites)?
        }
        _ => VoteTable::default(),
    };
    let hets: Vec<&Call> = hets.into_iter().map(|i| &calls[i]).collect();
    let mut parents = family.map(|f| f.vote(chrom, &hets)).unwrap_or_default();
    parents.votes.resize(hets.len(), 0.0);
    summary.snvs += parents.snvs;
    summary.contradictions += parents.contradictions;

    let preset = cfg.reads.as_ref().map_or(Preset::Hifi, |r| r.preset);
    let mut phaser = Phaser::new(votes, parents.votes);
    let blocks = phaser.solve(min_link_support(preset));
    let phased = |&i: &usize| phaser.side[i] != 0.0;
    let position = |i: usize| hets[i].pos as u32 + 1;

    let (placed, separate): (Vec<_>, Vec<_>) =
        blocks.into_iter().partition(|b| phaser.family_support(b) >= MIN_FAMILY_SUPPORT);
    let placed: Vec<usize> = placed.into_iter().flatten().filter(phased).collect();
    let family_set = placed.first().map(|&i| position(i));
    let mut write_set = |members: &[usize], by_family: bool| {
        let (set, end) = (position(members[0]), position(members[members.len() - 1]));
        summary.phased += members.len();
        summary.block_lens.push(u64::from(end - set) + 1);
        for &i in members {
            let first_on_hap1 = phaser.side[i] > 0.0;
            phases[hets[i].record] = Phase::Phased { first_on_hap1, set, by_family };
        }
    };
    for block in separate {
        let members: Vec<usize> = block.filter(phased).collect();
        let (Some(&first), Some(&last)) = (members.first(), members.last()) else {
            continue;
        };
        // Blocks need two positions, which also keeps the phase set numbers unique.
        if position(first) != position(last) && family_set != Some(position(first)) {
            write_set(&members, false);
        }
    }
    if !placed.is_empty() {
        write_set(&placed, true);
        summary.by_family += placed.len();
    }
    Ok(phases)
}

/// `info` with the fields that list haplotype 1 before haplotype 2 turned round.
fn swap_info(info: &str) -> String {
    let swap = |field: &str, separator: &str| {
        let (key, value) = field.split_once('=')?;
        let (first, second) = value.split_once(separator)?;
        Some(format!("{key}={second}{separator}{first}"))
    };
    let fields = info.split(';').map(|field| {
        let swapped = match field.split('=').next() {
            Some("HAP_SUPPORT") => swap(field, ","),
            Some("PH_HAPS") => swap(field, "|"),
            _ => None,
        };
        swapped.unwrap_or_else(|| field.to_string())
    });
    fields.collect::<Vec<_>>().join(";")
}

/// The record `line` with its new genotype, phase set and, with parents, `PM`; ends in a newline.
fn phased_record(line: &str, phase: Phase, with_family: bool) -> String {
    let mut cols: Vec<&str> = line.split('\t').collect();
    if phase == Phase::Untouched || cols.len() != 10 {
        return format!("{line}\n");
    }
    let sample = cols[9];
    let old = |key| cols[8].split(':').position(|k| k == key);
    let dropped = [old("PS"), old("PM")];
    let kept = |text: &str| -> Vec<String> {
        let fields = text.split(':').enumerate();
        fields.filter(|(i, _)| !dropped.contains(&Some(*i))).map(|(_, f)| f.to_string()).collect()
    };
    let (mut keys, mut values) = (kept(cols[8]), kept(sample));
    let mut info = None;
    if let Some((first, second)) = genotype(sample).filter(|(a, b)| a != b) {
        let old_genotype = std::mem::replace(&mut values[0], format!("{first}/{second}"));
        if let Phase::Phased { first_on_hap1, set, by_family } = phase {
            let (a, b) = if first_on_hap1 { (first, second) } else { (second, first) };
            if old_genotype == format!("{b}|{a}") {
                info = Some(swap_info(cols[7]));
            }
            values[0] = format!("{a}|{b}");
            values.resize(keys.len(), ".".to_string());
            keys.push("PS".to_string());
            values.push(set.to_string());
            if with_family {
                keys.push("PM".to_string());
                values.push(if by_family { "FAMILY" } else { "READS" }.to_string());
            }
        }
    }
    let (keys, values) = (keys.join(":"), values.join(":"));
    if let Some(info) = &info {
        cols[7] = info;
    }
    (cols[8], cols[9]) = (&keys, &values);
    cols.join("\t") + "\n"
}

/// Read the records of the next contig into `buf` (the lines keep their newlines).
fn next_contig(vcf: &mut dyn BufRead, pending: &mut String, buf: &mut String) -> io::Result<bool> {
    buf.clear();
    buf.push_str(pending);
    let chrom_len = pending.find('\t').map_or(0, |i| i + 1);
    loop {
        pending.clear();
        if vcf.read_line(pending)? == 0 || pending.get(..chrom_len) != buf.get(..chrom_len) {
            return Ok(!buf.is_empty());
        }
        buf.push_str(pending);
    }
}

fn open_vcf(path: &Path) -> io::Result<Box<dyn BufRead + Send>> {
    let file = File::open(path)
        .map_err(|e| io::Error::new(e.kind(), format!("cannot open '{}': {e}", path.display())))?;
    let mut file = BufReader::with_capacity(1 << 20, file);
    let gzipped = file.fill_buf()?.starts_with(&[0x1f, 0x8b]);
    Ok(if gzipped {
        let plain = flate2::bufread::MultiGzDecoder::new(file);
        Box::new(BufReader::with_capacity(1 << 20, plain))
    } else {
        Box::new(file)
    })
}

/// `header` is the `#CHROM` line of the VCF at `path`.
fn check_one_sample(header: &str, path: &Path) -> io::Result<()> {
    if header.trim_end().split('\t').count() == 10 {
        return Ok(());
    }
    Err(invalid(format!("'{}' must have exactly one sample", path.display())))
}

const PS_HEADER: &str = "##FORMAT=<ID=PS,Number=1,Type=Integer,Description=\"Phase set: position of the first phased variant of the block\">\n";
const PM_HEADER: &str = "##FORMAT=<ID=PM,Number=1,Type=String,Description=\"What the phase rests on: FAMILY (the first allele came from the father, the second from the mother) or READS (linked by reads, parent unknown)\">\n";

/// Phase every contig of the VCF in turn and write the records in their original order.
fn phase_vcf(cfg: &PhaseConfig, out: &mut VcfWriter) -> io::Result<Summary> {
    let load = |path: &Option<PathBuf>| path.as_deref().map(Parent::load).transpose();
    let (father, mother) = rayon::join(|| load(&cfg.father), || load(&cfg.mother));
    let (father, mother) = (father?, mother?);
    let family = (father.is_some() || mother.is_some()).then_some(Family { father, mother });
    let bam_contigs = match &cfg.reads {
        Some(reads) => read_bam_contigs(&reads.bam_path)?,
        None => Vec::new(),
    };

    let mut vcf = open_vcf(&cfg.vcf_path)?;
    let mut line = String::new();
    while vcf.read_line(&mut line)? > 0 && line.starts_with('#') {
        if line.starts_with("#CHROM") {
            check_one_sample(&line, &cfg.vcf_path)?;
            out.header(PS_HEADER)?;
            if family.is_some() {
                out.header(PM_HEADER)?;
            }
        }
        if !["##FORMAT=<ID=PS,", "##FORMAT=<ID=PM,"].iter().any(|h| line.starts_with(h)) {
            out.header(&line)?;
        }
        line.clear();
    }

    let mut summary = Summary::default();
    let mut buf = String::new();
    while next_contig(vcf.as_mut(), &mut line, &mut buf)? {
        let lines: Vec<&str> = buf.lines().collect();
        let chrom = lines[0].split('\t').next().unwrap_or("");
        let wanted = cfg.region.as_ref().is_none_or(|r| r.chrom == chrom);
        let has_reads = wanted && bam_contigs.iter().any(|c| c.name == chrom);
        let mut fasta = Default::default();
        if let Some(reads) = cfg.reads.as_ref().filter(|_| has_reads) {
            // Without an index, each window scans the whole file; only small SAM files may do that.
            let whole = RegionFilter { chrom: chrom.to_string(), start: 0, end: u32::MAX };
            let is_sam = reads.bam_path.extension().is_some_and(|e| e == "sam");
            if !is_sam && !region_is_seekable(&reads.bam_path, &whole) {
                let bam = reads.bam_path.display();
                return Err(invalid(format!("'{bam}' has no index; run 'samtools index {bam}' first")));
            }
            fasta = load_fasta(&reads.ref_path, Some(chrom))?;
        }
        let reference = fasta.get(chrom).map(Vec::as_slice);
        let phases = phase_contig(cfg, family.as_ref(), chrom, &lines, reference, &mut summary)?;
        let records: Vec<String> = lines
            .par_iter()
            .zip(&phases)
            .map(|(line, &phase)| phased_record(line, phase, family.is_some()))
            .collect();
        for record in &records {
            out.record(chrom, record)?;
        }
    }
    Ok(summary)
}

pub fn run_phase(cfg: &PhaseConfig) -> io::Result<()> {
    let t0 = Instant::now();
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(cfg.threads.max(1))
        .build()
        .map_err(io::Error::other)?;
    let summary = pool.install(|| {
        let mut out = VcfWriter::create(Some(&cfg.out_path))?;
        let summary = phase_vcf(cfg, &mut out)?;
        out.finish()?;
        io::Result::Ok(summary)
    })?;
    let percent = |n: usize, of: usize| 100.0 * n as f64 / of.max(1) as f64;
    eprintln!(
        "[tagalign phase] {} of {} heterozygous calls phased ({:.2}%), {} phase sets, N50 {} bp, {:.1}s",
        summary.phased,
        summary.hets,
        percent(summary.phased, summary.hets),
        summary.block_lens.len(),
        summary.n50(),
        t0.elapsed().as_secs_f64()
    );
    if cfg.father.is_some() || cfg.mother.is_some() {
        let contradicted = percent(summary.contradictions, summary.snvs);
        eprintln!(
            "[tagalign phase] {} calls assigned to father and mother; {contradicted:.2}% of \
             heterozygous SNVs do not fit the parents",
            summary.by_family
        );
        if contradicted > 100.0 * MAX_CONTRADICTIONS {
            eprintln!("[tagalign phase] WARNING: are these the VCF files of the parents?");
        }
    }
    Ok(())
}
