//! Wave 3B — High-speed streaming Rust candidate-pileup & native-haplotype feature extractor.
//!
//! Scans coordinate-sorted BAM/SAM alignments in streaming 4 Mb windows (keeping peak RAM
//! under ~1 GB even on 30x whole human genomes), skips ~99.5%+ homozygous-reference positions,
//! left-normalizes candidate indels to match GIAB VCF coordinates, and emits memory-mappable
//! `(N, 33, 28)` quantized `i16` tensors (`scale = 1000.0`) containing both standard pileup
//! features and TagAlign's pangenome-native alignment signals (`MAPQ` differential, HPRC
//! alt-haplotype fraction, length-normalized haplotype edit density `hn`, and GRCh38-vs-HPRC
//! haplotype advantage `NM - hn`).

use std::collections::{BTreeMap, HashMap};
use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Read, Write};
use std::path::{Path, PathBuf};
use std::time::Instant;

use rayon::prelude::*;

use crate::bam::{
    for_each_region_window, load_fasta, region_is_seekable, stream_alignments, BamRecord,
    ContigMeta, RegionFilter, REGION_PAD,
};
use crate::seed::Preset;

/// Default 1D context window width for TagAlign v3.2 (65 bp = +/-32 bp around candidate center,
/// capturing full long homopolymers/STRs plus both unique flanking anchors).
pub const PILEUP_WIN: usize = 65;
#[allow(dead_code)]
pub const PILEUP_HALF: usize = PILEUP_WIN / 2;
/// Number of feature channels per genomic column:
/// 24 base/indel/context + 4 TagAlign native + 8 HP1/HP2 phased + 4 allele summary
/// + 8 exact-allele HP1/HP2/strand/stutter + 8 v3.1 homopolymer delta-distribution/alt2/BQ channels.
pub const PILEUP_CH: usize = 56;
/// Number of genotype classes (`0..=9`: 0/0, 0/1+1/1 SNP/INS/DEL on alt1, 1/2 multi, 0/1+1/1 on alt2).
pub const PILEUP_N_CLASSES: usize = 10;
/// Fixed-point quantization multiplier for `.x.i16` tensors (`float = i16 / 1000.0`).
pub const PILEUP_SCALE: f32 = 1000.0;

pub const CHANNEL_NAMES: [&str; PILEUP_CH] = [
    "ref_A",
    "ref_C",
    "ref_G",
    "ref_T",
    "fwd_A_af",
    "fwd_C_af",
    "fwd_G_af",
    "fwd_T_af",
    "rev_A_af",
    "rev_C_af",
    "rev_G_af",
    "rev_T_af",
    "qual_A",
    "qual_C",
    "qual_G",
    "qual_T",
    "ins_fwd_af",
    "ins_rev_af",
    "del_fwd_af",
    "del_rev_af",
    "depth_confidence",
    "mean_mapq",
    "alt_ref_mapq_diff",
    "alt_hap_frac",
    "alt_hn_per_kb",
    "alt_hap_adv_per_kb",
    "homopolymer_len",
    "rel_depth_ratio",
    "hp1_alt_af",
    "hp2_alt_af",
    "hp1_ins_af",
    "hp2_ins_af",
    "hp1_del_af",
    "hp2_del_af",
    "hp_phase_frac",
    "hp_alt_imbalance",
    "del_start_af",
    "cand_alt1_af",
    "cand_alt2_af",
    "cand_indel_len",
    "cand_alt1_hp1_af",
    "cand_alt1_hp2_af",
    "cand_alt2_hp1_af",
    "cand_alt2_hp2_af",
    "cand_alt1_hp_diff",
    "cand_alt1_strand_bal",
    "cand_alt2_len_signed",
    "cand_other_af",
    "hp1_mean_delta",
    "hp2_mean_delta",
    "hp_delta_diff",
    "hp1_delta_std",
    "hp2_delta_std",
    "cand_alt2_hp_diff",
    "cand_alt2_strand_bal",
    "cand_alt1_bq_diff",
];

/// Configuration for `tagalign pileup`.
#[derive(Clone, Debug)]
pub struct PileupConfig {
    pub bam_path: PathBuf,
    pub ref_path: PathBuf,
    pub out_prefix: PathBuf,
    pub preset: Preset,
    pub region: Option<RegionFilter>,
    pub truth_vcf: Option<PathBuf>,
    pub truth_bed: Option<PathBuf>,
    /// Odd 1D context window width (default 65 for v3.2; pass 33 for legacy v3.1 checkpoints).
    pub window: usize,
    /// Legacy compatibility flag: emit unbounded `ln(1+DP)/5` on Ch20 ONLY for legacy v3.1 checkpoints.
    pub legacy_log_depth: bool,
    /// Training-ONLY deterministic per-read retention fraction `(0.0, 1.0]` for multi-depth training
    /// across real read coverage distributions (strictly rejected unless `--truth-vcf` is set).
    pub train_read_frac: f32,
    /// Deterministic FNV-1a seed for `--train-read-frac`.
    pub train_seed: u64,
    pub min_mapq: u8,
    pub min_dp: u16,
    pub min_alt_count: u16,
    pub min_snp_af: f32,
    pub min_indel_af: f32,
    pub max_indel_len: u32,
    pub threads: usize,
}

impl PileupConfig {
    pub fn for_preset(preset: Preset) -> Self {
        let (min_snp_af, min_indel_af) = match preset {
            Preset::Hifi | Preset::OntDuplex => (0.08, 0.08),
            Preset::Ont => (0.09, 0.10),
        };
        Self {
            bam_path: PathBuf::new(),
            ref_path: PathBuf::new(),
            out_prefix: PathBuf::new(),
            preset,
            region: None,
            truth_vcf: None,
            truth_bed: None,
            window: PILEUP_WIN,
            legacy_log_depth: false,
            train_read_frac: 1.0,
            train_seed: 42,
            min_mapq: 1,
            min_dp: 4,
            min_alt_count: 2,
            min_snp_af,
            min_indel_af,
            max_indel_len: 49,
            threads: 0,
        }
    }
}

/// Summary statistics returned by `run_pileup`.
#[derive(Clone, Debug, Default)]
pub struct PileupStats {
    pub total_bases_scanned: u64,
    pub total_candidates: u64,
    pub snp_candidates: u64,
    pub ins_candidates: u64,
    pub del_candidates: u64,
    pub multi_candidates: u64,
    pub in_bed_candidates: u64,
    pub truth_snps_total: u64,
    pub truth_snps_captured: u64,
    pub truth_indels_total: u64,
    pub truth_indels_captured: u64,
    pub truth_indels_captured_5bp: u64,
    pub class_counts: [u64; PILEUP_N_CLASSES],
    pub elapsed_secs: f64,
}

/// Per-column compact pileup accumulator (Pass 1, zero heap allocations).
#[derive(Clone, Copy, Default)]
struct PileupCol {
    /// Forward strand counts for A, C, G, T.
    fwd: [u16; 4],
    /// Reverse strand counts for A, C, G, T.
    rev: [u16; 4],
    /// Sum of Phred base qualities for A, C, G, T.
    qsum: [u32; 4],
    /// Insertion anchored immediately after this column (`pos`).
    ins_fwd: u16,
    ins_rev: u16,
    /// Deletion spanning this column (for 1D convolutional context).
    del_span_fwd: u16,
    del_span_rev: u16,
    /// Deletion anchored at this column (`pos`, VCF left-anchor = `del_start - 1`).
    del_start_fwd: u16,
    del_start_rev: u16,
    /// Total read depth covering this column (bases + spanning deletions).
    dp: u16,
    /// Sum of MAPQ across covering reads.
    mapq_sum: u32,
    /// Alt-supporting vs ref-supporting read counts at this column (for TagAlign native signals).
    alt_reads: u16,
    ref_reads: u16,
    alt_mapq_sum: u32,
    ref_mapq_sum: u32,
    /// Count of ALT-supporting reads aligned via an HPRC alternate haplotype (`ph != GRCh38`).
    alt_hap_reads: u16,
    /// Sum of length-normalized `hn / kb` (scaled x100) for ALT reads with `hn:i:`.
    alt_hn_rate_sum: u32,
    alt_hn_n: u16,
    /// Sum of length-normalized `(NM - hn) / kb` (scaled x100, signed) for ALT reads.
    alt_hap_adv_sum: i32,
    alt_hap_adv_n: u16,
    /// Haplotype-split (HP1 vs HP2) read counts for phase-aware SNP/indel genotyping.
    hp1_dp: u16,
    hp2_dp: u16,
    hp1_alt: u16,
    hp2_alt: u16,
    hp1_ins: u16,
    hp2_ins: u16,
    hp1_del: u16,
    hp2_del: u16,
}

#[inline]
pub(crate) fn base_to_idx(b: u8) -> Option<usize> {
    match b {
        b'A' | b'a' => Some(0),
        b'C' | b'c' => Some(1),
        b'G' | b'g' => Some(2),
        b'T' | b't' => Some(3),
        _ => None,
    }
}

#[inline]
fn quantize(v: f32) -> i16 {
    let scaled = (v * PILEUP_SCALE).round();
    scaled.clamp(-32767.0, 32767.0) as i16
}

/// Precompute local homopolymer run length at every position of `ref_slice`.
pub(crate) fn compute_homopolymer_lens(ref_slice: &[u8]) -> Vec<u8> {
    let n = ref_slice.len();
    let mut hp = vec![1u8; n];
    let mut i = 0usize;
    while i < n {
        let b = ref_slice[i].to_ascii_uppercase();
        let mut j = i + 1;
        while j < n && ref_slice[j].to_ascii_uppercase() == b {
            j += 1;
        }
        let run = (j - i).min(255) as u8;
        for slot in &mut hp[i..j] {
            *slot = run;
        }
        i = j;
    }
    hp
}

/// Standard Tan et al. (2015) VCF left-normalization of a `(pos0, ref_allele, alt_allele)` pair
/// against `ref_seq`. Keeps alleles minimal and shifted as far left as possible.
pub(crate) fn left_normalize(
    mut pos0: usize,
    mut ref_a: Vec<u8>,
    mut alt_a: Vec<u8>,
    ref_seq: &[u8],
) -> (usize, Vec<u8>, Vec<u8>) {
    if ref_a.is_empty() || alt_a.is_empty() || ref_a == alt_a {
        return (pos0, ref_a, alt_a);
    }
    // Trim common suffix, prepending preceding reference base when either allele would empty.
    loop {
        if ref_a.last() == alt_a.last() {
            if ref_a.len() > 1 && alt_a.len() > 1 {
                ref_a.pop();
                alt_a.pop();
                continue;
            } else if pos0 > 0 {
                pos0 -= 1;
                let prev = ref_seq[pos0].to_ascii_uppercase();
                ref_a.pop();
                alt_a.pop();
                ref_a.insert(0, prev);
                alt_a.insert(0, prev);
                continue;
            }
        }
        break;
    }
    // Trim common prefix while keeping at least 1 base in both alleles.
    while ref_a.len() > 1 && alt_a.len() > 1 && ref_a[0] == alt_a[0] {
        ref_a.remove(0);
        alt_a.remove(0);
        pos0 += 1;
    }
    (pos0, ref_a, alt_a)
}

/// Zero-allocation exact left-shift of an insertion anchored immediately after `rpos - 1`
/// across homopolymers and short tandem repeats. Returns `(shifted_anchor, right_rot)`.
#[inline]
pub(crate) fn left_shift_ins_anchor(rpos: u32, ins: &[u8], ref_seq: &[u8], min_anchor: u32) -> (u32, usize) {
    let k = ins.len();
    if k == 0 || rpos == 0 {
        return (rpos.saturating_sub(1), 0);
    }
    let mut anchor = rpos - 1;
    let mut rot = 0usize;
    while anchor > min_anchor && (anchor as usize) < ref_seq.len() {
        let last_b = ins[(k - 1 - rot) % k].to_ascii_uppercase();
        if ref_seq[anchor as usize].to_ascii_uppercase() == last_b {
            anchor -= 1;
            rot += 1;
            if rot == k {
                rot = 0;
            }
        } else {
            break;
        }
    }
    (anchor, rot)
}

/// Zero-allocation exact left-shift of a deletion of `del_len` bases starting at `rpos`
/// (initial VCF anchor `rpos - 1`) across homopolymers and short tandem repeats.
#[inline]
pub(crate) fn left_shift_del_anchor(rpos: u32, del_len: u32, ref_seq: &[u8], min_anchor: u32) -> u32 {
    if del_len == 0 || rpos == 0 {
        return rpos.saturating_sub(1);
    }
    let mut anchor = rpos - 1;
    let ref_len = ref_seq.len() as u32;
    while anchor > min_anchor && anchor.saturating_add(del_len) < ref_len {
        if ref_seq[anchor as usize].to_ascii_uppercase()
            == ref_seq[(anchor + del_len) as usize].to_ascii_uppercase()
        {
            anchor -= 1;
        } else {
            break;
        }
    }
    anchor
}

/// Phased, strand-resolved & base-quality support counts for one exact normalized allele at a candidate site.
#[derive(Clone, Copy, Debug, Default)]
struct AlleleStat {
    tot: u16,
    hp1: u16,
    hp2: u16,
    fwd: u16,
    rev: u16,
    qsum: u32,
    qn: u16,
}

impl AlleleStat {
    #[inline]
    fn add_read(&mut self, hp: u8, is_rev: bool, bq: u8) {
        self.tot = self.tot.saturating_add(1);
        if hp == 1 {
            self.hp1 = self.hp1.saturating_add(1);
        } else if hp == 2 {
            self.hp2 = self.hp2.saturating_add(1);
        }
        if is_rev {
            self.rev = self.rev.saturating_add(1);
        } else {
            self.fwd = self.fwd.saturating_add(1);
        }
        self.qsum = self.qsum.saturating_add(bq as u32);
        self.qn = self.qn.saturating_add(1);
    }

    #[inline]
    fn merge(&mut self, other: AlleleStat) {
        self.tot = self.tot.saturating_add(other.tot);
        self.hp1 = self.hp1.saturating_add(other.hp1);
        self.hp2 = self.hp2.saturating_add(other.hp2);
        self.fwd = self.fwd.saturating_add(other.fwd);
        self.rev = self.rev.saturating_add(other.rev);
        self.qsum = self.qsum.saturating_add(other.qsum);
        self.qn = self.qn.saturating_add(other.qn);
    }

    #[inline]
    fn mean_bq(&self) -> f32 {
        if self.qn > 0 {
            self.qsum as f32 / self.qn as f32
        } else {
            30.0
        }
    }
}

#[derive(Clone, Debug, PartialEq, Eq, Hash)]
enum AlleleKey {
    Snp(u8),
    Ins(Vec<u8>),
    Del(u16),
}

impl AlleleKey {
    fn kind_code(&self) -> u8 {
        match self {
            AlleleKey::Snp(_) => 1,
            AlleleKey::Ins(_) => 2,
            AlleleKey::Del(_) => 3,
        }
    }
    fn format_vcf(&self, pos0: usize, ref_seq: &[u8]) -> (String, String) {
        let rb = ref_seq.get(pos0).copied().unwrap_or(b'N').to_ascii_uppercase();
        match self {
            AlleleKey::Snp(b) => (String::from(rb as char), String::from(*b as char)),
            AlleleKey::Ins(ins) => {
                let mut alt = Vec::with_capacity(1 + ins.len());
                alt.push(rb);
                alt.extend_from_slice(ins);
                (
                    String::from(rb as char),
                    String::from_utf8_lossy(&alt).into_owned(),
                )
            }
            AlleleKey::Del(len) => {
                let end = (pos0 + 1 + *len as usize).min(ref_seq.len());
                let r: Vec<u8> = ref_seq[pos0..end]
                    .iter()
                    .map(|b| b.to_ascii_uppercase())
                    .collect();
                (
                    String::from_utf8_lossy(&r).into_owned(),
                    String::from(rb as char),
                )
            }
        }
    }
}

/// Output candidate record produced by one parallel sub-chunk.
struct CandidateOutput {
    pos0: u32,
    ref_allele: String,
    alt1: String,
    alt2: String,
    /// Unpadded left-normalized `(ref, alt)` pairs for exact-allele truth matching.
    alt1_norm: (String, String),
    alt2_norm: Option<(String, String)>,
    dp: u16,
    alt1_cnt: u16,
    alt2_cnt: u16,
    kind: &'static str,
    mean_mapq: f32,
    alt_hap_frac: f32,
    alt_hn_kb: f32,
    alt_hap_adv_kb: f32,
    tensor: Vec<i16>,
}

/// Parsed ground-truth small variant(s) at one canonical left-normalized `pos0`.
#[derive(Clone, Debug)]
struct TruthVariant {
    is_indel: bool,
    is_hom: bool,
    /// Left-normalized `(ref, alt)` allele(s): length 1 for `0/1` or `1/1`, length 2 for `1/2`.
    alleles: Vec<(String, String)>,
}

impl TruthVariant {
    /// Assign exact 10-class ground-truth label (`0..=9`) by matching `cand`'s normalized
    /// `alt1` and `alt2` against GIAB truth alleles (never training the network to call a wrong allele!).
    fn label_for_candidate(&self, cand: &CandidateOutput) -> u8 {
        let a1_match = self.alleles.iter().any(|a| a == &cand.alt1_norm);
        let a2_match = cand
            .alt2_norm
            .as_ref()
            .map(|c2| self.alleles.iter().any(|a| a == c2))
            .unwrap_or(false);

        if self.alleles.len() >= 2 {
            // Compound-het truth (`1/2`)
            if a1_match && a2_match {
                return 7; // 1/2_MULTI
            } else if a1_match {
                return allele_class(&cand.alt1_norm.0, &cand.alt1_norm.1, false);
            } else if a2_match {
                return 8; // 0/1_ALT2
            } else {
                return 0;
            }
        }
        // Biallelic truth (`0/1` or `1/1`)
        if a1_match {
            allele_class(&cand.alt1_norm.0, &cand.alt1_norm.1, self.is_hom)
        } else if a2_match {
            if self.is_hom { 9 } else { 8 }
        } else {
            0
        }
    }
}

#[inline]
fn allele_class(ref_a: &str, alt_a: &str, is_hom: bool) -> u8 {
    if ref_a.len() == alt_a.len() {
        if is_hom { 2 } else { 1 }
    } else if alt_a.len() > ref_a.len() {
        if is_hom { 4 } else { 3 }
    } else if is_hom {
        6
    } else {
        5
    }
}

/// Confident BED intervals + truth variants per chromosome.
struct TruthIndex {
    bed_intervals: HashMap<String, Vec<(u32, u32)>>,
    /// Map `chrom -> (pos0 -> TruthVariant)` for small variants (`< 50 bp`).
    variants: HashMap<String, BTreeMap<u32, TruthVariant>>,
}

impl TruthIndex {
    fn load(vcf_path: &Path, bed_path: Option<&Path>, only_chrom: Option<&str>, refs: &HashMap<String, Vec<u8>>) -> io::Result<Self> {
        let mut bed_intervals: HashMap<String, Vec<(u32, u32)>> = HashMap::new();
        if let Some(bp) = bed_path {
            let reader = open_maybe_gz(bp)?;
            for line_res in reader.lines() {
                let line = line_res?;
                if line.is_empty() || line.starts_with('#') || line.starts_with("track") {
                    continue;
                }
                let mut cols = line.split('\t');
                let Some(c) = cols.next() else { continue };
                if let Some(oc) = only_chrom {
                    if c != oc {
                        continue;
                    }
                }
                let Some(s) = cols.next().and_then(|x| x.parse::<u32>().ok()) else { continue };
                let Some(e) = cols.next().and_then(|x| x.parse::<u32>().ok()) else { continue };
                if e > s {
                    bed_intervals.entry(c.to_string()).or_default().push((s, e));
                }
            }
            for ivs in bed_intervals.values_mut() {
                ivs.sort_unstable();
            }
        }

        let mut variants: HashMap<String, BTreeMap<u32, TruthVariant>> = HashMap::new();
        let reader = open_maybe_gz(vcf_path)?;
        for line_res in reader.lines() {
            let line = line_res?;
            if line.is_empty() || line.starts_with('#') {
                continue;
            }
            let mut cols = line.split('\t');
            let Some(chrom) = cols.next() else { continue };
            if let Some(oc) = only_chrom {
                if chrom != oc {
                    continue;
                }
            }
            let Some(pos1) = cols.next().and_then(|x| x.parse::<u32>().ok()) else { continue };
            let _id = cols.next();
            let Some(ref_s) = cols.next() else { continue };
            let Some(alt_s) = cols.next() else { continue };
            let _qual = cols.next();
            let Some(flt) = cols.next() else { continue };
            if flt != "PASS" && flt != "." {
                continue;
            }
            let _info = cols.next();
            let fmt = cols.next().unwrap_or("");
            let sample = cols.next().unwrap_or("");

            // Parse GT from sample column
            let gt_idx = fmt.split(':').position(|k| k == "GT").unwrap_or(0);
            let gt_str = sample.split(':').nth(gt_idx).unwrap_or("0/1");
            let alleles_gt: Vec<usize> = gt_str
                .split(|c| c == '/' || c == '|')
                .filter_map(|t| t.parse::<usize>().ok())
                .collect();
            if alleles_gt.is_empty() || alleles_gt.iter().all(|&a| a == 0) {
                continue;
            }

            let alts: Vec<&str> = alt_s.split(',').collect();
            let mut nonref_indices: Vec<usize> = alleles_gt.iter().copied().filter(|&a| a > 0).collect();
            if nonref_indices.is_empty() {
                continue;
            }
            nonref_indices.sort_unstable();
            nonref_indices.dedup();
            let is_hom_alt = alleles_gt.len() >= 2 && alleles_gt[0] == alleles_gt[1] && alleles_gt[0] > 0;

            let max_diff = alts
                .iter()
                .map(|a| (a.len() as isize - ref_s.len() as isize).unsigned_abs())
                .max()
                .unwrap_or(0);
            if max_diff >= 50 {
                continue; // SVs >= 50 bp belong to Stage 3A POA caller
            }

            // Normalize each active non-ref allele independently so compound sites match cleanly
            let raw_pos0 = pos1.saturating_sub(1) as usize;
            let ref_seq_opt = refs.get(chrom);
            for &ai in &nonref_indices {
                let Some(&alt_raw) = alts.get(ai - 1) else { continue };
                if alt_raw == "*" || alt_raw.is_empty() {
                    continue;
                }
                let r_raw = ref_s.as_bytes().to_ascii_uppercase();
                let a_raw = alt_raw.as_bytes().to_ascii_uppercase();
                let (np, nr, na) = if let Some(ref_seq) = ref_seq_opt {
                    left_normalize(raw_pos0, r_raw, a_raw, ref_seq)
                } else {
                    (raw_pos0, r_raw, a_raw)
                };
                let is_ind = nr.len() != na.len();
                let pair = (
                    String::from_utf8_lossy(&nr).into_owned(),
                    String::from_utf8_lossy(&na).into_owned(),
                );
                let cmap = variants.entry(chrom.to_string()).or_default();
                let entry = cmap.entry(np as u32).or_insert_with(|| TruthVariant {
                    is_indel: is_ind,
                    is_hom: is_hom_alt,
                    alleles: Vec::with_capacity(2),
                });
                if !entry.alleles.contains(&pair) {
                    entry.alleles.push(pair);
                }
                entry.is_indel |= is_ind;
                if entry.alleles.len() >= 2 {
                    entry.is_hom = false;
                }
            }
        }
        Ok(Self {
            bed_intervals,
            variants,
        })
    }

    fn in_bed(&self, chrom: &str, pos0: u32) -> bool {
        let Some(ivs) = self.bed_intervals.get(chrom) else {
            return true; // If no BED provided, treat all positions as in-scope
        };
        if ivs.is_empty() {
            return false;
        }
        let idx = ivs.partition_point(|&(s, _)| s <= pos0);
        idx > 0 && pos0 < ivs[idx - 1].1
    }
}

fn open_maybe_gz(path: &Path) -> io::Result<Box<dyn BufRead>> {
    let mut f = File::open(path)?;
    let mut magic = [0u8; 2];
    let n = f.read(&mut magic)?;
    drop(f);
    let f2 = File::open(path)?;
    if n >= 2 && magic == [0x1f, 0x8b] {
        Ok(Box::new(BufReader::with_capacity(
            1 << 18,
            flate2::read::MultiGzDecoder::new(f2),
        )))
    } else {
        Ok(Box::new(BufReader::with_capacity(1 << 18, f2)))
    }
}

/// Fast streaming pure-Rust local read phaser for a genomic chunk `[ext_start, ext_end)`.
///
/// Honors existing `HP:i:1`/`HP:i:2` tags directly; for unphased BAMs (e.g. raw `tagalign align-wgs`
/// output without `whatshap`), identifies high-confidence heterozygous SNP anchors from Pass-1
/// pileup columns, builds a read-read agreement/conflict graph (reinforced gently by shared
/// non-reference HPRC `ph:Z:` donor haplotypes), and runs deterministic greedy max-cut 2-coloring.
fn phase_chunk_reads(
    ext_start: u32,
    ext_end: u32,
    het_src: &dyn Fn() -> (Vec<u32>, Vec<(u8, u8)>),
    records: &[&BamRecord],
    ref_seq: &[u8],
) -> Vec<u8> {
    let mut read_hp = vec![0u8; records.len()];
    let mut active_indices: Vec<usize> = Vec::new();
    let mut any_unphased = false;
    for (ri, rec) in records.iter().enumerate() {
        if rec.is_supplementary() || rec.is_secondary() || rec.is_unmapped() {
            continue;
        }
        if rec.ref_end <= ext_start || rec.pos >= ext_end {
            continue;
        }
        if let Some(hp) = rec.hp_tag {
            if hp == 1 || hp == 2 {
                read_hp[ri] = hp;
            } else {
                any_unphased = true;
            }
        } else {
            any_unphased = true;
        }
        active_indices.push(ri);
    }
    if !any_unphased || active_indices.len() < 4 {
        return read_hp;
    }

    let (het_pos, het_alleles) = het_src();
    if het_pos.is_empty() {
        return read_hp;
    }

    // 2. Collect read alleles at each het-SNP anchor via binary search on CIGAR ops
    let n_act = active_indices.len();
    let mut obs_per_snp: Vec<Vec<(usize, u8)>> = vec![Vec::new(); het_pos.len()];
    for (ai, &ri) in active_indices.iter().enumerate() {
        let rec = records[ri];
        let mut rpos = rec.pos;
        let mut qpos = 0usize;
        for &(op, len) in &rec.cigar {
            match op {
                b'M' | b'=' | b'X' => {
                    let op_end = rpos.saturating_add(len);
                    let mut hi = het_pos.partition_point(|&p| p < rpos);
                    while hi < het_pos.len() && het_pos[hi] < op_end {
                        let p = het_pos[hi];
                        let qp = qpos + (p - rpos) as usize;
                        if qp < rec.seq.len() && (p as usize) < ref_seq.len() {
                            let qb = rec.seq[qp].to_ascii_uppercase();
                            let (a0, a1) = het_alleles[hi];
                            if qb == a0 {
                                obs_per_snp[hi].push((ai, 0));
                            } else if qb == a1 {
                                obs_per_snp[hi].push((ai, 1));
                            }
                        }
                        hi += 1;
                    }
                    rpos = op_end;
                    qpos += len as usize;
                }
                b'I' | b'S' => qpos += len as usize,
                b'D' | b'N' => rpos = rpos.saturating_add(len),
                _ => {}
            }
        }
    }

    // 3. Build sparse read-read signed weight graph (+2 same het allele, -2 opposite)
    let mut adj: Vec<HashMap<usize, i32>> = vec![HashMap::new(); n_act];
    for obs in &obs_per_snp {
        if obs.len() < 2 || obs.len() > 160 {
            continue;
        }
        for i in 0..obs.len() {
            let (u, au) = obs[i];
            for &(v, av) in &obs[i + 1..] {
                let w = if au == av { 2 } else { -2 };
                *adj[u].entry(v).or_insert(0) += w;
                *adj[v].entry(u).or_insert(0) += w;
            }
        }
    }

    // Gentle TagAlign pangenome prior (+1) when overlapping reads share the same non-ref HPRC
    // donor haplotype and have zero het-SNP conflict
    let mut by_ph: HashMap<&str, Vec<usize>> = HashMap::new();
    for (ai, &ri) in active_indices.iter().enumerate() {
        let rec = records[ri];
        if rec.is_alt_haplotype() {
            if let Some(sh) = rec.ph_sample_hap() {
                by_ph.entry(sh).or_default().push(ai);
            }
        }
    }
    for group in by_ph.values() {
        if group.len() < 2 || group.len() > 80 {
            continue;
        }
        for i in 0..group.len() {
            let u = group[i];
            let ru = records[active_indices[u]];
            for &v in &group[i + 1..] {
                let rv = records[active_indices[v]];
                let ov = ru.ref_end.min(rv.ref_end).saturating_sub(ru.pos.max(rv.pos));
                if ov >= 1000 && !adj[u].contains_key(&v) {
                    adj[u].insert(v, 1);
                    adj[v].insert(u, 1);
                }
            }
        }
    }

    // Iterate neighbours in read order: std HashMap order is random per process.
    let adj: Vec<Vec<(usize, i32)>> = adj
        .into_iter()
        .map(|m| {
            let mut v: Vec<(usize, i32)> = m.into_iter().collect();
            v.sort_unstable_by_key(|x| x.0);
            v
        })
        .collect();

    // 4. Deterministic connected-component greedy max-cut 2-coloring
    let mut spin = vec![0i8; n_act];
    let mut locked = vec![false; n_act];
    for (ai, &ri) in active_indices.iter().enumerate() {
        if read_hp[ri] == 1 {
            spin[ai] = 1;
            locked[ai] = true;
        } else if read_hp[ri] == 2 {
            spin[ai] = -1;
            locked[ai] = true;
        }
    }

    // Order nodes by total |edge weight| descending so best-anchored reads seed each component
    let mut order: Vec<usize> = (0..n_act).filter(|&u| !adj[u].is_empty()).collect();
    let deg: Vec<i32> = (0..n_act)
        .map(|u| adj[u].iter().map(|x| x.1.abs()).sum())
        .collect();
    order.sort_unstable_by(|&a, &b| deg[b].cmp(&deg[a]).then_with(|| a.cmp(&b)));

    // BFS-seed each unseeded connected component from its highest-degree read
    let mut queue = std::collections::VecDeque::new();
    for &seed in &order {
        if spin[seed] == 0 {
            // Check if any neighbor is already assigned; otherwise start new component at +1
            let mut sum = 0i32;
            for &(v, w) in &adj[seed] {
                sum += w * (spin[v] as i32);
            }
            spin[seed] = if sum < 0 { -1 } else { 1 };
        }
        queue.push_back(seed);
        while let Some(u) = queue.pop_front() {
            let su = spin[u] as i32;
            for &(v, w) in &adj[u] {
                if spin[v] == 0 && w != 0 {
                    spin[v] = if w * su >= 0 { 1 } else { -1 };
                    queue.push_back(v);
                }
            }
        }
    }

    // 6 sweeps of greedy max-cut refinement
    for _ in 0..6 {
        let mut changed = false;
        for &u in &order {
            if locked[u] {
                continue;
            }
            let mut vote = 0i32;
            for &(v, w) in &adj[u] {
                vote += w * (spin[v] as i32);
            }
            let ns = if vote > 0 {
                1
            } else if vote < 0 {
                -1
            } else {
                spin[u]
            };
            if ns != spin[u] {
                spin[u] = ns;
                changed = true;
            }
        }
        if !changed {
            break;
        }
    }

    // Keep only reads with clear phase margin (|vote| >= 2)
    for &u in &order {
        let ri = active_indices[u];
        if locked[u] {
            continue;
        }
        let mut vote = 0i32;
        for &(v, w) in &adj[u] {
            vote += w * (spin[v] as i32);
        }
        if vote >= 2 {
            read_hp[ri] = 1;
        } else if vote <= -2 {
            read_hp[ri] = 2;
        }
    }
    read_hp
}

// ---------------------------------------------------------------------------------------------
// Sparse column engine: depth and MAPQ by difference arrays, everything else only where a read
// differs from the reference.
// ---------------------------------------------------------------------------------------------
#[derive(Clone, Copy, Default)]
struct EvCol {
    mf: [u16; 5],
    mr: [u16; 5],
    mis_mapq: u32,
    qsum: [u32; 4],
    ins_fwd: u16,
    ins_rev: u16,
    del_fwd: u16,
    del_rev: u16,
    alt_reads: u16,
    alt_mapq_sum: u32,
    alt_hap_reads: u16,
    alt_hn_rate_sum: u32,
    alt_hn_n: u16,
    alt_hap_adv_sum: i32,
    alt_hap_adv_n: u16,
    hp1_alt: u16,
    hp2_alt: u16,
    hp1_ins: u16,
    hp2_ins: u16,
    hp1_del: u16,
    hp2_del: u16,
}

struct Sparse {
    start: u32,
    slot: Vec<u32>,
    ev: Vec<EvCol>,
    /// Per column: M coverage fwd / rev, deletion span fwd / rev, MAPQ sum over M, MAPQ sum over D.
    cf: Vec<i32>,
    cr: Vec<i32>,
    df: Vec<i32>,
    dr: Vec<i32>,
    qm: Vec<i32>,
    qd: Vec<i32>,
    /// (column, kind 0 = SNP, 1 = INS, 2 = DEL) of alt events, grouped by read.
    events: Vec<(u32, u8)>,
    ev_range: Vec<(u32, u32)>,
}

#[inline]
fn slot_of<'a>(slot: &mut [u32], ev: &'a mut Vec<EvCol>, i: usize) -> &'a mut EvCol {
    if slot[i] == 0 {
        ev.push(EvCol::default());
        slot[i] = ev.len() as u32;
    }
    &mut ev[slot[i] as usize - 1]
}

#[inline]
fn add_range(d: &mut [i32], lo: usize, hi: usize, v: i32) {
    d[lo] += v;
    d[hi] -= v;
}

#[inline]
fn for_each_mismatch(q: &[u8], r: &[u8], mut f: impl FnMut(usize)) {
    let n = q.len().min(r.len());
    let (q, r) = (&q[..n], &r[..n]);
    let mut k = 0;
    while k + 32 <= n {
        let (a, b) = (&q[k..k + 32], &r[k..k + 32]);
        let mut acc = 0u8;
        for i in 0..32 {
            acc |= a[i] ^ b[i];
        }
        if acc != 0 {
            for i in 0..32 {
                if a[i] != b[i] {
                    f(k + i);
                }
            }
        }
        k += 32;
    }
    while k < n {
        if q[k] != r[k] {
            f(k);
        }
        k += 1;
    }
}

/// `full = false` is the light pass used by `phase_reads_in_span` (raw indel anchors, no qualities).
fn build_sparse(
    ext_start: u32,
    ext_end: u32,
    records: &[&BamRecord],
    ref_seq: &[u8],
    max_indel_len: u32,
    full: bool,
) -> Sparse {
    let n = (ext_end - ext_start) as usize;
    let z = || vec![0i32; n + 1];
    let mut s = Sparse {
        start: ext_start,
        slot: vec![0; n],
        ev: Vec::with_capacity(n / 8),
        cf: z(),
        cr: z(),
        df: z(),
        dr: z(),
        qm: z(),
        qd: z(),
        events: Vec::new(),
        ev_range: vec![(0, 0); records.len()],
    };
    let slack = if full { 64 } else { 0 };
    for (ri, rec) in records.iter().enumerate() {
        if rec.is_supplementary() || rec.is_secondary() || rec.is_unmapped() {
            continue;
        }
        if rec.ref_end <= ext_start || rec.pos >= ext_end.saturating_add(slack) {
            continue;
        }
        let e0 = s.events.len() as u32;
        let is_rev = rec.is_rev();
        let mapq = rec.mapq as u32;
        let is_alt_hap = full && rec.is_alt_haplotype();
        let rlen_kb = (rec.seq.len().max(100) as f32) / 1000.0;
        let hn: Option<u32> = rec
            .hn_tag
            .map(|hn| ((hn.max(0) as f32 / rlen_kb) * 100.0).min(10_000.0) as u32);
        let adv: Option<i32> = match (rec.nm_tag, rec.hn_tag) {
            (Some(nm), Some(hn)) => {
                let adv = ((nm - hn) as f32 / rlen_kb) * 100.0;
                Some(adv.clamp(-10_000.0, 10_000.0) as i32)
            }
            _ => None,
        };
        let has_qual = rec.qual.len() == rec.seq.len();
        let alt = |c: &mut EvCol| {
            c.alt_reads += 1;
            c.alt_mapq_sum += mapq;
            c.alt_hap_reads += is_alt_hap as u16;
            if let Some(h) = hn {
                c.alt_hn_rate_sum += h;
                c.alt_hn_n += 1;
            }
            if let Some(a) = adv {
                c.alt_hap_adv_sum += a;
                c.alt_hap_adv_n += 1;
            }
        };
        let mut rpos = rec.pos;
        let mut qpos = 0usize;
        for &(op, len) in &rec.cigar {
            match op {
                b'M' | b'=' | b'X' => {
                    let op_end = rpos.saturating_add(len);
                    if op_end > ext_start && rpos < ext_end {
                        let lo = rpos.max(ext_start);
                        let q_off = qpos + (lo - rpos) as usize;
                        let want = (op_end.min(ext_end) - lo) as usize;
                        let nb = want.min(rec.seq.len().saturating_sub(q_off));
                        if nb > 0 {
                            let i0 = (lo - ext_start) as usize;
                            add_range(if is_rev { &mut s.cr } else { &mut s.cf }, i0, i0 + nb, 1);
                            add_range(&mut s.qm, i0, i0 + nb, mapq as i32);
                            let q = &rec.seq[q_off..q_off + nb];
                            let r = &ref_seq[lo as usize..lo as usize + nb];
                            for_each_mismatch(q, r, |k| {
                                let c = slot_of(&mut s.slot, &mut s.ev, i0 + k);
                                let bi = base_to_idx(q[k]).unwrap_or(4);
                                if is_rev {
                                    c.mr[bi] += 1;
                                } else {
                                    c.mf[bi] += 1;
                                }
                                c.mis_mapq += mapq;
                                if full && bi < 4 {
                                    c.qsum[bi] += if has_qual { rec.qual[q_off + k] as u32 } else { 30 };
                                    alt(c);
                                    s.events.push(((i0 + k) as u32, 0));
                                }
                            });
                        }
                    }
                    rpos = op_end;
                    qpos += len as usize;
                }
                b'I' => {
                    if full {
                        if len <= max_indel_len && rpos > 0 && rpos <= ext_end.saturating_add(64) {
                            let end_q = (qpos + len as usize).min(rec.seq.len());
                            if end_q > qpos {
                                let (a, _) = left_shift_ins_anchor(rpos, &rec.seq[qpos..end_q], ref_seq, 0);
                                if a >= ext_start && a < ext_end {
                                    let i = (a - ext_start) as usize;
                                    let c = slot_of(&mut s.slot, &mut s.ev, i);
                                    if is_rev { c.ins_rev += 1 } else { c.ins_fwd += 1 }
                                    alt(c);
                                    s.events.push((i as u32, 1));
                                }
                            }
                        }
                    } else if rpos > ext_start && rpos < ext_end {
                        let c = slot_of(&mut s.slot, &mut s.ev, (rpos - 1 - ext_start) as usize);
                        if is_rev { c.ins_rev += 1 } else { c.ins_fwd += 1 }
                    }
                    qpos += len as usize;
                }
                b'D' => {
                    let op_end = rpos.saturating_add(len);
                    if full {
                        if len <= max_indel_len && rpos > 0 && rpos <= ext_end.saturating_add(64) {
                            let a = left_shift_del_anchor(rpos, len, ref_seq, 0);
                            if a >= ext_start && a < ext_end {
                                let i = (a - ext_start) as usize;
                                let c = slot_of(&mut s.slot, &mut s.ev, i);
                                if is_rev { c.del_rev += 1 } else { c.del_fwd += 1 }
                                alt(c);
                                s.events.push((i as u32, 2));
                            }
                        }
                        if op_end > ext_start && rpos < ext_end {
                            let lo = (rpos.max(ext_start) - ext_start) as usize;
                            let hi = (op_end.min(ext_end) - ext_start) as usize;
                            add_range(if is_rev { &mut s.dr } else { &mut s.df }, lo, hi, 1);
                            add_range(&mut s.qd, lo, hi, mapq as i32);
                        }
                    } else if rpos > ext_start && rpos < ext_end {
                        let c = slot_of(&mut s.slot, &mut s.ev, (rpos - 1 - ext_start) as usize);
                        if is_rev { c.del_rev += 1 } else { c.del_fwd += 1 }
                    }
                    rpos = op_end;
                }
                b'N' => rpos = rpos.saturating_add(len),
                b'S' => qpos += len as usize,
                _ => {}
            }
        }
        s.ev_range[ri] = (e0, s.events.len() as u32);
    }
    for d in [&mut s.cf, &mut s.cr, &mut s.df, &mut s.dr, &mut s.qm, &mut s.qd] {
        let mut acc = 0i32;
        for x in d.iter_mut() {
            acc += *x;
            *x = acc;
        }
    }
    s
}

impl Sparse {
    #[inline]
    fn dp(&self, i: usize) -> u16 {
        (self.cf[i] + self.cr[i] + self.df[i] + self.dr[i]).min(65535) as u16
    }
    fn ev(&self, i: usize) -> Option<&EvCol> {
        match self.slot[i] {
            0 => None,
            k => Some(&self.ev[k as usize - 1]),
        }
    }
    /// Per-strand A/C/G/T counts at column `i`.
    fn counts(&self, i: usize, ref_seq: &[u8]) -> ([u16; 4], [u16; 4]) {
        let (mut f, mut r) = ([0u16; 4], [0u16; 4]);
        let (mut nf, mut nr) = (0i32, 0i32);
        if let Some(e) = self.ev(i) {
            f.copy_from_slice(&e.mf[..4]);
            r.copy_from_slice(&e.mr[..4]);
            nf = e.mf.iter().map(|&x| x as i32).sum();
            nr = e.mr.iter().map(|&x| x as i32).sum();
        }
        if let Some(bi) = base_to_idx(ref_seq[self.start as usize + i]) {
            f[bi] = (self.cf[i] - nf) as u16;
            r[bi] = (self.cr[i] - nr) as u16;
        }
        (f, r)
    }
    fn hets(&self, hp_lens: &[u8], ref_seq: &[u8]) -> (Vec<u32>, Vec<(u8, u8)>) {
        const IDX_TO_BASE: [u8; 4] = *b"ACGT";
        let mut het_pos = Vec::new();
        let mut het_alleles = Vec::new();
        for i in 0..self.slot.len() {
            let Some(e) = self.ev(i) else { continue };
            let dp = self.dp(i);
            if dp < 8 || hp_lens[i] > 3 {
                continue;
            }
            if ((self.qm[i] + self.qd[i]) as u32 / dp as u32) < 20 {
                continue;
            }
            let indel_tot = e.ins_fwd + e.ins_rev + e.del_fwd + e.del_rev;
            if indel_tot * 8 >= dp {
                continue;
            }
            let (f, r) = self.counts(i, ref_seq);
            let mut counts = [(0u16, 0usize); 4];
            for bi in 0..4 {
                counts[bi] = (f[bi].saturating_add(r[bi]), bi);
            }
            counts.sort_unstable_by(|a, b| b.0.cmp(&a.0));
            let top1 = counts[0].0;
            let top2 = counts[1].0;
            if top2 >= 3
                && (top2 as u32) * 4 >= (dp as u32)
                && ((top1 + top2) as u32) * 10 >= (dp as u32) * 9
            {
                het_pos.push(self.start + i as u32);
                het_alleles.push((IDX_TO_BASE[counts[0].1], IDX_TO_BASE[counts[1].1]));
            }
        }
        (het_pos, het_alleles)
    }
}

/// Process a single genomic chunk `[chunk_start, chunk_end)` in parallel, extracting
/// candidate positions and their `(win, 56)` quantized haplotype-aware pileup tensors.
fn process_chunk(
    _chrom_idx: usize,
    chunk_start: u32,
    chunk_end: u32,
    records: &[&BamRecord],
    ref_seq: &[u8],
    cfg: &PileupConfig,
) -> Vec<CandidateOutput> {
    if chunk_end <= chunk_start || records.is_empty() {
        return Vec::new();
    }
    let win = cfg.window.max(3) | 1;
    let half = win / 2;
    let pad = half as u32;
    let ext_start = chunk_start.saturating_sub(pad);
    let ext_end = chunk_end.saturating_add(pad).min(ref_seq.len() as u32);
    let ext_len = (ext_end - ext_start) as usize;
    if ext_len == 0 {
        return Vec::new();
    }

    let mut sp = build_sparse(ext_start, ext_end, records, ref_seq, cfg.max_indel_len, true);

    // Estimate chunk median depth from sampled covered positions (for relative depth channel)
    let mut dp_sample: Vec<u16> = (0..ext_len).step_by(64).map(|i| sp.dp(i)).filter(|&d| d > 0).collect();
    let median_dp: f32 = if dp_sample.is_empty() {
        30.0
    } else {
        dp_sample.sort_unstable();
        (dp_sample[dp_sample.len() / 2] as f32).max(4.0)
    };

    // -------------------------------------------------------------------------
    // Candidate discovery inside core `[chunk_start, chunk_end)`
    // -------------------------------------------------------------------------
    let core_lo = (chunk_start - ext_start) as usize;
    let core_hi = (chunk_end.min(ref_seq.len() as u32) - ext_start) as usize;
    let mut raw_cands: Vec<u32> = Vec::new();

    for idx in core_lo..core_hi {
        let Some(c) = sp.ev(idx) else { continue };
        let dp = sp.dp(idx);
        if dp < cfg.min_dp {
            continue;
        }
        let rpos = (ext_start as usize) + idx;
        let rb = ref_seq[rpos].to_ascii_uppercase();
        let ref_bi = match base_to_idx(rb) {
            Some(bi) => bi,
            None => continue, // Skip N reference bases
        };
        let dp_f = dp as f32;

        // Top non-reference base count
        let mut best_snp = 0u16;
        for bi in 0..4 {
            if bi != ref_bi {
                let cnt = c.mf[bi] + c.mr[bi];
                if cnt > best_snp {
                    best_snp = cnt;
                }
            }
        }
        let ins_cnt = c.ins_fwd.saturating_add(c.ins_rev);
        let del_cnt = c.del_fwd + c.del_rev;

        let pass_snp = best_snp >= cfg.min_alt_count && (best_snp as f32 / dp_f) >= cfg.min_snp_af;
        let pass_ins = ins_cnt >= cfg.min_alt_count && (ins_cnt as f32 / dp_f) >= cfg.min_indel_af;
        let pass_del = del_cnt >= cfg.min_alt_count && (del_cnt as f32 / dp_f) >= cfg.min_indel_af;

        if pass_snp || pass_ins || pass_del {
            raw_cands.push(rpos as u32);
        }
    }

    if raw_cands.is_empty() {
        return Vec::new();
    }

    // Precompute homopolymer run lengths and phase reads BEFORE Pass 2 so every exact
    // candidate allele receives its own HP1/HP2 & forward/reverse strand breakdown.
    let hp_lens = compute_homopolymer_lens(&ref_seq[ext_start as usize..ext_end as usize]);
    let read_hp = phase_chunk_reads(ext_start, ext_end, &|| sp.hets(&hp_lens, ref_seq), records, ref_seq);
    let mut h1 = vec![0i32; ext_len + 1];
    let mut h2 = vec![0i32; ext_len + 1];
    for (ri, rec) in records.iter().enumerate() {
        let hp = read_hp[ri];
        if (hp != 1 && hp != 2) || rec.ref_end <= ext_start || rec.pos >= ext_end {
            continue;
        }
        let h = if hp == 1 { &mut h1 } else { &mut h2 };
        let mut rpos = rec.pos;
        let mut qpos = 0usize;
        for &(op, len) in &rec.cigar {
            match op {
                b'M' | b'=' | b'X' | b'D' => {
                    let op_end = rpos.saturating_add(len);
                    if op_end > ext_start && rpos < ext_end {
                        let lo = rpos.max(ext_start);
                        let mut nb = (op_end.min(ext_end) - lo) as usize;
                        if op != b'D' {
                            nb = nb.min(rec.seq.len().saturating_sub(qpos + (lo - rpos) as usize));
                        }
                        add_range(h, (lo - ext_start) as usize, (lo - ext_start) as usize + nb, 1);
                    }
                    rpos = op_end;
                    if op != b'D' {
                        qpos += len as usize;
                    }
                }
                b'N' => rpos = rpos.saturating_add(len),
                b'I' | b'S' => qpos += len as usize,
                _ => {}
            }
        }
        let (e0, e1) = sp.ev_range[ri];
        for &(i, kind) in &sp.events[e0 as usize..e1 as usize] {
            let c = &mut sp.ev[sp.slot[i as usize] as usize - 1];
            if hp == 1 {
                c.hp1_alt += 1;
                c.hp1_ins += (kind == 1) as u16;
                c.hp1_del += (kind == 2) as u16;
            } else {
                c.hp2_alt += 1;
                c.hp2_ins += (kind == 1) as u16;
                c.hp2_del += (kind == 2) as u16;
            }
        }
    }
    for h in [&mut h1, &mut h2] {
        let mut acc = 0i32;
        for x in h.iter_mut() {
            acc += *x;
            *x = acc;
        }
    }

    // -------------------------------------------------------------------------
    // Pass 2: Collect exact allele strings + HP1/HP2 & strand counts at candidate sites
    // -------------------------------------------------------------------------
    let mut cand_map: HashMap<u32, usize> = HashMap::with_capacity(raw_cands.len() * 2);
    for (ci, &p) in raw_cands.iter().enumerate() {
        cand_map.insert(p, ci);
    }
    let mut allele_counts: Vec<HashMap<AlleleKey, AlleleStat>> = vec![HashMap::new(); raw_cands.len()];

    for (ri, rec) in records.iter().enumerate() {
        if rec.is_supplementary() || rec.is_secondary() || rec.is_unmapped() {
            continue;
        }
        if rec.ref_end <= chunk_start || rec.pos >= chunk_end.saturating_add(64) {
            continue;
        }
        let hp = read_hp.get(ri).copied().unwrap_or(0);
        let is_rev = rec.is_rev();
        let has_qual = rec.qual.len() == rec.seq.len();
        let mut rpos = rec.pos;
        let mut qpos = 0usize;
        for &(op, len) in &rec.cigar {
            match op {
                b'M' | b'=' | b'X' => {
                    let op_end = rpos.saturating_add(len);
                    // Binary search candidate positions inside [rpos, op_end)
                    let lo_ci = raw_cands.partition_point(|&p| p < rpos);
                    let mut ci = lo_ci;
                    while ci < raw_cands.len() && raw_cands[ci] < op_end {
                        let p = raw_cands[ci];
                        let qp = qpos + (p - rpos) as usize;
                        if qp < rec.seq.len() && (p as usize) < ref_seq.len() {
                            let qb = rec.seq[qp].to_ascii_uppercase();
                            let rb = ref_seq[p as usize].to_ascii_uppercase();
                            if qb != rb && base_to_idx(qb).is_some() {
                                let bq = if has_qual { rec.qual[qp] } else { 30 };
                                allele_counts[ci]
                                    .entry(AlleleKey::Snp(qb))
                                    .or_default()
                                    .add_read(hp, is_rev, bq);
                            }
                        }
                        ci += 1;
                    }
                    rpos = op_end;
                    qpos += len as usize;
                }
                b'I' => {
                    if len <= cfg.max_indel_len && rpos > 0 {
                        let end_q = (qpos + len as usize).min(rec.seq.len());
                        if end_q > qpos {
                            let raw_ins = &rec.seq[qpos..end_q];
                            let (anchor, rot) = left_shift_ins_anchor(rpos, raw_ins, ref_seq, 0);
                            if let Some(&ci) = cand_map.get(&anchor) {
                                let k = raw_ins.len();
                                let mut ins = Vec::with_capacity(k);
                                if rot == 0 {
                                    for &b in raw_ins {
                                        ins.push(b.to_ascii_uppercase());
                                    }
                                } else {
                                    for &b in &raw_ins[k - rot..] {
                                        ins.push(b.to_ascii_uppercase());
                                    }
                                    for &b in &raw_ins[..k - rot] {
                                        ins.push(b.to_ascii_uppercase());
                                    }
                                }
                                let bq = if has_qual {
                                    let qsum: u32 = rec.qual[qpos..end_q].iter().map(|&q| q as u32).sum();
                                    (qsum / (end_q - qpos) as u32).min(93) as u8
                                } else {
                                    30
                                };
                                allele_counts[ci]
                                    .entry(AlleleKey::Ins(ins))
                                    .or_default()
                                    .add_read(hp, is_rev, bq);
                            }
                        }
                    }
                    qpos += len as usize;
                }
                b'D' => {
                    if len <= cfg.max_indel_len && rpos > 0 {
                        let anchor = left_shift_del_anchor(rpos, len, ref_seq, 0);
                        if let Some(&ci) = cand_map.get(&anchor) {
                            let bq = if has_qual && !rec.qual.is_empty() {
                                let ql = rec.qual[qpos.saturating_sub(1).min(rec.qual.len() - 1)] as u32;
                                let qr = rec.qual[qpos.min(rec.qual.len() - 1)] as u32;
                                ((ql + qr) / 2).min(93) as u8
                            } else {
                                30
                            };
                            allele_counts[ci]
                                .entry(AlleleKey::Del(len as u16))
                                .or_default()
                                .add_read(hp, is_rev, bq);
                        }
                    }
                    rpos = rpos.saturating_add(len);
                }
                b'N' => rpos = rpos.saturating_add(len),
                b'S' => qpos += len as usize,
                _ => {}
            }
        }
    }

    // Left-normalize candidate indels and merge AlleleStats onto canonical VCF anchor positions.
    // Retain tot >= 1 here so singleton reads still contribute to exact HP1/HP2 homopolymer length-delta moments.
    let mut norm_alleles: BTreeMap<u32, Vec<(String, String, AlleleStat, u8)>> = BTreeMap::new();
    for (ci, &raw_pos) in raw_cands.iter().enumerate() {
        for (akey, st) in allele_counts[ci].drain() {
            if st.tot == 0 {
                continue;
            }
            let (r_str, a_str) = akey.format_vcf(raw_pos as usize, ref_seq);
            let (norm_pos, nr, na) = left_normalize(
                raw_pos as usize,
                r_bytes_from(&r_str),
                r_bytes_from(&a_str),
                ref_seq,
            );
            let np32 = norm_pos as u32;
            if np32 < chunk_start || np32 >= chunk_end {
                continue;
            }
            let nr_s = String::from_utf8_lossy(&nr).into_owned();
            let na_s = String::from_utf8_lossy(&na).into_owned();
            let kind = akey.kind_code();
            let entry = norm_alleles.entry(np32).or_default();
            if let Some(ex) = entry.iter_mut().find(|x| x.0 == nr_s && x.1 == na_s) {
                ex.2.merge(st);
            } else {
                entry.push((nr_s, na_s, st, kind));
            }
        }
    }

    if norm_alleles.is_empty() {
        return Vec::new();
    }

    // Columns that some candidate window reads: merged runs -> dense index.
    let mut runs: Vec<(usize, usize, usize)> = Vec::new(); // (lo, hi, index of lo)
    let mut n_want = 0usize;
    for &p in norm_alleles.keys() {
        let c = (p - ext_start) as usize;
        let (lo, hi) = (c.saturating_sub(half), (c + half + 1).min(ext_len));
        match runs.last_mut() {
            Some(r) if lo <= r.1 => {
                n_want += hi - r.1.min(hi);
                r.1 = r.1.max(hi);
            }
            _ => {
                runs.push((lo, hi, n_want));
                n_want += hi - lo;
            }
        }
    }
    let mut want_ix = vec![u32::MAX; ext_len];
    let mut want_cols: Vec<usize> = Vec::with_capacity(n_want);
    for &(lo, hi, ix) in &runs {
        for i in lo..hi {
            want_ix[i] = (ix + i - lo) as u32;
            want_cols.push(i);
        }
    }
    // Sum of reference-matching base qualities, wanted columns only.
    let mut qref = vec![0u32; n_want];
    for rec in records {
        if rec.is_supplementary() || rec.is_secondary() || rec.is_unmapped() {
            continue;
        }
        if rec.ref_end <= ext_start || rec.pos >= ext_end {
            continue;
        }
        let has_qual = rec.qual.len() == rec.seq.len();
        let mut rpos = rec.pos;
        let mut qpos = 0usize;
        let mut ru = runs.partition_point(|r| (r.1 as u32 + ext_start) <= rec.pos);
        for &(op, len) in &rec.cigar {
            match op {
                b'M' | b'=' | b'X' => {
                    let op_end = rpos.saturating_add(len);
                    while ru < runs.len() && runs[ru].1 as u32 + ext_start <= rpos {
                        ru += 1;
                    }
                    let mut k = ru;
                    while k < runs.len() && (runs[k].0 as u32 + ext_start) < op_end {
                        let lo = rpos.max(runs[k].0 as u32 + ext_start);
                        let hi = op_end.min(runs[k].1 as u32 + ext_start);
                        let qo = qpos + (lo - rpos) as usize;
                        let nb = ((hi - lo) as usize).min(rec.seq.len().saturating_sub(qo));
                        let ix = runs[k].2 + (lo - ext_start) as usize - runs[k].0;
                        let dst = &mut qref[ix..ix + nb];
                        let q = &rec.seq[qo..qo + nb];
                        let r = &ref_seq[lo as usize..lo as usize + nb];
                        if has_qual {
                            let ql = &rec.qual[qo..qo + nb];
                            for i in 0..nb {
                                dst[i] += (ql[i] & (((q[i] == r[i]) as u8).wrapping_neg())) as u32;
                            }
                        } else {
                            for i in 0..nb {
                                dst[i] += 30 * (q[i] == r[i]) as u32;
                            }
                        }
                        k += 1;
                    }
                    rpos = op_end;
                    qpos += len as usize;
                }
                b'D' | b'N' => rpos = rpos.saturating_add(len),
                b'I' | b'S' => qpos += len as usize,
                _ => {}
            }
        }
    }
    let cols: Vec<PileupCol> = want_cols
        .iter()
        .enumerate()
        .map(|(ix, &i)| {
            let (fwd, rev) = sp.counts(i, ref_seq);
            let e = sp.ev(i).copied().unwrap_or_default();
            let mut qsum = e.qsum;
            let mut ref_reads = 0;
            let mut ref_mapq_sum = 0;
            if let Some(bi) = base_to_idx(ref_seq[ext_start as usize + i]) {
                qsum[bi] = qref[ix];
                ref_reads = fwd[bi] + rev[bi];
                ref_mapq_sum = sp.qm[i] as u32 - e.mis_mapq;
            }
            PileupCol {
                fwd,
                rev,
                qsum,
                ins_fwd: e.ins_fwd,
                ins_rev: e.ins_rev,
                del_span_fwd: sp.df[i] as u16,
                del_span_rev: sp.dr[i] as u16,
                del_start_fwd: e.del_fwd,
                del_start_rev: e.del_rev,
                dp: sp.dp(i),
                mapq_sum: (sp.qm[i] + sp.qd[i]) as u32,
                alt_reads: e.alt_reads,
                ref_reads,
                alt_mapq_sum: e.alt_mapq_sum,
                ref_mapq_sum,
                alt_hap_reads: e.alt_hap_reads,
                alt_hn_rate_sum: e.alt_hn_rate_sum,
                alt_hn_n: e.alt_hn_n,
                alt_hap_adv_sum: e.alt_hap_adv_sum,
                alt_hap_adv_n: e.alt_hap_adv_n,
                hp1_dp: h1[i] as u16,
                hp2_dp: h2[i] as u16,
                hp1_alt: e.hp1_alt,
                hp2_alt: e.hp2_alt,
                hp1_ins: e.hp1_ins,
                hp2_ins: e.hp2_ins,
                hp1_del: e.hp1_del,
                hp2_del: e.hp2_del,
            }
        })
        .collect();

    // Quantized feature vectors of the wanted columns
    let mut col_feats: Vec<[i16; PILEUP_CH]> = vec![[0i16; PILEUP_CH]; n_want];
    for (ix, &i) in want_cols.iter().enumerate() {
        let c = &cols[ix];
        let rp = ext_start as usize + i;
        let rb = ref_seq[rp].to_ascii_uppercase();
        let mut f = [0.0f32; PILEUP_CH];

        if let Some(bi) = base_to_idx(rb) {
            f[bi] = 1.0;
        }
        if c.dp > 0 {
            let dp_f = c.dp as f32;
            for bi in 0..4 {
                f[4 + bi] = c.fwd[bi] as f32 / dp_f;
                f[8 + bi] = c.rev[bi] as f32 / dp_f;
                let tot_b = c.fwd[bi].saturating_add(c.rev[bi]);
                if tot_b > 0 {
                    f[12 + bi] = (c.qsum[bi] as f32 / tot_b as f32 / 60.0).min(1.0);
                }
            }
            f[16] = (c.ins_fwd as f32 / dp_f).min(1.0);
            f[17] = (c.ins_rev as f32 / dp_f).min(1.0);
            f[18] = (c.del_span_fwd as f32 / dp_f).min(1.0);
            f[19] = (c.del_span_rev as f32 / dp_f).min(1.0);
            // Channel 20: saturating low-depth binomial certainty `1 - exp(-DP / 12.0)` in [0, 1].
            // Distinguishes low-depth sampling uncertainty (DP 4 -> 0.28, 10 -> 0.57, 20 -> 0.81, 30 -> 0.92,
            // 50 -> 0.98) without exposing unbounded raw depth that causes single-coverage paralog shortcuts;
            // scale-invariant copy-number / paralog collapse is carried cleanly by Channel 27 (`DP / median_DP`).
            f[20] = if cfg.legacy_log_depth {
                (1.0 + dp_f).ln() / 5.0
            } else {
                1.0 - (-dp_f / 12.0).exp()
            };
            f[21] = (c.mapq_sum as f32 / dp_f / 60.0).min(1.0);

            if c.alt_reads > 0 {
                let alt_m = c.alt_mapq_sum as f32 / c.alt_reads as f32;
                let ref_m = if c.ref_reads > 0 {
                    c.ref_mapq_sum as f32 / c.ref_reads as f32
                } else {
                    alt_m
                };
                f[22] = ((alt_m - ref_m) / 60.0).clamp(-1.0, 1.0);
                f[23] = (c.alt_hap_reads as f32 / c.alt_reads as f32).min(1.0);
                if c.alt_hn_n > 0 {
                    let hn_kb = (c.alt_hn_rate_sum as f32 / c.alt_hn_n as f32) / 100.0;
                    f[24] = (hn_kb / 10.0).min(1.0);
                }
                if c.alt_hap_adv_n > 0 {
                    let adv_kb = (c.alt_hap_adv_sum as f32 / c.alt_hap_adv_n as f32) / 100.0;
                    f[25] = (adv_kb / 5.0).clamp(-1.0, 1.0);
                }
            }
            f[27] = (dp_f / median_dp).clamp(0.0, 3.0) / 3.0;

            // Haplotype-split (HP1 vs HP2) column channels (28..35)
            let hp1_af = if c.hp1_dp > 0 {
                let d1 = c.hp1_dp as f32;
                let a1 = (c.hp1_alt as f32 / d1).min(1.0);
                f[28] = a1;
                f[30] = (c.hp1_ins as f32 / d1).min(1.0);
                f[32] = (c.hp1_del as f32 / d1).min(1.0);
                a1
            } else {
                0.0
            };
            let hp2_af = if c.hp2_dp > 0 {
                let d2 = c.hp2_dp as f32;
                let a2 = (c.hp2_alt as f32 / d2).min(1.0);
                f[29] = a2;
                f[31] = (c.hp2_ins as f32 / d2).min(1.0);
                f[33] = (c.hp2_del as f32 / d2).min(1.0);
                a2
            } else {
                0.0
            };
            f[34] = (c.hp1_dp.saturating_add(c.hp2_dp) as f32 / dp_f).min(1.0);
            if c.hp1_dp > 0 && c.hp2_dp > 0 {
                f[35] = (hp1_af - hp2_af).abs().min(1.0);
            }
            f[36] = (c.del_start_fwd.saturating_add(c.del_start_rev) as f32 / dp_f).min(1.0);
        }
        f[26] = (hp_lens[i] as f32 / 12.0).min(1.0);

        for ch in 0..PILEUP_CH {
            col_feats[ix][ch] = quantize(f[ch]);
        }
    }

    // Build final sorted CandidateOutput list with convex diploid + haplotype-consensus ranking & strict VCF v4.2 REF padding
    let mut outputs = Vec::with_capacity(norm_alleles.len());
    for (pos0, mut alleles) in norm_alleles {
        let center = (pos0 - ext_start) as usize;
        let c = &cols[want_ix[center] as usize];
        let use_diploid_rank = c.hp1_dp >= 4 && c.hp2_dp >= 4;
        let d1_f = c.hp1_dp.max(1) as f32;
        let d2_f = c.hp2_dp.max(1) as f32;

        // Compute exact HP1/HP2 signed indel length-delta mean, std, and weighted median BEFORE min_alt_count filtering
        // so even scattered Δ±1 singleton reads contribute to the true haplotype homopolymer length distribution!
        let mut h1_ind_n = 0u32;
        let mut h2_ind_n = 0u32;
        let mut h1_dsum = 0.0f32;
        let mut h2_dsum = 0.0f32;
        let mut h1_dsq = 0.0f32;
        let mut h2_dsq = 0.0f32;
        let mut h1_bins: Vec<(isize, u32)> = Vec::with_capacity(alleles.len() + 1);
        let mut h2_bins: Vec<(isize, u32)> = Vec::with_capacity(alleles.len() + 1);
        for (nr, na, st, _) in &alleles {
            let delta = na.len() as isize - nr.len() as isize;
            if delta == 0 {
                continue;
            }
            let dc = (delta as f32).clamp(-20.0, 20.0);
            if st.hp1 > 0 {
                let n1 = st.hp1 as u32;
                h1_ind_n += n1;
                h1_dsum += (n1 as f32) * dc;
                h1_dsq += (n1 as f32) * dc * dc;
                h1_bins.push((delta, n1));
            }
            if st.hp2 > 0 {
                let n2 = st.hp2 as u32;
                h2_ind_n += n2;
                h2_dsum += (n2 as f32) * dc;
                h2_dsq += (n2 as f32) * dc * dc;
                h2_bins.push((delta, n2));
            }
        }
        let h1_tot = (c.hp1_dp as u32).max(h1_ind_n);
        let h2_tot = (c.hp2_dp as u32).max(h2_ind_n);
        let (hp1_mean_delta, hp1_std_delta, hp1_med_delta) = if h1_tot > 0 {
            let ref1 = h1_tot - h1_ind_n;
            if ref1 > 0 {
                h1_bins.push((0, ref1));
            }
            h1_bins.sort_unstable_by_key(|&(d, _)| d);
            let half = h1_tot / 2;
            let mut acc = 0u32;
            let mut med = 0isize;
            for &(d, cnt) in &h1_bins {
                acc += cnt;
                if acc > half {
                    med = d;
                    break;
                }
            }
            let mean = h1_dsum / (h1_tot as f32);
            let var = (h1_dsq / (h1_tot as f32) - mean * mean).max(0.0);
            (mean, var.sqrt(), med)
        } else {
            (0.0, 0.0, 0)
        };
        let (hp2_mean_delta, hp2_std_delta, hp2_med_delta) = if h2_tot > 0 {
            let ref2 = h2_tot - h2_ind_n;
            if ref2 > 0 {
                h2_bins.push((0, ref2));
            }
            h2_bins.sort_unstable_by_key(|&(d, _)| d);
            let half = h2_tot / 2;
            let mut acc = 0u32;
            let mut med = 0isize;
            for &(d, cnt) in &h2_bins {
                acc += cnt;
                if acc > half {
                    med = d;
                    break;
                }
            }
            let mean = h2_dsum / (h2_tot as f32);
            let var = (h2_dsq / (h2_tot as f32) - mean * mean).max(0.0);
            (mean, var.sqrt(), med)
        } else {
            (0.0, 0.0, 0)
        };

        // Keep only candidate alleles supported by >= min_alt_count reads for VCF alt1/alt2 slots
        alleles.retain(|x| x.2.tot >= cfg.min_alt_count);
        if alleles.is_empty() {
            continue;
        }

        let rank_key = |nr: &str, na: &str, st: &AlleleStat| -> i32 {
            if use_diploid_rank {
                let h1 = (st.hp1 as f32 / d1_f).min(1.0);
                let h2 = (st.hp2 as f32 / d2_f).min(1.0);
                let hi = h1.max(h2);
                let lo = h1.min(h2);
                // Convex diploid score: hom (0.6,0.6)=0.54 > true het (0.45,0.0)=0.203 > symmetric stutter (0.33,0.33)=0.163
                let mut score = hi * hi + 0.5 * lo * lo;
                // Haplotype-consensus length boost: when ONT/HiFi homopolymer reads scatter across Δ±1,
                // promote the exact indel allele matching HP1 or HP2's non-zero median length delta.
                let delta = na.len() as isize - nr.len() as isize;
                if delta != 0
                    && ((hp1_med_delta != 0 && delta == hp1_med_delta && h1 >= 0.12)
                        || (hp2_med_delta != 0 && delta == hp2_med_delta && h2 >= 0.12))
                {
                    score += 0.15;
                }
                (score * 10_000.0).round() as i32
            } else {
                st.tot as i32
            }
        };
        alleles.sort_by(|a, b| {
            rank_key(&b.0, &b.1, &b.2)
                .cmp(&rank_key(&a.0, &a.1, &a.2))
                .then_with(|| b.2.tot.cmp(&a.2.tot))
                .then_with(|| a.0.cmp(&b.0))
                .then_with(|| a.1.cmp(&b.1))
        });

        let (orig_r1, orig_a1, st1, k1) = alleles[0].clone();
        let alt1_norm = (orig_r1.clone(), orig_a1.clone());
        let mut ref_a = orig_r1;
        let mut alt1 = orig_a1;
        let alt1_cnt = st1.tot;

        let (mut alt2, st2, k2, mut alt2_norm) = if alleles.len() > 1 {
            let (ref2, a2, s2, kk2) = alleles[1].clone();
            let norm2 = Some((ref2.clone(), a2.clone()));
            if ref2.len() > ref_a.len() {
                alt1.push_str(&ref2[ref_a.len()..]);
                ref_a = ref2;
                (a2, s2, kk2, norm2)
            } else if ref_a.len() > ref2.len() {
                let mut padded = a2;
                padded.push_str(&ref_a[ref2.len()..]);
                (padded, s2, kk2, norm2)
            } else {
                (a2, s2, kk2, norm2)
            }
        } else {
            (".".to_string(), AlleleStat::default(), 0, None)
        };
        if alt1 == ref_a {
            continue;
        }
        if alt2 == alt1 || alt2 == ref_a {
            alt2 = ".".to_string();
            alt2_norm = None;
        }
        let alt2_cnt = if alt2 != "." { st2.tot } else { 0 };
        let other_cnt: u32 = alleles.iter().skip(2).map(|x| x.2.tot as u32).sum();

        let kind = if k2 > 0
            && alt2 != "."
            && alt2_cnt >= cfg.min_alt_count
            && (alt2_cnt as f32 / c.dp.max(1) as f32) >= cfg.min_snp_af
        {
            "MULTI"
        } else {
            match k1 {
                1 => "SNP",
                2 => "INS",
                _ => "DEL",
            }
        };

        let mut tensor = vec![0i16; win * PILEUP_CH];
        let (lo, hi) = (center.saturating_sub(half), (center + half + 1).min(ext_len));
        let src = &col_feats[want_ix[lo] as usize..want_ix[lo] as usize + (hi - lo)];
        let w0 = lo + half - center;
        tensor[w0 * PILEUP_CH..(w0 + hi - lo) * PILEUP_CH].copy_from_slice(src.as_flattened());
        // Stamp exact normalized candidate allele purity, HP1/HP2 breakdown, strand balance & stutter entropy at center column
        let dp_c = c.dp.max(1) as f32;
        let mid_off = half * PILEUP_CH;
        tensor[mid_off + 37] = quantize((alt1_cnt as f32 / dp_c).min(1.0));
        tensor[mid_off + 38] = quantize((alt2_cnt as f32 / dp_c).min(1.0));
        let enc_len = |diff: isize| -> f32 {
            if diff == 0 {
                0.0
            } else {
                ((diff.signum() as f32) * (1.0 + diff.unsigned_abs() as f32).ln() / 4.0)
                    .clamp(-1.0, 1.0)
            }
        };
        tensor[mid_off + 39] = quantize(enc_len(alt1.len() as isize - ref_a.len() as isize));

        // Channels 40..47: Exact-allele HP1/HP2 support, phase separation, strand balance, alt2 length, and 3rd+ stutter AF
        let a1_h1 = if c.hp1_dp > 0 { (st1.hp1 as f32 / d1_f).min(1.0) } else { 0.0 };
        let a1_h2 = if c.hp2_dp > 0 { (st1.hp2 as f32 / d2_f).min(1.0) } else { 0.0 };
        let a2_h1 = if alt2 != "." && c.hp1_dp > 0 { (st2.hp1 as f32 / d1_f).min(1.0) } else { 0.0 };
        let a2_h2 = if alt2 != "." && c.hp2_dp > 0 { (st2.hp2 as f32 / d2_f).min(1.0) } else { 0.0 };
        tensor[mid_off + 40] = quantize(a1_h1);
        tensor[mid_off + 41] = quantize(a1_h2);
        tensor[mid_off + 42] = quantize(a2_h1);
        tensor[mid_off + 43] = quantize(a2_h2);
        tensor[mid_off + 44] = quantize(if c.hp1_dp > 0 && c.hp2_dp > 0 {
            (a1_h1 - a1_h2).abs().min(1.0)
        } else {
            0.0
        });
        let s_max = st1.fwd.max(st1.rev);
        let strand_bal = if s_max > 0 {
            st1.fwd.min(st1.rev) as f32 / s_max as f32
        } else {
            0.0
        };
        tensor[mid_off + 45] = quantize(strand_bal);
        tensor[mid_off + 46] = quantize(if alt2 != "." {
            enc_len(alt2.len() as isize - ref_a.len() as isize)
        } else {
            0.0
        });
        tensor[mid_off + 47] = quantize((other_cnt as f32 / dp_c).min(1.0));

        // Channels 48..55 (v3.1): HP1/HP2 signed length-delta mean/std/diff, alt2 HP-diff/strand-bal, and alt1-vs-ref BQ diff
        tensor[mid_off + 48] = quantize((hp1_mean_delta / 5.0).clamp(-1.0, 1.0));
        tensor[mid_off + 49] = quantize((hp2_mean_delta / 5.0).clamp(-1.0, 1.0));
        tensor[mid_off + 50] = quantize(if h1_tot > 0 && h2_tot > 0 {
            ((hp1_mean_delta - hp2_mean_delta).abs() / 5.0).min(1.0)
        } else {
            0.0
        });
        tensor[mid_off + 51] = quantize((hp1_std_delta / 3.0).min(1.0));
        tensor[mid_off + 52] = quantize((hp2_std_delta / 3.0).min(1.0));
        tensor[mid_off + 53] = quantize(if alt2 != "." && c.hp1_dp > 0 && c.hp2_dp > 0 {
            (a2_h1 - a2_h2).abs().min(1.0)
        } else {
            0.0
        });
        let s2_max = st2.fwd.max(st2.rev);
        tensor[mid_off + 54] = quantize(if alt2 != "." && s2_max > 0 {
            st2.fwd.min(st2.rev) as f32 / s2_max as f32
        } else {
            0.0
        });
        let ref_mean_bq = base_to_idx(ref_seq[pos0 as usize].to_ascii_uppercase())
            .and_then(|rbi| {
                let rcnt = c.fwd[rbi].saturating_add(c.rev[rbi]);
                if rcnt > 0 {
                    Some(c.qsum[rbi] as f32 / rcnt as f32)
                } else {
                    None
                }
            })
            .unwrap_or(30.0);
        tensor[mid_off + 55] = quantize(((st1.mean_bq() - ref_mean_bq) / 40.0).clamp(-1.0, 1.0));

        let mean_mapq = if c.dp > 0 { c.mapq_sum as f32 / c.dp as f32 } else { 0.0 };
        let alt_hap_frac = if c.alt_reads > 0 { c.alt_hap_reads as f32 / c.alt_reads as f32 } else { 0.0 };
        let alt_hn_kb = if c.alt_hn_n > 0 { (c.alt_hn_rate_sum as f32 / c.alt_hn_n as f32) / 100.0 } else { 0.0 };
        let alt_hap_adv_kb = if c.alt_hap_adv_n > 0 { (c.alt_hap_adv_sum as f32 / c.alt_hap_adv_n as f32) / 100.0 } else { 0.0 };

        outputs.push(CandidateOutput {
            pos0,
            ref_allele: ref_a,
            alt1,
            alt2,
            alt1_norm,
            alt2_norm,
            dp: c.dp,
            alt1_cnt,
            alt2_cnt,
            kind,
            mean_mapq,
            alt_hap_frac,
            alt_hn_kb,
            alt_hap_adv_kb,
            tensor,
        });
    }
    outputs
}

#[inline]
fn r_bytes_from(s: &str) -> Vec<u8> {
    s.as_bytes().to_ascii_uppercase()
}

#[inline]
pub(crate) fn keep_train_read(qname: &str, seed: u64, frac: f32) -> bool {
    if frac >= 1.0 {
        return true;
    }
    let mut h: u64 = 0xcbf29ce484222325 ^ seed.wrapping_mul(0x9e3779b97f4a7c15);
    for b in qname.as_bytes() {
        h ^= *b as u64;
        h = h.wrapping_mul(0x100000001b3);
    }
    h ^= h >> 33;
    h = h.wrapping_mul(0xff51afd7ed558ccd);
    h ^= h >> 33;
    let u = ((h >> 11) as f64) / ((1u64 << 53) as f64);
    u < (frac as f64)
}

/// Phase reads covering `[span_start, span_end)` using the exact same streaming het-SNP +
/// TagAlign `ph:Z:` max-cut 2-coloring phaser used by 1D `tagalign pileup`.
pub(crate) fn phase_reads_in_span(
    span_start: u32,
    span_end: u32,
    records: &[&BamRecord],
    ref_seq: &[u8],
) -> Vec<u8> {
    let ext_end = span_end.min(ref_seq.len() as u32);
    if ext_end <= span_start || records.is_empty() {
        return vec![0u8; records.len()];
    }
    phase_chunk_reads(
        span_start,
        ext_end,
        &|| {
            let hp_lens = compute_homopolymer_lens(&ref_seq[span_start as usize..ext_end as usize]);
            build_sparse(span_start, ext_end, records, ref_seq, 0, false).hets(&hp_lens, ref_seq)
        },
        records,
        ref_seq,
    )
}

/// Reads are loaded in windows of this many bases, which are phased in chunks of `SUB_CHUNK`.
const STREAM_WIN: u32 = 4_000_000;
const SUB_CHUNK: u32 = 250_000;

type WindowCandidates = Option<(u64, Vec<Vec<CandidateOutput>>)>;

/// Pure, parallel half of a window: candidates of `[w_start, w_end)` plus the bases scanned.
fn window_candidates(
    cfg: &PileupConfig,
    refs: &HashMap<String, Vec<u8>>,
    tid: i32,
    w_start: u32,
    w_end: u32,
    recs: &[BamRecord],
    contigs: &[ContigMeta],
) -> WindowCandidates {
    if w_end <= w_start || recs.is_empty() {
        return None;
    }
    let cm = contigs.get(tid as usize)?;
    let ref_seq = refs.get(&cm.name)?;
    let cl_end = w_end.min(ref_seq.len() as u32);
    let (eff_lo, eff_hi) = match &cfg.region {
        Some(reg) if reg.chrom == cm.name => (w_start.max(reg.start), cl_end.min(reg.end)),
        Some(_) => return None,
        None => (w_start, cl_end),
    };
    if eff_hi <= eff_lo {
        return None;
    }

    let mut chunks = Vec::new();
    let mut s = eff_lo;
    while s < eff_hi {
        let e = s.saturating_add(SUB_CHUNK).min(eff_hi);
        chunks.push((s, e));
        s = e;
    }
    let rec_refs: Vec<&BamRecord> = recs.iter().collect();
    let per_chunk: Vec<Vec<CandidateOutput>> = chunks
        .into_par_iter()
        .map(|(cs, ce)| process_chunk(tid as usize, cs, ce, &rec_refs, ref_seq, cfg))
        .collect();
    Some(((eff_hi - eff_lo) as u64, per_chunk))
}

/// The first 13 columns of a `.cand.tsv` row.
fn candidate_row(chrom: &str, cand: &CandidateOutput) -> String {
    format!(
        "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.1}\t{:.3}\t{:.3}\t{:.3}",
        chrom,
        cand.pos0 + 1,
        cand.ref_allele,
        cand.alt1,
        cand.alt2,
        cand.dp,
        cand.alt1_cnt,
        cand.alt2_cnt,
        cand.kind,
        cand.mean_mapq,
        cand.alt_hap_frac,
        cand.alt_hn_kb,
        cand.alt_hap_adv_kb,
    )
}

/// `run_pileup` without files, for calling: hands each window's candidate rows and tensors to
/// `emit` in genome order. `cfg.region` must name one contig of an indexed BAM.
pub(crate) fn for_each_candidate_window<E>(
    cfg: &PileupConfig,
    refs: &HashMap<String, Vec<u8>>,
    mut emit: E,
) -> io::Result<()>
where
    E: FnMut(Vec<(String, Vec<i16>)>) -> io::Result<()>,
{
    let reg = cfg.region.as_ref().expect("a region");
    for_each_region_window(
        &cfg.bam_path,
        reg,
        STREAM_WIN,
        (cfg.window / 2) as u32,
        cfg.min_mapq,
        |_| true,
        |tid, ws, we, recs, cs| window_candidates(cfg, refs, tid, ws, we, recs, cs),
        |_, result, _| {
            let Some((_, per_chunk)) = result else {
                return Ok(());
            };
            let rows = per_chunk
                .into_iter()
                .flatten()
                .map(|c| (candidate_row(&reg.chrom, &c), c.tensor));
            emit(rows.collect())
        },
    )?;
    Ok(())
}

/// Execute streaming candidate-pileup feature extraction (TagAlign v3.2: 65-bp default window,
/// saturating low-depth reliability Ch20, scale-invariant Ch27, native pangenome + phased channels).
pub fn run_pileup(cfg: &PileupConfig) -> io::Result<PileupStats> {
    if cfg.window < 3 || cfg.window % 2 == 0 || cfg.window > 255 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("--window must be an odd integer in [3, 255] (got {})", cfg.window),
        ));
    }
    if !(0.05..=1.0).contains(&cfg.train_read_frac) {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("--train-read-frac must be in [0.05, 1.0] (got {})", cfg.train_read_frac),
        ));
    }
    if cfg.train_read_frac < 1.0 && cfg.truth_vcf.is_none() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "--train-read-frac < 1.0 is strictly restricted to labeled training data extraction (--truth-vcf required); never subsample reads at inference time",
        ));
    }

    let win = cfg.window;
    let half = (win / 2) as u32;
    let t0 = Instant::now();
    if cfg.threads > 0 {
        let _ = rayon::ThreadPoolBuilder::new()
            .num_threads(cfg.threads)
            .build_global();
    }

    let only_chrom = cfg.region.as_ref().map(|r| r.chrom.as_str());
    let refs = load_fasta(&cfg.ref_path, only_chrom)?;
    // A wrong reference used to give an empty result and exit status 0.
    let (bam_contigs, _) = crate::bam::read_bam_header_info(&cfg.bam_path)?;
    super::all::check_reference(&bam_contigs, &refs, cfg.region.as_ref())?;

    let truth = match &cfg.truth_vcf {
        Some(vp) => Some(TruthIndex::load(vp, cfg.truth_bed.as_deref(), only_chrom, &refs)?),
        None => None,
    };

    // Prepare output files: <prefix>.x.i16, optional <prefix>.y.u8, <prefix>.cand.tsv, <prefix>.meta.json
    let base = cfg.out_prefix.to_string_lossy().into_owned();
    let x_path = PathBuf::from(format!("{}.x.i16", base));
    let y_path = PathBuf::from(format!("{}.y.u8", base));
    let tsv_path = PathBuf::from(format!("{}.cand.tsv", base));
    let meta_path = PathBuf::from(format!("{}.meta.json", base));
    if let Some(parent) = x_path.parent() {
        if !parent.as_os_str().is_empty() {
            std::fs::create_dir_all(parent)?;
        }
    }

    let mut x_writer = BufWriter::with_capacity(1 << 20, File::create(&x_path)?);
    let mut y_writer = if truth.is_some() {
        Some(BufWriter::with_capacity(1 << 18, File::create(&y_path)?))
    } else {
        None
    };
    let mut tsv_writer = BufWriter::with_capacity(1 << 20, File::create(&tsv_path)?);
    writeln!(
        tsv_writer,
        "chrom\tpos1\tref\talt1\talt2\tdp\talt1_cnt\talt2_cnt\tkind\tmean_mapq\talt_hap_frac\talt_hn_kb\talt_hap_adv_kb\tin_bed\tlabel"
    )?;

    let mut stats = PileupStats::default();
    let mut captured_truth_exact: HashMap<String, std::collections::HashSet<u32>> = HashMap::new();
    let mut captured_cand_positions: HashMap<String, Vec<u32>> = HashMap::new();

    let mut cur_tid: Option<i32> = None;
    let mut win_start: u32 = 0;
    let mut win_end: u32 = 0;
    let mut buf_recs: Vec<BamRecord> = Vec::new();

    let compute_window = |tid: i32, ws: u32, we: u32, recs: &[BamRecord], cs: &[ContigMeta]| {
        window_candidates(cfg, &refs, tid, ws, we, recs, cs)
    };

    // Ordered half: must be called window by window in genome order.
    let mut write_window = |tid: i32,
                            result: WindowCandidates,
                            contigs: &[ContigMeta],
                            stats: &mut PileupStats|
     -> io::Result<()> {
        let Some((bases, per_chunk)) = result else {
            return Ok(());
        };
        let cm = &contigs[tid as usize];
        stats.total_bases_scanned += bases;

        let truth_chrom = truth.as_ref().and_then(|t| t.variants.get(&cm.name));
        let exact_set = captured_truth_exact.entry(cm.name.clone()).or_default();
        let cand_pos_vec = captured_cand_positions.entry(cm.name.clone()).or_default();

        for chunk_cands in per_chunk {
            for cand in chunk_cands {
                stats.total_candidates += 1;
                match cand.kind {
                    "SNP" => stats.snp_candidates += 1,
                    "INS" => stats.ins_candidates += 1,
                    "DEL" => stats.del_candidates += 1,
                    _ => stats.multi_candidates += 1,
                }
                cand_pos_vec.push(cand.pos0);

                // Write flat little-endian i16 tensor
                x_writer.write_all(bytemuck::cast_slice(&cand.tensor))?;

                let (in_bed, label) = if let Some(tr) = &truth {
                    let ib = tr.in_bed(&cm.name, cand.pos0);
                    if ib {
                        stats.in_bed_candidates += 1;
                    }
                    let lbl = if let Some(tv) = truth_chrom.and_then(|m| m.get(&cand.pos0)) {
                        let c_lbl = tv.label_for_candidate(&cand);
                        if ib && c_lbl > 0 {
                            exact_set.insert(cand.pos0);
                        }
                        c_lbl
                    } else {
                        0u8
                    };
                    stats.class_counts[lbl as usize] += 1;
                    if let Some(yw) = y_writer.as_mut() {
                        let kcode: u8 = match cand.kind {
                            "SNP" => 1,
                            "INS" => 2,
                            "DEL" => 3,
                            _ => 4,
                        };
                        yw.write_all(&[lbl, if ib { 1 } else { 0 }, kcode, 0])?;
                    }
                    (if ib { 1 } else { 0 }, lbl as i32)
                } else {
                    (1, -1)
                };

                writeln!(tsv_writer, "{}\t{}\t{}", candidate_row(&cm.name, &cand), in_bed, label)?;
            }
        }
        Ok(())
    };

    // One indexed region at inference time: 4 Mb windows are read and scored in parallel and
    // written in order. A window needs the same reads the streaming loop below would show it.
    let seek_region = cfg
        .region
        .as_ref()
        .filter(|reg| truth.is_none() && region_is_seekable(&cfg.bam_path, reg));
    if let Some(reg) = seek_region {
        for_each_region_window(
            &cfg.bam_path,
            reg,
            STREAM_WIN,
            half,
            cfg.min_mapq,
            |_| true,
            &compute_window,
            |tid, result, cs| write_window(tid, result, cs, &mut stats),
        )?;
    } else {
        let mut flush_window = |tid: i32,
                                ws: u32,
                                we: u32,
                                recs: &[BamRecord],
                                cs: &[ContigMeta],
                                stats: &mut PileupStats| {
            write_window(tid, compute_window(tid, ws, we, recs, cs), cs, stats)
        };
        let contigs = stream_alignments(
            &cfg.bam_path,
            cfg.region.as_ref(),
            REGION_PAD,
            cfg.min_mapq,
            true,
            |cs, rec| {
                if rec.is_supplementary() || rec.is_secondary() || rec.is_unmapped() {
                    return Ok(());
                }
                if !keep_train_read(&rec.qname, cfg.train_seed, cfg.train_read_frac) {
                    return Ok(());
                }
                if cur_tid != Some(rec.ref_id) {
                    if let Some(old_tid) = cur_tid {
                        let old_len = cs.get(old_tid as usize).map(|c| c.len).unwrap_or(win_end);
                        let mut ws = win_start;
                        while ws < old_len && !buf_recs.is_empty() {
                            let we = ws.saturating_add(STREAM_WIN).min(old_len);
                            flush_window(old_tid, ws, we, &buf_recs, cs, &mut stats)?;
                            buf_recs.retain(|r| r.ref_end > we.saturating_sub(half));
                            ws = we;
                        }
                        buf_recs.clear();
                    }
                    cur_tid = Some(rec.ref_id);
                    let start0 = match &cfg.region {
                        Some(reg)
                            if cs.get(rec.ref_id as usize).map(|c| c.name.as_str())
                                == Some(reg.chrom.as_str()) =>
                        {
                            reg.start
                        }
                        _ => (rec.pos / STREAM_WIN) * STREAM_WIN,
                    };
                    win_start = start0;
                    win_end = start0.saturating_add(STREAM_WIN);
                }

                while rec.pos >= win_end.saturating_add(half) {
                    if let Some(tid) = cur_tid {
                        flush_window(tid, win_start, win_end, &buf_recs, cs, &mut stats)?;
                        buf_recs.retain(|r| r.ref_end > win_end.saturating_sub(half));
                        win_start = win_end;
                        win_end = win_start.saturating_add(STREAM_WIN);
                    } else {
                        break;
                    }
                }
                buf_recs.push(rec);
                Ok(())
            },
        )?;

        // Flush final contig windows
        if let Some(old_tid) = cur_tid {
            let old_len = contigs.get(old_tid as usize).map(|c| c.len).unwrap_or(win_end);
            let max_end = match &cfg.region {
                Some(reg) if contigs.get(old_tid as usize).map(|c| c.name.as_str()) == Some(reg.chrom.as_str()) => reg.end.min(old_len),
                _ => old_len,
            };
            let mut ws = win_start;
            while ws < max_end && !buf_recs.is_empty() {
                let we = ws.saturating_add(STREAM_WIN).min(max_end);
                flush_window(old_tid, ws, we, &buf_recs, &contigs, &mut stats)?;
                buf_recs.retain(|r| r.ref_end > we.saturating_sub(half));
                ws = we;
            }
        }
    }

    x_writer.flush()?;
    if let Some(mut yw) = y_writer {
        yw.flush()?;
    }
    tsv_writer.flush()?;

    // Compute exact GIAB truth capture / recall metrics inside region & confident BED
    if let Some(tr) = &truth {
        for (chrom, vmap) in &tr.variants {
            let exact = captured_truth_exact.get(chrom);
            let cands = captured_cand_positions.get(chrom);
            for (&pos0, tv) in vmap {
                if let Some(reg) = &cfg.region {
                    if chrom != &reg.chrom || pos0 < reg.start || pos0 >= reg.end {
                        continue;
                    }
                }
                if !tr.in_bed(chrom, pos0) {
                    continue;
                }
                let hit_exact = exact.map(|s| s.contains(&pos0)).unwrap_or(false);
                if tv.is_indel {
                    stats.truth_indels_total += 1;
                    if hit_exact {
                        stats.truth_indels_captured += 1;
                        stats.truth_indels_captured_5bp += 1;
                    } else if let Some(cp) = cands {
                        let idx = cp.partition_point(|&p| p + 5 < pos0);
                        if idx < cp.len() && cp[idx] <= pos0 + 5 {
                            stats.truth_indels_captured_5bp += 1;
                        }
                    }
                } else {
                    stats.truth_snps_total += 1;
                    if hit_exact {
                        stats.truth_snps_captured += 1;
                    }
                }
            }
        }
    }

    stats.elapsed_secs = t0.elapsed().as_secs_f64();

    // Write machine-readable JSON manifest for PyTorch memmap loader
    let snp_rec = if stats.truth_snps_total > 0 {
        stats.truth_snps_captured as f64 / stats.truth_snps_total as f64
    } else {
        0.0
    };
    let indel_rec = if stats.truth_indels_total > 0 {
        stats.truth_indels_captured as f64 / stats.truth_indels_total as f64
    } else {
        0.0
    };
    let indel_rec_5bp = if stats.truth_indels_total > 0 {
        stats.truth_indels_captured_5bp as f64 / stats.truth_indels_total as f64
    } else {
        0.0
    };
    let skip_pct = if stats.total_bases_scanned > 0 {
        100.0 * (1.0 - stats.total_candidates as f64 / stats.total_bases_scanned as f64)
    } else {
        0.0
    };

    let preset_name = match cfg.preset {
        Preset::Hifi => "hifi",
        Preset::Ont => "ont",
        Preset::OntDuplex => "ont-duplex",
    };
    let depth_enc = if cfg.legacy_log_depth {
        "legacy_log"
    } else {
        "saturating_exp12"
    };
    let ch_json: Vec<String> = CHANNEL_NAMES
        .iter()
        .enumerate()
        .map(|(i, s)| {
            if i == 20 && cfg.legacy_log_depth {
                "\"log_depth\"".to_string()
            } else {
                format!("\"{}\"", s)
            }
        })
        .collect();
    let meta_json = format!(
        "{{\n\
         \x20 \"format\": \"TAGPIL02\",\n\
         \x20 \"preset\": \"{}\",\n\
         \x20 \"depth_encoding\": \"{}\",\n\
         \x20 \"dtype\": \"int16\",\n\
         \x20 \"scale\": {},\n\
         \x20 \"shape\": [{}, {}, {}],\n\
         \x20 \"n_classes\": {},\n\
         \x20 \"has_labels\": {},\n\
         \x20 \"label_shape\": [{}, 4],\n\
         \x20 \"channels\": [{}],\n\
         \x20 \"total_bases_scanned\": {},\n\
         \x20 \"hom_ref_skip_pct\": {:.4},\n\
         \x20 \"candidates\": {{\"total\": {}, \"snp\": {}, \"ins\": {}, \"del\": {}, \"multi\": {}, \"in_bed\": {}}},\n\
         \x20 \"class_counts\": [{}, {}, {}, {}, {}, {}, {}, {}, {}, {}],\n\
         \x20 \"truth_recall\": {{\n\
         \x20   \"snps_total\": {}, \"snps_captured\": {}, \"snp_recall\": {:.6},\n\
         \x20   \"indels_total\": {}, \"indels_captured_exact\": {}, \"indel_recall_exact\": {:.6},\n\
         \x20   \"indels_captured_5bp\": {}, \"indel_recall_5bp\": {:.6}\n\
         \x20 }},\n\
         \x20 \"elapsed_secs\": {:.3}\n\
         }}\n",
        preset_name,
        depth_enc,
        PILEUP_SCALE,
        stats.total_candidates,
        win,
        PILEUP_CH,
        PILEUP_N_CLASSES,
        truth.is_some(),
        stats.total_candidates,
        ch_json.join(", "),
        stats.total_bases_scanned,
        skip_pct,
        stats.total_candidates,
        stats.snp_candidates,
        stats.ins_candidates,
        stats.del_candidates,
        stats.multi_candidates,
        stats.in_bed_candidates,
        stats.class_counts[0],
        stats.class_counts[1],
        stats.class_counts[2],
        stats.class_counts[3],
        stats.class_counts[4],
        stats.class_counts[5],
        stats.class_counts[6],
        stats.class_counts[7],
        stats.class_counts[8],
        stats.class_counts[9],
        stats.truth_snps_total,
        stats.truth_snps_captured,
        snp_rec,
        stats.truth_indels_total,
        stats.truth_indels_captured,
        indel_rec,
        stats.truth_indels_captured_5bp,
        indel_rec_5bp,
        stats.elapsed_secs
    );
    std::fs::write(&meta_path, meta_json)?;

    eprintln!(
        "[tagalign pileup] {} candidates ({} SNP, {} INS, {} DEL, {} MULTI; skipped {:.3}% hom-ref) from {:.2} Mb in {:.2}s ({:.1} Mb/s)",
        stats.total_candidates,
        stats.snp_candidates,
        stats.ins_candidates,
        stats.del_candidates,
        stats.multi_candidates,
        skip_pct,
        stats.total_bases_scanned as f64 / 1e6,
        stats.elapsed_secs,
        if stats.elapsed_secs > 0.0 {
            (stats.total_bases_scanned as f64 / 1e6) / stats.elapsed_secs
        } else {
            0.0
        }
    );
    if truth.is_some() {
        eprintln!(
            "[tagalign pileup] GIAB candidate recall: SNP {}/{} ({:.3}%) | INDEL exact {}/{} ({:.3}%), ±5bp {}/{} ({:.3}%)",
            stats.truth_snps_captured,
            stats.truth_snps_total,
            snp_rec * 100.0,
            stats.truth_indels_captured,
            stats.truth_indels_total,
            indel_rec * 100.0,
            stats.truth_indels_captured_5bp,
            stats.truth_indels_total,
            indel_rec_5bp * 100.0,
        );
    }

    Ok(stats)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_left_normalize_homopolymer_indel() {
        // Ref: G C A A A A A T (0-based: 0=G, 1=C, 2..=6=A, 7=T)
        // Deletion of last A at pos 5 (ref="AA", alt="A") must shift left to pos 1 (ref="CA", alt="C").
        let ref_seq = b"GCAAAAAT";
        let (p, r, a) = left_normalize(5, b"AA".to_vec(), b"A".to_vec(), ref_seq);
        assert_eq!(p, 1);
        assert_eq!(r, b"CA");
        assert_eq!(a, b"C");

        // Insertion of A after pos 6 (ref="A", alt="AA") must shift left to pos 1 (ref="C", alt="CA").
        let (p2, r2, a2) = left_normalize(6, b"A".to_vec(), b"AA".to_vec(), ref_seq);
        assert_eq!(p2, 1);
        assert_eq!(r2, b"C");
        assert_eq!(a2, b"CA");
    }

    #[test]
    fn test_process_chunk_snp_and_native_haplotype_channels() {
        // Build 200 bp ref with het SNP at pos 100 (A -> G on 10 HPRC alt-hap reads, A on 10 GRCh38 reads)
        let mut ref_seq = vec![b'C'; 200];
        ref_seq[100] = b'A';
        let mut alt_seq = ref_seq.clone();
        alt_seq[100] = b'G';

        let mut recs = Vec::new();
        for i in 0..10 {
            recs.push(BamRecord {
                qname: format!("alt_{}", i),
                ref_id: 0,
                pos: 0,
                ref_end: 200,
                flag: if i % 2 == 0 { 0 } else { 16 },
                mapq: 60,
                cigar: vec![(b'=', 100), (b'X', 1), (b'=', 99)],
                seq: alt_seq.clone(),
                qual: vec![40; 200],
                ph_tag: Some("HG00438#1#chr20:0-200".to_string()),
                hn_tag: Some(0),
                nm_tag: Some(1),
                as_tag: Some(390),
                hp_tag: Some(1),
                sa_tag: None,
            });
            recs.push(BamRecord {
                qname: format!("ref_{}", i),
                ref_id: 0,
                pos: 0,
                ref_end: 200,
                flag: if i % 2 == 0 { 0 } else { 16 },
                mapq: 60,
                cigar: vec![(b'=', 200)],
                seq: ref_seq.clone(),
                qual: vec![40; 200],
                ph_tag: Some("GRCh38#0#chr20:0-200".to_string()),
                hn_tag: Some(0),
                nm_tag: Some(0),
                as_tag: Some(400),
                hp_tag: Some(2),
                sa_tag: None,
            });
        }
        let rec_refs: Vec<&BamRecord> = recs.iter().collect();
        let cfg = PileupConfig::for_preset(Preset::Hifi);
        let cands = process_chunk(0, 0, 200, &rec_refs, &ref_seq, &cfg);
        assert_eq!(cands.len(), 1);
        let c = &cands[0];
        assert_eq!(c.pos0, 100);
        assert_eq!(c.ref_allele, "A");
        assert_eq!(c.alt1, "G");
        assert_eq!(c.dp, 20);
        assert_eq!(c.alt1_cnt, 10);
        assert_eq!(c.kind, "SNP");
        // Verify TagAlign native channels + HP1/HP2 phased channels at center column (idx = 16):
        // ch 23 = alt_hap_frac == 1.0 (1000), ch 24 = alt_hn_per_kb == 0.0 (0), ch 25 = hap_adv > 0,
        // ch 28 = hp1_alt_af == 1.0, ch 29 = hp2_alt_af == 0.0, ch 34 = phase_frac == 1.0, ch 35 = imbalance == 1.0!
        let center_off = PILEUP_HALF * PILEUP_CH;
        assert_eq!(c.tensor[center_off + 23], 1000);
        assert_eq!(c.tensor[center_off + 24], 0);
        assert!(c.tensor[center_off + 25] > 0, "NM=1 > hn=0 must yield positive haplotype advantage");
        assert_eq!(c.tensor[center_off + 28], 1000);
        assert_eq!(c.tensor[center_off + 29], 0);
        assert_eq!(c.tensor[center_off + 34], 1000);
        assert_eq!(c.tensor[center_off + 35], 1000);
    }

    #[test]
    fn test_unphased_local_het_phasing_channels() {
        // 300 bp non-homopolymer ref with 2 linked cis het SNPs (pos 80: A->G, pos 160: C->T)
        // on unphased reads (hp_tag = None); verify streaming local phaser splits HP1 vs HP2 cleanly!
        let pat = b"ACGTCGTAGTCATGCA";
        let mut ref_seq: Vec<u8> = (0..300).map(|i| pat[i % pat.len()]).collect();
        ref_seq[80] = b'A';
        ref_seq[160] = b'C';
        let mut alt_seq = ref_seq.clone();
        alt_seq[80] = b'G';
        alt_seq[160] = b'T';

        let mut recs = Vec::new();
        for i in 0..8 {
            recs.push(BamRecord {
                qname: format!("h1_{}", i),
                ref_id: 0,
                pos: 0,
                ref_end: 300,
                flag: if i % 2 == 0 { 0 } else { 16 },
                mapq: 60,
                cigar: vec![(b'M', 300)],
                seq: alt_seq.clone(),
                qual: vec![40; 300],
                ph_tag: Some("HG00438#1#chr20:0-300".to_string()),
                hn_tag: Some(0),
                nm_tag: Some(2),
                as_tag: Some(580),
                hp_tag: None,
                sa_tag: None,
            });
            recs.push(BamRecord {
                qname: format!("h2_{}", i),
                ref_id: 0,
                pos: 0,
                ref_end: 300,
                flag: if i % 2 == 0 { 0 } else { 16 },
                mapq: 60,
                cigar: vec![(b'M', 300)],
                seq: ref_seq.clone(),
                qual: vec![40; 300],
                ph_tag: Some("GRCh38#0#chr20:0-300".to_string()),
                hn_tag: Some(0),
                nm_tag: Some(0),
                as_tag: Some(600),
                hp_tag: None,
                sa_tag: None,
            });
        }
        let rec_refs: Vec<&BamRecord> = recs.iter().collect();
        let cfg = PileupConfig::for_preset(Preset::Hifi);
        let cands = process_chunk(0, 0, 300, &rec_refs, &ref_seq, &cfg);
        assert_eq!(cands.len(), 2);
        let center_off = PILEUP_HALF * PILEUP_CH;
        for c in &cands {
            assert_eq!(c.tensor[center_off + 34], 1000, "all 16 reads must phase cleanly");
            assert_eq!(c.tensor[center_off + 35], 1000, "true het must show 1.0 HP1-HP2 imbalance");
        }
    }

    #[test]
    fn test_homopolymer_left_shift_diploid_rank_and_alt2_channels() {
        // Build 220 bp ref with a 10 bp 'A' homopolymer at pos 101..111 (left anchor = 100 'C')
        let mut ref_seq = vec![b'G'; 220];
        ref_seq[100] = b'C';
        for rp in 101..111 {
            ref_seq[rp] = b'A';
        }
        ref_seq[111] = b'T';

        let mut recs = Vec::new();
        // 10 HP1 reads carrying true het +1A insertion placed at DIFFERENT right-shifted CIGAR offsets
        // inside the homopolymer (pos 101, 105, 109, 111) -> MUST all coalesce onto pos 100!
        let shifts = [101u32, 103, 105, 107, 109, 111, 102, 106, 108, 110];
        for (i, &ins_at) in shifts.iter().enumerate() {
            let mut seq = ref_seq[..ins_at as usize].to_vec();
            seq.push(b'A');
            seq.extend_from_slice(&ref_seq[ins_at as usize..]);
            recs.push(BamRecord {
                qname: format!("hp1_true_{}", i),
                ref_id: 0,
                pos: 0,
                ref_end: 220,
                flag: if i % 2 == 0 { 0 } else { 16 },
                mapq: 60,
                cigar: vec![(b'M', ins_at), (b'I', 1), (b'M', 220 - ins_at)],
                seq,
                qual: vec![40; 221],
                ph_tag: Some("HG00438#1#chr20:0-220".to_string()),
                hn_tag: Some(0),
                nm_tag: Some(1),
                as_tag: Some(430),
                hp_tag: Some(1),
                sa_tag: None,
            });
        }
        // 11 symmetric +2AA stutter reads split across BOTH haplotypes (6 HP1 + 5 HP2 -> raw tot=11 > 10!)
        // plus 10 clean HP2 ref reads so hp1_dp=16, hp2_dp=15:
        //   true +1A:   hp1=10/16=0.625, hp2=0/15=0.000 -> diploid score = 0.625
        //   stutter +2: hp1=6/16=0.375,  hp2=5/15=0.333 -> diploid score = 0.375 + 0.167 = 0.542 < 0.625!
        for i in 0..11 {
            let mut seq = ref_seq[..106].to_vec();
            seq.extend_from_slice(b"AA");
            seq.extend_from_slice(&ref_seq[106..]);
            recs.push(BamRecord {
                qname: format!("stutter_{}", i),
                ref_id: 0,
                pos: 0,
                ref_end: 220,
                flag: if i % 2 == 0 { 0 } else { 16 },
                mapq: 60,
                cigar: vec![(b'M', 106), (b'I', 2), (b'M', 114)],
                seq,
                qual: vec![35; 222],
                ph_tag: Some("GRCh38#0#chr20:0-220".to_string()),
                hn_tag: Some(2),
                nm_tag: Some(2),
                as_tag: Some(420),
                hp_tag: Some(if i < 6 { 1 } else { 2 }),
                sa_tag: None,
            });
        }
        for i in 0..10 {
            recs.push(BamRecord {
                qname: format!("hp2_ref_{}", i),
                ref_id: 0,
                pos: 0,
                ref_end: 220,
                flag: if i % 2 == 0 { 0 } else { 16 },
                mapq: 60,
                cigar: vec![(b'M', 220)],
                seq: ref_seq.clone(),
                qual: vec![40; 220],
                ph_tag: Some("GRCh38#0#chr20:0-220".to_string()),
                hn_tag: Some(0),
                nm_tag: Some(0),
                as_tag: Some(440),
                hp_tag: Some(2),
                sa_tag: None,
            });
        }

        let rec_refs: Vec<&BamRecord> = recs.iter().collect();
        let cfg = PileupConfig::for_preset(Preset::Hifi);
        let cands = process_chunk(0, 0, 220, &rec_refs, &ref_seq, &cfg);
        assert_eq!(cands.len(), 1, "all scattered homopolymer insertions must coalesce to 1 candidate");
        let c = &cands[0];
        assert_eq!(c.pos0, 100);
        assert_eq!(c.ref_allele, "C");
        assert_eq!(c.alt1, "CA", "phased het +1A must outrank higher-raw-count symmetric +2AA stutter");
        assert_eq!(c.alt2, "CAA");
        assert_eq!(c.alt1_cnt, 10);
        assert_eq!(c.alt2_cnt, 11);

        let mid = PILEUP_HALF * PILEUP_CH;
        // Exact-allele HP1/HP2 channels (40..45)
        assert_eq!(c.tensor[mid + 40], 625, "cand_alt1_hp1_af = 10/16 = 0.625");
        assert_eq!(c.tensor[mid + 41], 0, "cand_alt1_hp2_af = 0/15 = 0.000");
        assert_eq!(c.tensor[mid + 42], 375, "cand_alt2_hp1_af = 6/16 = 0.375");
        assert_eq!(c.tensor[mid + 43], 333, "cand_alt2_hp2_af = 5/15 = 0.333");
        assert_eq!(c.tensor[mid + 44], 625, "cand_alt1_hp_diff = |0.625 - 0.0|");
        assert_eq!(c.tensor[mid + 45], 1000, "cand_alt1_strand_bal = 5/5 = 1.0");
        assert!(c.tensor[mid + 46] > c.tensor[mid + 39], "alt2 (+2bp) length > alt1 (+1bp)");
        // v3.1 channels 48..55: HP1 mean delta (10*1+6*2)/16 = +1.375 > HP2 mean delta (5*2)/15 = +0.667
        assert!(c.tensor[mid + 48] > c.tensor[mid + 49], "HP1 mean delta must exceed HP2 mean delta");
        assert!(c.tensor[mid + 50] > 100, "hp_delta_diff must detect HP1 vs HP2 shift");
        assert!(c.tensor[mid + 51] > 0 && c.tensor[mid + 52] > 0, "HP1/HP2 delta std must be > 0");
        assert!(c.tensor[mid + 54] > 800, "alt2 strand balance must be high");
        assert!(
            c.tensor[mid + 55] > 0 && c.tensor[mid + 55] < 100,
            "alt1 BQ (40) slightly exceeds mixed ref anchor BQ (~38.2)"
        );

        // Verify 10-class exact-allele truth labeling (including class 8 = 0/1_ALT2 and 7 = 1/2_MULTI)
        let tv_a1 = TruthVariant { is_indel: true, is_hom: false, alleles: vec![("C".into(), "CA".into())] };
        let tv_a2 = TruthVariant { is_indel: true, is_hom: false, alleles: vec![("C".into(), "CAA".into())] };
        let tv_multi = TruthVariant { is_indel: true, is_hom: false, alleles: vec![("C".into(), "CA".into()), ("C".into(), "CAA".into())] };
        let tv_wrong = TruthVariant { is_indel: true, is_hom: false, alleles: vec![("CA".into(), "C".into())] };
        assert_eq!(tv_a1.label_for_candidate(c), 3);
        assert_eq!(tv_a2.label_for_candidate(c), 8);
        assert_eq!(tv_multi.label_for_candidate(c), 7);
        assert_eq!(tv_wrong.label_for_candidate(c), 0);
    }

    #[test]
    fn test_depth_confidence_saturation_and_training_only_guard() {
        // Verify Ch20 (`depth_confidence = 1 - exp(-DP/12)`) saturates cleanly at high depth while
        // Ch27 (`rel_depth_ratio = DP/median_DP / 3`) stays identical across 20x and 60x diploid genomes.
        let mut ref_seq = vec![b'G'; 240];
        ref_seq[120] = b'A';
        let mut alt_seq = ref_seq.clone();
        alt_seq[120] = b'C';

        let make_reads = |n_per_hap: usize| -> Vec<BamRecord> {
            let mut out = Vec::with_capacity(n_per_hap * 2);
            for i in 0..n_per_hap {
                out.push(BamRecord {
                    qname: format!("alt_{}", i),
                    ref_id: 0,
                    pos: 0,
                    ref_end: 240,
                    flag: if i % 2 == 0 { 0 } else { 16 },
                    mapq: 60,
                    cigar: vec![(b'M', 240)],
                    seq: alt_seq.clone(),
                    qual: vec![40; 240],
                    ph_tag: Some("HG00438#1#chr20:0-240".to_string()),
                    hn_tag: Some(0),
                    nm_tag: Some(1),
                    as_tag: Some(470),
                    hp_tag: Some(1),
                    sa_tag: None,
                });
                out.push(BamRecord {
                    qname: format!("ref_{}", i),
                    ref_id: 0,
                    pos: 0,
                    ref_end: 240,
                    flag: if i % 2 == 0 { 0 } else { 16 },
                    mapq: 60,
                    cigar: vec![(b'M', 240)],
                    seq: ref_seq.clone(),
                    qual: vec![40; 240],
                    ph_tag: Some("GRCh38#0#chr20:0-240".to_string()),
                    hn_tag: Some(0),
                    nm_tag: Some(0),
                    as_tag: Some(480),
                    hp_tag: Some(2),
                    sa_tag: None,
                });
            }
            out
        };

        let cfg = PileupConfig::for_preset(Preset::Hifi);
        assert_eq!(cfg.window, 65);
        let r20 = make_reads(10); // 20x
        let r60 = make_reads(30); // 60x
        let c20 = process_chunk(0, 0, 240, &r20.iter().collect::<Vec<_>>(), &ref_seq, &cfg);
        let c60 = process_chunk(0, 0, 240, &r60.iter().collect::<Vec<_>>(), &ref_seq, &cfg);
        assert_eq!(c20.len(), 1);
        assert_eq!(c60.len(), 1);
        assert_eq!(c20[0].tensor.len(), 65 * PILEUP_CH);
        let mid = 32 * PILEUP_CH;
        // Ch20 = 1 - exp(-DP/12): 20x -> ~811, 60x -> ~993 (both bounded in [0, 1000]!)
        assert!((800..=820).contains(&c20[0].tensor[mid + 20]), "20x Ch20={}", c20[0].tensor[mid + 20]);
        assert!((985..=1000).contains(&c60[0].tensor[mid + 20]), "60x Ch20={}", c60[0].tensor[mid + 20]);
        // Ch27 = (DP / median_DP) / 3 = 1/3 -> 333 identically at 20x and 60x!
        assert_eq!(c20[0].tensor[mid + 27], 333);
        assert_eq!(c60[0].tensor[mid + 27], 333);

        // Verify --train-read-frac < 1.0 without --truth-vcf is strictly rejected!
        let mut bad_cfg = PileupConfig::for_preset(Preset::Ont);
        bad_cfg.train_read_frac = 0.5;
        bad_cfg.truth_vcf = None;
        let err = run_pileup(&bad_cfg).unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidInput);
    }
}
