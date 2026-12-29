//! Native-Haplotype Diploid POA Complex Variant Caller (`tagalign call`).
//!
//! Architecture:
//! 1. **Window Discovery:** Rejoins reads that the aligner split around one event (`stitch`), then
//!    finds indels, fragmented STR/VNTR expansions (net length change over overlapping 500 bp
//!    windows), densely mismatched stretches (HiFi) and optional tandem-repeat BED regions.
//! 2. **Local Diploid Phasing:** Separates reads into maternal/paternal haplotypes using
//!    pre-assigned `HP:i:` tags, `±15 kb` flanking heterozygous SNP max-cut phasing, and
//!    exact 1D optimal bimodal `ΔL` clustering (reinforced by TagAlign `ph:Z:` tags).
//! 3. **Per-Haplotype Banded / Anchor-Segmented POA Consensus:** Reconstructs Q40-Q50 diploid
//!    haplotype sequences `C_H1`, `C_H2` in parallel via `rayon`.
//! 4. **Two-Piece Convex Gotoh Decomposition:** Aligns each haplotype consensus back to the
//!    reference with assembly costs (`consensus_scratch`). Each gap is one left-aligned variant;
//!    segments that match in reverse complement become sequence-resolved inversions.
//! 5. **Biological Classification & Split-Read Calling:** Separates `DUP_TANDEM`, `STR_EXP/CON`,
//!    `VNTR_EXP/CON`, and `NOVEL_INS`, and calls `INV`, tandem `DUP`, breakends and unspanned
//!    deletions and insertions from `SA:Z:` split reads.
//!
//! SNPs and small indels come from candidate sites (`pileup`, `pileup2d`) that two networks
//! genotype (`nets`, `small`). `all` runs both callers and merges them into one VCF, and `xy`
//! gives a man one copy of X and Y.

mod all;
pub mod classify;
mod gpu_nets;
mod nets;
mod phase;
pub mod pileup;
pub mod pileup2d;
pub mod poa;
mod small;
mod stitch;
pub(crate) mod vcf_out;
mod xy;

pub use all::run_call;
pub use xy::Sex;
pub use gpu_nets::exit_if_runtime_loaded;
pub use nets::Device;

use crate::bam::{
    load_alignments, read_bam_header_info, stream_alignments, BamRecord, ContigMeta,
    RegionFilter,
};
use crate::call::classify::{
    classify_deletion, classify_insertion, detect_split_read_svs, SvAnnotation, SvClass,
};
use crate::call::phase::link_windows;
use crate::call::poa::poa_consensus;
use crate::call::stitch::stitch_split_reads;
use crate::dna::revcomp_ascii;
use crate::extend::{align_consensus_to_ref, DpScratch, ScoreParams};
use crate::seed::Preset;
use rayon::prelude::*;
use std::cmp::Reverse;
use std::collections::{HashMap, VecDeque};
use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Write};
use std::path::{Path, PathBuf};
use std::time::Instant;

const FLANK_PAD: u32 = 400;
const MAX_WIN_REF_SPAN: u32 = 40_000;
const MAX_SPAN_READS: usize = 60;
const PHASE_FLANK_BP: u32 = 25_000;

/// Which variants `tagalign call` looks for (`--only`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CallKind {
    All,
    Sv,
    Small,
}

/// Configuration for `tagalign call`.
#[derive(Clone, Debug)]
pub struct CallConfig {
    pub bam_path: PathBuf,
    pub ref_path: PathBuf,
    pub out_path: Option<PathBuf>,
    pub region: Option<RegionFilter>,
    pub tandem_repeats_bed: Option<PathBuf>,
    pub preset: Preset,
    pub kind: CallKind,
    /// `None`: measured from the SNPs on X.
    pub sex: Option<Sex>,
    /// Pseudoautosomal regions; built in for GRCh38 and T2T-CHM13v2.0.
    pub par_bed: Option<PathBuf>,
    /// Where the SNP and indel networks run.
    pub device: Device,
    /// Folder with other SNP and indel networks than the built-in ones (`--models`).
    pub models_dir: Option<PathBuf>,
    pub min_sv_len: usize,
    pub min_support: u32,
    pub min_mapq: u8,
    pub emit_nested_small: bool,
    /// Write read support of each phased SV (`--phase-reads`).
    pub phase_reads_path: Option<PathBuf>,
    /// Ignore `HP:i:` tags and phase each window from the reads alone.
    pub ignore_hp: bool,
    pub sample_name: String,
    pub threads: usize,
}

impl Default for CallConfig {
    fn default() -> Self {
        Self {
            bam_path: PathBuf::new(),
            ref_path: PathBuf::new(),
            out_path: None,
            region: None,
            tandem_repeats_bed: None,
            preset: Preset::Hifi,
            kind: CallKind::All,
            sex: None,
            par_bed: None,
            device: Device::Auto,
            models_dir: None,
            min_sv_len: 50,
            min_support: 3,
            min_mapq: 10,
            emit_nested_small: false,
            phase_reads_path: None,
            ignore_hp: false,
            sample_name: "SAMPLE".to_string(),
            threads: 4,
        }
    }
}

/// Candidate SV calling window on one contig.
#[derive(Clone, Debug)]
struct CandidateWindow {
    core_start: u32,
    core_end: u32,
    win_start: u32,
    win_end: u32,
    own_start: u32,
    own_end: u32,
    signal_reads: u32,
    low_mapq_fallback: bool,
}

/// Extracted read slice spanning a candidate window.
#[derive(Clone)]
struct SpanRead<'a> {
    rec_idx: usize,
    subseq: &'a [u8],
    delta_len: i32,
    hp_tag: Option<u8>,
    ph_hap: Option<&'a str>,
    has_big_indel_op: bool,
}

/// Single haplotype allele extracted from consensus-vs-reference alignment.
#[derive(Clone, Debug)]
struct HapVariant {
    pos: u32, // 0-based VCF anchor coordinate
    ref_allele: Vec<u8>,
    alt_allele: Vec<u8>,
    svlen: isize,
    svtype: &'static str, // "INS", "DEL", "COMPLEX", "SNP", "INDEL"
    is_sv: bool,
}

/// Final phased diploid VCF record.
#[derive(Clone, Debug)]
pub struct CalledVariant {
    pub tid: i32,
    pub chrom: String,
    pub pos: u32, // 0-based anchor coordinate (written as pos + 1 in VCF)
    pub ref_allele: Vec<u8>,
    pub alt_allele: Vec<u8>,
    pub qual: u32,
    pub filter: &'static str,
    pub svtype: &'static str,
    pub svlen: isize,
    pub end: u32, // 1-based inclusive END coordinate
    pub svclass: SvClass,
    pub motif: Option<String>,
    pub copy_delta: Option<f32>,
    pub flank_sim: Option<f32>,
    pub gt: &'static str, // "1|1", "1|0", "0|1", "1/1", "0/1"
    pub gq: u32,
    pub dp: u32,
    pub ad_ref: u32,
    pub ad_alt: u32,
    pub ps: Option<u32>,
    pub hap_support: (u32, u32),
    pub phase_method: &'static str,
    pub ph_haps: String,
    pub mate_chrom: Option<String>,
    pub mate_pos: Option<u32>,
    /// `(record index in the contig, carries ALT)` for phased heterozygous calls.
    pub reads: Vec<(u32, bool)>,
    /// The same with read names; filled only for `--phase-reads`.
    pub phase_reads: Vec<(String, bool)>,
}

impl CalledVariant {
    /// REF and ALT as written in the VCF.
    fn allele_text(&self) -> (String, String) {
        let text = |a: &[u8]| std::str::from_utf8(a).unwrap_or("N").to_string();
        (text(&self.ref_allele), text(&self.alt_allele))
    }
}

/// Map a 0-based reference coordinate `target_ref` to its corresponding 0-based query coordinate
/// within `rec.seq` by walking `cigar` starting at `rec_pos`.
/// Stops immediately upon reaching `r_pos >= target_ref` (before consuming an `I` at `target_ref`).
#[inline]
fn ref_to_query_pos(cigar: &[(u8, u32)], rec_pos: u32, target_ref: u32) -> usize {
    let mut r_pos = rec_pos;
    let mut q_pos = 0usize;
    for &(op, len) in cigar {
        match op {
            b'S' => q_pos += len as usize,
            b'H' | b'P' => {}
            b'I' => {
                if r_pos >= target_ref {
                    return q_pos;
                }
                q_pos += len as usize;
            }
            b'M' | b'=' | b'X' => {
                if r_pos >= target_ref {
                    return q_pos;
                }
                if r_pos + len > target_ref {
                    return q_pos + (target_ref - r_pos) as usize;
                }
                r_pos += len;
                q_pos += len as usize;
            }
            b'D' | b'N' => {
                if r_pos >= target_ref {
                    return q_pos;
                }
                if r_pos + len > target_ref {
                    return q_pos;
                }
                r_pos += len;
            }
            _ => {}
        }
    }
    q_pos
}

/// Load optional tandem repeat BED intervals grouped by chromosome name.
fn load_bed_intervals(path: &Path) -> io::Result<HashMap<String, Vec<(u32, u32)>>> {
    let f = BufReader::new(File::open(path)?);
    let mut map: HashMap<String, Vec<(u32, u32)>> = HashMap::new();
    for line_res in f.lines() {
        let line = line_res?;
        if line.is_empty() || line.starts_with('#') || line.starts_with("track") {
            continue;
        }
        let mut cols = line.split('\t');
        let Some(chr) = cols.next() else { continue };
        let Some(s_s) = cols.next() else { continue };
        let Some(e_s) = cols.next() else { continue };
        if let (Ok(s), Ok(e)) = (s_s.parse::<u32>(), e_s.parse::<u32>()) {
            if e > s {
                map.entry(chr.to_string()).or_default().push((s, e));
            }
        }
    }
    for v in map.values_mut() {
        v.sort_unstable();
    }
    Ok(map)
}

/// Aligner state for placing a finished haplotype consensus on the reference.
///
/// A POA consensus is close to assembly quality, so it is scored like an assembly
/// (minimap2 `asm5`: match 1, mismatch -19, gaps 39 + 3k and 81 + k; doubled here), not like a raw
/// read. Read scoring (mismatch -4) aligns through 50-250 bp replacements as runs of mismatches and
/// spreads one event over several small gaps, which loses the SV. The band is widened as far as
/// needed for the same reason: a fixed one cannot hold a replacement longer than its padding.
fn consensus_scratch() -> DpScratch {
    let mut dp = DpScratch::new();
    dp.exact_band = true;
    dp.score = ScoreParams {
        x_cost: 40,
        goe1: 85,
        ge1: 7,
        goe2: 165,
        ge2: 3,
        ..dp.score
    };
    dp
}

/// A read segment is densely divergent when `DENSE_MIN_EDITS` edits fall within `DENSE_WIN` bp.
const DENSE_WIN: u32 = 80;
const DENSE_MIN_EDITS: usize = 12;

/// Append reference intervals inside `[lo, hi]` where one read is densely divergent.
///
/// These are balanced replacements and short inversions that the aligner carried through as
/// mismatches and small gaps, so that no single indel gives them away. Each mismatch and each gap
/// counts as one edit. Only meaningful for HiFi: ONT read errors alone reach this density.
fn dense_edit_intervals(
    rec: &BamRecord,
    ref_seq: &[u8],
    lo: u32,
    hi: u32,
    out: &mut Vec<(u32, u32)>,
) {
    let mut recent: VecDeque<u32> = VecDeque::with_capacity(DENSE_MIN_EDITS);
    let mut add_edit = |p: u32| {
        if recent.len() == DENSE_MIN_EDITS {
            recent.pop_front();
        }
        recent.push_back(p);
        if recent.len() == DENSE_MIN_EDITS && p - recent[0] <= DENSE_WIN {
            match out.last_mut() {
                Some(last) if recent[0] <= last.1 + 20 => last.1 = last.1.max(p + 1),
                _ => out.push((recent[0], p + 1)),
            }
        }
    };
    let (mut r, mut q) = (rec.pos, 0usize);
    for &(op, len) in &rec.cigar {
        if r > hi {
            break;
        }
        match op {
            b'=' | b'X' | b'M' => {
                let from = lo.saturating_sub(r).min(len);
                let to = (hi - r).saturating_add(1).min(len);
                if op != b'=' {
                    for k in from..to {
                        let (ri, qi) = ((r + k) as usize, q + k as usize);
                        if op == b'X' || ref_seq.get(ri) != rec.seq.get(qi) {
                            add_edit(r + k);
                        }
                    }
                }
                r += len;
                q += len as usize;
            }
            b'I' | b'D' => {
                if r >= lo {
                    add_edit(r);
                }
                if op == b'I' {
                    q += len as usize;
                } else {
                    r += len;
                }
            }
            b'N' => r += len,
            b'S' => q += len as usize,
            _ => {}
        }
    }
}

/// Collect per-read SV signal intervals `(core_s, core_e, read_idx)` for reads meeting `min_mq`.
fn collect_read_signals(
    records: &[&BamRecord],
    ref_seq: &[u8],
    tr_intervals: Option<&[(u32, u32)]>,
    cfg: &CallConfig,
    min_mq: u8,
) -> Vec<(u32, u32, usize)> {
    let trigger = cfg.min_sv_len.saturating_sub(20).max(25) as u32;
    let trigger_i = trigger as i32;
    let mut signals: Vec<(u32, u32, usize)> = Vec::new();
    let mut read_ev: Vec<(u32, u32)> = Vec::new();
    let mut small_indels: Vec<(u32, i32)> = Vec::new();
    let mut read_dense: Vec<(u32, u32)> = Vec::new();

    for (ri, rec) in records.iter().enumerate() {
        if rec.is_supplementary() || rec.is_secondary() || rec.mapq < min_mq {
            continue;
        }
        read_ev.clear();
        small_indels.clear();
        let mut r_pos = rec.pos;
        for &(op, len) in &rec.cigar {
            match op {
                b'M' | b'=' | b'X' => r_pos = r_pos.saturating_add(len),
                b'I' => {
                    if len >= trigger {
                        read_ev.push((r_pos, r_pos.saturating_add(1)));
                    } else if len >= 2 {
                        small_indels.push((r_pos, len as i32));
                    }
                }
                b'D' => {
                    let end = r_pos.saturating_add(len);
                    if len >= trigger {
                        read_ev.push((r_pos, end));
                    } else if len >= 2 {
                        small_indels.push((r_pos, -(len as i32)));
                    }
                    r_pos = end;
                }
                b'N' => r_pos = r_pos.saturating_add(len),
                _ => {}
            }
        }

        // Two-pointer 500 bp sliding window over small indels to catch fragmented VNTR/STR SVs
        if small_indels.len() >= 2 {
            let mut l = 0usize;
            let mut net_dl = 0i32;
            for r in 0..small_indels.len() {
                let (rp, rd) = small_indels[r];
                net_dl += rd;
                while l < r && rp.saturating_sub(small_indels[l].0) > 500 {
                    net_dl -= small_indels[l].1;
                    l += 1;
                }
                if net_dl.abs() >= trigger_i {
                    read_ev.push((small_indels[l].0, rp.saturating_add(1)));
                }
            }
        }

        if matches!(cfg.preset, Preset::Hifi) {
            read_dense.clear();
            dense_edit_intervals(rec, ref_seq, 0, u32::MAX - 1, &mut read_dense);
            read_ev.append(&mut read_dense);
        }

        if read_ev.is_empty() {
            continue;
        }
        // Merge signals within the same read within 250 bp so each read votes at most once per locus
        read_ev.sort_unstable();
        let mut cur_s = read_ev[0].0;
        let mut cur_e = read_ev[0].1;
        for &(s, e) in &read_ev[1..] {
            if s <= cur_e.saturating_add(250) {
                cur_e = cur_e.max(e);
            } else {
                signals.push((cur_s, cur_e, ri));
                cur_s = s;
                cur_e = e;
            }
        }
        signals.push((cur_s, cur_e, ri));
    }

    // Add optional TR BED intervals with >= min_support reads showing |ΔL| >= 20
    if let Some(trs) = tr_intervals {
        for &(ts, te) in trs {
            if te <= ts || te - ts > 15_000 {
                continue;
            }
            let span_ref = (te - ts) as i32;
            let lo = records.partition_point(|r| r.pos <= ts);
            let start_idx = lo.saturating_sub(256);
            for (ri, r) in records.iter().enumerate().skip(start_idx) {
                if r.pos > ts {
                    break;
                }
                if r.ref_end < te || r.is_supplementary() || r.is_secondary() || r.mapq < min_mq {
                    continue;
                }
                let q0 = ref_to_query_pos(&r.cigar, r.pos, ts);
                let q1 = ref_to_query_pos(&r.cigar, r.pos, te);
                let dl = (q1 as i32 - q0 as i32) - span_ref;
                if dl.abs() >= 20 {
                    signals.push((ts, te, ri));
                }
            }
        }
    }
    signals
}

/// Sweep-line active-read island extraction: keeps ONLY intervals supported by `>= min_cand`
/// simultaneous distinct reads (after ±`event_pad` per-read fuzz), completely preventing a single
/// noisy read from chain-bridging distant loci into giant super-windows.
fn sweep_active_islands(
    signals: &[(u32, u32, usize)],
    min_cand: u32,
    event_pad: u32,
    chrom_len: u32,
) -> Vec<(u32, u32, u32)> {
    if signals.is_empty() {
        return Vec::new();
    }
    // Deduplicate/merge padded intervals per read so each read contributes at most +1 at any pos
    let mut by_read: HashMap<usize, Vec<(u32, u32)>> = HashMap::new();
    for &(s, e, ri) in signals {
        let ps = s.saturating_sub(event_pad);
        let pe = e.saturating_add(event_pad).min(chrom_len);
        by_read.entry(ri).or_default().push((ps, pe));
    }
    let mut events: Vec<(u32, i32)> = Vec::with_capacity(signals.len() * 2);
    for (_, mut ivs) in by_read {
        ivs.sort_unstable();
        let mut cs = ivs[0].0;
        let mut ce = ivs[0].1;
        for &(s, e) in &ivs[1..] {
            if s <= ce {
                ce = ce.max(e);
            } else {
                events.push((cs, 1));
                events.push((ce, -1));
                cs = s;
                ce = e;
            }
        }
        events.push((cs, 1));
        events.push((ce, -1));
    }
    // Sort by coordinate, with +1 before -1 so touching intervals stay merged
    events.sort_unstable_by(|a, b| a.0.cmp(&b.0).then_with(|| b.1.cmp(&a.1)));

    let mut raw_islands: Vec<(u32, u32, u32)> = Vec::new();
    let mut active = 0i32;
    let mut iv_start = 0u32;
    let mut max_active = 0u32;
    for (pos, delta) in events {
        let prev = active;
        active += delta;
        if prev < min_cand as i32 && active >= min_cand as i32 {
            iv_start = pos;
            max_active = active as u32;
        } else if active >= min_cand as i32 {
            max_active = max_active.max(active as u32);
        } else if prev >= min_cand as i32 && active < min_cand as i32 {
            // Trim artificial event_pad back off both edges to recover crisp core bounds
            let cs = iv_start.saturating_add(event_pad).min(pos);
            let ce = pos.saturating_sub(event_pad).max(cs.saturating_add(1));
            if ce.saturating_sub(cs) <= MAX_WIN_REF_SPAN {
                raw_islands.push((cs, ce, max_active));
            }
        }
    }

    // Merge only truly adjacent cores within <= 260 bp (preserves compound bubbles like Fig 5
    // while keeping independent SVs > 400 bp apart cleanly separated!)
    let mut merged: Vec<(u32, u32, u32)> = Vec::with_capacity(raw_islands.len());
    for (cs, ce, sup) in raw_islands {
        if let Some(last) = merged.last_mut() {
            if cs <= last.1.saturating_add(260) && ce.saturating_sub(last.0) <= MAX_WIN_REF_SPAN {
                last.1 = last.1.max(ce);
                last.2 = last.2.max(sup);
                continue;
            }
        }
        merged.push((cs, ce, sup));
    }
    merged
}

/// Stage 1: Discover candidate SV windows on a single chromosome using:
/// - sweep-line multi-read active support (prevents single-read noise chaining!)
/// - non-chaining context flanks with midpoint ownership partitioning
/// - adaptive low-MAPQ (`MAPQ >= 1`) fallback exclusively in low-mappability / SegDup regions
fn discover_windows(
    records: &[&BamRecord],
    ref_seq: &[u8],
    chrom_len: u32,
    tr_intervals: Option<&[(u32, u32)]>,
    cfg: &CallConfig,
) -> Vec<CandidateWindow> {
    let min_cand = cfg.min_support.min(2).max(2);
    const EVENT_PAD: u32 = 180;

    let hi_signals = collect_read_signals(records, ref_seq, tr_intervals, cfg, cfg.min_mapq);
    let hi_islands = sweep_active_islands(&hi_signals, min_cand, EVENT_PAD, chrom_len);

    let mut all_islands: Vec<(u32, u32, u32, bool)> = hi_islands
        .iter()
        .map(|&(cs, ce, sup)| (cs, ce, sup, false))
        .collect();

    // Adaptive SegDup / low-mappability rescue: check MAPQ >= 1 signals ONLY where no high-MAPQ
    // island already exists and high-MAPQ spanning coverage is sparse (< 6 reads)
    if cfg.min_mapq > 1 {
        let lo_signals = collect_read_signals(records, ref_seq, tr_intervals, cfg, 1);
        let lo_islands = sweep_active_islands(&lo_signals, cfg.min_support.max(3), EVENT_PAD, chrom_len);
        for (cs, ce, sup) in lo_islands {
            let idx = hi_islands.partition_point(|&(_, he, _)| he.saturating_add(300) < cs);
            let overlaps_hi = idx < hi_islands.len() && ce.saturating_add(300) >= hi_islands[idx].0;
            if overlaps_hi {
                continue;
            }
            // Check high-MAPQ coverage at midpoint
            let mid = cs + (ce - cs) / 2;
            let hi_idx = records.partition_point(|r| r.pos <= mid);
            let mut hi_cov = 0u32;
            let scan_lo = hi_idx.saturating_sub(256);
            for r in &records[scan_lo..hi_idx] {
                if r.ref_end > mid && !r.is_supplementary() && !r.is_secondary() && r.mapq >= cfg.min_mapq {
                    hi_cov += 1;
                    if hi_cov >= 6 {
                        break;
                    }
                }
            }
            if hi_cov < 6 {
                all_islands.push((cs, ce, sup, true));
            }
        }
        all_islands.sort_unstable_by_key(|&(cs, ce, _, _)| (cs, ce));
    }

    let n = all_islands.len();
    let mut windows = Vec::with_capacity(n);
    for (i, &(cs, ce, sup, lo_fb)) in all_islands.iter().enumerate() {
        let ws = cs.saturating_sub(FLANK_PAD);
        let we = ce.saturating_add(FLANK_PAD).min(chrom_len);
        let own_start = if i == 0 {
            ws
        } else {
            let prev_ce = all_islands[i - 1].1;
            ws.max(prev_ce.saturating_add(cs) / 2)
        };
        let own_end = if i + 1 == n {
            we
        } else {
            let next_cs = all_islands[i + 1].0;
            we.min(ce.saturating_add(next_cs) / 2)
        };
        windows.push(CandidateWindow {
            core_start: cs,
            core_end: ce,
            win_start: ws,
            win_end: we,
            own_start,
            own_end: own_end.max(own_start.saturating_add(1)),
            signal_reads: sup,
            low_mapq_fallback: lo_fb,
        });
    }
    windows
}

/// Check if a read's CIGAR contains any single `I` or `D` op `>= min_op` inside `[win_start, win_end]`.
fn read_has_big_indel_in_window(rec: &BamRecord, win_start: u32, win_end: u32, min_op: u32) -> bool {
    let mut r_pos = rec.pos;
    for &(op, len) in &rec.cigar {
        match op {
            b'M' | b'=' | b'X' | b'N' => {
                r_pos = r_pos.saturating_add(len);
                if r_pos > win_end {
                    break;
                }
            }
            b'I' => {
                if len >= min_op && r_pos >= win_start && r_pos <= win_end {
                    return true;
                }
            }
            b'D' => {
                let end = r_pos.saturating_add(len);
                if len >= min_op && end >= win_start && r_pos <= win_end {
                    return true;
                }
                r_pos = end;
            }
            _ => {}
        }
    }
    false
}

/// Collect flanking mismatch positions `(ref_pos, alt_base)` and deleted reference spans for one read
/// in `[flank_lo, flank_hi]` excluding `[excl_lo, excl_hi]`.
fn scan_flanking_mismatches(
    rec: &BamRecord,
    ref_seq: &[u8],
    flank_lo: u32,
    flank_hi: u32,
    excl_lo: u32,
    excl_hi: u32,
    out_snps: &mut Vec<(u32, u8)>,
    out_dels: &mut Vec<(u32, u32)>,
) {
    out_snps.clear();
    out_dels.clear();
    let mut r_pos = rec.pos;
    let mut q_pos = 0usize;
    let rlen = ref_seq.len() as u32;
    let qlen = rec.seq.len();

    for (ci, &(op, len)) in rec.cigar.iter().enumerate() {
        match op {
            b'S' => q_pos += len as usize,
            b'H' | b'P' => {}
            b'I' => {
                if r_pos >= flank_lo && r_pos <= flank_hi {
                    // Mark tiny guard zone around indels so indel-edge mismatches don't pollute SNPs
                    out_dels.push((r_pos.saturating_sub(2), r_pos.saturating_add(3)));
                }
                q_pos += len as usize;
            }
            b'D' | b'N' => {
                let end = r_pos.saturating_add(len);
                if end >= flank_lo && r_pos <= flank_hi {
                    out_dels.push((r_pos.saturating_sub(2), end.saturating_add(2)));
                }
                r_pos = end;
            }
            b'M' | b'=' | b'X' => {
                let end = r_pos.saturating_add(len);
                if end > flank_lo && r_pos < flank_hi && op != b'=' {
                    // Skip first/last 2 bp if adjacent to an indel op
                    let prev_indel = ci > 0 && matches!(rec.cigar[ci - 1].0, b'I' | b'D');
                    let next_indel =
                        ci + 1 < rec.cigar.len() && matches!(rec.cigar[ci + 1].0, b'I' | b'D');
                    let skip_l = if prev_indel { 2u32 } else { 0u32 };
                    let skip_r = if next_indel { 2u32 } else { 0u32 };
                    let seg_lo = r_pos.saturating_add(skip_l).max(flank_lo);
                    let seg_hi = end.saturating_sub(skip_r).min(flank_hi).min(rlen);
                    if seg_lo < seg_hi {
                        for p in seg_lo..seg_hi {
                            if p >= excl_lo && p < excl_hi {
                                continue;
                            }
                            let qi = q_pos + (p - r_pos) as usize;
                            if qi >= qlen {
                                break;
                            }
                            let qb = rec.seq[qi];
                            let rb = ref_seq[p as usize];
                            if qb != rb
                                && matches!(qb, b'A' | b'C' | b'G' | b'T')
                                && matches!(rb, b'A' | b'C' | b'G' | b'T')
                            {
                                out_snps.push((p, qb));
                            }
                        }
                    }
                }
                r_pos = end;
                q_pos += len as usize;
            }
            _ => {}
        }
        if r_pos > flank_hi {
            break;
        }
    }
}

/// Evaluate best 1D optimal bimodal split of a slice of `delta_len` values.
/// Returns `Some((split_k_in_sorted, sorted_indices, gap, var_ratio, max_mad))` if a clean
/// bimodal separation exists.
fn best_bimodal_split(
    deltas: &[i32],
    min_hap: usize,
    is_ont: bool,
) -> Option<(usize, Vec<usize>, i32, f64, i32)> {
    let n = deltas.len();
    if n < min_hap * 2 {
        return None;
    }
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_unstable_by_key(|&i| deltas[i]);
    let s: Vec<i32> = order.iter().map(|&i| deltas[i]).collect();

    let med_all = s[n / 2];
    let l1_all: i64 = s.iter().map(|&x| (x - med_all).abs() as i64).sum();
    if l1_all == 0 {
        return None;
    }

    let mut best_k = 0usize;
    let mut best_l1 = i64::MAX;
    let mut best_gap = 0i32;
    let mut best_mad = 0i32;

    for k in min_hap..=(n - min_hap) {
        let left = &s[..k];
        let right = &s[k..];
        let m1 = left[left.len() / 2];
        let m2 = right[right.len() / 2];
        let gap = (m2 - m1).abs();
        let l1_l: i64 = left.iter().map(|&x| (x - m1).abs() as i64).sum();
        let l1_r: i64 = right.iter().map(|&x| (x - m2).abs() as i64).sum();
        let tot = l1_l + l1_r;
        if tot < best_l1 || (tot == best_l1 && gap > best_gap) {
            best_l1 = tot;
            best_k = k;
            best_gap = gap;
            let mut dl: Vec<i32> = left.iter().map(|&x| (x - m1).abs()).collect();
            let mut dr: Vec<i32> = right.iter().map(|&x| (x - m2).abs()).collect();
            dl.sort_unstable();
            dr.sort_unstable();
            // Use lower-median MAD so 2-read clusters don't collapse to max(|a-b|)
            let mad1 = dl[(dl.len() - 1) / 2];
            let mad2 = dr[(dr.len() - 1) / 2];
            best_mad = mad1.max(mad2);
        }
    }

    let ratio = best_l1 as f64 / l1_all as f64;
    let (min_tight_gap, tight_ratio, mad_floor, loose_gap, loose_ratio) = if is_ont {
        (14, 0.48, 4, 30, 0.55)
    } else {
        (5, 0.45, 1, 25, 0.55)
    };
    let tight_ok =
        best_gap >= min_tight_gap && ratio <= tight_ratio && best_gap >= 3 * best_mad.max(mad_floor);
    let loose_ok = best_gap >= loose_gap && ratio <= loose_ratio;
    // Compound-het VNTR split: two well-balanced clusters separated by >= 8 bp (>= 3x MAD) on HiFi
    let min_side = best_k.min(n - best_k);
    let compound_ok = !is_ont
        && n >= 10
        && min_side * 4 >= n
        && best_gap >= 8
        && ratio <= 0.52
        && best_gap >= 3 * best_mad.max(2);
    if tight_ok || loose_ok || compound_ok {
        Some((best_k, order, best_gap, ratio, best_mad))
    } else {
        None
    }
}

/// Stage 2: Partition spanning reads into diploid haplotypes `(H1, Option<H2>, phase_method)`.
fn partition_reads_diploid(
    span_reads: &[SpanRead<'_>],
    records: &[&BamRecord],
    ref_seq: &[u8],
    win: &CandidateWindow,
    is_ont: bool,
) -> (Vec<usize>, Option<Vec<usize>>, &'static str) {
    let n = span_reads.len();
    let min_hap = if n >= 10 { 3usize } else { 2usize };
    if n < min_hap * 2 {
        return ((0..n).collect(), None, "SINGLE");
    }

    // Signal A: Pre-phased `HP:i:1` / `HP:i:2` tags on >= 70% of spanning reads
    let mut hp1 = Vec::new();
    let mut hp2 = Vec::new();
    for (i, sr) in span_reads.iter().enumerate() {
        match sr.hp_tag {
            Some(1) => hp1.push(i),
            Some(2) => hp2.push(i),
            _ => {}
        }
    }
    if (hp1.len() + hp2.len()) * 10 >= n * 7 && hp1.len() >= min_hap && hp2.len() >= min_hap {
        return (hp1, Some(hp2), "HP_TAG");
    }

    // Signal B: Local ±15 kb flanking heterozygous SNP max-cut phasing
    let flank_lo = win.win_start.saturating_sub(PHASE_FLANK_BP);
    let flank_hi = win
        .win_end
        .saturating_add(PHASE_FLANK_BP)
        .min(ref_seq.len() as u32);
    let excl_lo = win.core_start.saturating_sub(50);
    let excl_hi = win.core_end.saturating_add(50);

    let mut per_read_snps: Vec<Vec<(u32, u8)>> = vec![Vec::new(); n];
    let mut per_read_dels: Vec<Vec<(u32, u32)>> = vec![Vec::new(); n];
    let mut site_counts: HashMap<u32, [u16; 4]> = HashMap::new();

    for (i, sr) in span_reads.iter().enumerate() {
        let rec = records[sr.rec_idx];
        scan_flanking_mismatches(
            rec,
            ref_seq,
            flank_lo,
            flank_hi,
            excl_lo,
            excl_hi,
            &mut per_read_snps[i],
            &mut per_read_dels[i],
        );
        for &(p, b) in &per_read_snps[i] {
            let bi = match b {
                b'A' => 0,
                b'C' => 1,
                b'G' => 2,
                b'T' => 3,
                _ => continue,
            };
            site_counts.entry(p).or_insert([0; 4])[bi] += 1;
        }
    }

    // Filter to clean flanking heterozygous SNPs
    let min_het = if n >= 12 { 3u16 } else { 2u16 };
    let win_mid = (win.core_start + win.core_end) / 2;
    let mut het_sites: Vec<(u32, u32, u8)> = Vec::new(); // (dist_to_mid, pos, alt_base)
    let mut has_ultra_clean_het = false;
    for (&pos, counts) in &site_counts {
        let mut best_bi = 0usize;
        let mut best_c = 0u16;
        let mut other_c = 0u16;
        for bi in 0..4 {
            if counts[bi] > best_c {
                other_c += best_c;
                best_c = counts[bi];
                best_bi = bi;
            } else {
                other_c += counts[bi];
            }
        }
        if best_c < min_het {
            continue;
        }
        // Count covering spanning reads that do NOT have a deletion/indel guard at `pos`
        let mut cov = 0u16;
        for (i, sr) in span_reads.iter().enumerate() {
            let rec = records[sr.rec_idx];
            if rec.pos <= pos && pos < rec.ref_end {
                let in_del = per_read_dels[i]
                    .iter()
                    .any(|&(ds, de)| pos >= ds && pos < de);
                if !in_del {
                    cov += 1;
                }
            }
        }
        if cov < 6 {
            continue;
        }
        let ref_c = cov.saturating_sub(best_c + other_c);
        if ref_c < min_het || other_c * 10 > cov {
            continue;
        }
        let denom = (best_c + ref_c) as f64;
        let vaf = best_c as f64 / denom;
        if (0.22..=0.78).contains(&vaf) {
            if (!is_ont
                && best_c >= 4
                && ref_c >= 4
                && other_c == 0
                && (0.28..=0.72).contains(&vaf))
                || (is_ont
                    && best_c >= 5
                    && ref_c >= 5
                    && other_c * 20 <= cov
                    && (0.28..=0.72).contains(&vaf))
            {
                has_ultra_clean_het = true;
            }
            het_sites.push((pos.abs_diff(win_mid), pos, b"ACGT"[best_bi]));
        }
    }

    het_sites.sort_unstable();
    het_sites.truncate(80);

    // Helper: check whether a cluster's ΔL distribution is itself a clean bimodal mixture
    let bad_mix = |ds: &[i32]| -> bool {
        if ds.len() < 6 {
            return false;
        }
        if let Some((_, _, gap, ratio, _)) = best_bimodal_split(ds, 3, is_ont) {
            gap >= 25 && ratio <= 0.25
        } else {
            false
        }
    };

    // Allow a single flanking het-SNP if ultra-clean OR if TagAlign's `ph:Z:` tags independently
    // corroborate the two-haplotype split (checked below before accepting).
    let single_het_needs_ph_confirm = het_sites.len() == 1 && !has_ultra_clean_het;

    if !het_sites.is_empty() {
        // Build N x N signed concordance matrix W
        let mut w_mat = vec![0i32; n * n];
        let mut allele = vec![0i8; n]; // 0 = uncovered/ambig, -1 = ref, +1 = alt
        for &(_, pos, alt_b) in &het_sites {
            allele.fill(0);
            for (i, sr) in span_reads.iter().enumerate() {
                let rec = records[sr.rec_idx];
                if rec.pos > pos || pos >= rec.ref_end {
                    continue;
                }
                if per_read_dels[i]
                    .iter()
                    .any(|&(ds, de)| pos >= ds && pos < de)
                {
                    continue;
                }
                match per_read_snps[i].binary_search_by_key(&pos, |&(p, _)| p) {
                    Ok(idx) => {
                        if per_read_snps[i][idx].1 == alt_b {
                            allele[i] = 1;
                        }
                    }
                    Err(_) => allele[i] = -1,
                }
            }
            for i in 0..n {
                if allele[i] == 0 {
                    continue;
                }
                for j in (i + 1)..n {
                    if allele[j] == 0 {
                        continue;
                    }
                    let delta = if allele[i] == allele[j] { 1 } else { -1 };
                    w_mat[i * n + j] += delta;
                    w_mat[j * n + i] += delta;
                }
            }
        }

        // Solve weighted 2-coloring (BFS-ordered within connected components + `ph:Z:` bridging
        // across disconnected left/right SNP components + Kernighan-Lin 1-flip refinement).
        let mut deg = vec![0i32; n];
        for i in 0..n {
            let mut d = 0i32;
            for j in 0..n {
                d += w_mat[i * n + j].abs();
            }
            deg[i] = d;
        }
        let mut order: Vec<usize> = (0..n).collect();
        order.sort_unstable_by_key(|&i| std::cmp::Reverse(deg[i]));

        let mut side = vec![0i8; n];
        if deg[order[0]] > 0 {
            let mut placed = 0usize;
            for &seed in &order {
                if deg[seed] == 0 || side[seed] != 0 {
                    continue;
                }
                // BFS to collect this entire SNP-connected component before orienting it
                let mut comp = vec![seed];
                let mut comp_sign = vec![0i8; n];
                comp_sign[seed] = 1;
                let mut head = 0usize;
                while head < comp.len() {
                    let u = comp[head];
                    head += 1;
                    // Visit strongest-weight neighbors first for stable 2-coloring
                    let mut nbrs: Vec<(i32, usize)> = (0..n)
                        .filter(|&v| v != u && w_mat[u * n + v] != 0 && comp_sign[v] == 0)
                        .map(|v| (w_mat[u * n + v].abs(), v))
                        .collect();
                    nbrs.sort_unstable_by(|a, b| b.0.cmp(&a.0));
                    for (_, v) in nbrs {
                        let mut s_v = 0i64;
                        for &w_node in &comp {
                            s_v += (w_mat[v * n + w_node] as i64) * (comp_sign[w_node] as i64);
                        }
                        comp_sign[v] = if s_v >= 0 { 1 } else { -1 };
                        comp.push(v);
                    }
                }

                // Orient component relative to already-placed components using TagAlign `ph:Z:`
                // haplotype concordance (turns 50/50 coin flips on disconnected flanks into exact phasing!)
                let mut flip = 1i8;
                if placed > 0 {
                    let mut bridge_vote = 0i64;
                    for &u in &comp {
                        if let Some(hu) = span_reads[u].ph_hap {
                            for v in 0..n {
                                if side[v] != 0 && span_reads[v].ph_hap == Some(hu) {
                                    bridge_vote += (comp_sign[u] as i64) * (side[v] as i64);
                                }
                            }
                        }
                    }
                    if bridge_vote < 0 {
                        flip = -1;
                    }
                }
                for &u in &comp {
                    side[u] = comp_sign[u] * flip;
                    placed += 1;
                }
            }

            // Local 1-flip refinement until local optimum
            for _ in 0..16 {
                let mut improved = false;
                for u in 0..n {
                    if deg[u] == 0 {
                        continue;
                    }
                    let mut cur_contrib = 0i64;
                    for v in 0..n {
                        if u != v {
                            cur_contrib += (w_mat[u * n + v] as i64)
                                * (side[u] as i64)
                                * (side[v] as i64);
                        }
                    }
                    if cur_contrib < 0 {
                        side[u] = -side[u];
                        improved = true;
                    }
                }
                if !improved {
                    break;
                }
            }

            let mut agree = 0i64;
            let mut disagree = 0i64;
            for i in 0..n {
                for j in (i + 1)..n {
                    let w = w_mat[i * n + j] as i64;
                    if w == 0 {
                        continue;
                    }
                    let prod = w * (side[i] as i64) * (side[j] as i64);
                    if prod > 0 {
                        agree += prod;
                    } else {
                        disagree += -prod;
                    }
                }
            }

            let coh = if agree + disagree > 0 {
                agree as f64 / (agree + disagree) as f64
            } else {
                0.0
            };

            let mut g1 = Vec::new();
            let mut g2 = Vec::new();
            for i in 0..n {
                if deg[i] == 0 {
                    continue;
                }
                if side[i] >= 0 {
                    g1.push(i);
                } else {
                    g2.push(i);
                }
            }

            // If we only had 1 borderline flanking het-SNP, require independent `ph:Z:` corroboration
            let ph_confirms_single_het = if single_het_needs_ph_confirm {
                let mut c1: HashMap<&str, usize> = HashMap::new();
                let mut c2: HashMap<&str, usize> = HashMap::new();
                for &i in &g1 {
                    if let Some(h) = span_reads[i].ph_hap {
                        *c1.entry(h).or_insert(0) += 1;
                    }
                }
                for &i in &g2 {
                    if let Some(h) = span_reads[i].ph_hap {
                        *c2.entry(h).or_insert(0) += 1;
                    }
                }
                let top1 = c1.iter().max_by_key(|&(&h, &c)| (c, Reverse(h))).map(|(&h, &c)| (h, c));
                let top2 = c2.iter().max_by_key(|&(&h, &c)| (c, Reverse(h))).map(|(&h, &c)| (h, c));
                match (top1, top2) {
                    (Some((h1, n1)), Some((h2, n2))) if h1 != h2 => {
                        let tot_t: usize = c1.values().sum::<usize>() + c2.values().sum::<usize>();
                        let cross = *c1.get(h2).unwrap_or(&0) + *c2.get(h1).unwrap_or(&0);
                        tot_t >= 4 && (n1 + n2) * 4 >= tot_t * 3 && cross * 4 <= n1 + n2
                    }
                    _ => false,
                }
            } else {
                true
            };

            // Assign any zero-degree reads: prefer strongly enriched `ph:Z:` haplotype before ΔL fallback
            if ph_confirms_single_het && g1.len() >= min_hap && g2.len() >= min_hap && coh >= 0.78 {
                let mut ph_c1: HashMap<&str, usize> = HashMap::new();
                let mut ph_c2: HashMap<&str, usize> = HashMap::new();
                for &i in &g1 {
                    if let Some(h) = span_reads[i].ph_hap {
                        *ph_c1.entry(h).or_insert(0) += 1;
                    }
                }
                for &i in &g2 {
                    if let Some(h) = span_reads[i].ph_hap {
                        *ph_c2.entry(h).or_insert(0) += 1;
                    }
                }
                let mut d1: Vec<i32> = g1.iter().map(|&i| span_reads[i].delta_len).collect();
                let mut d2: Vec<i32> = g2.iter().map(|&i| span_reads[i].delta_len).collect();
                d1.sort_unstable();
                d2.sort_unstable();
                let m1 = d1[d1.len() / 2];
                let m2 = d2[d2.len() / 2];
                for i in 0..n {
                    if deg[i] == 0 {
                        let mut placed_by_ph = false;
                        if let Some(h) = span_reads[i].ph_hap {
                            let a = *ph_c1.get(h).unwrap_or(&0);
                            let b = *ph_c2.get(h).unwrap_or(&0);
                            if (a >= 2 && b == 0) || (a >= 3 && a >= 3 * b) {
                                g1.push(i);
                                placed_by_ph = true;
                            } else if (b >= 2 && a == 0) || (b >= 3 && b >= 3 * a) {
                                g2.push(i);
                                placed_by_ph = true;
                            }
                        }
                        if !placed_by_ph {
                            if (span_reads[i].delta_len - m1).abs()
                                <= (span_reads[i].delta_len - m2).abs()
                            {
                                g1.push(i);
                            } else {
                                g2.push(i);
                            }
                        }
                    }
                }

                // Self-check: verify SNP phasing didn't accidentally mix two distinct SV length
                // alleles inside a single cluster (e.g. due to a paralog or local switch error)
                let d1_check: Vec<i32> = g1.iter().map(|&i| span_reads[i].delta_len).collect();
                let d2_check: Vec<i32> = g2.iter().map(|&i| span_reads[i].delta_len).collect();
                if !bad_mix(&d1_check) && !bad_mix(&d2_check) {
                    return (g1, Some(g2), "SNP_PHASE");
                }
            }
        }
    }

    // Signal C: Exact 1D optimal bimodal ΔL clustering (handles ROH & SNP-free VNTRs!)
    let all_deltas: Vec<i32> = span_reads.iter().map(|r| r.delta_len).collect();
    if let Some((split_k, order, _gap, _ratio, _mad)) = best_bimodal_split(&all_deltas, min_hap, is_ont)
    {
        let g1 = order[..split_k].to_vec();
        let g2 = order[split_k..].to_vec();
        return (g1, Some(g2), "BIMODAL_DL");
    }
    // Geometric spanning-bias rescue for large heterozygous SVs (>= 250 bp):
    // when a >= 250 bp insertion reduces spanning depth of the alt allele to just 2 reads vs >= 8 ref reads
    if min_hap > 2 {
        if let Some((split_k, order, gap, ratio, mad)) = best_bimodal_split(&all_deltas, 2, is_ont) {
            if gap >= 250 && ratio <= 0.35 && mad <= 15 {
                let g1 = order[..split_k].to_vec();
                let g2 = order[split_k..].to_vec();
                return (g1, Some(g2), "BIMODAL_DL");
            }
        }
    }

    // Signal D: Native TagAlign pangenome haplotype (`ph:Z:`) diploid partitioning.
    // Runs ONLY when HP_TAG, SNP_PHASE, and BIMODAL_DL all fell through — rescuing close-length
    // compound-hets (e.g. CAG 40 vs 41 in an ROH, 6-13 bp ONT compound-hets) and equal-length
    // sequence-divergent compound-hets while strictly rejecting identical 1|1 homozygotes!
    if let Some((g1, g2)) = try_ph_hap_partition(span_reads, min_hap, is_ont, &bad_mix) {
        return (g1, Some(g2), "PH_HAP");
    }

    // Unimodal homozygous locus
    ((0..n).collect(), None, "HOM_UNIMODAL")
}

/// Partition spanning reads using TagAlign's native `ph:Z:` pangenome donor haplotype tags when
/// flanking het-SNPs and 1D bimodal ΔL failed. Requires strict statistical divergence (Mann-Whitney
/// separation on ΔL, or trimmed-core sequence divergence on HiFi) so homozygous `1|1` loci with
/// arbitrary `ph:Z:` tie-breaks are never falsely split.
fn try_ph_hap_partition<F>(
    span_reads: &[SpanRead<'_>],
    min_hap: usize,
    is_ont: bool,
    bad_mix: &F,
) -> Option<(Vec<usize>, Vec<usize>)>
where
    F: Fn(&[i32]) -> bool,
{
    let n = span_reads.len();
    let mut by_hap: HashMap<&str, Vec<usize>> = HashMap::new();
    let mut tagged_n = 0usize;
    for (i, sr) in span_reads.iter().enumerate() {
        if let Some(h) = sr.ph_hap {
            by_hap.entry(h).or_default().push(i);
            tagged_n += 1;
        }
    }
    if tagged_n * 10 < n * 6 || by_hap.len() < 2 {
        return None;
    }

    // Build non-singleton ph:Z: groups with their median ΔL
    struct PhGroup<'a> {
        name: &'a str,
        reads: Vec<usize>,
        med_dl: i32,
    }
    let mut groups: Vec<PhGroup<'_>> = by_hap
        .into_iter()
        .filter(|(_, v)| v.len() >= 2)
        .map(|(name, reads)| {
            let mut ds: Vec<i32> = reads.iter().map(|&i| span_reads[i].delta_len).collect();
            ds.sort_unstable();
            let med_dl = ds[ds.len() / 2];
            PhGroup {
                name,
                reads,
                med_dl,
            }
        })
        .collect();
    if groups.len() < 2 {
        return None;
    }

    // Path 1: Optimal 2-partition of ph:Z: groups ordered by median ΔL with Mann-Whitney U guard
    groups.sort_unstable_by(|a, b| {
        a.med_dl
            .cmp(&b.med_dl)
            .then_with(|| b.reads.len().cmp(&a.reads.len()))
            .then_with(|| a.name.cmp(b.name))
    });

    let min_ph_gap = if is_ont { 6 } else { 3 };
    let mut best_len_split: Option<(f64, i32, Vec<usize>, Vec<usize>)> = None;
    for k in 1..groups.len() {
        let mut g1 = Vec::new();
        let mut g2 = Vec::new();
        for g in &groups[..k] {
            g1.extend_from_slice(&g.reads);
        }
        for g in &groups[k..] {
            g2.extend_from_slice(&g.reads);
        }
        if g1.len() < min_hap || g2.len() < min_hap || (g1.len() + g2.len()) * 10 < n * 6 {
            continue;
        }
        let mut d1: Vec<i32> = g1.iter().map(|&i| span_reads[i].delta_len).collect();
        let mut d2: Vec<i32> = g2.iter().map(|&i| span_reads[i].delta_len).collect();
        d1.sort_unstable();
        d2.sort_unstable();
        let m1 = d1[d1.len() / 2];
        let m2 = d2[d2.len() / 2];
        let gap = (m2 - m1).abs();
        if gap < min_ph_gap {
            continue;
        }
        // Exact Mann-Whitney U separation (probability a g2 read exceeds a g1 read)
        let mut wins = 0.0f64;
        for &x in &d1 {
            for &y in &d2 {
                if y > x {
                    wins += 1.0;
                } else if y == x {
                    wins += 0.5;
                }
            }
        }
        let auc = wins / ((d1.len() * d2.len()) as f64);
        if auc >= 0.75 && !bad_mix(&d1) && !bad_mix(&d2) {
            let better = match &best_len_split {
                None => true,
                Some((b_auc, b_gap, _, _)) => auc > *b_auc || (auc == *b_auc && gap > *b_gap),
            };
            if better {
                best_len_split = Some((auc, gap, g1, g2));
            }
        }
    }

    if let Some((_, _, mut g1, mut g2)) = best_len_split {
        let mut assigned = vec![false; n];
        for &i in &g1 {
            assigned[i] = true;
        }
        for &i in &g2 {
            assigned[i] = true;
        }
        let mut d1: Vec<i32> = g1.iter().map(|&i| span_reads[i].delta_len).collect();
        let mut d2: Vec<i32> = g2.iter().map(|&i| span_reads[i].delta_len).collect();
        d1.sort_unstable();
        d2.sort_unstable();
        let m1 = d1[d1.len() / 2];
        let m2 = d2[d2.len() / 2];
        for i in 0..n {
            if !assigned[i] {
                if (span_reads[i].delta_len - m1).abs() <= (span_reads[i].delta_len - m2).abs() {
                    g1.push(i);
                } else {
                    g2.push(i);
                }
            }
        }
        let d1_f: Vec<i32> = g1.iter().map(|&i| span_reads[i].delta_len).collect();
        let d2_f: Vec<i32> = g2.iter().map(|&i| span_reads[i].delta_len).collect();
        if !bad_mix(&d1_f) && !bad_mix(&d2_f) {
            return Some((g1, g2));
        }
    }

    // Path 2 (HiFi only): Equal-length sequence-divergent compound-het rescue across top-2 `ph:Z:`
    // groups (e.g., two distinct alleles of identical length inside a SNP-free ROH).
    if !is_ont {
        groups.sort_unstable_by(|a, b| b.reads.len().cmp(&a.reads.len()).then_with(|| a.name.cmp(b.name)));
        let g1 = &groups[0].reads;
        let g2 = &groups[1].reads;
        if g1.len() >= min_hap && g2.len() >= min_hap && (g1.len() + g2.len()) * 10 >= n * 7 {
            let mut d1: Vec<i32> = g1.iter().map(|&i| span_reads[i].delta_len).collect();
            let mut d2: Vec<i32> = g2.iter().map(|&i| span_reads[i].delta_len).collect();
            d1.sort_unstable();
            d2.sort_unstable();
            let m1 = d1[d1.len() / 2];
            let m2 = d2[d2.len() / 2];
            let mut mad1_v: Vec<i32> = d1.iter().map(|&x| (x - m1).abs()).collect();
            let mut mad2_v: Vec<i32> = d2.iter().map(|&x| (x - m2).abs()).collect();
            mad1_v.sort_unstable();
            mad2_v.sort_unstable();
            let mad1 = mad1_v[(mad1_v.len() - 1) / 2];
            let mad2 = mad2_v[(mad2_v.len() - 1) / 2];
            if mad1 <= 2 && mad2 <= 2 && !bad_mix(&d1) && !bad_mix(&d2) {
                let med_i1 = *g1
                    .iter()
                    .min_by_key(|&&i| (span_reads[i].delta_len - m1).abs())
                    .unwrap();
                let med_i2 = *g2
                    .iter()
                    .min_by_key(|&&i| (span_reads[i].delta_len - m2).abs())
                    .unwrap();
                let s1 = span_reads[med_i1].subseq;
                let s2 = span_reads[med_i2].subseq;
                // Trim shared identical reference flanks so divergence is scale-invariant
                let pre = s1.iter().zip(s2.iter()).take_while(|(a, b)| a == b).count();
                let rem1 = &s1[pre..];
                let rem2 = &s2[pre..];
                let suf = rem1
                    .iter()
                    .rev()
                    .zip(rem2.iter().rev())
                    .take_while(|(a, b)| a == b)
                    .count();
                let core1 = &rem1[..rem1.len().saturating_sub(suf)];
                let core2 = &rem2[..rem2.len().saturating_sub(suf)];
                if core1.len().max(core2.len()) >= 15 && allele_similarity(core1, core2) < 0.85 {
                    return Some((g1.clone(), g2.clone()));
                }
            }
        }
    }

    None
}

/// Remove extreme length-outlier reads within one haplotype cluster before POA consensus.
/// Returns `(clean_slices, support, median_dl, mad_dl, any_big_indel_op)`.
fn clean_cluster<'a>(
    indices: &[usize],
    span_reads: &'a [SpanRead<'a>],
    is_ont: bool,
) -> (Vec<&'a [u8]>, usize, i32, i32, bool) {
    if indices.is_empty() {
        return (Vec::new(), 0, 0, 0, false);
    }
    let mut ds: Vec<i32> = indices.iter().map(|&i| span_reads[i].delta_len).collect();
    ds.sort_unstable();
    let med = ds[ds.len() / 2];
    let tol = if is_ont {
        (med.abs() / 3).max(60)
    } else {
        (med.abs() / 4).max(30)
    };

    let mut clean_idx: Vec<usize> = indices
        .iter()
        .copied()
        .filter(|&i| (span_reads[i].delta_len - med).abs() <= tol)
        .collect();
    if clean_idx.len() * 5 < indices.len() * 3 || clean_idx.len() < 2 {
        clean_idx = indices.to_vec();
    }

    let mut clean_ds: Vec<i32> = clean_idx.iter().map(|&i| span_reads[i].delta_len).collect();
    clean_ds.sort_unstable();
    let clean_med = clean_ds[clean_ds.len() / 2];
    let mut devs: Vec<i32> = clean_ds.iter().map(|&x| (x - clean_med).abs()).collect();
    devs.sort_unstable();
    let mad = devs[(devs.len() - 1) / 2];

    let any_big_op = clean_idx
        .iter()
        .filter(|&&i| span_reads[i].has_big_indel_op)
        .count()
        >= 2;
    let slices: Vec<&'a [u8]> = clean_idx.iter().map(|&i| span_reads[i].subseq).collect();
    let sup = clean_idx.len();
    (slices, sup, clean_med, mad, any_big_op)
}

/// Canonical Tan-Abecasis left-alignment & trimming of `(pos_0based, ref_allele, alt_allele)`
/// within reference sequence `ref_seq` starting no earlier than `min_pos`.
fn normalize_variant(
    ref_seq: &[u8],
    min_pos: u32,
    mut pos: u32,
    mut r_al: Vec<u8>,
    mut a_al: Vec<u8>,
) -> (u32, Vec<u8>, Vec<u8>) {
    // 1. Trim identical suffix bases down to length 1
    while r_al.len() > 1 && a_al.len() > 1 && r_al.last() == a_al.last() {
        r_al.pop();
        a_al.pop();
    }
    // 2. Left-shift while last bases match (or either allele would empty) and pos > min_pos
    loop {
        if r_al.is_empty() || a_al.is_empty() {
            if pos == 0 {
                break;
            }
            pos -= 1;
            let b = ref_seq[pos as usize];
            r_al.insert(0, b);
            a_al.insert(0, b);
        }
        if r_al.len() > 1 && a_al.len() > 1 && r_al.last() == a_al.last() {
            r_al.pop();
            a_al.pop();
            continue;
        }
        if pos > min_pos
            && ((r_al.len() == 1 && a_al.len() > 1 && r_al[0] == *a_al.last().unwrap())
                || (a_al.len() == 1 && r_al.len() > 1 && a_al[0] == *r_al.last().unwrap()))
        {
            r_al.pop();
            a_al.pop();
            pos -= 1;
            let b = ref_seq[pos as usize];
            r_al.insert(0, b);
            a_al.insert(0, b);
            continue;
        }
        break;
    }
    // 3. Trim identical leading prefix bases down to length 1
    let mut lead = 0usize;
    while r_al.len() - lead > 1 && a_al.len() - lead > 1 && r_al[lead] == a_al[lead] {
        lead += 1;
    }
    if lead > 0 {
        pos += lead as u32;
        r_al.drain(0..lead);
        a_al.drain(0..lead);
    }
    (pos, r_al, a_al)
}

/// Stage 4: turn the consensus-to-reference alignment of one haplotype into variants.
///
/// Every `I` and `D` operation is one variant and every run of `X` is one substitution, as in
/// assembly-based callers: the scoring of `consensus_scratch` already decides which gaps belong together.
/// Alleles are left-aligned, but never across the previous variant on the same haplotype, so the
/// records of one haplotype can always be applied together.
fn extract_variants_from_ops(
    ops: &[(u8, usize)],
    cons: &[u8],
    ref_seq: &[u8],
    win_start: u32,
    win_end: u32,
    cfg: &CallConfig,
) -> Vec<HapVariant> {
    let win_ref = &ref_seq[win_start as usize..win_end as usize];
    let edge_guard = 25usize.min(win_ref.len() / 6).max(1);
    let inside = |rs: usize, re: usize| rs >= edge_guard && re + edge_guard <= win_ref.len();

    let inversions = find_short_inversions(ops, cons, win_ref, cfg.min_sv_len);
    let mut out: Vec<HapVariant> = Vec::new();
    for inv in inversions.iter().filter(|v| inside(v.rs, v.re)) {
        out.push(HapVariant {
            pos: win_start + inv.rs as u32 - 1,
            ref_allele: win_ref[inv.rs - 1..inv.re].to_vec(),
            alt_allele: [&win_ref[inv.rs - 1..inv.rs], &cons[inv.qs..inv.qe]].concat(),
            svlen: (inv.re - inv.rs) as isize,
            svtype: "INV",
            is_sv: true,
        });
    }

    // Leftmost anchor the next variant may shift to.
    let mut floor = win_start;
    let (mut r, mut q) = (0usize, 0usize);
    for &(op, len) in ops {
        let (rs, qs) = (r, q);
        if op != b'I' {
            r += len;
        }
        if op != b'D' {
            q += len;
        }
        let is_sv = matches!(op, b'I' | b'D') && len >= cfg.min_sv_len;
        if op == b'='
            || !(is_sv || cfg.emit_nested_small)
            || !inside(rs, r)
            || inversions.iter().any(|v| rs < v.re && r.max(rs + 1) > v.rs)
        {
            continue;
        }
        // Substitutions stand alone; indels carry the reference base before them.
        let first = if matches!(op, b'I' | b'D') { rs - 1 } else { rs };
        let ref_allele = win_ref[first..r].to_vec();
        let alt_allele = [&win_ref[first..rs], &cons[qs..q]].concat();
        let start = win_start + first as u32;
        let (pos, ref_allele, alt_allele) =
            normalize_variant(ref_seq, floor.min(start), start, ref_allele, alt_allele);
        if ref_allele == alt_allele || ref_allele.contains(&b'N') {
            continue;
        }
        let svlen = alt_allele.len() as isize - ref_allele.len() as isize;
        let svtype = match (is_sv, svlen) {
            (_, 0) => "SNP",
            (true, 1..) => "INS",
            (true, _) => "DEL",
            (false, _) => "INDEL",
        };
        floor = pos + (ref_allele.len() as u32 - 1).max(u32::from(svlen > 0));
        out.push(HapVariant { pos, ref_allele, alt_allele, svlen, svtype, is_sv });
    }
    out
}

/// One inverted segment: `ref[rs..re]` is replaced by its reverse complement `cons[qs..qe]`.
struct ShortInversion {
    rs: usize,
    re: usize,
    qs: usize,
    qe: usize,
}

/// Fraction of `a`'s distinct 11-mers also present in `b`.
fn kmer_containment(a: &[u8], b: &[u8]) -> f32 {
    const K: usize = 11;
    if a.len() < K || b.len() < K {
        return 0.0;
    }
    let sb: std::collections::HashSet<&[u8]> = b.windows(K).collect();
    let sa: std::collections::HashSet<&[u8]> = a.windows(K).collect();
    sa.iter().filter(|k| sb.contains(*k)).count() as f32 / sa.len() as f32
}

/// Find short inversions inside one aligned consensus: divergent stretches between `>= 20 bp` exact
/// anchors whose two sides have similar lengths and match each other in reverse-complement, not
/// forward, orientation.
fn find_short_inversions(
    ops: &[(u8, usize)],
    cons: &[u8],
    win_ref: &[u8],
    min_len: usize,
) -> Vec<ShortInversion> {
    const ANCHOR: usize = 20;
    let mut out = Vec::new();
    let mut close = |seg: Option<ShortInversion>| {
        let Some(s) = seg else { return };
        let (lr, lq) = (s.re - s.rs, s.qe - s.qs);
        let (mn, mx) = (lr.min(lq), lr.max(lq));
        if mn < min_len || mn * 10 < mx * 6 {
            return;
        }
        let (rseg, qseg) = (&win_ref[s.rs..s.re], &cons[s.qs..s.qe]);
        let c_rc = kmer_containment(&revcomp_ascii(qseg), rseg);
        if c_rc >= 0.5 && c_rc >= kmer_containment(qseg, rseg) + 0.3 {
            out.push(s);
        }
    };
    let (mut r, mut q) = (0usize, 0usize);
    let mut seg: Option<ShortInversion> = None;
    for &(op, len) in ops {
        if op == b'=' {
            if len >= ANCHOR {
                close(seg.take());
            }
            r += len;
            q += len;
            continue;
        }
        let s = seg.get_or_insert(ShortInversion { rs: r, re: r, qs: q, qe: q });
        if op != b'I' {
            r += len;
        }
        if op != b'D' {
            q += len;
        }
        s.re = r;
        s.qe = q;
    }
    close(seg);
    out
}

/// Fast approximate sequence identity between two variant allele strings (for deciding whether
/// H1 and H2 carry the same homozygous allele vs. two distinct compound-het alleles).
fn allele_similarity(a: &[u8], b: &[u8]) -> f32 {
    if a == b {
        return 1.0;
    }
    let la = a.len();
    let lb = b.len();
    if la == 0 || lb == 0 {
        return 0.0;
    }
    if la <= 12 && lb <= 12 {
        return 0.0;
    }
    // Fast 7-mer multiset Jaccard similarity
    let k = 7usize.min(la).min(lb);
    let mut ka: Vec<u16> = Vec::with_capacity(la - k + 1);
    let mut kb: Vec<u16> = Vec::with_capacity(lb - k + 1);
    let pack = |s: &[u8]| -> Option<u16> {
        let mut v = 0u16;
        for &c in &s[..k] {
            let b = match c {
                b'A' => 0,
                b'C' => 1,
                b'G' => 2,
                b'T' => 3,
                _ => return None,
            };
            v = (v << 2) | b;
        }
        Some(v)
    };
    for i in 0..=la - k {
        if let Some(x) = pack(&a[i..]) {
            ka.push(x);
        }
    }
    for i in 0..=lb - k {
        if let Some(x) = pack(&b[i..]) {
            kb.push(x);
        }
    }
    if ka.is_empty() || kb.is_empty() {
        return 0.0;
    }
    ka.sort_unstable();
    kb.sort_unstable();
    let mut inter = 0usize;
    let mut i = 0usize;
    let mut j = 0usize;
    while i < ka.len() && j < kb.len() {
        if ka[i] == kb[j] {
            inter += 1;
            i += 1;
            j += 1;
        } else if ka[i] < kb[j] {
            i += 1;
        } else {
            j += 1;
        }
    }
    (2 * inter) as f32 / (ka.len() + kb.len()) as f32
}

/// Decide whether haplotype 1 variant `a` and haplotype 2 variant `b` represent the same
/// homozygous allele (`1|1`) vs. distinct multiallelic alleles (`1|0` + `0|1`).
#[allow(clippy::too_many_arguments)]
fn variants_are_same_allele(
    a: &HapVariant,
    b: &HapVariant,
    is_ont: bool,
    sup1: u32,
    med1: i32,
    mad1: i32,
    sup2: u32,
    med2: i32,
    mad2: i32,
) -> bool {
    if a.svtype != b.svtype {
        return false;
    }
    if a.pos == b.pos && a.ref_allele == b.ref_allele && a.alt_allele == b.alt_allele {
        return true;
    }
    if !a.is_sv || !b.is_sv {
        return false;
    }
    if a.svtype == "INV" {
        return a.pos.abs_diff(b.pos) <= 50 && a.svlen.abs_diff(b.svlen) <= 50;
    }
    let la = a.svlen.unsigned_abs();
    let lb = b.svlen.unsigned_abs();
    let ldiff = la.abs_diff(lb);
    let lmax = la.max(lb);
    let med_gap = (med1 - med2).abs();
    let max_mad = mad1.max(mad2);

    if !is_ont {
        // HiFi POA consensus is Q45-Q50 exact: preserve genuine compound-het alleles (1|0 + 0|1)
        // when both haplotypes have strong read support, while collapsing 1-2 bp homopolymer
        // jitter in low-depth (<= 4 read) split clusters of a true homozygous 1|1 SV.
        if sup1.min(sup2) <= 4
            && a.pos.abs_diff(b.pos) <= 5
            && lmax >= 100
            && ldiff <= 2
            && med_gap <= 2
        {
            let sim = if a.svlen > 0 {
                allele_similarity(&a.alt_allele, &b.alt_allele)
            } else {
                allele_similarity(&a.ref_allele, &b.ref_allele)
            };
            return sim >= 0.985;
        }
        return false;
    }

    // ONT: NEVER collapse two haplotypes whose spanning read length distributions are
    // statistically separated (e.g. compound-het +1928 vs +1951 or +163 vs +174)!
    if sup1.min(sup2) >= 4 && med_gap >= 6 && med_gap >= 3 * max_mad.max(2) {
        return false;
    }
    if a.pos.abs_diff(b.pos) > 25 {
        return false;
    }
    let len_tol = (lmax * 5 / 1000).max(3).min(10);
    if ldiff > len_tol {
        return false;
    }
    let sim = if a.svlen > 0 {
        allele_similarity(&a.alt_allele, &b.alt_allele)
    } else {
        allele_similarity(&a.ref_allele, &b.ref_allele)
    };
    sim >= 0.94
}

/// Summarize up to 2 most frequent TagAlign `ph:Z:` haplotypes among a set of spanning reads.
fn summarize_ph_haps(indices: &[usize], span_reads: &[SpanRead<'_>]) -> String {
    let mut counts: HashMap<&str, u32> = HashMap::new();
    for &i in indices {
        if let Some(h) = span_reads[i].ph_hap {
            *counts.entry(h).or_insert(0) += 1;
        }
    }
    if counts.is_empty() {
        return ".".to_string();
    }
    let mut items: Vec<(&str, u32)> = counts.into_iter().collect();
    items.sort_unstable_by(|a, b| b.1.cmp(&a.1).then_with(|| a.0.cmp(b.0)));
    items.truncate(2);
    items
        .into_iter()
        .map(|(h, c)| format!("{}:{}", h, c))
        .collect::<Vec<_>>()
        .join(",")
}

/// Build a classified `CalledVariant` from a `HapVariant` and genotype evidence.
fn make_called_variant(
    tid: i32,
    chrom: &str,
    ref_seq: &[u8],
    v: &HapVariant,
    gt: &'static str,
    dp: u32,
    ad_ref: u32,
    ad_alt: u32,
    hap_support: (u32, u32),
    ps: Option<u32>,
    phase_method: &'static str,
    ph_haps: String,
    cfg: &CallConfig,
) -> CalledVariant {
    let ann: SvAnnotation = if !v.is_sv {
        SvAnnotation {
            class: SvClass::Complex,
            motif: None,
            copy_delta: None,
            flank_sim: None,
        }
    } else if v.svtype == "INV" {
        SvAnnotation {
            class: SvClass::Inv,
            motif: None,
            copy_delta: None,
            flank_sim: None,
        }
    } else if v.svlen > 0 && v.alt_allele.len() > 1 {
        classify_insertion(ref_seq, v.pos as usize, &v.alt_allele[1..])
    } else if v.svlen < 0 && v.ref_allele.len() > 1 {
        classify_deletion(&v.ref_allele[1..])
    } else {
        SvAnnotation {
            class: SvClass::Complex,
            motif: None,
            copy_delta: None,
            flank_sim: None,
        }
    };

    let abs_len = v.svlen.unsigned_abs();
    // Large insertions (>= 500 bp) suffer geometric spanning-read depletion `(L - S)/L` relative to
    // reference reads, so allow lower spanning VAF (7%) and 2 spanning reads for >= 1.5 kb events.
    let min_req = if dp <= 8 || (abs_len >= 1500 && dp >= 4) {
        cfg.min_support.min(2)
    } else {
        cfg.min_support
    };
    let min_vaf_pct = if abs_len >= 500 {
        7u32
    } else if matches!(cfg.preset, Preset::Ont) {
        10u32
    } else {
        12u32
    };
    let pass = ad_alt >= min_req && ad_alt.saturating_mul(100) >= dp.saturating_mul(min_vaf_pct);
    let filter = if pass { "PASS" } else { "LowSupport" };

    // Principled Phred-scaled QUAL / GQ from read support and allele fraction
    let vaf = ad_alt as f64 / dp.max(1) as f64;
    let gq = ((ad_alt as f64 * 4.5 * vaf.clamp(0.15, 1.0)).round() as u32).clamp(3, 60);
    let qual = (ad_alt * 6).clamp(5, 99);

    let end = (v.pos as usize + v.ref_allele.len()).min(ref_seq.len()) as u32;
    CalledVariant {
        tid,
        chrom: chrom.to_string(),
        pos: v.pos,
        ref_allele: v.ref_allele.clone(),
        alt_allele: v.alt_allele.clone(),
        qual,
        filter,
        svtype: v.svtype,
        svlen: v.svlen,
        end,
        svclass: ann.class,
        motif: ann.motif,
        copy_delta: ann.copy_delta,
        flank_sim: ann.flank_sim,
        gt,
        gq,
        dp,
        ad_ref,
        ad_alt,
        ps,
        hap_support,
        phase_method,
        ph_haps,
        mate_chrom: None,
        mate_pos: None,
        reads: Vec::new(),
        phase_reads: Vec::new(),
    }
}

/// Optional per-stage nanosecond profiler enabled only when `TAGALIGN_PROFILE=1`.
#[derive(Default)]
struct CallProfile {
    enabled: bool,
    span_ns: std::sync::atomic::AtomicU64,
    part_ns: std::sync::atomic::AtomicU64,
    poa_ns: std::sync::atomic::AtomicU64,
    gotoh_ns: std::sync::atomic::AtomicU64,
    poa_calls: std::sync::atomic::AtomicU64,
    poa_reads: std::sync::atomic::AtomicU64,
}

/// Process a single candidate window on one contig: extract spanning reads, phase into diploid
/// haplotypes, polish POA consensuses, decompose variants via two-piece Gotoh, and classify.
#[allow(clippy::too_many_arguments)]
fn call_single_window(
    tid: i32,
    chrom: &str,
    win: &CandidateWindow,
    records: &[&BamRecord],
    prefix_max_end: &[u32],
    ref_seq: &[u8],
    cfg: &CallConfig,
    dp_scratch: &mut DpScratch,
    ops_buf: &mut Vec<(u8, usize)>,
    prof: &CallProfile,
) -> Vec<CalledVariant> {
    use std::sync::atomic::Ordering::Relaxed;
    let t_s0 = if prof.enabled { Some(Instant::now()) } else { None };
    let is_ont = matches!(cfg.preset, Preset::Ont);
    let chrom_len = ref_seq.len() as u32;
    let eff_min_mq = if win.low_mapq_fallback { 1 } else { cfg.min_mapq };

    // Collect reads strictly spanning [w_s, w_e]; if too sparse, tighten flanks once
    let mut w_s = win.win_start;
    let mut w_e = win.win_end;
    let mut span_reads: Vec<SpanRead<'_>> = Vec::new();
    let mut dense_buf: Vec<(u32, u32)> = Vec::new();

    for attempt in 0..2 {
        if attempt == 1 {
            w_s = win.core_start.saturating_sub(150);
            w_e = win.core_end.saturating_add(150).min(chrom_len);
        }
        span_reads.clear();
        if w_e <= w_s {
            return Vec::new();
        }
        let win_ref_len = (w_e - w_s) as usize;
        // Binary search: first record whose prefix_max_end >= w_e, up to first record with pos > w_s
        let lo = prefix_max_end.partition_point(|&me| me < w_e);
        let hi = records.partition_point(|r| r.pos <= w_s);
        for ri in lo..hi {
            let rec = records[ri];
            if rec.ref_end < w_e
                || rec.is_supplementary()
                || rec.is_secondary()
                || rec.mapq < eff_min_mq
                || rec.seq.is_empty()
            {
                continue;
            }
            let q0 = ref_to_query_pos(&rec.cigar, rec.pos, w_s);
            let q1 = ref_to_query_pos(&rec.cigar, rec.pos, w_e);
            if q1 < q0 || q1 > rec.seq.len() {
                continue;
            }
            let sublen = q1 - q0;
            if sublen > win_ref_len + 60_000 {
                continue;
            }
            let dl = sublen as i32 - win_ref_len as i32;
            let mut has_big = read_has_big_indel_in_window(
                rec,
                w_s,
                w_e,
                cfg.min_sv_len.saturating_sub(15).max(25) as u32,
            );
            if !has_big && matches!(cfg.preset, Preset::Hifi) {
                dense_buf.clear();
                dense_edit_intervals(rec, ref_seq, w_s, w_e, &mut dense_buf);
                has_big = !dense_buf.is_empty();
            }
            span_reads.push(SpanRead {
                rec_idx: ri,
                subseq: &rec.seq[q0..q1],
                delta_len: dl,
                hp_tag: if cfg.ignore_hp { None } else { rec.hp_tag },
                ph_hap: rec.ph_sample_hap(),
                has_big_indel_op: has_big,
            });
        }
        if span_reads.len() >= cfg.min_support as usize {
            break;
        }
    }

    let dp = span_reads.len() as u32;
    if dp < cfg.min_support.min(2) {
        return Vec::new();
    }

    // Deterministic stride downsampling for ultra-deep (>60x) repeat pileups
    if span_reads.len() > MAX_SPAN_READS {
        let step = span_reads.len() as f64 / MAX_SPAN_READS as f64;
        let mut sub = Vec::with_capacity(MAX_SPAN_READS);
        for k in 0..MAX_SPAN_READS {
            let idx = ((k as f64) * step) as usize;
            if idx < span_reads.len() {
                sub.push(span_reads[idx].clone());
            }
        }
        span_reads = sub;
    }

    if let Some(t) = t_s0 {
        prof.span_ns.fetch_add(t.elapsed().as_nanos() as u64, Relaxed);
    }

    let eff_win = CandidateWindow {
        core_start: win.core_start,
        core_end: win.core_end,
        win_start: w_s,
        win_end: w_e,
        own_start: win.own_start.max(w_s),
        own_end: win.own_end.min(w_e),
        signal_reads: win.signal_reads,
        low_mapq_fallback: win.low_mapq_fallback,
    };

    let t_p0 = if prof.enabled { Some(Instant::now()) } else { None };
    let (h1_idx, h2_opt, phase_method) =
        partition_reads_diploid(&span_reads, records, ref_seq, &eff_win, is_ont);
    if let Some(t) = t_p0 {
        prof.part_ns.fetch_add(t.elapsed().as_nanos() as u64, Relaxed);
    }

    let win_ref = &ref_seq[w_s as usize..w_e as usize];
    let dp_eff = span_reads.len() as u32;
    let ps = Some(w_s + 1);
    let own_s = eff_win.own_start;
    let own_e = eff_win.own_end;

    // Helper: run POA + Gotoh + variant extraction on one haplotype cluster
    let call_hap = |idx: &[usize],
                        dp_s: &mut DpScratch,
                        ops: &mut Vec<(u8, usize)>|
     -> (Vec<HapVariant>, u32, i32, i32) {
        let (slices, sup, med_dl, mad_dl, any_big_op) = clean_cluster(idx, &span_reads, is_ont);
        if slices.is_empty() {
            return (Vec::new(), 0, 0, 0);
        }
        // Fast reference shortcut: if haplotype matches reference length closely and has no big
        // balanced indel ops, skip POA/Gotoh completely unless `--emit-nested-small` is requested
        if !cfg.emit_nested_small && med_dl.abs() < 12 && !any_big_op {
            return (Vec::new(), sup as u32, med_dl, mad_dl);
        }
        let t_poa0 = if prof.enabled { Some(Instant::now()) } else { None };
        let cons = poa_consensus(&slices);
        if let Some(t) = t_poa0 {
            prof.poa_ns.fetch_add(t.elapsed().as_nanos() as u64, Relaxed);
            prof.poa_calls.fetch_add(1, Relaxed);
            prof.poa_reads.fetch_add(slices.len().min(16) as u64, Relaxed);
        }
        if cons.is_empty() {
            return (Vec::new(), sup as u32, med_dl, mad_dl);
        }
        let t_g0 = if prof.enabled { Some(Instant::now()) } else { None };
        align_consensus_to_ref(&cons, win_ref, dp_s, ops);
        if let Some(t) = t_g0 {
            prof.gotoh_ns.fetch_add(t.elapsed().as_nanos() as u64, Relaxed);
        }
        let mut vars = extract_variants_from_ops(ops, &cons, ref_seq, w_s, w_e, cfg);
        // Retain only variants inside this window's non-overlapping ownership zone so adjacent
        // independent windows with overlapping ±400 bp context flanks never double-emit
        vars.retain(|v| v.pos >= own_s && v.pos < own_e);
        (vars, sup as u32, med_dl, mad_dl)
    };

    let mut out = Vec::new();
    match h2_opt {
        None => {
            // Unimodal homozygous locus
            let (v1, sup1, _, _) = call_hap(&h1_idx, dp_scratch, ops_buf);
            let ph_str = summarize_ph_haps(&h1_idx, &span_reads);
            for v in &v1 {
                out.push(make_called_variant(
                    tid,
                    chrom,
                    ref_seq,
                    v,
                    "1|1",
                    dp_eff,
                    dp_eff.saturating_sub(sup1),
                    sup1,
                    (sup1, 0),
                    ps,
                    phase_method,
                    ph_str.clone(),
                    cfg,
                ));
            }
        }
        Some(h2_idx) => {
            let (v1, sup1, med1, mad1) = call_hap(&h1_idx, dp_scratch, ops_buf);
            let (v2, sup2, med2, mad2) = call_hap(&h2_idx, dp_scratch, ops_buf);
            let ph1 = summarize_ph_haps(&h1_idx, &span_reads);
            let ph2 = summarize_ph_haps(&h2_idx, &span_reads);
            let ph_both = if ph1 == ph2 {
                ph1.clone()
            } else {
                format!("{}|{}", ph1, ph2)
            };

            let reads = |alt_on_h1: bool| -> Vec<(u32, bool)> {
                let h1 = h1_idx.iter().map(|&i| (i, alt_on_h1));
                let h2 = h2_idx.iter().map(|&i| (i, !alt_on_h1));
                h1.chain(h2).map(|(i, alt)| (span_reads[i].rec_idx as u32, alt)).collect()
            };

            let mut matched_v2 = vec![false; v2.len()];
            for a in &v1 {
                let mut match_j = None;
                for (j, b) in v2.iter().enumerate() {
                    if !matched_v2[j]
                        && variants_are_same_allele(a, b, is_ont, sup1, med1, mad1, sup2, med2, mad2)
                    {
                        match_j = Some(j);
                        break;
                    }
                }
                if let Some(j) = match_j {
                    matched_v2[j] = true;
                    // Pick the better-supported haplotype's exact representation
                    let chosen = if sup1 >= sup2 { a } else { &v2[j] };
                    let alt_sup = sup1 + sup2;
                    out.push(make_called_variant(
                        tid,
                        chrom,
                        ref_seq,
                        chosen,
                        "1|1",
                        dp_eff,
                        dp_eff.saturating_sub(alt_sup),
                        alt_sup,
                        (sup1, sup2),
                        ps,
                        phase_method,
                        ph_both.clone(),
                        cfg,
                    ));
                } else {
                    let call = make_called_variant(
                        tid,
                        chrom,
                        ref_seq,
                        a,
                        "1|0",
                        dp_eff,
                        sup2,
                        sup1,
                        (sup1, 0),
                        ps,
                        phase_method,
                        ph1.clone(),
                        cfg,
                    );
                    out.push(CalledVariant { reads: reads(true), ..call });
                }
            }
            for (j, b) in v2.iter().enumerate() {
                if !matched_v2[j] {
                    let call = make_called_variant(
                        tid,
                        chrom,
                        ref_seq,
                        b,
                        "0|1",
                        dp_eff,
                        sup1,
                        sup2,
                        (0, sup2),
                        ps,
                        phase_method,
                        ph2.clone(),
                        cfg,
                    );
                    out.push(CalledVariant { reads: reads(false), ..call });
                }
            }
        }
    }

    out
}

/// VCF ID of the `idx`-th record; unique across all contigs of one run.
fn variant_id(idx: usize, v: &CalledVariant) -> String {
    format!("TagAlign.{}.{}", v.svtype, idx + 1)
}

fn write_phase_reads_file(path: &Path, variants: &[CalledVariant]) -> io::Result<()> {
    write_phase_reads(BufWriter::new(File::create(path)?), variants)
}

/// Write which side each read supports at every phased heterozygous SV, one read per line, so SVs
/// and small variants can be phased together.
fn write_phase_reads<W: Write>(mut w: W, variants: &[CalledVariant]) -> io::Result<()> {
    writeln!(w, "#CHROM\tPOS\tID\tREAD\tALT")?;
    for (idx, v) in variants.iter().enumerate() {
        for (read, alt) in &v.phase_reads {
            let id = variant_id(idx, v);
            writeln!(w, "{}\t{}\t{}\t{}\t{}", v.chrom, v.pos + 1, id, read, u8::from(*alt))?;
        }
    }
    w.flush()
}

const VCF_FIELDS: &str = r#"##ALT=<ID=INV,Description="Inversion">
##ALT=<ID=DEL,Description="Large deletion">
##ALT=<ID=INS,Description="Large insertion">
##ALT=<ID=BND,Description="Inter-chromosomal translocation breakend">
##FILTER=<ID=PASS,Description="All filters passed">
##FILTER=<ID=LowSupport,Description="Haplotype read support or VAF below threshold">
##FILTER=<ID=LowQual,Description="SNP or indel quality below 3">
##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type of structural or nested variant">
##INFO=<ID=SVLEN,Number=1,Type=Integer,Description="Difference in length between ALT and REF alleles">
##INFO=<ID=END,Number=1,Type=Integer,Description="End position of the variant">
##INFO=<ID=MATECHROM,Number=1,Type=String,Description="Partner chromosome for inter-chromosomal BND breakend">
##INFO=<ID=MATEPOS,Number=1,Type=Integer,Description="1-based partner breakpoint coordinate for inter-chromosomal BND">
##INFO=<ID=SVCLASS,Number=1,Type=String,Description="Biological subclass (STR_EXP, STR_CON, VNTR_EXP, VNTR_CON, DUP_TANDEM, NOVEL_INS, DEL, INV, SPLIT_DEL, BND, COMPLEX)">
##INFO=<ID=DUP_ORIGIN,Number=1,Type=String,Description="Origin flank of local tandem duplication (LEFT or RIGHT)">
##INFO=<ID=MOTIF,Number=1,Type=String,Description="Consensus repeat motif for STR/VNTR variants">
##INFO=<ID=COPY_DELTA,Number=1,Type=Float,Description="Estimated repeat copy number change">
##INFO=<ID=FLANK_SIM,Number=1,Type=Float,Description="11-mer containment similarity to flanking reference for DUP_TANDEM">
##INFO=<ID=HAP_SUPPORT,Number=2,Type=Integer,Description="Supporting reads on H1 and H2">
##INFO=<ID=PHASE_METHOD,Number=1,Type=String,Description="Local diploid phasing method (HP_TAG, SNP_PHASE, BIMODAL_DL, PH_HAP, HOM_UNIMODAL, SPLIT_READ)">
##INFO=<ID=PH_HAPS,Number=.,Type=String,Description="Top TagAlign native pangenome haplotypes (ph:Z:) supporting this allele">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype, phased where written with |">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Spanning read depth">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Reference and alternate haplotype read depths">
##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Phase set: calls that share a value are phased together by reads">
"#;

/// Header of the VCF; `nets` names the networks when SNPs and indels were called.
fn vcf_header(
    contigs: &[ContigMeta],
    sample_name: &str,
    nets: Option<&nets::Nets>,
    copies: Option<&xy::CopyRule>,
) -> String {
    let version = env!("TAGALIGN_VERSION");
    let mut h = format!("##fileformat=VCFv4.2\n##source=TagAlign-call-v{version}\n");
    if let Some(n) = nets {
        let [column, reads] = &n.names;
        h.push_str(&format!(
            "##tagalignModel={column}\n##tagalignModel2D={reads},alpha={}\n",
            n.reads_weight
        ));
    }
    if let Some(sex) = copies.and_then(|rule| rule.sex) {
        h.push_str(&format!("##tagalignSex={}\n", sex.as_str()));
    }
    for c in contigs {
        h.push_str(&format!("##contig=<ID={},length={}>\n", c.name, c.len));
    }
    h.push_str(VCF_FIELDS);
    h.push_str(&copies.map_or(String::new(), |rule| rule.header_fields()));
    h.push_str("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t");
    h.push_str(sample_name);
    h.push('\n');
    h
}

/// The VCF line of SV number `idx`.
fn vcf_record(idx: usize, v: &CalledVariant) -> String {
    let mut info = if v.svtype == "BND" {
        let mc = v.mate_chrom.as_deref().unwrap_or(".");
        let mp = v.mate_pos.map(|p| p + 1).unwrap_or(1);
        format!(
            "SVTYPE=BND;MATECHROM={};MATEPOS={};SVCLASS={};HAP_SUPPORT={},{};PHASE_METHOD={};PH_HAPS={}",
            mc,
            mp,
            v.svclass.as_str(),
            v.hap_support.0,
            v.hap_support.1,
            v.phase_method,
            v.ph_haps
        )
    } else {
        format!(
            "SVTYPE={};SVLEN={};END={};SVCLASS={};HAP_SUPPORT={},{};PHASE_METHOD={};PH_HAPS={}",
            v.svtype,
            v.svlen,
            v.end,
            v.svclass.as_str(),
            v.hap_support.0,
            v.hap_support.1,
            v.phase_method,
            v.ph_haps
        )
    };
    if let Some(orig) = v.svclass.dup_origin() {
        info.push_str(";DUP_ORIGIN=");
        info.push_str(orig);
    }
    if let Some(ref m) = v.motif {
        info.push_str(";MOTIF=");
        info.push_str(m);
    }
    if let Some(cd) = v.copy_delta {
        info.push_str(&format!(";COPY_DELTA={:.2}", cd));
    }
    if let Some(fs) = v.flank_sim {
        info.push_str(&format!(";FLANK_SIM={:.3}", fs));
    }

    let (ref_s, alt_s) = v.allele_text();
    let (fmt, sample_col) = if let Some(ps) = v.ps {
        (
            "GT:GQ:DP:AD:PS",
            format!("{}:{}:{}:{},{}:{}", v.gt, v.gq, v.dp, v.ad_ref, v.ad_alt, ps),
        )
    } else {
        (
            "GT:GQ:DP:AD",
            format!("{}:{}:{}:{},{}", v.gt, v.gq, v.dp, v.ad_ref, v.ad_alt),
        )
    };

    format!(
        "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\n",
        v.chrom,
        v.pos + 1,
        variant_id(idx, v),
        ref_s,
        alt_s,
        v.qual,
        v.filter,
        info,
        fmt,
        sample_col
    )
}

/// Call all POA diploid SVs + split-read INV/DEL/INS/BND on one prepared contig.
#[allow(clippy::too_many_arguments)]
fn call_contig_prepared(
    tid: i32,
    chrom: &str,
    c_recs: &[&BamRecord],
    prefix_max_end: &[u32],
    windows: &[CandidateWindow],
    ref_seq: &[u8],
    cfg: &CallConfig,
    pool: &rayon::ThreadPool,
    prof: &CallProfile,
) -> Vec<CalledVariant> {
    // Parallel diploid POA + Gotoh calling across all windows on this contig
    let mut window_vars: Vec<Vec<CalledVariant>> = pool.install(|| {
        windows
            .par_iter()
            .map_init(
                || (consensus_scratch(), Vec::<(u8, usize)>::with_capacity(256)),
                |(dp, ops), win| {
                    call_single_window(
                        tid,
                        chrom,
                        win,
                        c_recs,
                        prefix_max_end,
                        ref_seq,
                        cfg,
                        dp,
                        ops,
                        prof,
                    )
                },
            )
            .collect()
    });
    link_windows(&mut window_vars);
    let mut contig_vars: Vec<CalledVariant> = window_vars.into_iter().flatten().collect();
    for v in &mut contig_vars {
        let reads = std::mem::take(&mut v.reads);
        if cfg.phase_reads_path.is_some() {
            v.phase_reads =
                reads.iter().map(|&(r, alt)| (c_recs[r as usize].qname.clone(), alt)).collect();
        }
    }

    // Stage 5: Split-read inversions (`INV`), unspanned deletions (`SPLIT_DEL`), split insertions (`INS`), and inter-chrom `BND`
    let split_svs = detect_split_read_svs(c_recs, chrom, cfg.min_mapq, cfg.min_support);
    for sv in split_svs {
        if let Some(ref reg) = cfg.region {
            if sv.end < reg.start || sv.start >= reg.end {
                continue;
            }
        }
        // Skip split-read DEL/INS/INV if already resolved by spanned diploid POA consensus
        if sv.svtype == "INV" {
            let already_called = contig_vars.iter().any(|v| {
                v.svtype == "INV"
                    && v.pos.abs_diff(sv.start) <= 250
                    && v.end.abs_diff(sv.end) <= 250
            });
            if already_called {
                continue;
            }
        } else if sv.svtype == "DEL" {
            let already_called = contig_vars.iter().any(|v| {
                v.svtype == "DEL"
                    && v.pos <= sv.end
                    && v.end >= sv.start
                    && (v.svlen.unsigned_abs() as u32) * 2 >= sv.end - sv.start
            });
            if already_called {
                continue;
            }
        } else if sv.svtype == "DUP" {
            let already_called = contig_vars.iter().any(|v| {
                v.svtype == "INS"
                    && v.pos.saturating_add(600) >= sv.start
                    && v.pos <= sv.end.saturating_add(600)
                    && (v.svlen.unsigned_abs() as u32) * 2 >= sv.end - sv.start
            });
            if already_called {
                continue;
            }
        } else if sv.svtype == "INS" {
            let already_called = contig_vars
                .iter()
                .any(|v| v.svtype == "INS" && v.pos.abs_diff(sv.start) <= 600);
            if already_called {
                continue;
            }
        }
        let span = sv.end.saturating_sub(sv.start);
        let anchor_pos = if sv.svtype == "BND" {
            sv.start.min((ref_seq.len() - 1) as u32)
        } else {
            sv.start.saturating_sub(1).min((ref_seq.len() - 1) as u32)
        };
        let mut svclass = sv.class;
        let mut svtype = sv.svtype;
        let mut motif = None;
        let mut copy_delta = None;
        let mut flank_sim = None;
        let (ref_al, alt_al, svlen, end_coord) = if sv.svtype == "BND" {
            let ref_b = ref_seq[anchor_pos as usize];
            let t = ref_b as char;
            let mc = sv.mate_chrom.as_deref().unwrap_or(".");
            let mp1 = sv.mate_pos.map(|p| p + 1).unwrap_or(1);
            let (join_after_t, mate_right_piece) = sv.bnd_orient.unwrap_or((true, true));
            let alt_str = match (join_after_t, mate_right_piece) {
                (true, true) => format!("{}[{}:{}[", t, mc, mp1),
                (true, false) => format!("{}]{}:{}]", t, mc, mp1),
                (false, true) => format!("[{}:{}[{}", mc, mp1, t),
                (false, false) => format!("]{}:{}]{}", mc, mp1, t),
            };
            (
                vec![ref_b],
                alt_str.into_bytes(),
                0isize,
                (anchor_pos + 1).min(ref_seq.len() as u32),
            )
        } else if sv.svtype == "INV" {
            (
                vec![ref_seq[anchor_pos as usize]],
                b"<INV>".to_vec(),
                span as isize,
                sv.end.min(ref_seq.len() as u32),
            )
        } else if sv.svtype == "DUP" {
            // Written as an insertion of the extra copy before the first one, which is how
            // assembly-based callsets represent it.
            svtype = "INS";
            copy_delta = Some(1.0);
            let first = anchor_pos as usize;
            (
                vec![ref_seq[first]],
                ref_seq[first..(sv.end as usize).min(ref_seq.len())].to_vec(),
                span as isize,
                anchor_pos + 1,
            )
        } else if sv.svtype == "INS" {
            if let Some(ref seq) = sv.ins_seq {
                let ann = classify_insertion(ref_seq, anchor_pos as usize, seq);
                svclass = ann.class;
                motif = ann.motif;
                copy_delta = ann.copy_delta;
                flank_sim = ann.flank_sim;
                let mut alt = Vec::with_capacity(1 + seq.len());
                alt.push(ref_seq[anchor_pos as usize]);
                alt.extend_from_slice(seq);
                (
                    vec![ref_seq[anchor_pos as usize]],
                    alt,
                    seq.len() as isize,
                    (anchor_pos + 1).min(ref_seq.len() as u32),
                )
            } else {
                (
                    vec![ref_seq[anchor_pos as usize]],
                    b"<INS>".to_vec(),
                    span as isize,
                    (anchor_pos + 1).min(ref_seq.len() as u32),
                )
            }
        } else if span <= 25_000 && (sv.end as usize) <= ref_seq.len() {
            (
                ref_seq[anchor_pos as usize..sv.end as usize].to_vec(),
                vec![ref_seq[anchor_pos as usize]],
                -(span as isize),
                sv.end.min(ref_seq.len() as u32),
            )
        } else {
            (
                vec![ref_seq[anchor_pos as usize]],
                b"<DEL>".to_vec(),
                -(span as isize),
                sv.end.min(ref_seq.len() as u32),
            )
        };
        let vaf = sv.support as f64 / sv.total_depth.max(1) as f64;
        let gt = if vaf >= 0.78 { "1/1" } else { "0/1" };
        let gq = ((sv.support as f64 * 4.5 * vaf.clamp(0.15, 1.0)).round() as u32).clamp(3, 60);
        contig_vars.push(CalledVariant {
            tid,
            chrom: chrom.to_string(),
            pos: anchor_pos,
            ref_allele: ref_al,
            alt_allele: alt_al,
            qual: (sv.support * 6).clamp(5, 99),
            filter: "PASS",
            svtype,
            svlen,
            end: end_coord,
            svclass,
            motif,
            copy_delta,
            flank_sim,
            gt,
            gq,
            dp: sv.total_depth,
            ad_ref: sv.total_depth.saturating_sub(sv.support),
            ad_alt: sv.support,
            ps: None,
            hap_support: (sv.support, 0),
            phase_method: "SPLIT_READ",
            ph_haps: ".".to_string(),
            mate_chrom: sv.mate_chrom,
            mate_pos: sv.mate_pos,
            reads: Vec::new(),
            phase_reads: Vec::new(),
        });
    }
    contig_vars
}

/// Call structural variants, STRs/VNTRs, duplications and inversions, sorted and without
/// duplicates.
fn call_svs(
    cfg: &CallConfig,
    ref_seqs: &HashMap<String, Vec<u8>>,
) -> io::Result<Vec<CalledVariant>> {
    let t0 = Instant::now();
    let load_min_mq = cfg.min_mapq.min(1);
    let tr_map = if let Some(ref bed) = cfg.tandem_repeats_bed {
        Some(load_bed_intervals(bed)?)
    } else {
        None
    };

    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(cfg.threads.max(1))
        .build()
        .map_err(|e| io::Error::new(io::ErrorKind::Other, format!("rayon init failed: {}", e)))?;

    let mut all_variants: Vec<CalledVariant> = Vec::new();
    let mut total_windows = 0usize;
    let mut total_records = 0usize;
    let prof = CallProfile {
        enabled: std::env::var_os("TAGALIGN_PROFILE").is_some(),
        ..Default::default()
    };
    let mut t_bam = 0.0f64;
    let mut t_disc_s = 0.0f64;
    let mut t_call_wall_s = 0.0f64;

    // Fast single-pass streaming whole-genome path: for coordinate-sorted BAM/SAM without
    // `--region`, stream contigs directly from parallel `bgzip -d -c` (C zlib/libdeflate) into a
    // bounded 1-contig channel, overlapping fast BGZF decoding with `rayon` POA calling while
    // keeping peak RAM bounded to at most 2 contigs (~10 GB on 50x WGS vs ~80 GB full load!).
    let sorted_hdr = if cfg.region.is_none() {
        read_bam_header_info(&cfg.bam_path).ok()
    } else {
        None
    };

    if let Some((cs, true)) = sorted_hdr {
        let (tx, rx) = std::sync::mpsc::sync_channel::<io::Result<(i32, Vec<BamRecord>, f64)>>(1);
        let mut first_err: Option<io::Error> = None;

        std::thread::scope(|s| {
            let cs_ref = &cs;
            let ref_seqs_ref = ref_seqs;
            let tx_p = tx.clone();
            s.spawn(move || {
                let mut cur_tid: Option<i32> = None;
                let mut cur_has_ref = false;
                let mut cur_recs: Vec<BamRecord> = Vec::new();
                let mut t_chunk0 = Instant::now();
                let mut chan_closed = false;

                let stream_res = stream_alignments(
                    &cfg.bam_path,
                    None,
                    PHASE_FLANK_BP,
                    load_min_mq,
                    false,
                    |_hdr_cs, rec| {
                        if chan_closed {
                            return Ok(());
                        }
                        if cur_tid != Some(rec.ref_id) {
                            if let Some(prev_tid) = cur_tid {
                                if !cur_recs.is_empty() {
                                    let load_s = t_chunk0.elapsed().as_secs_f64();
                                    let batch = std::mem::take(&mut cur_recs);
                                    if tx_p.send(Ok((prev_tid, batch, load_s))).is_err() {
                                        chan_closed = true;
                                        return Ok(());
                                    }
                                }
                            }
                            t_chunk0 = Instant::now();
                            cur_tid = Some(rec.ref_id);
                            let tid_u = rec.ref_id as usize;
                            if tid_u < cs_ref.len() {
                                let cname = &cs_ref[tid_u].name;
                                cur_has_ref = ref_seqs_ref.contains_key(cname);
                                if !cur_has_ref {
                                    eprintln!(
                                        "[tagalign call] warning: contig '{}' missing from reference FASTA; skipping",
                                        cname
                                    );
                                }
                            } else {
                                cur_has_ref = false;
                            }
                        }
                        if cur_has_ref {
                            cur_recs.push(rec);
                        }
                        Ok(())
                    },
                );

                if let Err(e) = stream_res {
                    let _ = tx_p.send(Err(e));
                } else if !chan_closed {
                    if let Some(prev_tid) = cur_tid {
                        if !cur_recs.is_empty() {
                            let load_s = t_chunk0.elapsed().as_secs_f64();
                            let _ = tx_p.send(Ok((prev_tid, cur_recs, load_s)));
                        }
                    }
                }
            });
            drop(tx);

            for msg in rx {
                match msg {
                    Ok((tid, mut recs, load_s)) => {
                        t_bam += load_s;
                        total_records += recs.len();
                        stitch_split_reads(&mut recs, cfg.min_mapq);
                        recs.sort_by_key(|r| r.pos);
                        let mut prefix_max_end = Vec::with_capacity(recs.len());
                        let mut cur_max = 0u32;
                        for r in &recs {
                            cur_max = cur_max.max(r.ref_end);
                            prefix_max_end.push(cur_max);
                        }
                        let contig = &cs[tid as usize];
                        let ref_seq = &ref_seqs[&contig.name];
                        let tr_slice = tr_map
                            .as_ref()
                            .and_then(|m| m.get(&contig.name))
                            .map(|v| v.as_slice());
                        let rec_refs: Vec<&BamRecord> = recs.iter().collect();
                        let td0 = Instant::now();
                        let windows =
                            discover_windows(&rec_refs, ref_seq, ref_seq.len() as u32, tr_slice, cfg);
                        t_disc_s += td0.elapsed().as_secs_f64();
                        total_windows += windows.len();

                        let tc0 = Instant::now();
                        let contig_vars = call_contig_prepared(
                            tid,
                            &contig.name,
                            &rec_refs,
                            &prefix_max_end,
                            &windows,
                            ref_seq,
                            cfg,
                            &pool,
                            &prof,
                        );
                        t_call_wall_s += tc0.elapsed().as_secs_f64();
                        all_variants.extend(contig_vars);
                        // `recs` is dropped immediately here, keeping peak RAM bounded to <= 2 contigs!
                    }
                    Err(e) => {
                        if first_err.is_none() {
                            first_err = Some(e);
                        }
                    }
                }
            }
        });
        if let Some(e) = first_err {
            return Err(e);
        }
    } else {
        // Region query or unsorted BAM/SAM: single-pass loader (uses .bai seek when region is set)
        let tl0 = Instant::now();
        let (cs, mut records) =
            load_alignments(&cfg.bam_path, cfg.region.as_ref(), PHASE_FLANK_BP, load_min_mq)?;
        t_bam = tl0.elapsed().as_secs_f64();
        total_records = records.len();

        stitch_split_reads(&mut records, cfg.min_mapq);
        records.sort_by_key(|r| (r.ref_id, r.pos));
        let mut per_tid: HashMap<i32, Vec<&BamRecord>> = HashMap::new();
        for rec in &records {
            per_tid.entry(rec.ref_id).or_default().push(rec);
        }

        for (tid_usize, contig) in cs.iter().enumerate() {
            let tid = tid_usize as i32;
            if let Some(ref reg) = cfg.region {
                if reg.chrom != contig.name {
                    continue;
                }
            }
            let Some(c_recs) = per_tid.get(&tid) else {
                continue;
            };
            let Some(ref_seq) = ref_seqs.get(&contig.name) else {
                eprintln!(
                    "[tagalign call] warning: contig '{}' missing from reference FASTA; skipping",
                    contig.name
                );
                continue;
            };

            let mut prefix_max_end = Vec::with_capacity(c_recs.len());
            let mut cur_max = 0u32;
            for r in c_recs {
                cur_max = cur_max.max(r.ref_end);
                prefix_max_end.push(cur_max);
            }

            let tr_slice = tr_map
                .as_ref()
                .and_then(|m| m.get(&contig.name))
                .map(|v| v.as_slice());

            let td0 = Instant::now();
            let mut windows = discover_windows(c_recs, ref_seq, ref_seq.len() as u32, tr_slice, cfg);
            t_disc_s += td0.elapsed().as_secs_f64();
            if let Some(ref reg) = cfg.region {
                windows.retain(|w| w.core_end >= reg.start && w.core_start < reg.end);
            }
            total_windows += windows.len();

            let tc0 = Instant::now();
            let contig_vars = call_contig_prepared(
                tid,
                &contig.name,
                c_recs,
                &prefix_max_end,
                &windows,
                ref_seq,
                cfg,
                &pool,
                &prof,
            );
            t_call_wall_s += tc0.elapsed().as_secs_f64();
            all_variants.extend(contig_vars);
        }
    }

    // Filter to exact requested region if specified, sort, and deduplicate exact duplicates
    if let Some(ref reg) = cfg.region {
        all_variants.retain(|v| v.pos >= reg.start && v.pos < reg.end);
    }
    all_variants.sort_unstable_by(|a, b| {
        a.tid
            .cmp(&b.tid)
            .then_with(|| a.pos.cmp(&b.pos))
            .then_with(|| a.svlen.cmp(&b.svlen))
            .then_with(|| a.alt_allele.cmp(&b.alt_allele))
    });
    let mut deduped: Vec<CalledVariant> = Vec::with_capacity(all_variants.len());
    for v in all_variants {
        if let Some(last) = deduped.last_mut() {
            if last.tid == v.tid
                && last.pos == v.pos
                && last.ref_allele == v.ref_allele
                && last.alt_allele == v.alt_allele
            {
                if v.ad_alt > last.ad_alt {
                    *last = v;
                }
                continue;
            }
        }
        deduped.push(v);
    }

    let pass_cnt = deduped.iter().filter(|v| v.filter == "PASS").count();
    let sv_cnt = deduped
        .iter()
        .filter(|v| {
            v.filter == "PASS"
                && (v.svlen.unsigned_abs() >= cfg.min_sv_len || v.svtype == "BND")
        })
        .count();

    eprintln!(
        "[tagalign call] {} records loaded ({:.2}s) | {} windows | {} PASS variants ({} SVs >= {} bp) in {:.2}s wall",
        total_records,
        t_bam,
        total_windows,
        pass_cnt,
        sv_cnt,
        cfg.min_sv_len,
        t0.elapsed().as_secs_f64()
    );
    if prof.enabled {
        use std::sync::atomic::Ordering::Relaxed;
        eprintln!(
            "[tagalign call profile] discover={:.3}s call_wall={:.3}s | cpu_sum: span={:.3}s part={:.3}s poa={:.3}s gotoh={:.3}s | poa_calls={} poa_reads={}",
            t_disc_s,
            t_call_wall_s,
            prof.span_ns.load(Relaxed) as f64 / 1e9,
            prof.part_ns.load(Relaxed) as f64 / 1e9,
            prof.poa_ns.load(Relaxed) as f64 / 1e9,
            prof.gotoh_ns.load(Relaxed) as f64 / 1e9,
            prof.poa_calls.load(Relaxed),
            prof.poa_reads.load(Relaxed),
        );
    }
    Ok(deduped)
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;

    pub(crate) fn gen_dna(len: usize, mut seed: u64) -> Vec<u8> {
        const B: [u8; 4] = [b'A', b'C', b'G', b'T'];
        let mut out = Vec::with_capacity(len);
        for _ in 0..len {
            seed = seed
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            out.push(B[((seed >> 62) & 3) as usize]);
        }
        out
    }

    #[test]
    fn test_diploid_compound_het_vntr_and_bimodal_split() {
        // Synthetic diploid locus with -66 bp (H1) vs -71 bp (H2) deletions in an ROH
        // (exactly like GIAB chr20:17081294 where Sniffles2 collapses into one allele!)
        let ref_seq = gen_dna(3000, 0x1111_2222);
        let mut h1_seq = Vec::new();
        h1_seq.extend_from_slice(&ref_seq[..1400]);
        h1_seq.extend_from_slice(&ref_seq[1466..]); // -66 bp deletion

        let mut h2_seq = Vec::new();
        h2_seq.extend_from_slice(&ref_seq[..1400]);
        h2_seq.extend_from_slice(&ref_seq[1471..]); // -71 bp deletion

        let mut recs = Vec::new();
        for i in 0..10 {
            recs.push(BamRecord {
                qname: format!("h1_{}", i),
                ref_id: 0,
                pos: 0,
                ref_end: 3000,
                flag: 0,
                mapq: 60,
                cigar: vec![(b'=', 1400), (b'D', 66), (b'=', 1534)],
                seq: h1_seq.clone(),
                qual: Vec::new(),
                ph_tag: Some("HG001#1#chr20:0-3000".to_string()),
                hn_tag: Some(0),
                nm_tag: None,
                as_tag: None,
                hp_tag: None,
                sa_tag: None,
            });
            recs.push(BamRecord {
                qname: format!("h2_{}", i),
                ref_id: 0,
                pos: 0,
                ref_end: 3000,
                flag: 0,
                mapq: 60,
                cigar: vec![(b'=', 1400), (b'D', 71), (b'=', 1529)],
                seq: h2_seq.clone(),
                qual: Vec::new(),
                ph_tag: Some("HG002#2#chr20:0-3000".to_string()),
                hn_tag: Some(0),
                nm_tag: None,
                as_tag: None,
                hp_tag: None,
                sa_tag: None,
            });
        }
        let rec_refs: Vec<&BamRecord> = recs.iter().collect();
        let prefix_max = vec![3000u32; rec_refs.len()];
        let cfg = CallConfig::default();
        let wins = discover_windows(&rec_refs, &ref_seq, 3000, None, &cfg);
        assert_eq!(wins.len(), 1);

        let mut dp = consensus_scratch();
        let mut ops = Vec::new();
        let vars = call_single_window(0, "chr20", &wins[0], &rec_refs, &prefix_max, &ref_seq, &cfg, &mut dp, &mut ops, &CallProfile::default());
        let mut svlens: Vec<isize> = vars.iter().map(|v| v.svlen).collect();
        svlens.sort_unstable();
        assert_eq!(svlens, vec![-71, -66], "must recover BOTH compound-het deletions (-71 and -66)");
        assert!(vars.iter().all(|v| v.gt == "1|0" || v.gt == "0|1"));
    }

    #[test]
    fn test_fragmented_split_cigar_vntr_recovery() {
        // Read carries +89 bp insertion fragmented as 45I + 8= + 44I (< 50 bp each!)
        let ref_seq = gen_dna(3000, 0x3333_4444);
        let ins1 = gen_dna(45, 0x5555_6666);
        let ins2 = gen_dna(44, 0x7777_8888);
        let mut alt_seq = Vec::new();
        alt_seq.extend_from_slice(&ref_seq[..1400]);
        alt_seq.extend_from_slice(&ins1);
        alt_seq.extend_from_slice(&ref_seq[1400..1408]);
        alt_seq.extend_from_slice(&ins2);
        alt_seq.extend_from_slice(&ref_seq[1408..]);

        let mut recs = Vec::new();
        for i in 0..8 {
            recs.push(BamRecord {
                qname: format!("r_{}", i),
                ref_id: 0,
                pos: 0,
                ref_end: 3000,
                flag: 0,
                mapq: 60,
                cigar: vec![
                    (b'=', 1400),
                    (b'I', 45),
                    (b'=', 8),
                    (b'I', 44),
                    (b'=', 1592),
                ],
                seq: alt_seq.clone(),
                qual: Vec::new(),
                ph_tag: None,
                hn_tag: None,
                nm_tag: None,
                as_tag: None,
                hp_tag: None,
                sa_tag: None,
            });
        }
        let rec_refs: Vec<&BamRecord> = recs.iter().collect();
        let prefix_max = vec![3000u32; rec_refs.len()];
        let cfg = CallConfig::default();
        let wins = discover_windows(&rec_refs, &ref_seq, 3000, None, &cfg);
        assert_eq!(wins.len(), 1, "sliding-window net-ΔL must catch fragmented 45I+44I SV");

        let mut dp = consensus_scratch();
        let mut ops = Vec::new();
        let vars = call_single_window(0, "chr20", &wins[0], &rec_refs, &prefix_max, &ref_seq, &cfg, &mut dp, &mut ops, &CallProfile::default());
        assert_eq!(vars.len(), 1);
        // Assembly costs treat 8 matching bases between two novel insertions as chance, so the
        // insertion may absorb them, balanced by an equally small deletion.
        assert!((89..=97).contains(&vars[0].svlen), "got {}", vars[0].svlen);
        assert_eq!(vars[0].gt, "1|1");
    }

    #[test]
    fn test_compound_bubble_two_insertions_plus_nested_snp() {
        // Mimics GIAB Figure 5 compound bubble: +1800 bp INS, 180 bp shared anchor with 1 SNP, +2200 bp INS
        let ref_seq = gen_dna(4000, 0x9999_AAAA);
        let ins_a = gen_dna(1800, 0xAAAA_1111);
        let ins_b = gen_dna(2200, 0xBBBB_2222);
        let mut mid = ref_seq[1500..1680].to_vec();
        mid[90] = if mid[90] == b'A' { b'G' } else { b'A' }; // nested SNP inside 180 bp anchor

        let mut alt_seq = Vec::new();
        alt_seq.extend_from_slice(&ref_seq[..1500]);
        alt_seq.extend_from_slice(&ins_a);
        alt_seq.extend_from_slice(&mid);
        alt_seq.extend_from_slice(&ins_b);
        alt_seq.extend_from_slice(&ref_seq[1680..]);

        let mut recs = Vec::new();
        for i in 0..8 {
            recs.push(BamRecord {
                qname: format!("alt_{}", i),
                ref_id: 0,
                pos: 0,
                ref_end: 4000,
                flag: 0,
                mapq: 60,
                cigar: vec![
                    (b'=', 1500),
                    (b'I', 1800),
                    (b'=', 90),
                    (b'X', 1),
                    (b'=', 89),
                    (b'I', 2200),
                    (b'=', 2320),
                ],
                seq: alt_seq.clone(),
                qual: Vec::new(),
                ph_tag: None,
                hn_tag: None,
                nm_tag: None,
                as_tag: None,
                hp_tag: None,
                sa_tag: None,
            });
            recs.push(BamRecord {
                qname: format!("ref_{}", i),
                ref_id: 0,
                pos: 0,
                ref_end: 4000,
                flag: 0,
                mapq: 60,
                cigar: vec![(b'=', 4000)],
                seq: ref_seq.clone(),
                qual: Vec::new(),
                ph_tag: None,
                hn_tag: None,
                nm_tag: None,
                as_tag: None,
                hp_tag: None,
                sa_tag: None,
            });
        }
        let rec_refs: Vec<&BamRecord> = recs.iter().collect();
        let prefix_max = vec![4000u32; rec_refs.len()];
        let mut cfg = CallConfig::default();
        cfg.emit_nested_small = true;
        let wins = discover_windows(&rec_refs, &ref_seq, 4000, None, &cfg);
        assert_eq!(wins.len(), 1);

        let mut dp = consensus_scratch();
        let mut ops = Vec::new();
        let vars = call_single_window(0, "chr20", &wins[0], &rec_refs, &prefix_max, &ref_seq, &cfg, &mut dp, &mut ops, &CallProfile::default());
        let sv_lens: Vec<isize> = vars
            .iter()
            .filter(|v| v.svlen.unsigned_abs() >= 50)
            .map(|v| v.svlen)
            .collect();
        let snp_cnt = vars.iter().filter(|v| v.svtype == "SNP").count();
        assert_eq!(sv_lens, vec![1800, 2200], "must decompose BOTH compound-bubble insertions");
        assert_eq!(snp_cnt, 1, "must recover phased nested SNP inside 180 bp internal anchor");
    }

    /// Align `cons` to `ref_seq` as the caller does and return its variants.
    fn call_consensus(cons: &[u8], ref_seq: &[u8], cfg: &CallConfig) -> Vec<HapVariant> {
        let mut dp = consensus_scratch();
        let mut ops = Vec::new();
        align_consensus_to_ref(cons, ref_seq, &mut dp, &mut ops);
        extract_variants_from_ops(&ops, cons, ref_seq, 0, ref_seq.len() as u32, cfg)
    }

    /// Rebuild the haplotype from its variants; fails if records overlap or are misplaced.
    fn apply_variants(ref_seq: &[u8], vars: &[HapVariant]) -> Vec<u8> {
        let mut hap = Vec::new();
        let mut at = 0usize;
        for v in vars {
            let p = v.pos as usize;
            assert_eq!(&ref_seq[p..p + v.ref_allele.len()], &v.ref_allele[..]);
            if p + 1 == at {
                hap.extend_from_slice(&v.alt_allele[1..]); // shares the anchor base
            } else {
                assert!(p >= at, "records on one haplotype must not overlap");
                hap.extend_from_slice(&ref_seq[at..p]);
                hap.extend_from_slice(&v.alt_allele);
            }
            at = at.max(p + v.ref_allele.len());
        }
        hap.extend_from_slice(&ref_seq[at..]);
        hap
    }

    #[test]
    fn test_balanced_replacement_is_a_del_and_an_ins() {
        // 140 bp replaced by 130 unrelated bp: a net change of -10 bp that must not vanish
        let ref_seq = gen_dna(2000, 0xCAFE_BABE);
        let cons = [&ref_seq[..900], &gen_dna(130, 0x1234_9876)[..], &ref_seq[1040..]].concat();
        let vars = call_consensus(&cons, &ref_seq, &CallConfig::default());
        let del: isize = vars.iter().map(|v| v.svlen.min(0)).sum();
        let ins: isize = vars.iter().map(|v| v.svlen.max(0)).sum();
        assert!((-140..=-100).contains(&del) && (90..=130).contains(&ins), "got {} {}", del, ins);
    }

    #[test]
    fn test_variants_of_one_haplotype_never_overlap() {
        // A deletion next to an insertion inside a tandem repeat: free left-alignment would slide
        // the second record across the first.
        let unit = gen_dna(30, 0x77);
        let repeat: Vec<u8> = unit.iter().copied().cycle().take(600).collect();
        let (left, right) = (gen_dna(700, 0x51), gen_dna(700, 0x52));
        let novel = gen_dna(80, 0x53);
        let ref_seq = [&left[..], &repeat[..], &right[..]].concat();
        let cons = [&left[..], &repeat[..210], &novel[..], &repeat[300..], &unit[..], &unit[..], &right[..]].concat();
        let mut cfg = CallConfig::default();
        cfg.emit_nested_small = true;
        let vars = call_consensus(&cons, &ref_seq, &cfg);
        assert_eq!(apply_variants(&ref_seq, &vars), cons);
    }

    #[test]
    fn test_short_inversion_is_one_resolved_record() {
        let ref_seq = gen_dna(2000, 0xBEEF_0001);
        let cons = [&ref_seq[..800], &revcomp_ascii(&ref_seq[800..1100])[..], &ref_seq[1100..]].concat();
        let vars = call_consensus(&cons, &ref_seq, &CallConfig::default());
        assert_eq!(vars.len(), 1);
        assert_eq!(vars[0].svtype, "INV");
        assert!(vars[0].svlen.abs_diff(300) <= 6, "got {}", vars[0].svlen);
        assert_eq!(apply_variants(&ref_seq, &vars), cons);
    }

    #[test]
    fn test_dense_edits_flag_replacements_not_scattered_snps() {
        let ref_seq = gen_dna(3000, 0xD15C_0001);
        let mut rec = BamRecord { ref_end: 3000, mapq: 60, seq: ref_seq.clone(), ..Default::default() };
        rec.cigar = vec![(b'M', 3000)];
        let flip = |b: u8| if b == b'A' { b'C' } else { b'A' };
        for p in (100..2900).step_by(40) {
            rec.seq[p] = flip(rec.seq[p]);
        }
        let mut out = Vec::new();
        dense_edit_intervals(&rec, &ref_seq, 0, 3000, &mut out);
        assert!(out.is_empty(), "one SNP every 40 bp is not dense");
        for p in (1500..1560).step_by(3) {
            rec.seq[p] = flip(ref_seq[p]);
        }
        dense_edit_intervals(&rec, &ref_seq, 0, 3000, &mut out);
        assert_eq!(out.len(), 1);
        assert!(out[0].0 >= 1440 && out[0].1 <= 1600, "got {:?}", out[0]);
    }

    #[test]
    fn test_ph_hap_compound_het_cag_40_vs_41_in_roh() {
        // SNP-free ROH with a 3 bp compound-het repeat expansion: CAG+20 (+60 bp) vs CAG+21 (+63 bp).
        // Gap is 3 bp (< BIMODAL_DL's 5 bp floor), so ONLY `ph:Z:` haplotype tags can separate H1 & H2!
        let ref_seq = gen_dna(3000, 0x4041_CACA);
        let ins60: Vec<u8> = b"CAG".iter().copied().cycle().take(60).collect();
        let ins63: Vec<u8> = b"CAG".iter().copied().cycle().take(63).collect();
        let mut h1_seq = Vec::new();
        h1_seq.extend_from_slice(&ref_seq[..1400]);
        h1_seq.extend_from_slice(&ins60);
        h1_seq.extend_from_slice(&ref_seq[1400..]);
        let mut h2_seq = Vec::new();
        h2_seq.extend_from_slice(&ref_seq[..1400]);
        h2_seq.extend_from_slice(&ins63);
        h2_seq.extend_from_slice(&ref_seq[1400..]);

        let mut recs = Vec::new();
        for i in 0..8 {
            recs.push(BamRecord {
                qname: format!("cag40_{}", i),
                ref_id: 0,
                pos: 0,
                ref_end: 3000,
                flag: 0,
                mapq: 60,
                cigar: vec![(b'=', 1400), (b'I', 60), (b'=', 1600)],
                seq: h1_seq.clone(),
                qual: Vec::new(),
                ph_tag: Some("HG01106#1#chr20:0-3000".to_string()),
                hn_tag: Some(0),
                nm_tag: None,
                as_tag: None,
                hp_tag: None,
                sa_tag: None,
            });
            recs.push(BamRecord {
                qname: format!("cag41_{}", i),
                ref_id: 0,
                pos: 0,
                ref_end: 3000,
                flag: 0,
                mapq: 60,
                cigar: vec![(b'=', 1400), (b'I', 63), (b'=', 1600)],
                seq: h2_seq.clone(),
                qual: Vec::new(),
                ph_tag: Some("HG01175#1#chr20:0-3000".to_string()),
                hn_tag: Some(0),
                nm_tag: None,
                as_tag: None,
                hp_tag: None,
                sa_tag: None,
            });
        }
        let rec_refs: Vec<&BamRecord> = recs.iter().collect();
        let prefix_max = vec![3000u32; rec_refs.len()];
        let cfg = CallConfig::default();
        let wins = discover_windows(&rec_refs, &ref_seq, 3000, None, &cfg);
        assert_eq!(wins.len(), 1);
        let mut dp = consensus_scratch();
        let mut ops = Vec::new();
        let vars = call_single_window(0, "chr20", &wins[0], &rec_refs, &prefix_max, &ref_seq, &cfg, &mut dp, &mut ops, &CallProfile::default());
        let mut svlens: Vec<isize> = vars.iter().map(|v| v.svlen).collect();
        svlens.sort_unstable();
        assert_eq!(svlens, vec![60, 63], "PH_HAP must recover BOTH CAG 40 (+60) and CAG 41 (+63) in SNP-free ROH");
        assert!(vars.iter().all(|v| v.phase_method == "PH_HAP" && (v.gt == "1|0" || v.gt == "0|1")));
    }

    #[test]
    fn test_ph_hap_ont_close_compound_het_in_roh() {
        // ONT preset, SNP-free ROH: +60 bp vs +68 bp (8 bp diff, below ONT BIMODAL_DL's 14 bp floor!)
        let ref_seq = gen_dna(3000, 0x0970_6068);
        let ins60 = gen_dna(60, 0xAAAA_6060);
        let mut ins68 = ins60.clone();
        ins68.extend_from_slice(&gen_dna(8, 0xBBBB_0008));

        let mut recs = Vec::new();
        let jitter = [-1i32, 0, 0, 1, 0, -1, 1, 0];
        for (i, &j) in jitter.iter().enumerate() {
            let l1 = (60 + j) as usize;
            let mut s1 = Vec::new();
            s1.extend_from_slice(&ref_seq[..1400]);
            s1.extend_from_slice(&ins68[..l1]);
            s1.extend_from_slice(&ref_seq[1400..]);
            recs.push(BamRecord {
                qname: format!("ont_h1_{}", i),
                ref_id: 0,
                pos: 0,
                ref_end: 3000,
                flag: 0,
                mapq: 60,
                cigar: vec![(b'=', 1400), (b'I', l1 as u32), (b'=', 1600)],
                seq: s1,
                qual: Vec::new(),
                ph_tag: Some("HG00733#1#chr20:0-3000".to_string()),
                hn_tag: Some(0),
                nm_tag: None,
                as_tag: None,
                hp_tag: None,
                sa_tag: None,
            });

            let l2 = (68 + j) as usize;
            let mut s2 = Vec::new();
            s2.extend_from_slice(&ref_seq[..1400]);
            let mut extra = ins68.clone();
            if l2 > extra.len() {
                extra.push(b'A');
            }
            s2.extend_from_slice(&extra[..l2]);
            s2.extend_from_slice(&ref_seq[1400..]);
            recs.push(BamRecord {
                qname: format!("ont_h2_{}", i),
                ref_id: 0,
                pos: 0,
                ref_end: 3000,
                flag: 0,
                mapq: 60,
                cigar: vec![(b'=', 1400), (b'I', l2 as u32), (b'=', 1600)],
                seq: s2,
                qual: Vec::new(),
                ph_tag: Some("HG00621#2#chr20:0-3000".to_string()),
                hn_tag: Some(0),
                nm_tag: None,
                as_tag: None,
                hp_tag: None,
                sa_tag: None,
            });
        }
        let rec_refs: Vec<&BamRecord> = recs.iter().collect();
        let prefix_max = vec![3000u32; rec_refs.len()];
        let mut cfg = CallConfig::default();
        cfg.preset = Preset::Ont;
        let wins = discover_windows(&rec_refs, &ref_seq, 3000, None, &cfg);
        assert_eq!(wins.len(), 1);
        let mut dp = consensus_scratch();
        let mut ops = Vec::new();
        let vars = call_single_window(0, "chr20", &wins[0], &rec_refs, &prefix_max, &ref_seq, &cfg, &mut dp, &mut ops, &CallProfile::default());
        let mut svlens: Vec<isize> = vars.iter().map(|v| v.svlen).collect();
        svlens.sort_unstable();
        assert_eq!(svlens, vec![60, 68], "PH_HAP must recover ONT 8 bp compound-het (+60 & +68) in ROH");
        assert!(vars.iter().all(|v| v.phase_method == "PH_HAP"));
    }

    #[test]
    fn test_ph_hap_equal_length_divergent_compound_het() {
        // SNP-free ROH with TWO distinct +120 bp insertions of identical length!
        let ref_seq = gen_dna(3000, 0x1200_1200);
        let ins_a = gen_dna(120, 0x1111_AAAA);
        let ins_b = gen_dna(120, 0x9999_5555);
        let mut s_a = Vec::new();
        s_a.extend_from_slice(&ref_seq[..1400]);
        s_a.extend_from_slice(&ins_a);
        s_a.extend_from_slice(&ref_seq[1400..]);
        let mut s_b = Vec::new();
        s_b.extend_from_slice(&ref_seq[..1400]);
        s_b.extend_from_slice(&ins_b);
        s_b.extend_from_slice(&ref_seq[1400..]);

        let mut recs = Vec::new();
        for i in 0..8 {
            recs.push(BamRecord {
                qname: format!("eqA_{}", i),
                ref_id: 0,
                pos: 0,
                ref_end: 3000,
                flag: 0,
                mapq: 60,
                cigar: vec![(b'=', 1400), (b'I', 120), (b'=', 1600)],
                seq: s_a.clone(),
                qual: Vec::new(),
                ph_tag: Some("HG01106#1#chr20:0-3000".to_string()),
                hn_tag: Some(0),
                nm_tag: None,
                as_tag: None,
                hp_tag: None,
                sa_tag: None,
            });
            recs.push(BamRecord {
                qname: format!("eqB_{}", i),
                ref_id: 0,
                pos: 0,
                ref_end: 3000,
                flag: 0,
                mapq: 60,
                cigar: vec![(b'=', 1400), (b'I', 120), (b'=', 1600)],
                seq: s_b.clone(),
                qual: Vec::new(),
                ph_tag: Some("HG01175#1#chr20:0-3000".to_string()),
                hn_tag: Some(0),
                nm_tag: None,
                as_tag: None,
                hp_tag: None,
                sa_tag: None,
            });
        }
        let rec_refs: Vec<&BamRecord> = recs.iter().collect();
        let prefix_max = vec![3000u32; rec_refs.len()];
        let cfg = CallConfig::default();
        let wins = discover_windows(&rec_refs, &ref_seq, 3000, None, &cfg);
        assert_eq!(wins.len(), 1);
        let mut dp = consensus_scratch();
        let mut ops = Vec::new();
        let vars = call_single_window(0, "chr20", &wins[0], &rec_refs, &prefix_max, &ref_seq, &cfg, &mut dp, &mut ops, &CallProfile::default());
        assert_eq!(vars.len(), 2, "PH_HAP must recover BOTH distinct equal-length +120 bp alleles");
        assert!(vars.iter().all(|v| v.svlen == 120 && v.phase_method == "PH_HAP"));
        assert_ne!(vars[0].alt_allele, vars[1].alt_allele);
    }

    #[test]
    fn test_ph_hap_does_not_false_split_hom_1_1_locus() {
        // True homozygous 1|1 -287 bp deletion where reads tie-break across 2 different ph:Z: tags
        // (exactly like chr20:21869264): must stay HOM_UNIMODAL and emit ONE 1|1 record!
        let ref_seq = gen_dna(3000, 0x2870_2870);
        let mut del_seq = Vec::new();
        del_seq.extend_from_slice(&ref_seq[..1400]);
        del_seq.extend_from_slice(&ref_seq[1687..]);

        let mut recs = Vec::new();
        for i in 0..16 {
            let ph = if i < 10 {
                "HG00621#1#chr20:0-3000"
            } else {
                "GRCh38#0#chr20:0-3000"
            };
            recs.push(BamRecord {
                qname: format!("hom_{}", i),
                ref_id: 0,
                pos: 0,
                ref_end: 3000,
                flag: 0,
                mapq: 60,
                cigar: vec![(b'=', 1400), (b'D', 287), (b'=', 1313)],
                seq: del_seq.clone(),
                qual: Vec::new(),
                ph_tag: Some(ph.to_string()),
                hn_tag: Some(0),
                nm_tag: None,
                as_tag: None,
                hp_tag: None,
                sa_tag: None,
            });
        }
        let rec_refs: Vec<&BamRecord> = recs.iter().collect();
        let prefix_max = vec![3000u32; rec_refs.len()];
        let cfg = CallConfig::default();
        let wins = discover_windows(&rec_refs, &ref_seq, 3000, None, &cfg);
        let mut dp = consensus_scratch();
        let mut ops = Vec::new();
        let vars = call_single_window(0, "chr20", &wins[0], &rec_refs, &prefix_max, &ref_seq, &cfg, &mut dp, &mut ops, &CallProfile::default());
        assert_eq!(vars.len(), 1);
        assert_eq!(vars[0].svlen, -287);
        assert_eq!(vars[0].gt, "1|1");
        assert_eq!(vars[0].phase_method, "HOM_UNIMODAL");
    }

    #[test]
    fn test_ph_hap_bridges_disconnected_snp_components() {
        // Left-spanning reads [0..4000) cover left het-SNP at pos=200 (and SV at 2500).
        // Right-spanning reads [1000..5000) cover right het-SNP at pos=4800 (and SV at 2500).
        // ZERO reads cover both SNPs, so the SNP graph has 2 disconnected components!
        // `ph:Z:` bridges left-H1<->right-H1 and left-H2<->right-H2 deterministically.
        let ref_seq = gen_dna(5000, 0x5555_AAAA);
        let flip_b = |b: u8| if b == b'A' { b'G' } else { b'A' };
        let ins_a = gen_dna(60, 0xAAAA_0001);
        let ins_b = gen_dna(63, 0xBBBB_0002);

        // Build full H1 (alt at pos 200 & pos 4800, +60 at 2500) and H2 (ref at 200 & 4800, +63 at 2500)
        let mut full_h1 = ref_seq.clone();
        full_h1[200] = flip_b(full_h1[200]);
        full_h1[4800] = flip_b(full_h1[4800]);
        let mut seq_h1 = Vec::new();
        seq_h1.extend_from_slice(&full_h1[..2500]);
        seq_h1.extend_from_slice(&ins_a);
        seq_h1.extend_from_slice(&full_h1[2500..]);

        let mut seq_h2 = Vec::new();
        seq_h2.extend_from_slice(&ref_seq[..2500]);
        seq_h2.extend_from_slice(&ins_b);
        seq_h2.extend_from_slice(&ref_seq[2500..]);

        let mut recs = Vec::new();
        for i in 0..4 {
            // Left component: [0..4000), covers pos=200 (alt on H1, ref on H2)
            recs.push(BamRecord {
                qname: format!("L_h1_{}", i),
                ref_id: 0,
                pos: 0,
                ref_end: 4000,
                flag: 0,
                mapq: 60,
                cigar: vec![(b'=', 200), (b'X', 1), (b'=', 2299), (b'I', 60), (b'=', 1500)],
                seq: seq_h1[..4060].to_vec(),
                qual: Vec::new(),
                ph_tag: Some("HG01106#1#chr20:0-5000".to_string()),
                hn_tag: Some(0),
                nm_tag: None,
                as_tag: None,
                hp_tag: None,
                sa_tag: None,
            });
            recs.push(BamRecord {
                qname: format!("L_h2_{}", i),
                ref_id: 0,
                pos: 0,
                ref_end: 4000,
                flag: 0,
                mapq: 60,
                cigar: vec![(b'=', 2500), (b'I', 63), (b'=', 1500)],
                seq: seq_h2[..4063].to_vec(),
                qual: Vec::new(),
                ph_tag: Some("HG01175#1#chr20:0-5000".to_string()),
                hn_tag: Some(0),
                nm_tag: None,
                as_tag: None,
                hp_tag: None,
                sa_tag: None,
            });
            // Right component: [1000..5000), covers pos=4800 (alt on H1, ref on H2)
            recs.push(BamRecord {
                qname: format!("R_h1_{}", i),
                ref_id: 0,
                pos: 1000,
                ref_end: 5000,
                flag: 0,
                mapq: 60,
                cigar: vec![(b'=', 1500), (b'I', 60), (b'=', 2300), (b'X', 1), (b'=', 199)],
                seq: seq_h1[1000..].to_vec(),
                qual: Vec::new(),
                ph_tag: Some("HG01106#1#chr20:0-5000".to_string()),
                hn_tag: Some(0),
                nm_tag: None,
                as_tag: None,
                hp_tag: None,
                sa_tag: None,
            });
            recs.push(BamRecord {
                qname: format!("R_h2_{}", i),
                ref_id: 0,
                pos: 1000,
                ref_end: 5000,
                flag: 0,
                mapq: 60,
                cigar: vec![(b'=', 1500), (b'I', 63), (b'=', 2500)],
                seq: seq_h2[1000..].to_vec(),
                qual: Vec::new(),
                ph_tag: Some("HG01175#1#chr20:0-5000".to_string()),
                hn_tag: Some(0),
                nm_tag: None,
                as_tag: None,
                hp_tag: None,
                sa_tag: None,
            });
        }
        let rec_refs: Vec<&BamRecord> = recs.iter().collect();
        let prefix_max: Vec<u32> = rec_refs.iter().map(|r| r.ref_end).scan(0, |st, x| {
            *st = (*st).max(x);
            Some(*st)
        }).collect();
        let cfg = CallConfig::default();
        let wins = discover_windows(&rec_refs, &ref_seq, 5000, None, &cfg);
        assert_eq!(wins.len(), 1);
        let mut dp = consensus_scratch();
        let mut ops = Vec::new();
        let vars = call_single_window(0, "chr20", &wins[0], &rec_refs, &prefix_max, &ref_seq, &cfg, &mut dp, &mut ops, &CallProfile::default());
        let mut svlens: Vec<isize> = vars.iter().map(|v| v.svlen).collect();
        svlens.sort_unstable();
        assert_eq!(svlens, vec![60, 63], "ph:Z: must bridge disconnected left/right SNP components cleanly");
        assert!(vars.iter().all(|v| v.phase_method == "SNP_PHASE" && v.ad_alt == 8));
    }
}
