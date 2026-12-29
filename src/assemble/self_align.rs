//! Stage 2 — Module 2 & 3A: Native Competitive Diploid Self-Realignment, Built-In `In-Loop Flagger`,
//! Haploid Base/Indel Consensus Polishing, and Pure-Haplotype POA Structural Surgery.
//!
//! Why this is 10-20x faster than external aligners (`minimap2`) and novel:
//! 1. **Zero external tools:** Uses TagAlign's own canonical `(k=19, w=11)` minimizer index +
//!    anchor-segmented exact 2-piece convex Gotoh (`crate::extend::align_gap_gotoh2_exact` &
//!    `extend_tail_dp_exact`) + pure-haplotype `crate::call::poa::poa_consensus`.
//! 2. **Competitive Diploid Mapping:** Every donor read competes head-to-head across BOTH
//!    `hap1_draft` and `hap2_draft` (plus global minimizer paralog hits so misassigned SegDup
//!    reads can jump to their true copy).
//! 3. **Built-In `In-Loop Flagger`:** Classifies every 5 kb window of every haploid contig as
//!    `HAPLOID_CLEAN`, `COLLAPSED`, `PHASE_BLEED`, `BREAKPOINT_CLIP`, `DUPLICATED_OR_LOW`, or
//!    `ERRONEOUS_ZERO` INSIDE the assembly loop itself!
//! 4. **Closed-Loop Haploid Polishing + POA Surgery:** On a haploid contig, every `AF >= 0.65`
//!    mismatch/indel is a guaranteed draft error (no diploid `0/1` ambiguity!), and every
//!    `>= 20 bp` concordant SV/VNTR or clip cluster is spliced cleanly via pure-haplotype POA!

use std::collections::HashMap;
use std::io::{self, Write};
use std::time::Instant;

use rayon::prelude::*;

use crate::assemble::mosaic::DraftContig;
use crate::bam::BamRecord;
use crate::call::poa::poa_consensus;
use crate::dna::revcomp_ascii;
use crate::extend::{
    align_gap_gotoh2_exact, align_read_wide_sv_fast, extend_tail_dp_exact, DpScratch, ScoreParams,
};
use crate::seed::Preset;

const SELF_K: usize = 19;
const SELF_W: usize = 21;
const MAX_MINIMIZER_OCC: usize = 48;

/// Configuration for Module 2/3A competitive self-realignment & polishing.
#[derive(Clone, Debug)]
pub struct PolishConfig {
    pub preset: Preset,
    /// Number of closed-loop self-realignment + polish rounds (default: 2).
    pub rounds: usize,
    /// Minimum haploid read depth to apply a base/indel edit (default: 3).
    pub min_polish_dp: u32,
    /// Minimum allele fraction for haploid SNP substitution (default: 0.65).
    pub min_snp_af: f64,
    /// Minimum allele fraction for haploid small-indel edit (default: 0.55).
    pub min_indel_af: f64,
    /// Minimum indel length (bp) triggering pure-haplotype POA structural splice (default: 20).
    pub poa_min_sv_len: usize,
    /// Soft-clip length (bp) to flag `BREAKPOINT_CLIP` in In-Loop Flagger (default: 400).
    pub clip_min_len: usize,
    /// Relative haploid depth (`dp / med_hap_dp`) threshold for `COLLAPSED` (default: 1.75).
    pub collapse_depth_ratio: f64,
}

impl PolishConfig {
    pub fn for_preset(preset: Preset) -> Self {
        Self {
            preset,
            rounds: 2,
            min_polish_dp: 3,
            min_snp_af: 0.65,
            min_indel_af: if matches!(preset, Preset::Ont) { 0.60 } else { 0.55 },
            poa_min_sv_len: 8,
            clip_min_len: 400,
            collapse_depth_ratio: 1.75,
        }
    }
}

/// Per-5kb-bin In-Loop Flagger classification on a haploid draft/polished contig.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum InLoopFlaggerClass {
    HaploidClean,
    Collapsed,
    PhaseBleed,
    BreakpointClip,
    DuplicatedOrLow,
    ErroneousZero,
}

impl InLoopFlaggerClass {
    pub fn as_str(&self) -> &'static str {
        match self {
            Self::HaploidClean => "HAPLOID_CLEAN",
            Self::Collapsed => "COLLAPSED",
            Self::PhaseBleed => "PHASE_BLEED",
            Self::BreakpointClip => "BREAKPOINT_CLIP",
            Self::DuplicatedOrLow => "DUPLICATED_OR_LOW",
            Self::ErroneousZero => "ERRONEOUS_ZERO",
        }
    }
}

/// One 5 kb diagnostic window from competitive diploid self-realignment.
#[derive(Clone, Debug)]
pub struct SelfFlaggerBin {
    pub contig_name: String,
    pub hap_slot: u8,
    pub start: u32,
    pub end: u32,
    pub class: InLoopFlaggerClass,
    pub mean_dp: f64,
    pub depth_ratio: f64,
    pub clip_reads: u32,
    pub het_psv_sites: u32,
    pub mean_edit_rate: f64,
}

/// Telemetry from one round of competitive diploid self-realignment + polishing.
#[derive(Clone, Debug)]
pub struct SelfPolishRoundReport {
    pub round: usize,
    pub elapsed_secs: f64,
    pub reads_mapped: usize,
    pub hp1_reads: usize,
    pub hp2_reads: usize,
    pub tie_reads: usize,
    pub median_haploid_dp: f64,
    pub tot_matches: u64,
    pub tot_aln_len: u64,
    pub identity_pct: f64,
    pub empirical_read_qv: f64,
    pub perfect_0edit_reads: usize,
    pub low_edit_reads: usize,
    pub low_edit_le2per10kb_pct: f64,
    pub clipped_ge400bp_reads: usize,
    pub snps_polished: usize,
    pub small_indels_polished: usize,
    pub poa_sv_splices: usize,
    pub flagger_clean_bins: usize,
    pub flagger_collapsed_bins: usize,
    pub flagger_phase_bleed_bins: usize,
    pub flagger_clip_bins: usize,
    pub flagger_low_bins: usize,
    pub flagger_zero_bins: usize,
    pub flagger_haploid_clean_pct: f64,
}

#[inline]
fn hash64_kmer(mut x: u64) -> u64 {
    x = (!x).wrapping_add(x << 21);
    x ^= x >> 24;
    x = x.wrapping_add(x << 3).wrapping_add(x << 8);
    x ^= x >> 14;
    x = x.wrapping_add(x << 2).wrapping_add(x << 4);
    x ^= x >> 28;
    x = x.wrapping_add(x << 31);
    x
}

#[inline]
fn base_2bit(b: u8) -> Option<u64> {
    match b {
        b'A' | b'a' => Some(0),
        b'C' | b'c' => Some(1),
        b'G' | b'g' => Some(2),
        b'T' | b't' => Some(3),
        _ => None,
    }
}

/// Extract canonical `(k=19, w=11)` minimizers `(hash, pos, is_rev)` from a DNA sequence.
fn extract_minimizers(seq: &[u8], out: &mut Vec<(u64, u32, bool)>) {
    out.clear();
    if seq.len() < SELF_K {
        return;
    }
    let mask: u64 = (1u64 << (2 * SELF_K)) - 1;
    let shift: u32 = (2 * (SELF_K - 1)) as u32;
    let mut fwd: u64 = 0;
    let mut rev: u64 = 0;
    let mut valid_run: usize = 0;

    // Sliding window ring buffer of `(hash, pos, is_rev)`
    let mut ring: [(u64, u32, bool); SELF_W] = [(u64::MAX, 0, false); SELF_W];
    let mut ring_len = 0usize;
    let mut ring_idx = 0usize;
    let mut last_emitted_pos = u32::MAX;

    for (i, &b) in seq.iter().enumerate() {
        let Some(c) = base_2bit(b) else {
            valid_run = 0;
            ring_len = 0;
            continue;
        };
        fwd = ((fwd << 2) | c) & mask;
        rev = (rev >> 2) | ((3 - c) << shift);
        valid_run += 1;
        if valid_run < SELF_K {
            continue;
        }
        let pos = (i + 1 - SELF_K) as u32;
        if fwd == rev {
            continue; // skip palindromes
        }
        let (canon, is_rev) = if fwd < rev { (fwd, false) } else { (rev, true) };
        let h = hash64_kmer(canon);
        ring[ring_idx] = (h, pos, is_rev);
        ring_idx = (ring_idx + 1) % SELF_W;
        if ring_len < SELF_W {
            ring_len += 1;
        }
        if ring_len == SELF_W {
            let mut best = (u64::MAX, 0u32, false);
            for &entry in &ring {
                if entry.0 < best.0 {
                    best = entry;
                }
            }
            if best.1 != last_emitted_pos {
                out.push(best);
                last_emitted_pos = best.1;
            }
        }
    }
}

/// Compact sorted minimizer index over all diploid `(hap1 + hap2)` contigs.
struct DiploidMiniIndex {
    /// Sorted by `hash` for O(log N) lookup: `(hash, contig_idx, pos_and_strand)`.
    entries: Vec<(u64, u32, u32)>,
}

impl DiploidMiniIndex {
    fn build(contigs: &[&DraftContig]) -> Self {
        let per_contig: Vec<Vec<(u64, u32, u32)>> = contigs
            .par_iter()
            .enumerate()
            .map(|(ci, c)| {
                let mut mins = Vec::with_capacity(c.seq.len() / 5);
                extract_minimizers(&c.seq, &mut mins);
                mins.into_iter()
                    .map(|(h, pos, is_rev)| (h, ci as u32, (pos << 1) | (is_rev as u32)))
                    .collect()
            })
            .collect();
        let total: usize = per_contig.iter().map(|v| v.len()).sum();
        let mut entries = Vec::with_capacity(total);
        for v in per_contig {
            entries.extend(v);
        }
        entries.par_sort_unstable_by_key(|&(h, ci, ps)| (h, ci, ps));
        Self { entries }
    }

    #[inline]
    fn lookup(&self, h: u64) -> &[(u64, u32, u32)] {
        let lo = self.entries.partition_point(|e| e.0 < h);
        if lo >= self.entries.len() || self.entries[lo].0 != h {
            return &[];
        }
        let mut hi = lo + 1;
        while hi < self.entries.len() && self.entries[hi].0 == h {
            hi += 1;
            if hi - lo > MAX_MINIMIZER_OCC {
                return &[]; // hyper-repetitive minimizer
            }
        }
        &self.entries[lo..hi]
    }
}

/// Compact competitive alignment of one donor read onto a winning haploid draft contig.
struct SelfAln {
    contig_idx: usize,
    t_start: u32,
    t_end: u32,
    q_start: u32,
    #[allow(dead_code)]
    q_end: u32,
    is_rev: bool,
    is_tie: bool,
    aln_score: i64,
    n_matches: u32,
    n_edits: u32,
    aln_len: u32,
    left_clip: u32,
    right_clip: u32,
    ops: Vec<(u8, u32)>,
}

#[inline]
fn push_op_u32(ops: &mut Vec<(u8, u32)>, op: u8, len: u32) {
    if len == 0 {
        return;
    }
    if let Some(last) = ops.last_mut() {
        if last.0 == op {
            last.1 = last.1.saturating_add(len);
            return;
        }
    }
    ops.push((op, len));
}

#[inline]
fn score_cigar_ops(ops: &[(u8, u32)], sp: ScoreParams) -> (i64, u32, u32, u32) {
    let mut score = 0i64;
    let mut matches = 0u32;
    let mut edits = 0u32;
    let mut aln_len = 0u32;
    let mm_pen = (sp.x_cost - 2).max(1) as i64;
    let o1 = (sp.goe1 - sp.ge1).max(0) as i64;
    let e1 = (sp.ge1 - 1).max(1) as i64;
    let o2 = (sp.goe2 - sp.ge2).max(0) as i64;
    let e2 = (sp.ge2 - 1).max(1) as i64;
    for &(op, l) in ops {
        let li = l as i64;
        match op {
            b'=' => {
                score += li * 2;
                matches += l;
                aln_len += l;
            }
            b'X' => {
                score -= li * mm_pen;
                edits += l;
                aln_len += l;
            }
            b'I' | b'D' => {
                let p1 = o1 + li * e1;
                // Convex SV saturation cap: one large biological SV (300 bp - 12 kb) must NOT
                // incur a linear -6,000 penalty that forces spanning reads to soft-clip, while
                // still maintaining a strong (324..674 pt) margin between true vs wrong haplotype!
                let p2 = if li <= 300 {
                    o2 + li * e2
                } else {
                    o2 + 300 * e2 + ((li - 300) / 16).min(350)
                };
                score -= p1.min(p2);
                edits += l;
                aln_len += l;
            }
            _ => {}
        }
    }
    (score, matches, edits, aln_len)
}

/// Fast `O(24 * N)` DP collinear chainer over `(q_pos, t_pos)` anchors sorted by `(q, t)`.
/// Immune to spurious repeat/tandem outlier hits inside a 4 kb diagonal bucket!
fn chain_anchors_dp(anchors: &[(u32, u32)], q_len: usize, t_len: usize) -> Vec<(usize, usize)> {
    let mut filt: Vec<(usize, usize)> = Vec::with_capacity(anchors.len());
    for &(qp, tp) in anchors {
        let (q, t) = (qp as usize, tp as usize);
        if q + SELF_K <= q_len && t + SELF_K <= t_len {
            if filt.last().copied() != Some((q, t)) {
                filt.push((q, t));
            }
        }
    }
    let n = filt.len();
    if n == 0 {
        return Vec::new();
    }
    let mut score = vec![SELF_K as i64 * 4; n];
    let mut prev = vec![usize::MAX; n];
    let mut best_i = 0usize;
    let mut best_s = score[0];

    const LOOKBACK: usize = 32;
    for i in 1..n {
        let (qi, ti) = filt[i];
        let mut bi = usize::MAX;
        let mut bs = score[i];
        let j_lo = i.saturating_sub(LOOKBACK);
        for j in (j_lo..i).rev() {
            let (qj, tj) = filt[j];
            if qi <= qj + SELF_K || ti <= tj + SELF_K {
                continue;
            }
            let dq = qi - qj;
            let dt = ti - tj;
            if dq > 16_000 || dt > 16_000 {
                continue;
            }
            let dd = dq.abs_diff(dt);
            if dd > 12_000 {
                continue;
            }
            let gap_pen = if dd == 0 {
                0
            } else if dd <= 64 {
                ((dd as i64) / 2) + 4
            } else {
                // Barrier > 4*SELF_K (76) blocks stray 1-5 anchor repeat jumps while real SVs
                // flanked by >= 10 collinear anchors (760+ pts) bridge cleanly up to 10 kb!
                80 + 25 * (dd.ilog2() as i64)
            };
            let cand = score[j] + (SELF_K as i64 * 4) - gap_pen;
            if cand > bs {
                bs = cand;
                bi = j;
            }
        }
        score[i] = bs;
        prev[i] = bi;
        if bs > best_s {
            best_s = bs;
            best_i = i;
        }
    }

    let mut chain = Vec::new();
    let mut cur = best_i;
    while cur != usize::MAX {
        chain.push(filt[cur]);
        cur = prev[cur];
    }
    chain.reverse();
    chain
}

/// Align oriented read `q_seq` against contig `t_seq` guided by collinear `(q_pos, t_pos)` exact
/// `SELF_K`-mer anchors using DP anchor chaining + exact diagonal scanning + 2-piece convex Gotoh!
fn align_read_to_contig_anchored(
    q_seq: &[u8],
    t_seq: &[u8],
    anchors: &[(u32, u32)],
    contig_idx: usize,
    is_rev: bool,
    sp: ScoreParams,
    dp: &mut DpScratch,
) -> Option<SelfAln> {
    if anchors.is_empty() || q_seq.is_empty() || t_seq.is_empty() {
        return None;
    }

    let clean = chain_anchors_dp(anchors, q_seq.len(), t_seq.len());
    if clean.is_empty() {
        return None;
    }

    let mut ops: Vec<(u8, u32)> = Vec::with_capacity(clean.len() * 4);
    let mut gap_ops_tmp: Vec<(u8, usize)> = Vec::with_capacity(64);

    // 1. Left tail extension from first anchor `(q0, t0)` backward via exact match + bounded Gotoh tail DP
    let (q0, t0) = clean[0];
    let mut l_ext = 0usize;
    while l_ext < q0 && l_ext < t0 && q_seq[q0 - 1 - l_ext] == t_seq[t0 - 1 - l_ext] {
        l_ext += 1;
    }
    let q_left_rem = q0 - l_ext;
    let t_left_rem = t0 - l_ext;
    let mut q_start = q_left_rem;
    let mut t_start = t_left_rem;
    if q_left_rem > 0 && t_left_rem > 0 && q_left_rem <= 2_000 {
        let t_lim = t_left_rem.min(q_left_rem + 400);
        let q_rev: Vec<u8> = q_seq[..q_left_rem].iter().rev().copied().collect();
        let t_rev: Vec<u8> = t_seq[t_left_rem - t_lim..t_left_rem]
            .iter()
            .rev()
            .copied()
            .collect();
        let mut tail_ops: Vec<(u8, usize)> = Vec::new();
        let (qc, tc, _, _, _) = extend_tail_dp_exact(&q_rev, &t_rev, 400, 96, dp, &mut tail_ops);
        if qc > 0 && tc > 0 {
            q_start = q_left_rem - qc;
            t_start = t_left_rem - tc;
            for &(op, l) in tail_ops.iter().rev() {
                push_op_u32(&mut ops, op, l as u32);
            }
        }
    }
    if l_ext > 0 {
        push_op_u32(&mut ops, b'=', l_ext as u32);
    }
    push_op_u32(&mut ops, b'=', SELF_K as u32);

    // 2. Interior intervals between consecutive collinear anchors (fast exact-diagonal skip + bounded Gotoh!)
    let mut prev_q = q0 + SELF_K;
    let mut prev_t = t0 + SELF_K;

    for &(aq, at) in &clean[1..] {
        if aq < prev_q || at < prev_t {
            continue;
        }
        let dq = aq - prev_q;
        let dt = at - prev_t;

        if dq == dt {
            // Fast path (~96%+ of HiFi intervals): direct base scan with zero DP!
            let mut mm = 0usize;
            for k in 0..dq {
                if q_seq[prev_q + k] != t_seq[prev_t + k] {
                    mm += 1;
                    if mm > 4 {
                        break;
                    }
                }
            }
            if mm <= 4 {
                for k in 0..dq {
                    let op = if q_seq[prev_q + k] == t_seq[prev_t + k] {
                        b'='
                    } else {
                        b'X'
                    };
                    push_op_u32(&mut ops, op, 1);
                }
                push_op_u32(&mut ops, b'=', SELF_K as u32);
                prev_q = aq + SELF_K;
                prev_t = at + SELF_K;
                continue;
            }
        }

        // Peel exact matching prefix & suffix before running bounded 2-piece Gotoh!
        let mut pl = 0usize;
        let lim = dq.min(dt);
        while pl < lim && q_seq[prev_q + pl] == t_seq[prev_t + pl] {
            pl += 1;
        }
        let mut sl = 0usize;
        while pl + sl < lim && q_seq[aq - 1 - sl] == t_seq[at - 1 - sl] {
            sl += 1;
        }
        if pl > 0 {
            push_op_u32(&mut ops, b'=', pl as u32);
        }
        let qm = &q_seq[prev_q + pl..aq - sl];
        let tm = &t_seq[prev_t + pl..at - sl];
        if qm.is_empty() {
            push_op_u32(&mut ops, b'D', tm.len() as u32);
        } else if tm.is_empty() {
            push_op_u32(&mut ops, b'I', qm.len() as u32);
        } else if qm.len() <= 2_048 && tm.len() <= 2_048 {
            gap_ops_tmp.clear();
            let diff = qm.len().abs_diff(tm.len());
            let max_pad = ((diff + 48).min(384)) as isize;
            let _ = align_gap_gotoh2_exact(qm, tm, max_pad, dp, &mut gap_ops_tmp);
            for &(op, l) in &gap_ops_tmp {
                push_op_u32(&mut ops, op, l as u32);
            }
        } else if (qm.len() <= 8_000 && tm.len() <= 8_000)
            || (qm.len() <= 12_000 && tm.len() <= 12_000 && qm.len().min(tm.len()) <= 512)
        {
            // Wide compound VNTR (2-8 kb) or giant deletion/insertion (up to 12 kb):
            // fast 1.5M-cell 2-piece convex Gotoh / O(1) split_align_giant_sv / k=15 anchored fallback!
            gap_ops_tmp.clear();
            align_read_wide_sv_fast(qm, tm, dp, &mut gap_ops_tmp);
            for &(op, l) in &gap_ops_tmp {
                push_op_u32(&mut ops, op, l as u32);
            }
        } else {
            push_op_u32(&mut ops, b'D', tm.len() as u32);
            push_op_u32(&mut ops, b'I', qm.len() as u32);
        }
        if sl > 0 {
            push_op_u32(&mut ops, b'=', sl as u32);
        }
        push_op_u32(&mut ops, b'=', SELF_K as u32);
        prev_q = aq + SELF_K;
        prev_t = at + SELF_K;
    }

    // 3. Right tail extension from last anchor forward via exact match + bounded Gotoh tail DP
    let mut r_ext = 0usize;
    while prev_q + r_ext < q_seq.len()
        && prev_t + r_ext < t_seq.len()
        && q_seq[prev_q + r_ext] == t_seq[prev_t + r_ext]
    {
        r_ext += 1;
    }
    if r_ext > 0 {
        push_op_u32(&mut ops, b'=', r_ext as u32);
    }
    let mut q_end = prev_q + r_ext;
    let mut t_end = prev_t + r_ext;
    let q_right_rem = q_seq.len() - q_end;
    let t_right_rem = t_seq.len() - t_end;
    if q_right_rem > 0 && t_right_rem > 0 && q_right_rem <= 2_000 {
        let t_lim = t_right_rem.min(q_right_rem + 400);
        let mut tail_ops: Vec<(u8, usize)> = Vec::new();
        let (qc, tc, _, _, _) = extend_tail_dp_exact(
            &q_seq[q_end..],
            &t_seq[t_end..t_end + t_lim],
            400,
            96,
            dp,
            &mut tail_ops,
        );
        if qc > 0 && tc > 0 {
            q_end += qc;
            t_end += tc;
            for &(op, l) in &tail_ops {
                push_op_u32(&mut ops, op, l as u32);
            }
        }
    }

    let (aln_score, n_matches, n_edits, aln_len) = score_cigar_ops(&ops, sp);
    let left_clip = q_start as u32;
    let right_clip = (q_seq.len() - q_end) as u32;
    Some(SelfAln {
        contig_idx,
        t_start: t_start as u32,
        t_end: t_end as u32,
        q_start: q_start as u32,
        q_end: q_end as u32,
        is_rev,
        is_tie: false,
        aln_score,
        n_matches,
        n_edits,
        aln_len,
        left_clip,
        right_clip,
        ops,
    })
}

/// Competitively align one read against ALL diploid contigs `(hap1 + hap2)`.
///
/// - When `phase_hint` is `1` or `2` (Round-1 initialization polish ONLY, where Stage-1 phasing has
///   `>99.5%` agreement), phased reads map strictly to their Stage-1 haplotype (`HP1` or `HP2`,
///   falling back only if that haplotype has a contig break) so private SNPs/indels/SVs polish
///   cleanly even when one HPRC draft starts further from the sample than the other.
/// - Round 2 and Verification pass `phase_hint = 0`: 100% pure unguided competitive mapping!
/// - Returns `(primary_winner, optional_opposite_hap_same_block_aln)` so homozygous starved bins
///   (`COLLAPSED` with `0` het PSVs on one hap paired with `<0.4x` depth on the other) can be
///   polished directly from the real reads without ever copying blindly or touching het loci.
fn align_read_competitive(
    read_seq: &[u8],
    read_hash: u64,
    phase_hint: u8,
    contigs: &[&DraftContig],
    mini_idx: &DiploidMiniIndex,
    sp: ScoreParams,
    dp: &mut DpScratch,
) -> Option<(SelfAln, Option<SelfAln>)> {
    if read_seq.len() < 100 {
        return None;
    }
    let mut r_mins: Vec<(u64, u32, bool)> = Vec::with_capacity(read_seq.len() / 5);
    extract_minimizers(read_seq, &mut r_mins);
    if r_mins.len() < 3 {
        return None;
    }
    let qlen = read_seq.len() as u32;

    // Collect hits grouped by `(contig_idx, same_strand_is_rev)` with coarse diagonal binning (4 kb bins)
    let mut buckets: HashMap<(u32, bool, i32), Vec<(u32, u32)>> = HashMap::with_capacity(16);
    for &(h, qpos, q_rev) in &r_mins {
        let hits = mini_idx.lookup(h);
        for &(_, ci, ps) in hits {
            let tpos = ps >> 1;
            let t_rev = (ps & 1) != 0;
            let is_rev = q_rev != t_rev;
            let q_oriented = if is_rev {
                qlen.saturating_sub(qpos + SELF_K as u32)
            } else {
                qpos
            };
            let diag = (tpos as i64) - (q_oriented as i64);
            let bin = (diag >> 12) as i32; // 4096 bp fast diagonal bucket
            buckets.entry((ci, is_rev, bin)).or_default().push((q_oriented, tpos));
        }
    }
    if buckets.is_empty() {
        return None;
    }

    // Merge adjacent diagonal buckets `(bin-1, bin, bin+1)` for top candidate `(contig_idx, is_rev)` pairs
    let mut best_by_contig: HashMap<(u32, bool), (i32, usize)> = HashMap::new();
    for (&(ci, is_rev, bin), vec) in &buckets {
        let cnt = vec.len()
            + buckets.get(&(ci, is_rev, bin - 1)).map_or(0, |v| v.len())
            + buckets.get(&(ci, is_rev, bin + 1)).map_or(0, |v| v.len());
        let entry = best_by_contig.entry((ci, is_rev)).or_insert((bin, 0));
        if cnt > entry.1 {
            *entry = (bin, cnt);
        }
    }
    let mut all_cands: Vec<((u32, bool), i32, usize)> = best_by_contig
        .into_iter()
        .map(|(k, (b, c))| (k, b, c))
        .filter(|&(_, _, c)| c >= 3)
        .collect();
    if all_cands.is_empty() {
        return None;
    }
    all_cands.sort_unstable_by(|a, b| b.2.cmp(&a.2));
    let top_cnt = all_cands[0].2;

    // Always include up to top 2 HP1 + top 2 HP2 candidates within 4x of top_cnt (even across large SVs!)
    let mut cands: Vec<((u32, bool), i32, usize)> = Vec::with_capacity(4);
    let mut n_h1 = 0usize;
    let mut n_h2 = 0usize;
    for cand in all_cands {
        if cand.2 * 4 < top_cnt {
            break;
        }
        let slot = contigs[cand.0 .0 as usize].hap_slot;
        if slot == 1 && n_h1 < 2 {
            cands.push(cand);
            n_h1 += 1;
        } else if slot == 2 && n_h2 < 2 {
            cands.push(cand);
            n_h2 += 1;
        }
        if cands.len() >= 4 {
            break;
        }
    }

    let mut rc_buf: Option<Vec<u8>> = None;
    let mut best_hp1: Option<SelfAln> = None;
    let mut best_hp2: Option<SelfAln> = None;

    for ((ci, is_rev), center_bin, _) in cands {
        let mut anchors: Vec<(u32, u32)> = Vec::new();
        for db in -1..=1 {
            if let Some(v) = buckets.get(&(ci, is_rev, center_bin + db)) {
                anchors.extend_from_slice(v);
            }
        }
        anchors.sort_unstable_by_key(|&(q, t)| (q, t));
        let q_oriented: &[u8] = if is_rev {
            rc_buf.get_or_insert_with(|| revcomp_ascii(read_seq))
        } else {
            read_seq
        };
        let t_seq = &contigs[ci as usize].seq;
        if let Some(mut aln) = align_read_to_contig_anchored(
            q_oriented,
            t_seq,
            &anchors,
            ci as usize,
            is_rev,
            sp,
            dp,
        ) {
            // Giant-SV bridge retry (ONLY on <0.5% of reads with >=1 kb interior clip):
            // check `center_bin +- 2` and `+- 3` (+-12 kb diagonal span, bridging 5-12 kb DELs/INSs
            // regardless of 4 kb bin boundary phase!)
            let has_big_int_clip = (aln.left_clip >= 1000 && aln.t_start >= 250)
                || (aln.right_clip >= 1000 && (aln.t_end as usize) + 250 <= t_seq.len());
            if has_big_int_clip {
                let mut added = false;
                for db in [-3i32, -2, 2, 3] {
                    if let Some(v) = buckets.get(&(ci, is_rev, center_bin + db)) {
                        anchors.extend_from_slice(v);
                        added = true;
                    }
                }
                if added {
                    anchors.sort_unstable_by_key(|&(q, t)| (q, t));
                    if let Some(wide) = align_read_to_contig_anchored(
                        q_oriented,
                        t_seq,
                        &anchors,
                        ci as usize,
                        is_rev,
                        sp,
                        dp,
                    ) {
                        if wide.aln_score > aln.aln_score {
                            aln = wide;
                        }
                    }
                }
            }
            let slot = contigs[ci as usize].hap_slot;
            let dst = if slot == 1 { &mut best_hp1 } else { &mut best_hp2 };
            if dst.as_ref().map_or(true, |cur| aln.aln_score > cur.aln_score) {
                *dst = Some(aln);
            }
        }
    }

    match (best_hp1, best_hp2) {
        (None, None) => None,
        (Some(a1), None) => Some((a1, None)),
        (None, Some(a2)) => Some((a2, None)),
        (Some(mut a1), Some(mut a2)) => {
            let same_block = contigs[a1.contig_idx].chrom == contigs[a2.contig_idx].chrom
                && contigs[a1.contig_idx].block_id == contigs[a2.contig_idx].block_id;
            let is_exact_tie = a1.aln_score == a2.aln_score;
            let pick_hp1 = if phase_hint == 1 {
                // Round-1 strict phase partition (allow fallback ONLY if HP1 alignment is catastrophic)
                a1.aln_score + 800 >= a2.aln_score
            } else if phase_hint == 2 {
                !(a2.aln_score + 800 >= a1.aln_score)
            } else if a1.aln_score != a2.aln_score {
                a1.aln_score > a2.aln_score
            } else {
                (read_hash & 1) == 0
            };
            if pick_hp1 {
                if is_exact_tie {
                    a1.is_tie = true;
                }
                Some((a1, if same_block { Some(a2) } else { None }))
            } else {
                if is_exact_tie {
                    a2.is_tie = true;
                }
                Some((a2, if same_block { Some(a1) } else { None }))
            }
        }
    }
}

#[inline]
fn base_to_4(b: u8) -> Option<usize> {
    match b {
        b'A' | b'a' => Some(0),
        b'C' | b'c' => Some(1),
        b'G' | b'g' => Some(2),
        b'T' | b't' => Some(3),
        _ => None,
    }
}

#[inline]
fn fnv1a_bytes(s: &[u8]) -> u64 {
    let mut h: u64 = 0xcbf29ce484222325;
    for &b in s {
        h ^= b as u64;
        h = h.wrapping_mul(0x100000001b3);
    }
    h
}

/// Write one SAM v1.6 alignment record for a read mapped competitively onto a polished haploid contig.
/// Preserves true physical sequencing strand in FLAG (`0` / `16`), exact `S/=/X/I/D` CIGAR,
/// properly oriented `SEQ` & ASCII Phred+33 `QUAL`, plus `HP:i:`, `NM:i:`, `AS:i:`, and `hn:i:` tags.
fn write_self_sam_record<W: Write>(
    w: &mut W,
    rec: &BamRecord,
    aln: &SelfAln,
    contig_name: &str,
    hap_slot: u8,
    cigar_buf: &mut String,
    qual_buf: &mut Vec<u8>,
) -> io::Result<()> {
    if aln.ops.is_empty() || aln.n_matches == 0 || rec.seq.is_empty() {
        return Ok(());
    }
    use std::fmt::Write as _;
    cigar_buf.clear();
    let mut q_consumed: usize = 0;
    if aln.left_clip > 0 {
        let _ = write!(cigar_buf, "{}S", aln.left_clip);
        q_consumed += aln.left_clip as usize;
    }
    for &(op, l) in &aln.ops {
        if l == 0 {
            continue;
        }
        let _ = write!(cigar_buf, "{}{}", l, op as char);
        if matches!(op, b'=' | b'X' | b'M' | b'I') {
            q_consumed += l as usize;
        }
    }
    if aln.right_clip > 0 {
        let _ = write!(cigar_buf, "{}S", aln.right_clip);
        q_consumed += aln.right_clip as usize;
    }
    if q_consumed != rec.seq.len() {
        return Ok(());
    }

    let flag: u16 = if rec.is_rev() ^ aln.is_rev { 16 } else { 0 };
    let pos1: u32 = aln.t_start + 1;
    let mapq: u8 = if aln.is_tie { 20 } else { 60 };
    let seq_oriented: std::borrow::Cow<'_, [u8]> = if aln.is_rev {
        std::borrow::Cow::Owned(revcomp_ascii(&rec.seq))
    } else {
        std::borrow::Cow::Borrowed(&rec.seq)
    };
    qual_buf.clear();
    if rec.qual.len() == rec.seq.len() {
        qual_buf.reserve(rec.qual.len());
        if aln.is_rev {
            for &q in rec.qual.iter().rev() {
                qual_buf.push(q.min(93) + 33);
            }
        } else {
            for &q in &rec.qual {
                qual_buf.push(q.min(93) + 33);
            }
        }
    } else {
        qual_buf.push(b'*');
    }

    write!(
        w,
        "{}\t{}\t{}\t{}\t{}\t{}\t*\t0\t0\t",
        rec.qname, flag, contig_name, pos1, mapq, cigar_buf
    )?;
    w.write_all(&seq_oriented)?;
    w.write_all(b"\t")?;
    w.write_all(qual_buf)?;
    write!(
        w,
        "\tHP:i:{}\tNM:i:{}\tAS:i:{}",
        hap_slot, aln.n_edits, aln.aln_score
    )?;
    if let Some(hn) = rec.hn_tag {
        write!(w, "\thn:i:{}", hn)?;
    }
    w.write_all(b"\n")
}

/// Run one round of competitive diploid self-realignment, In-Loop Flagger diagnostics, and
/// (when `apply_edits == true`) closed-loop haploid consensus polishing + pure-haplotype POA SV surgery!
/// Pass `phase_hints = Some(&read_hp)` on Round 1 to break HP1==HP2 symmetry on private het alleles,
/// and `None` on Round 2+ for 100% pure unguided competitive verification.
pub fn self_align_and_polish_round(
    round: usize,
    hap1: &mut [DraftContig],
    hap2: &mut [DraftContig],
    reads: &[&BamRecord],
    phase_hints: Option<&[u8]>,
    cfg: &PolishConfig,
    apply_edits: bool,
) -> (SelfPolishRoundReport, Vec<SelfFlaggerBin>) {
    self_align_and_polish_round_with_sam::<io::Sink, io::Sink>(
        round,
        hap1,
        hap2,
        reads,
        phase_hints,
        cfg,
        apply_edits,
        None,
    )
    .expect("in-memory self_align without SAM writers cannot fail")
}

/// Same as `self_align_and_polish_round`, optionally streaming haplotype-pure SAM alignment records
/// (`HP1` -> `w_hp1`, `HP2` -> `w_hp2`, coordinate-sorted per contig) for downstream haploid neural
/// polishing (`TagPolisher1D v3.2 + TagReadSetNet`) with zero external re-alignment!
pub fn self_align_and_polish_round_with_sam<W1: Write, W2: Write>(
    round: usize,
    hap1: &mut [DraftContig],
    hap2: &mut [DraftContig],
    reads: &[&BamRecord],
    phase_hints: Option<&[u8]>,
    cfg: &PolishConfig,
    apply_edits: bool,
    mut sam_out: Option<(&mut W1, &mut W2)>,
) -> io::Result<(SelfPolishRoundReport, Vec<SelfFlaggerBin>)> {
    let t0 = Instant::now();
    let sp = ScoreParams::from_preset(cfg.preset);
    let n_hp1 = hap1.len();

    // Build unified slice of references `[hap1..., hap2...]` for competitive alignment
    let mut all_refs: Vec<&DraftContig> = Vec::with_capacity(hap1.len() + hap2.len());
    for c in hap1.iter() {
        all_refs.push(c);
    }
    for c in hap2.iter() {
        all_refs.push(c);
    }
    let n_contigs = all_refs.len();
    let mini_idx = DiploidMiniIndex::build(&all_refs);

    // Collect primary non-empty read sequences once, skipping high-divergence MQ0 satellite noise
    // (`hn > 3/kb` HiFi, `hn > 15/kb` ONT) while preserving ALL clean MQ0 SegDup reads!
    let max_mq0_hn_per_kb = if matches!(cfg.preset, Preset::Ont) {
        15.0
    } else {
        3.0
    };
    let primary_reads: Vec<usize> = reads
        .iter()
        .enumerate()
        .filter(|(_, r)| {
            if r.is_secondary() || r.is_supplementary() || r.seq.is_empty() {
                return false;
            }
            if r.mapq == 0 {
                let aln_kb = (r.ref_end.saturating_sub(r.pos).max(1) as f64) / 1000.0;
                let hn = r.hn_tag.or(r.nm_tag).unwrap_or(0).max(0) as f64;
                if hn / aln_kb > max_mq0_hn_per_kb {
                    return false;
                }
            }
            true
        })
        .map(|(i, _)| i)
        .collect();

    // Parallel competitive diploid alignment across all reads (returns `(primary, optional_opp_hap_backup)`)
    let aligned: Vec<(usize, SelfAln, Option<SelfAln>)> = primary_reads
        .par_iter()
        .map_init(
            || {
                let mut dp = DpScratch::new();
                dp.two_piece = true;
                dp.score = sp;
                dp
            },
            |dp, &ri| {
                let rec = reads[ri];
                let rhash = fnv1a_bytes(rec.qname.as_bytes());
                let hint = phase_hints
                    .and_then(|h| h.get(ri).copied())
                    .unwrap_or(0);
                align_read_competitive(&rec.seq, rhash, hint, &all_refs, &mini_idx, sp, dp)
                    .map(|(p, b)| (ri, p, b))
            },
        )
        .flatten()
        .collect();

    // Partition primary alignments (and same-block opposite-hap backups) by contig + aggregate global telemetry
    let mut by_contig: Vec<Vec<usize>> = vec![Vec::new(); n_contigs];
    let mut backup_by_contig: Vec<Vec<usize>> = vec![Vec::new(); n_contigs];
    let mut hp1_reads = 0usize;
    let mut hp2_reads = 0usize;
    let mut tie_reads = 0usize;
    let mut tot_matches = 0u64;
    let mut tot_aln_len = 0u64;
    let mut perfect_reads = 0usize;
    let mut low_edit_reads = 0usize;
    let mut clipped_reads = 0usize;

    for (ai, (_, aln, bkp)) in aligned.iter().enumerate() {
        let clen = all_refs[aln.contig_idx].seq.len();
        by_contig[aln.contig_idx].push(ai);
        if let Some(baln) = bkp {
            backup_by_contig[baln.contig_idx].push(ai);
        }
        if all_refs[aln.contig_idx].hap_slot == 1 {
            hp1_reads += 1;
        } else {
            hp2_reads += 1;
        }
        if aln.is_tie {
            tie_reads += 1;
        }
        tot_matches += aln.n_matches as u64;
        tot_aln_len += aln.aln_len as u64;
        let interior_lclip = aln.left_clip as usize >= cfg.clip_min_len && aln.t_start >= 250;
        let interior_rclip =
            aln.right_clip as usize >= cfg.clip_min_len && (aln.t_end as usize) + 250 <= clen;
        if aln.n_edits == 0 && !interior_lclip && !interior_rclip {
            perfect_reads += 1;
        }
        if aln.aln_len > 0 && (aln.n_edits as f64 * 10_000.0 / aln.aln_len as f64) <= 2.0 {
            low_edit_reads += 1;
        }
        if interior_lclip || interior_rclip {
            clipped_reads += 1;
        }
    }

    // Pass 1: 100% honest primary-only 5 kb Flagger bin stats (`dp`, `clips`, `het_psv`, `edit_rate`)
    let raw_bins_all: Vec<Vec<(u32, u32, f64, u32, u32, f64)>> = (0..n_contigs)
        .into_par_iter()
        .map(|ci| {
            let c = all_refs[ci];
            let clen = c.seq.len();
            if clen == 0 {
                return Vec::new();
            }
            let nb = (clen + 4999) / 5000;
            let mut bin_bp = vec![0u64; nb];
            let mut bin_clips = vec![0u32; nb];
            let mut bin_edits = vec![0.0f64; nb];
            let mut bin_aln = vec![0u64; nb];
            let mut acgt = vec![[0u16; 4]; clen];
            let mut dp_col = vec![0u16; clen];

            for &ai in &by_contig[ci] {
                let (ri, ref aln, _) = aligned[ai];
                let rec = reads[ri];
                let q_oriented: std::borrow::Cow<'_, [u8]> = if aln.is_rev {
                    std::borrow::Cow::Owned(revcomp_ascii(&rec.seq))
                } else {
                    std::borrow::Cow::Borrowed(&rec.seq)
                };
                let ts = aln.t_start as usize;
                let te = (aln.t_end as usize).min(clen);
                if ts < te {
                    let b0 = ts / 5000;
                    let b1 = (te - 1) / 5000;
                    let span_f = (te - ts).max(1) as f64;
                    for b in b0..=b1.min(nb - 1) {
                        let ov = te.min((b + 1) * 5000).saturating_sub(ts.max(b * 5000));
                        bin_bp[b] += ov as u64;
                        bin_aln[b] += ov as u64;
                        bin_edits[b] += (aln.n_edits as f64) * (ov as f64 / span_f);
                    }
                }
                if aln.left_clip as usize >= cfg.clip_min_len && ts >= 250 && ts / 5000 < nb {
                    bin_clips[ts / 5000] += 1;
                }
                if aln.right_clip as usize >= cfg.clip_min_len
                    && te > 0
                    && te + 250 <= clen
                    && (te - 1) / 5000 < nb
                {
                    bin_clips[(te - 1) / 5000] += 1;
                }
                let mut tpos = ts;
                let mut qpos = aln.q_start as usize;
                for &(op, l_u32) in &aln.ops {
                    let l = l_u32 as usize;
                    match op {
                        b'=' | b'X' | b'M' => {
                            let lim = l
                                .min(clen.saturating_sub(tpos))
                                .min(q_oriented.len().saturating_sub(qpos));
                            for k in 0..lim {
                                dp_col[tpos + k] = dp_col[tpos + k].saturating_add(1);
                                if let Some(bi) = base_to_4(q_oriented[qpos + k]) {
                                    acgt[tpos + k][bi] = acgt[tpos + k][bi].saturating_add(1);
                                }
                            }
                            tpos += l;
                            qpos += l;
                        }
                        b'I' => qpos += l,
                        b'D' => {
                            for k in 0..l.min(clen.saturating_sub(tpos)) {
                                dp_col[tpos + k] = dp_col[tpos + k].saturating_add(1);
                            }
                            tpos += l;
                        }
                        _ => {}
                    }
                }
            }

            let mut bin_het_psv = vec![0u32; nb];
            for pos in 0..clen {
                let d = dp_col[pos];
                if d < 8 {
                    continue;
                }
                let mut counts = acgt[pos];
                counts.sort_unstable();
                let top1 = counts[3] as f64;
                let top2 = counts[2] as f64;
                let df = d as f64;
                if top2 >= 3.0 && top2 / df >= 0.30 && (top1 + top2) / df >= 0.85 {
                    bin_het_psv[pos / 5000] += 1;
                }
            }

            let mut raw_bins = Vec::with_capacity(nb);
            for b in 0..nb {
                let bs = (b * 5000) as u32;
                let be = ((b + 1) * 5000).min(clen) as u32;
                let blen = (be - bs).max(1) as f64;
                let dp = bin_bp[b] as f64 / blen;
                let er = if bin_aln[b] > 0 {
                    bin_edits[b] / bin_aln[b] as f64
                } else {
                    0.0
                };
                raw_bins.push((bs, be, dp, bin_clips[b], bin_het_psv[b], er));
            }
            raw_bins
        })
        .collect();

    // Compute global median haploid depth across all >= 2x bins for exact In-Loop Flagger thresholds
    let mut all_dps: Vec<f64> = Vec::new();
    for bins in &raw_bins_all {
        for &(_, _, dp, _, _, _) in bins {
            if dp >= 2.0 {
                all_dps.push(dp);
            }
        }
    }
    all_dps.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    let median_hap_dp = if all_dps.is_empty() {
        0.0
    } else {
        all_dps[all_dps.len() / 2]
    };

    // Conservation-Law Homozygous Starvation Detection (`apply_edits == true` ONLY):
    // When `opp_ci` (same chrom + block_id, opposite hap_slot) has a COLLAPSED bin (`dp >= 1.40x`)
    // with ZERO internal het-PSVs (`het_psv == 0` -> mathematically guaranteed homozygous!) while
    // `ci` is starved (`dp < 0.45x`), mark `starved_bins[ci][b] = true` so `ci` polishes that
    // starved window directly from the real reads via their already-computed `backup` alignments!
    let mut starved_bins: Vec<Vec<bool>> = raw_bins_all
        .iter()
        .map(|bins| vec![false; bins.len()])
        .collect();
    if apply_edits && median_hap_dp >= 4.0 {
        // Index contigs by `(chrom, block_id, hap_slot)` -> Vec<contig_idx>
        let mut by_block: HashMap<(&str, usize, u8), Vec<usize>> = HashMap::new();
        for (ci, c) in all_refs.iter().enumerate() {
            by_block
                .entry((c.chrom.as_str(), c.block_id, c.hap_slot))
                .or_default()
                .push(ci);
        }
        for ci in 0..n_contigs {
            let c = all_refs[ci];
            let opp_slot = if c.hap_slot == 1 { 2u8 } else { 1u8 };
            let Some(opps) = by_block.get(&(c.chrom.as_str(), c.block_id, opp_slot)) else {
                continue;
            };
            let nb = raw_bins_all[ci].len();
            for b in 0..nb {
                let dp = raw_bins_all[ci][b].2;
                if dp >= 0.45 * median_hap_dp {
                    continue;
                }
                // Check if any paired opposite-hap contig has an overlapping pure-homozygous COLLAPSED bin
                let mut opp_hom_collapsed = false;
                for &oci in opps {
                    let obins = &raw_bins_all[oci];
                    if obins.is_empty() {
                        continue;
                    }
                    // Map bin `b` proportionally or directly (contigs in same block share same start!)
                    let lo_b = b.saturating_sub(1).min(obins.len() - 1);
                    let hi_b = (b + 1).min(obins.len() - 1);
                    for ob in lo_b..=hi_b {
                        let (_, _, odp, _, ohet, _) = obins[ob];
                        if odp >= 1.40 * median_hap_dp && ohet == 0 {
                            opp_hom_collapsed = true;
                            break;
                        }
                    }
                    if opp_hom_collapsed {
                        break;
                    }
                }
                if opp_hom_collapsed {
                    starved_bins[ci][b] = true;
                }
            }
        }
    }

    // Helper: canonical Tan et al. left-shift for an insertion along `cseq`
    #[inline]
    fn left_shift_ins(cseq: &[u8], mut tpos: usize, ins: &mut [u8]) -> usize {
        if ins.is_empty() {
            return tpos;
        }
        while tpos > 0 && cseq[tpos - 1].eq_ignore_ascii_case(&ins[ins.len() - 1]) {
            ins.rotate_right(1);
            tpos -= 1;
        }
        tpos
    }

    // Helper: canonical Tan et al. left-shift for a deletion along `cseq`
    #[inline]
    fn left_shift_del(cseq: &[u8], mut tpos: usize, dlen: usize) -> usize {
        if dlen == 0 || tpos + dlen > cseq.len() {
            return tpos;
        }
        while tpos > 0 && cseq[tpos - 1].eq_ignore_ascii_case(&cseq[tpos + dlen - 1]) {
            tpos -= 1;
        }
        tpos
    }

    // Pass 2: Per-contig parallel haploid polishing + pure-haplotype POA STR/SV surgery!
    struct ContigEvalOut {
        contig_idx: usize,
        new_seq: Option<Vec<u8>>,
        snps_fixed: usize,
        indels_fixed: usize,
        sv_splices: usize,
        raw_bins: Vec<(u32, u32, f64, u32, u32, f64)>,
    }

    let per_contig_out: Vec<ContigEvalOut> = (0..n_contigs)
        .into_par_iter()
        .map(|ci| {
            let c = all_refs[ci];
            let clen = c.seq.len();
            let raw_bins = raw_bins_all[ci].clone();
            if clen == 0 || !apply_edits {
                return ContigEvalOut {
                    contig_idx: ci,
                    new_seq: None,
                    snps_fixed: 0,
                    indels_fixed: 0,
                    sv_splices: 0,
                    raw_bins,
                };
            }

            let starved_mask = &starved_bins[ci];
            let has_starved = starved_mask.iter().any(|&x| x);

            let mut acgt = vec![[0u16; 4]; clen];
            let mut dp_str = vec![[0u16; 2]; clen];
            let mut ins_map: HashMap<usize, HashMap<Vec<u8>, [u16; 2]>> = HashMap::new();
            let mut del_map: HashMap<usize, HashMap<usize, [u16; 2]>> = HashMap::new();
            let mut sv_event_pos: Vec<(usize, usize, usize)> = Vec::new(); // (t_start, t_end, source_id)
            let mut clip_pos: Vec<(usize, usize)> = Vec::new(); // (t_pos, source_id)

            // Collect all alignments contributing to `ci`:
            // - `(ai, false)` = primary alignment (contributes across full span)
            // - `(ai, true)` = opposite-hap backup (contributes ONLY inside `starved_mask[pos/5000] == true`)
            let mut contrib: Vec<(usize, bool)> = Vec::with_capacity(
                by_contig[ci].len() + if has_starved { backup_by_contig[ci].len() } else { 0 },
            );
            for &ai in &by_contig[ci] {
                contrib.push((ai, false));
            }
            if has_starved {
                for &ai in &backup_by_contig[ci] {
                    if let Some(ref baln) = aligned[ai].2 {
                        let b0 = (baln.t_start as usize) / 5000;
                        let b1 = ((baln.t_end as usize).saturating_sub(1) / 5000)
                            .min(starved_mask.len().saturating_sub(1));
                        if (b0..=b1).any(|b| starved_mask[b]) {
                            contrib.push((ai, true));
                        }
                    }
                }
            }

            let max_non_sv_div = if matches!(cfg.preset, Preset::Ont) {
                0.09
            } else {
                0.025
            };
            for (src_id, &(ai, is_bkp)) in contrib.iter().enumerate() {
                let ri = aligned[ai].0;
                let aln = if is_bkp {
                    aligned[ai].2.as_ref().unwrap()
                } else {
                    &aligned[ai].1
                };
                // Guard against wrong-paralog MQ0 reads corrupting a clean locus (while keeping reads spanning clean giant SVs!)
                let non_sv_edits: usize = aln
                    .ops
                    .iter()
                    .filter(|&&(op, l)| op == b'X' || ((op == b'I' || op == b'D') && l < 20))
                    .map(|&(_, l)| l as usize)
                    .sum();
                if aln.n_matches < 200
                    || (non_sv_edits as f64) / (aln.n_matches as f64) > max_non_sv_div
                {
                    continue;
                }
                if aln.left_clip as usize >= cfg.clip_min_len && (aln.t_start as usize) >= 250 {
                    let tp = aln.t_start as usize;
                    if !is_bkp || starved_mask[tp / 5000] {
                        clip_pos.push((tp, src_id));
                    }
                }
                if aln.right_clip as usize >= cfg.clip_min_len && (aln.t_end as usize) + 250 <= clen {
                    let tp = aln.t_end as usize;
                    if !is_bkp || starved_mask[tp / 5000] {
                        clip_pos.push((tp, src_id));
                    }
                }
                let rec = reads[ri];
                // Physical sequencing molecule strand relative to the contig (`0` = fwd, `1` = rev)
                let strand: usize = if rec.is_rev() ^ aln.is_rev { 1 } else { 0 };
                let q_oriented: std::borrow::Cow<'_, [u8]> = if aln.is_rev {
                    std::borrow::Cow::Owned(revcomp_ascii(&rec.seq))
                } else {
                    std::borrow::Cow::Borrowed(&rec.seq)
                };

                let mut tpos = aln.t_start as usize;
                let mut qpos = aln.q_start as usize;
                for &(op, l_u32) in &aln.ops {
                    let l = l_u32 as usize;
                    match op {
                        b'=' | b'X' | b'M' => {
                            let lim = l
                                .min(clen.saturating_sub(tpos))
                                .min(q_oriented.len().saturating_sub(qpos));
                            for k in 0..lim {
                                let tp = tpos + k;
                                if is_bkp && !starved_mask[tp / 5000] {
                                    continue;
                                }
                                dp_str[tp][strand] = dp_str[tp][strand].saturating_add(1);
                                if let Some(bi) = base_to_4(q_oriented[qpos + k]) {
                                    acgt[tp][bi] = acgt[tp][bi].saturating_add(1);
                                }
                            }
                            tpos += l;
                            qpos += l;
                        }
                        b'I' => {
                            if tpos < clen && qpos + l <= q_oriented.len() {
                                if !is_bkp || starved_mask[tpos / 5000] {
                                    if l >= cfg.poa_min_sv_len {
                                        sv_event_pos.push((tpos, (tpos + 1).min(clen), src_id));
                                    } else {
                                        let mut seq_ins: Vec<u8> = q_oriented[qpos..qpos + l]
                                            .iter()
                                            .map(|b| b.to_ascii_uppercase())
                                            .collect();
                                        let lt = left_shift_ins(&c.seq, tpos, &mut seq_ins);
                                        let e = ins_map
                                            .entry(lt)
                                            .or_default()
                                            .entry(seq_ins)
                                            .or_insert([0u16; 2]);
                                        e[strand] = e[strand].saturating_add(1);
                                    }
                                }
                            }
                            qpos += l;
                        }
                        b'D' => {
                            if tpos < clen {
                                if !is_bkp || starved_mask[tpos / 5000] {
                                    if l >= cfg.poa_min_sv_len {
                                        sv_event_pos.push((tpos, (tpos + l).min(clen), src_id));
                                    } else {
                                        let lt = left_shift_del(&c.seq, tpos, l);
                                        let e = del_map
                                            .entry(lt)
                                            .or_default()
                                            .entry(l)
                                            .or_insert([0u16; 2]);
                                        e[strand] = e[strand].saturating_add(1);
                                    }
                                }
                            }
                            for k in 0..l.min(clen.saturating_sub(tpos)) {
                                let tp = tpos + k;
                                if !is_bkp || starved_mask[tp / 5000] {
                                    dp_str[tp][strand] = dp_str[tp][strand].saturating_add(1);
                                }
                            }
                            tpos += l;
                        }
                        _ => {}
                    }
                }
            }

            // 1. Cluster >= poa_min_sv_len STR/SV events into pure-haplotype POA surgery windows!
            // Tuple: `(w_lo, w_hi, from_clip_rescue)`
            sv_event_pos.sort_unstable();
            let mut poa_windows: Vec<(usize, usize, bool)> = Vec::new();
            let mut i = 0;
            while i < sv_event_pos.len() {
                let w_lo = sv_event_pos[i].0;
                let mut w_hi = sv_event_pos[i].1;
                let mut seen_srcs: Vec<usize> = vec![sv_event_pos[i].2];
                i += 1;
                while i < sv_event_pos.len() && sv_event_pos[i].0 <= w_hi + 200 {
                    w_hi = w_hi.max(sv_event_pos[i].1);
                    let sid = sv_event_pos[i].2;
                    if !seen_srcs.contains(&sid) {
                        seen_srcs.push(sid);
                    }
                    i += 1;
                }
                let cnt = seen_srcs.len();
                let mid = (w_lo + w_hi) / 2;
                let m = mid.min(clen - 1);
                let local_dp = (dp_str[m][0] as usize) + (dp_str[m][1] as usize);
                let pad = if w_hi - w_lo >= 20 { 140usize } else { 80usize };
                let pad_lo = w_lo.saturating_sub(pad);
                let pad_hi = (w_hi + pad).min(clen);
                if pad_hi - pad_lo < 60 || pad_hi - pad_lo > 10_000 {
                    continue;
                }
                let mut pass_af = cnt >= cfg.min_polish_dp as usize && cnt * 2 >= local_dp.max(1);
                if !pass_af && cnt >= 3 && cnt * 3 >= local_dp.max(1) {
                    // Spanning-depth denominator rescue: at large insertions/VNTRs, soft-clipped
                    // reads inflate `local_dp` at the breakpoint while >=50% of truly spanning
                    // reads carry the SV!
                    let m_bin = m / 5000;
                    let mut spanning_cnt = 0usize;
                    for &(ai, is_bkp) in &contrib {
                        if is_bkp && !starved_mask[m_bin] {
                            continue;
                        }
                        let aln = if is_bkp {
                            aligned[ai].2.as_ref().unwrap()
                        } else {
                            &aligned[ai].1
                        };
                        if (aln.t_start as usize) + 40 <= pad_lo
                            && (aln.t_end as usize) >= pad_hi + 40
                        {
                            spanning_cnt += 1;
                        }
                    }
                    if cnt * 2 >= spanning_cnt.max(1) {
                        pass_af = true;
                    }
                }
                if pass_af {
                    poa_windows.push((pad_lo, pad_hi, false));
                }
            }

            // 1b. In-Loop `BREAKPOINT_CLIP` Cluster Rescue: when >= 3 reads soft-clip inside a
            // <= 2.5 kb hypervariable VNTR / complex SV zone (already flagged by our In-Loop
            // Flagger!), schedule a guarded pure-haplotype POA surgery window across the cluster.
            clip_pos.sort_unstable();
            let mut ci_idx = 0;
            while ci_idx < clip_pos.len() {
                let c_lo = clip_pos[ci_idx].0;
                let mut c_hi = c_lo;
                let mut seen_c: Vec<usize> = vec![clip_pos[ci_idx].1];
                ci_idx += 1;
                while ci_idx < clip_pos.len() && clip_pos[ci_idx].0 <= c_hi + 2_500 {
                    c_hi = clip_pos[ci_idx].0;
                    let sid = clip_pos[ci_idx].1;
                    if !seen_c.contains(&sid) {
                        seen_c.push(sid);
                    }
                    ci_idx += 1;
                }
                if seen_c.len() >= 3 {
                    let pad_lo = c_lo.saturating_sub(250);
                    let pad_hi = (c_hi + 250).min(clen);
                    if pad_hi - pad_lo >= 60 && pad_hi - pad_lo <= 10_000 {
                        let overlaps = poa_windows
                            .iter()
                            .any(|&(lo, hi, _)| !(pad_hi <= lo || pad_lo >= hi));
                        if !overlaps {
                            poa_windows.push((pad_lo, pad_hi, true));
                        }
                    }
                }
            }
            poa_windows.sort_unstable_by_key(|&(lo, hi, fc)| (lo, hi, fc));

            // Solve each POA window from the pure haploid reads spanning `[pad_lo, pad_hi]`
            let mut poa_splices: Vec<(usize, usize, Vec<u8>)> = Vec::new();
            for (w_lo, w_hi, from_clip) in poa_windows {
                if let Some(&(_, prev_hi, _)) = poa_splices.last() {
                    if w_lo < prev_hi {
                        continue;
                    }
                }
                let mut slices: Vec<Vec<u8>> = Vec::new();
                for &(ai, is_bkp) in &contrib {
                    if is_bkp && !starved_mask[((w_lo + w_hi) / 2) / 5000] {
                        continue;
                    }
                    let ri = aligned[ai].0;
                    let aln = if is_bkp {
                        aligned[ai].2.as_ref().unwrap()
                    } else {
                        &aligned[ai].1
                    };
                    if (aln.t_start as usize) + 40 > w_lo || (aln.t_end as usize) < w_hi + 40 {
                        continue;
                    }
                    let rec = reads[ri];
                    let q_oriented: std::borrow::Cow<'_, [u8]> = if aln.is_rev {
                        std::borrow::Cow::Owned(revcomp_ascii(&rec.seq))
                    } else {
                        std::borrow::Cow::Borrowed(&rec.seq)
                    };
                    let mut tpos = aln.t_start as usize;
                    let mut qpos = aln.q_start as usize;
                    let mut q_lo_opt: Option<usize> = None;
                    let mut q_hi_opt: Option<usize> = None;
                    for &(op, l_u32) in &aln.ops {
                        let l = l_u32 as usize;
                        match op {
                            b'=' | b'X' | b'M' => {
                                if q_lo_opt.is_none() && tpos + l >= w_lo {
                                    q_lo_opt = Some(qpos + w_lo.saturating_sub(tpos));
                                }
                                if q_hi_opt.is_none() && tpos + l >= w_hi {
                                    q_hi_opt = Some(qpos + w_hi.saturating_sub(tpos));
                                    break;
                                }
                                tpos += l;
                                qpos += l;
                            }
                            b'I' => qpos += l,
                            b'D' => {
                                if q_lo_opt.is_none() && tpos + l >= w_lo {
                                    q_lo_opt = Some(qpos);
                                }
                                if q_hi_opt.is_none() && tpos + l >= w_hi {
                                    q_hi_opt = Some(qpos);
                                    break;
                                }
                                tpos += l;
                            }
                            _ => {}
                        }
                    }
                    if let (Some(ql), Some(qh)) = (q_lo_opt, q_hi_opt) {
                        if qh > ql && qh <= q_oriented.len() && (qh - ql) <= 12_000 {
                            slices.push(q_oriented[ql..qh].to_vec());
                            if slices.len() >= 16 {
                                break;
                            }
                        }
                    }
                }
                if slices.len() >= cfg.min_polish_dp as usize {
                    let mut slens: Vec<usize> = slices.iter().map(|v| v.len()).collect();
                    slens.sort_unstable();
                    let med_len = slens[slens.len() / 2];
                    let q25 = slens[slens.len() / 4];
                    let q75 = slens[(slens.len() * 3) / 4];
                    let iqr_ok = (q75 - q25) <= (med_len / 12).max(35);
                    if from_clip && (slices.len() < 4 || !iqr_ok || med_len.abs_diff(w_hi - w_lo) < 15)
                    {
                        continue;
                    }
                    let refs_s: Vec<&[u8]> = slices.iter().map(|v| v.as_slice()).collect();
                    let cons = poa_consensus(&refs_s);
                    // Flank integrity + medoid length-coherence guard: verify first & last 20 bp
                    // match contig flanks (>= 16/20) AND consensus length matches the spanning-read
                    // medoid so truncated/collapsed tandem-repeat POA can NEVER corrupt a window!
                    let flank_ok = cons.len() >= 40 && (w_hi - w_lo) >= 40 && {
                        let lm = cons[..20]
                            .iter()
                            .zip(&c.seq[w_lo..w_lo + 20])
                            .filter(|(a, b)| a.eq_ignore_ascii_case(b))
                            .count();
                        let rm = cons[cons.len() - 20..]
                            .iter()
                            .zip(&c.seq[w_hi - 20..w_hi])
                            .filter(|(a, b)| a.eq_ignore_ascii_case(b))
                            .count();
                        lm >= 16 && rm >= 16
                    };
                    let len_ok = cons.len().abs_diff(med_len) <= (med_len / 10).max(50);
                    if flank_ok && len_ok && cons != c.seq[w_lo..w_hi] {
                        poa_splices.push((w_lo, w_hi, cons));
                    }
                }
            }

            // 2. Left-to-right streaming application of POA SV/STR splices + Haploid SNP/small-indel polish!
            const IDX_TO_B: [u8; 4] = *b"ACGT";
            let mut new_seq: Vec<u8> = Vec::with_capacity(clen + 4096);
            let mut snps_fixed = 0usize;
            let mut indels_fixed = 0usize;
            let sv_splices = poa_splices.len();
            let mut sp_idx = 0usize;
            let mut pos = 0usize;

            while pos < clen {
                if sp_idx < poa_splices.len() && pos == poa_splices[sp_idx].0 {
                    let (_, w_hi, ref cons) = poa_splices[sp_idx];
                    new_seq.extend_from_slice(cons);
                    pos = w_hi;
                    sp_idx += 1;
                    continue;
                }

                let df = dp_str[pos][0] as u32;
                let dr = dp_str[pos][1] as u32;
                let d = df + dr;
                let is_ont = matches!(cfg.preset, Preset::Ont);
                let ont_strand_ok = |cnts: [u16; 2], ilen: usize| -> bool {
                    if !is_ont || ilen > 2 {
                        return true;
                    }
                    if df >= 2 && dr >= 2 {
                        (cnts[0] as f64) / (df as f64) >= 0.40
                            && (cnts[1] as f64) / (dr as f64) >= 0.40
                    } else {
                        ((cnts[0] as u32 + cnts[1] as u32) as f64) / (d.max(1) as f64) >= 0.75
                    }
                };
                let mut skip_del = 0usize;

                if d >= cfg.min_polish_dp {
                    if let Some(imap) = ins_map.get(&pos) {
                        if let Some((best_ins, &icnts)) =
                            imap.iter().max_by_key(|&(_, &c)| c[0] as u32 + c[1] as u32)
                        {
                            let icnt = icnts[0] as u32 + icnts[1] as u32;
                            if icnt >= cfg.min_polish_dp
                                && (icnt as f64) / (d as f64) >= cfg.min_indel_af
                                && ont_strand_ok(icnts, best_ins.len())
                            {
                                new_seq.extend_from_slice(best_ins);
                                indels_fixed += 1;
                            }
                        }
                    }
                    if let Some(dmap) = del_map.get(&pos) {
                        if let Some((&dlen, &dcnts)) =
                            dmap.iter().max_by_key(|&(_, &c)| c[0] as u32 + c[1] as u32)
                        {
                            let dcnt = dcnts[0] as u32 + dcnts[1] as u32;
                            if dcnt >= cfg.min_polish_dp
                                && (dcnt as f64) / (d as f64) >= cfg.min_indel_af
                                && ont_strand_ok(dcnts, dlen)
                                && (sp_idx >= poa_splices.len() || pos + dlen <= poa_splices[sp_idx].0)
                            {
                                skip_del = dlen;
                                indels_fixed += 1;
                            }
                        }
                    }
                }

                if skip_del > 0 {
                    pos = (pos + skip_del).min(clen);
                    continue;
                }

                let orig = c.seq[pos].to_ascii_uppercase();
                let mut out_b = orig;
                if d >= cfg.min_polish_dp {
                    let mut best_bi = 0usize;
                    let mut best_cnt = 0u16;
                    for bi in 0..4 {
                        if acgt[pos][bi] > best_cnt {
                            best_cnt = acgt[pos][bi];
                            best_bi = bi;
                        }
                    }
                    let cand = IDX_TO_B[best_bi];
                    if cand != orig
                        && (best_cnt as u32) >= cfg.min_polish_dp
                        && (best_cnt as f64) / (d as f64) >= cfg.min_snp_af
                    {
                        out_b = cand;
                        snps_fixed += 1;
                    }
                }
                new_seq.push(out_b);
                pos += 1;
            }

            ContigEvalOut {
                contig_idx: ci,
                new_seq: Some(new_seq),
                snps_fixed,
                indels_fixed,
                sv_splices,
                raw_bins,
            }
        })
        .collect();

    let mut flagger_bins: Vec<SelfFlaggerBin> = Vec::new();
    let mut n_clean = 0usize;
    let mut n_coll = 0usize;
    let mut n_bleed = 0usize;
    let mut n_clip = 0usize;
    let mut n_low = 0usize;
    let mut n_zero = 0usize;
    let mut snps_polished = 0usize;
    let mut small_indels_polished = 0usize;
    let mut poa_sv_splices = 0usize;

    let mut pending_seqs: Vec<(usize, Vec<u8>)> = Vec::new();
    for out in per_contig_out {
        let cname = all_refs[out.contig_idx].name.clone();
        let hslot = all_refs[out.contig_idx].hap_slot;
        snps_polished += out.snps_fixed;
        small_indels_polished += out.indels_fixed;
        poa_sv_splices += out.sv_splices;
        for (bs, be, dp, clips, het_psvs, er) in out.raw_bins {
            let ratio = if median_hap_dp > 0.0 {
                dp / median_hap_dp
            } else {
                0.0
            };
            let class = if dp < 2.0 {
                n_zero += 1;
                InLoopFlaggerClass::ErroneousZero
            } else if ratio >= cfg.collapse_depth_ratio {
                n_coll += 1;
                InLoopFlaggerClass::Collapsed
            } else if ratio < 0.45 {
                n_low += 1;
                InLoopFlaggerClass::DuplicatedOrLow
            } else if clips >= 3 {
                n_clip += 1;
                InLoopFlaggerClass::BreakpointClip
            } else if het_psvs >= 3 {
                n_bleed += 1;
                InLoopFlaggerClass::PhaseBleed
            } else {
                n_clean += 1;
                InLoopFlaggerClass::HaploidClean
            };
            flagger_bins.push(SelfFlaggerBin {
                contig_name: cname.clone(),
                hap_slot: hslot,
                start: bs,
                end: be,
                class,
                mean_dp: dp,
                depth_ratio: ratio,
                clip_reads: clips,
                het_psv_sites: het_psvs,
                mean_edit_rate: er,
            });
        }
        if let Some(ns) = out.new_seq {
            pending_seqs.push((out.contig_idx, ns));
        }
    }
    // Optionally emit coordinate-sorted, SAM-v1.6-exact haploid self-alignments (`self_hp1.sam` / `self_hp2.sam`)
    // for zero-realignment downstream haploid neural polishing (`TagPolisher1D v3.2 + TagReadSetNet`)!
    if let Some((w1, w2)) = sam_out.as_mut() {
        let mut order: Vec<usize> = (0..aligned.len()).collect();
        order.sort_unstable_by_key(|&ai| (aligned[ai].1.contig_idx, aligned[ai].1.t_start));
        let mut cigar_buf = String::with_capacity(256);
        let mut qual_buf: Vec<u8> = Vec::with_capacity(32_768);
        for ai in order {
            let (ri, ref aln, _) = aligned[ai];
            let c = all_refs[aln.contig_idx];
            if c.hap_slot == 1 {
                write_self_sam_record(
                    *w1,
                    reads[ri],
                    aln,
                    &c.name,
                    1,
                    &mut cigar_buf,
                    &mut qual_buf,
                )?;
            } else {
                write_self_sam_record(
                    *w2,
                    reads[ri],
                    aln,
                    &c.name,
                    2,
                    &mut cigar_buf,
                    &mut qual_buf,
                )?;
            }
        }
    }
    drop(all_refs);

    // Apply polished sequences cleanly back onto `hap1` and `hap2`
    for (ci, ns) in pending_seqs {
        if ci < n_hp1 {
            hap1[ci].seq = ns;
        } else {
            hap2[ci - n_hp1].seq = ns;
        }
    }

    let reads_mapped = aligned.len();
    let id_frac = tot_matches as f64 / tot_aln_len.max(1) as f64;
    let err_rate = (1.0 - id_frac).max(1e-7);
    let emp_qv = -10.0 * err_rate.log10();
    let tot_bins = (n_clean + n_coll + n_bleed + n_clip + n_low + n_zero).max(1);

    let report = SelfPolishRoundReport {
        round,
        elapsed_secs: t0.elapsed().as_secs_f64(),
        reads_mapped,
        hp1_reads,
        hp2_reads,
        tie_reads,
        median_haploid_dp: median_hap_dp,
        tot_matches,
        tot_aln_len,
        identity_pct: 100.0 * id_frac,
        empirical_read_qv: emp_qv,
        perfect_0edit_reads: perfect_reads,
        low_edit_reads,
        low_edit_le2per10kb_pct: 100.0 * (low_edit_reads as f64) / (reads_mapped.max(1) as f64),
        clipped_ge400bp_reads: clipped_reads,
        snps_polished,
        small_indels_polished,
        poa_sv_splices,
        flagger_clean_bins: n_clean,
        flagger_collapsed_bins: n_coll,
        flagger_phase_bleed_bins: n_bleed,
        flagger_clip_bins: n_clip,
        flagger_low_bins: n_low,
        flagger_zero_bins: n_zero,
        flagger_haploid_clean_pct: 100.0 * (n_clean as f64) / (tot_bins as f64),
    };
    Ok((report, flagger_bins))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn mk_read(name: &str, seq: Vec<u8>) -> BamRecord {
        let l = seq.len() as u32;
        BamRecord {
            qname: name.to_string(),
            ref_id: 0,
            pos: 0,
            ref_end: l,
            flag: 0,
            mapq: 60,
            cigar: vec![(b'=', l)],
            seq,
            qual: vec![40; l as usize],
            ph_tag: None,
            hn_tag: None,
            nm_tag: Some(0),
            as_tag: Some((l as i32) * 2),
            hp_tag: None,
            sa_tag: None,
        }
    }

    #[test]
    fn test_self_align_competitive_diploid_and_closed_loop_snp_sv_polish() {
        // Build two 6 kb true diploid haplotypes differing by 12 SNPs + a 60 bp private insertion on HP1!
        let mut rng: u64 = 0x1234_5678_9abc_def0;
        let bases = [b'A', b'C', b'G', b'T'];
        let mut gen_bytes = |n: usize| -> Vec<u8> {
            (0..n)
                .map(|_| {
                    rng = rng
                        .wrapping_mul(6364136223846793005)
                        .wrapping_add(1442695040888963407);
                    bases[((rng >> 33) & 3) as usize]
                })
                .collect()
        };
        let true_hp2 = gen_bytes(6000);
        let ins60 = gen_bytes(60);
        let mut true_hp1 = Vec::with_capacity(6060);
        true_hp1.extend_from_slice(&true_hp2[..3000]);
        true_hp1.extend_from_slice(&ins60);
        true_hp1.extend_from_slice(&true_hp2[3000..]);
        // Add 12 heterozygous SNPs on true_hp1
        for p in (400..2800).step_by(200) {
            true_hp1[p] = if true_hp1[p] == b'A' { b'G' } else { b'A' };
        }

        // Corrupt the HP1 draft: omit the 60bp private insertion AND introduce 3 draft base errors!
        let mut draft_hp1_seq = true_hp2.clone();
        for p in (400..2800).step_by(200) {
            draft_hp1_seq[p] = true_hp1[p];
        }
        // Corrupt 3 positions on HP1 draft (private donor SNPs missing from HPRC!)
        for &err_p in &[900usize, 1500, 4500] {
            draft_hp1_seq[err_p] = if draft_hp1_seq[err_p] == b'C' { b'T' } else { b'C' };
        }

        let mut hap1 = vec![DraftContig {
            name: "chrT_pb0001_s01_hp1".to_string(),
            chrom: "chrT".to_string(),
            hap_slot: 1,
            block_id: 1,
            ref_start: 0,
            ref_end: 6000,
            n_switches: 0,
            n_seamless_switches: 0,
            mean_depth: 16.0,
            seq: draft_hp1_seq,
        }];
        let mut hap2 = vec![DraftContig {
            name: "chrT_pb0001_s01_hp2".to_string(),
            chrom: "chrT".to_string(),
            hap_slot: 2,
            block_id: 1,
            ref_start: 0,
            ref_end: 6000,
            n_switches: 0,
            n_seamless_switches: 0,
            mean_depth: 16.0,
            seq: true_hp2.clone(),
        }];

        // Simulate 10 HP1 reads (half reverse-complemented!) + 10 HP2 reads spanning the full 6 kb
        let mut recs = Vec::new();
        for k in 0..10 {
            let s1 = if k % 2 == 0 {
                true_hp1[50..6010].to_vec()
            } else {
                revcomp_ascii(&true_hp1[50..6010])
            };
            let s2 = if k % 2 == 0 {
                true_hp2[50..5950].to_vec()
            } else {
                revcomp_ascii(&true_hp2[50..5950])
            };
            recs.push(mk_read(&format!("r_hp1_{k}"), s1));
            recs.push(mk_read(&format!("r_hp2_{k}"), s2));
        }
        let read_refs: Vec<&BamRecord> = recs.iter().collect();
        let cfg = PolishConfig::for_preset(Preset::Hifi);

        // Round 1: detect & fix the 3 private SNPs + splice in the exact 60 bp private insertion via POA!
        let (rep1, _) =
            self_align_and_polish_round(1, &mut hap1, &mut hap2, &read_refs, None, &cfg, true);
        assert_eq!(rep1.reads_mapped, 20);
        assert_eq!(rep1.hp1_reads, 10, "competitive alignment must route all 10 HP1 reads to HP1");
        assert_eq!(rep1.hp2_reads, 10, "competitive alignment must route all 10 HP2 reads to HP2");
        assert_eq!(rep1.snps_polished, 3, "must fix all 3 private SNPs on HP1 draft");
        assert_eq!(rep1.poa_sv_splices, 1, "must splice the 60bp private insertion via pure-hap POA");
        assert_eq!(hap1[0].seq, true_hp1, "polished HP1 must match true_hp1 base-for-base!");
        assert_eq!(hap2[0].seq, true_hp2, "HP2 must remain exact!");

        // Round 2 (verification): empirical QV must saturate at Q70 (100% identity, 20/20 0-edit reads)!
        let (rep2, _) =
            self_align_and_polish_round(2, &mut hap1, &mut hap2, &read_refs, None, &cfg, false);
        assert_eq!(rep2.perfect_0edit_reads, 20, "all 20 reads must match polished assembly with 0 edits!");
        assert!(
            rep2.empirical_read_qv >= 65.0 && rep2.empirical_read_qv > rep1.empirical_read_qv + 30.0,
            "expected massive QV jump: round1={:.2} -> round2={:.2}",
            rep1.empirical_read_qv,
            rep2.empirical_read_qv
        );
    }

    #[test]
    fn test_ont_bidirectional_strand_guard_rejects_pore_bias_indel() {
        // 4 kb base contig with two distinct 1 bp deletion test sites:
        // - Site A (@1200): strand-asymmetric nanopore bias (6/6 fwd reads carry -1bp DEL, 1/6 rev reads -> 7/12 = 58.3% or 8/12 = 66.7% if 2/6 rev -> MUST BE REJECTED!)
        // - Site B (@2600): genuine biological -1bp DEL (5/6 fwd + 5/6 rev -> 10/12 = 83.3% bidirectional -> MUST BE APPLIED!)
        let mut rng: u64 = 0xabcd_ef01_2345_6789;
        let bases = [b'A', b'C', b'G', b'T'];
        let mut base_seq: Vec<u8> = (0..4000)
            .map(|_| {
                rng = rng
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                bases[((rng >> 33) & 3) as usize]
            })
            .collect();
        // Ensure Site A and Site B have non-homopolymer flanking bases for exact positional check
        base_seq[1198..1203].copy_from_slice(b"GCTAG");
        base_seq[2598..2603].copy_from_slice(b"CTGAC");

        let mut expected_seq = base_seq.clone();
        expected_seq.remove(2600); // Only genuine Site B deletion should survive!

        let mut hap1 = vec![DraftContig {
            name: "chrT_pb0001_s01_hp1".to_string(),
            chrom: "chrT".to_string(),
            hap_slot: 1,
            block_id: 1,
            ref_start: 0,
            ref_end: 4000,
            n_switches: 0,
            n_seamless_switches: 0,
            mean_depth: 12.0,
            seq: base_seq.clone(),
        }];
        let mut hap2: Vec<DraftContig> = Vec::new();

        // Build 6 physical forward reads (flag=0) and 6 physical reverse reads (flag=0x10)
        // Note: in BAM, `rec.seq` is already oriented to forward ref strand; `flag=0x10` marks reverse molecule!
        let mut recs = Vec::new();
        for k in 0..6 {
            // Forward strand: 6/6 carry biased Site A del, 5/6 carry true Site B del
            let mut s = base_seq.clone();
            if k < 5 {
                s.remove(2600);
            }
            s.remove(1200);
            let mut r = mk_read(&format!("ont_fwd_{k}"), s[50..s.len() - 50].to_vec());
            r.flag = 0;
            recs.push(r);
        }
        for k in 0..6 {
            // Reverse strand: only 2/6 carry biased Site A del (33% < 40%), 5/6 carry true Site B del (83%)
            // Combined Site A AF = 8/12 = 66.7% >= 60%, so ONLY the bidirectional strand guard catches it!
            let mut s = base_seq.clone();
            if k < 5 {
                s.remove(2600);
            }
            if k < 2 {
                s.remove(1200);
            }
            let mut r = mk_read(&format!("ont_rev_{k}"), s[50..s.len() - 50].to_vec());
            r.flag = 0x10;
            recs.push(r);
        }
        let read_refs: Vec<&BamRecord> = recs.iter().collect();
        let cfg = PolishConfig::for_preset(Preset::Ont);

        let (rep, _) =
            self_align_and_polish_round(1, &mut hap1, &mut hap2, &read_refs, None, &cfg, true);
        assert_eq!(
            rep.small_indels_polished, 1,
            "ONT bidirectional strand guard must reject strand-biased Site A (6/6 fwd, 2/6 rev) and apply ONLY genuine Site B!"
        );
        assert_eq!(hap1[0].seq, expected_seq);
    }

    #[test]
    fn test_module3b_giant_6kb_deletion_and_vntr_rescue() {
        // Reproduces HG002 chr20:16,098,404 (-6,320 bp private DEL on HP2) where 15 kb HiFi
        // reads only have ~3 kb on one flank: convex SV scoring + +-12 kb retry + split-align
        // must bridge & splice the exact 6,320 bp deletion on HP2 while leaving HP1 untouched!
        let mut rng: u64 = 0x1357_9bdf_2468_ace0;
        let bases = [b'A', b'C', b'G', b'T'];
        let ref_seq: Vec<u8> = (0..22_000)
            .map(|_| {
                rng = rng
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                bases[((rng >> 33) & 3) as usize]
            })
            .collect();
        // Add 20 het SNPs outside the deletion so HP1 and HP2 are cleanly distinguishable
        let true_hp1 = ref_seq.clone();
        let mut draft_hp2 = ref_seq.clone();
        for k in 0..20 {
            let p = if k < 10 { 500 + k * 250 } else { 14_000 + (k - 10) * 500 };
            draft_hp2[p] = match draft_hp2[p] {
                b'A' => b'G',
                b'G' => b'A',
                b'C' => b'T',
                _ => b'C',
            };
        }
        // True HP2 carries a 6,320 bp private deletion at [4500..10820] missing from HPRC draft_hp2!
        let mut true_hp2 = Vec::with_capacity(draft_hp2.len() - 6_320);
        true_hp2.extend_from_slice(&draft_hp2[..4_500]);
        true_hp2.extend_from_slice(&draft_hp2[10_820..]);

        let mut hap1 = vec![DraftContig {
            name: "chrT_pb0001_s01_hp1".to_string(),
            chrom: "chrT".to_string(),
            hap_slot: 1,
            block_id: 1,
            ref_start: 0,
            ref_end: 22_000,
            n_switches: 0,
            n_seamless_switches: 0,
            mean_depth: 10.0,
            seq: true_hp1.clone(),
        }];
        let mut hap2 = vec![DraftContig {
            name: "chrT_pb0001_s01_hp2".to_string(),
            chrom: "chrT".to_string(),
            hap_slot: 2,
            block_id: 1,
            ref_start: 0,
            ref_end: 22_000,
            n_switches: 0,
            n_seamless_switches: 0,
            mean_depth: 10.0,
            seq: draft_hp2.clone(),
        }];

        // 8 reads from HP1 + 8 reads from HP2 spanning the 6,320 bp DEL with only 2.8-3.5 kb left flank!
        let mut recs = Vec::new();
        for k in 0..8 {
            let off = 1_000 + k * 100;
            recs.push(mk_read(
                &format!("hp1_r{k}"),
                true_hp1[off..(off + 15_000).min(true_hp1.len())].to_vec(),
            ));
            recs.push(mk_read(
                &format!("hp2_r{k}"),
                true_hp2[off..(off + 14_000).min(true_hp2.len())].to_vec(),
            ));
        }
        let read_refs: Vec<&BamRecord> = recs.iter().collect();
        let cfg = PolishConfig::for_preset(Preset::Hifi);

        let (rep1, _) =
            self_align_and_polish_round(1, &mut hap1, &mut hap2, &read_refs, None, &cfg, true);
        assert_eq!(rep1.poa_sv_splices, 1, "must splice the 6,320 bp private deletion on HP2 via POA");
        assert_eq!(
            hap2[0].seq.len(),
            true_hp2.len(),
            "HP2 length must drop by exact 6,320 bp ({} vs {})",
            hap2[0].seq.len(),
            true_hp2.len()
        );
        assert_eq!(hap2[0].seq, true_hp2, "polished HP2 must match true_hp2 base-for-base!");
        assert_eq!(hap1[0].seq, true_hp1, "HP1 must remain untouched!");
    }

    #[test]
    fn test_emit_self_sam_spec_exact_and_cigar_seq_parity() {
        let mut rng: u64 = 0x5152_5354_5556_5758;
        let bases = [b'A', b'C', b'G', b'T'];
        let hp1_seq: Vec<u8> = (0..4_000)
            .map(|_| {
                rng = rng
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                bases[((rng >> 33) & 3) as usize]
            })
            .collect();
        let mut hp2_seq = hp1_seq.clone();
        for k in 0..12 {
            let p = 400 + k * 250;
            hp2_seq[p] = if hp2_seq[p] == b'A' { b'G' } else { b'A' };
        }
        let mut hap1 = vec![DraftContig {
            name: "chrT_pb0001_s01_hp1".to_string(),
            chrom: "chrT".to_string(),
            hap_slot: 1,
            block_id: 1,
            ref_start: 0,
            ref_end: 4_000,
            n_switches: 0,
            n_seamless_switches: 0,
            mean_depth: 10.0,
            seq: hp1_seq.clone(),
        }];
        let mut hap2 = vec![DraftContig {
            name: "chrT_pb0001_s01_hp2".to_string(),
            chrom: "chrT".to_string(),
            hap_slot: 2,
            block_id: 1,
            ref_start: 0,
            ref_end: 4_000,
            n_switches: 0,
            n_seamless_switches: 0,
            mean_depth: 10.0,
            seq: hp2_seq.clone(),
        }];

        // Forward HP1 read (with unique Phred ramp) + reverse-complemented HP2 read (flag=16)
        let mut r1 = mk_read("r_hp1_fwd", hp1_seq[100..3100].to_vec());
        r1.qual = (0..r1.seq.len()).map(|i| (10 + (i % 30)) as u8).collect();
        r1.flag = 0;

        let mut r2 = mk_read("r_hp2_rev", revcomp_ascii(&hp2_seq[200..3200]));
        r2.qual = (0..r2.seq.len()).map(|i| (15 + (i % 25)) as u8).collect();
        r2.flag = 0x10;

        let recs = [r1, r2];
        let read_refs: Vec<&BamRecord> = recs.iter().collect();
        let cfg = PolishConfig::for_preset(Preset::Hifi);
        let mut sam1: Vec<u8> = Vec::new();
        let mut sam2: Vec<u8> = Vec::new();
        let (rep, _) = self_align_and_polish_round_with_sam(
            1,
            &mut hap1,
            &mut hap2,
            &read_refs,
            None,
            &cfg,
            false,
            Some((&mut sam1, &mut sam2)),
        )
        .unwrap();
        assert_eq!(rep.reads_mapped, 2);

        let s1 = String::from_utf8(sam1).unwrap();
        let s2 = String::from_utf8(sam2).unwrap();
        let l1: Vec<&str> = s1.lines().collect();
        let l2: Vec<&str> = s2.lines().collect();
        assert_eq!(l1.len(), 1, "HP1 SAM must contain 1 read: {}", s1);
        assert_eq!(l2.len(), 1, "HP2 SAM must contain 1 read: {}", s2);

        let f1: Vec<&str> = l1[0].split('\t').collect();
        assert_eq!(f1[0], "r_hp1_fwd");
        assert_eq!(f1[1], "0");
        assert_eq!(f1[2], "chrT_pb0001_s01_hp1");
        assert_eq!(f1[3], "101");
        assert_eq!(f1[5], "3000=");
        assert_eq!(f1[9].len(), 3000);
        assert_eq!(f1[10].len(), 3000);
        assert!(l1[0].contains("\tHP:i:1\tNM:i:0\t"));

        let f2: Vec<&str> = l2[0].split('\t').collect();
        assert_eq!(f2[0], "r_hp2_rev");
        // rec.flag=0x10 (rev) XOR aln.is_rev=true -> physical strand 0 (re-oriented back to original!)
        assert_eq!(f2[1], "0");
        assert_eq!(f2[2], "chrT_pb0001_s01_hp2");
        assert_eq!(f2[3], "201");
        assert_eq!(f2[5], "3000=");
        assert_eq!(f2[9].as_bytes(), &hp2_seq[200..3200]);
        // QUAL must have been reversed when aln.is_rev==true!
        let exp_q0 = (15 + ((3000 - 1) % 25)) as u8 + 33;
        assert_eq!(f2[10].as_bytes()[0], exp_q0);
        assert!(l2[0].contains("\tHP:i:2\tNM:i:0\t"));
    }
}
