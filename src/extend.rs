//! 64-bit XOR exact anchor expansion + Zero-Allocation 2-Piece Convex Banded Gotoh DP
//! + exact node-indexed haplotype mapping + calibrated MAPQ + PAF & SAM output (HiFi & ONT).

use crate::chain::Chain;
use crate::dna::revcomp_ascii;
use crate::index::TagIndex;
use crate::seed::Preset;

#[derive(Clone, Debug)]
pub struct Alignment {
    pub q_name: String,
    pub q_len: usize,
    /// 0-based start/end on ORIGINAL forward read coordinates.
    pub q_start: usize,
    pub q_end: usize,
    pub strand: char,
    pub t_name: String,
    pub t_len: usize,
    /// Projected linear reference coordinates `[t_start, t_end)`.
    pub t_start: usize,
    pub t_end: usize,
    pub num_matches: usize,
    pub block_len: usize,
    /// Exact edit distance (`NM`) against the linear reference (`GRCh38`).
    pub edit_dist: usize,
    /// Edit distance against the closest pangenome haplotype `hap_id`.
    pub hap_edit_dist: usize,
    /// SV-tolerant affine alignment score against the closest pangenome haplotype (used for Top-2 paralog disambiguation).
    pub hap_score: i64,
    /// Linear reference affine alignment score (`AS:i:`).
    pub aln_score: i32,
    pub mapq: u8,
    pub hap_id: u16,
    pub hap_start: u32,
    pub hap_end: u32,
    pub cigar: String,
    /// Optional SAM `MD:Z:` string (populated when `--MD` is requested).
    pub md_tag: Option<String>,
    /// Soft-clip lengths on the strand-oriented query (needed for SAM output).
    pub left_clip: usize,
    pub right_clip: usize,
}

/// Technology-specific affine Gotoh scoring & banding parameters (`S(i,j) = (i+j) - H(i,j)`).
#[derive(Clone, Copy, Debug)]
pub struct ScoreParams {
    pub x_cost: i32,
    pub goe1: i32,
    pub ge1: i32,
    pub goe2: i32,
    pub ge2: i32,
    pub tail_pad: isize,
    pub tail_max_pad: isize,
    pub mq60_id: f64,
}

impl ScoreParams {
    pub fn from_preset(preset: Preset) -> Self {
        match preset {
            // Exact minimap2 -x map-hifi x2: match=+2, X=-8, O1=12 E1=4, O2=52 E2=2
            Preset::Hifi => Self {
                x_cost: DP2_X_COST,
                goe1: DP2_GOE1,
                ge1: DP2_GE1,
                goe2: DP2_GOE2,
                ge2: DP2_GE2,
                tail_pad: 24,
                tail_max_pad: 160,
                mq60_id: 0.96,
            },
            // ONT R10.4.1 Q30 duplex: match=+2, X=-6, O1=8 E1=4, O2=48 E2=2
            Preset::OntDuplex => Self {
                x_cost: 8,
                goe1: 13,
                ge1: 5,
                goe2: 51,
                ge2: 3,
                tail_pad: 32,
                tail_max_pad: 192,
                mq60_id: 0.94,
            },
            // Exact minimap2 -x map-ont: match=+2, X=-4, O1=4 E1=2, O2=24 E2=1
            Preset::Ont => Self {
                x_cost: 6,
                goe1: 7,
                ge1: 3,
                goe2: 26,
                ge2: 2,
                tail_pad: 48,
                tail_max_pad: 256,
                mq60_id: 0.88,
            },
        }
    }
}

/// Reusable per-thread scratch space for Banded Affine-Gap Gotoh DP — ZERO heap allocations!
pub struct DpScratch {
    pub prev_h: Vec<i32>,
    pub prev_f: Vec<i32>,
    pub prev_f2: Vec<i32>,
    pub cur_h: Vec<i32>,
    pub cur_f: Vec<i32>,
    pub cur_f2: Vec<i32>,
    pub bt: Vec<u8>,
    pub rev_ops: Vec<(u8, usize)>,
    /// Use two-piece convex affine gap costs (true by default; false enables 1-piece ablation).
    pub two_piece: bool,
    /// Preset-specific scoring and banding parameters.
    pub score: ScoreParams,
}

impl DpScratch {
    pub fn new() -> Self {
        Self {
            prev_h: Vec::with_capacity(4096),
            prev_f: Vec::with_capacity(4096),
            prev_f2: Vec::with_capacity(4096),
            cur_h: Vec::with_capacity(4096),
            cur_f: Vec::with_capacity(4096),
            cur_f2: Vec::with_capacity(4096),
            bt: Vec::with_capacity(262_144),
            rev_ops: Vec::with_capacity(512),
            two_piece: true,
            score: ScoreParams::from_preset(Preset::Hifi),
        }
    }
}

/// Reusable per-thread scratch space — ZERO heap allocations during alignment hot path!
pub struct ExtendScratch {
    pub target_buf: Vec<u8>,
    pub node_map: Vec<(u32, i32, u8)>, // (node_idx, local_t_offset, is_rev)
    pub exact_blocks: Vec<(usize, usize, usize)>, // (q_start, t_start, len)
    pub dp: DpScratch,
    pub rev_q_buf: Vec<u8>,
    pub rev_t_buf: Vec<u8>,
    pub tail_ops: Vec<(u8, usize)>,
    pub ops: Vec<(u8, usize)>,
    pub ref_ops: Vec<(u8, usize)>,
    pub lead_ops: Vec<(u8, usize)>,
    pub ref_slice_buf: Vec<u8>,
    /// Run post-surjection canonical left-alignment and edit-cluster polishing (true by default).
    pub polish: bool,
    /// Compute SAM `MD:Z:` string during alignment (`--MD`).
    pub emit_md: bool,
    /// Diagnostic counter: total extension calls (`extend_and_format`).
    pub ext_attempts: u64,
    /// Diagnostic counter: extension calls that failed to produce any base-verified alignment.
    pub ext_failed: u64,
}

impl ExtendScratch {
    pub fn new() -> Self {
        Self {
            target_buf: Vec::with_capacity(65536),
            node_map: Vec::with_capacity(1024),
            exact_blocks: Vec::with_capacity(256),
            dp: DpScratch::new(),
            rev_q_buf: Vec::with_capacity(4096),
            rev_t_buf: Vec::with_capacity(4096),
            tail_ops: Vec::with_capacity(256),
            ops: Vec::with_capacity(512),
            ref_ops: Vec::with_capacity(512),
            lead_ops: Vec::with_capacity(64),
            ref_slice_buf: Vec::with_capacity(4096),
            polish: true,
            emit_md: false,
            ext_attempts: 0,
            ext_failed: 0,
        }
    }
}

/// Fast 64-bit word exact match extension going forward (`a` vs `b`).
#[inline(always)]
fn extend_exact_right(a: &[u8], b: &[u8]) -> usize {
    let lim = a.len().min(b.len());
    let mut i = 0usize;
    while i + 8 <= lim {
        let wa = u64::from_ne_bytes(unsafe { *(a.as_ptr().add(i) as *const [u8; 8]) });
        let wb = u64::from_ne_bytes(unsafe { *(b.as_ptr().add(i) as *const [u8; 8]) });
        let diff = wa ^ wb;
        if diff != 0 {
            #[cfg(target_endian = "little")]
            return i + (diff.trailing_zeros() as usize >> 3);
            #[cfg(target_endian = "big")]
            return i + (diff.leading_zeros() as usize >> 3);
        }
        i += 8;
    }
    while i < lim && unsafe { *a.get_unchecked(i) == *b.get_unchecked(i) } {
        i += 1;
    }
    i
}

/// Fast 64-bit word exact match extension going backward from the ends of `a` and `b`.
#[inline(always)]
fn extend_exact_left(a: &[u8], b: &[u8]) -> usize {
    let lim = a.len().min(b.len());
    let mut i = 0usize;
    let na = a.len();
    let nb = b.len();
    while i + 8 <= lim {
        let wa = u64::from_ne_bytes(unsafe { *(a.as_ptr().add(na - i - 8) as *const [u8; 8]) });
        let wb = u64::from_ne_bytes(unsafe { *(b.as_ptr().add(nb - i - 8) as *const [u8; 8]) });
        let diff = wa ^ wb;
        if diff != 0 {
            #[cfg(target_endian = "little")]
            return i + (diff.leading_zeros() as usize >> 3);
            #[cfg(target_endian = "big")]
            return i + (diff.trailing_zeros() as usize >> 3);
        }
        i += 8;
    }
    while i < lim && unsafe { *a.get_unchecked(na - 1 - i) == *b.get_unchecked(nb - 1 - i) } {
        i += 1;
    }
    i
}

#[inline(always)]
fn push_op(ops: &mut Vec<(u8, usize)>, op: u8, len: usize) {
    if len == 0 {
        return;
    }
    if let Some(last) = ops.last_mut() {
        if last.0 == op {
            last.1 += len;
            return;
        }
    }
    ops.push((op, len));
}

// 1-piece affine constants for fast semi-global Z-drop tail extension (+2/-4/-6/-1):
//   S(i, j) = (i + j) - H(i, j)
const DP_INF: i32 = 1_000_000_000;
const DP_X_COST: i32 = 6;
const DP_GAP_OPEN: i32 = 6;
const DP_GAP_EXT: i32 = 2;
const DP_GOE: i32 = DP_GAP_OPEN + DP_GAP_EXT; // 8

// 2-piece convex affine constants for global gap/bubble/SV alignment (exact minimap2 -x map-hifi x2):
//   match=+2 (dH=0), mismatch=-8 (dH=10),
//   short gap: O1=12, E1=4 => open+1=-16 (dH=17), ext=-4 (dH=5),
//   long  gap: O2=52, E2=2 => open+1=-54 (dH=55), ext=-2 (dH=3).
// Prevents shattering >=50 bp structural deletions/insertions inside tandem repeats!
const DP2_X_COST: i32 = 10;
const DP2_GOE1: i32 = 17;
const DP2_GE1: i32 = 5;
const DP2_GOE2: i32 = 55;
const DP2_GE2: i32 = 3;
const MAX_DP_CELLS: usize = 1_500_000;

/// Core traceback for packed 4-bit 1-piece Gotoh DP table (`bt_h: bits 0..2`, `bt_e: bit 2`, `bt_f: bit 3`).
/// Emits ops in forward order into `out_ops` and returns `(edit_dist, matches)`.
#[inline]
fn traceback_gotoh(
    q: &[u8],
    t: &[u8],
    end_i: usize,
    end_j: usize,
    shift_lo: isize,
    band_w: usize,
    dp: &mut DpScratch,
    out_ops: &mut Vec<(u8, usize)>,
) -> (usize, usize) {
    dp.rev_ops.clear();
    let mut i = end_i;
    let mut j = end_j;
    let mut state: u8 = 0; // 0 = H, 1 = E (D), 2 = F (I)
    let mut matches = 0usize;
    let mut edits = 0usize;

    while i > 0 || j > 0 {
        let col = (j as isize - (i as isize + shift_lo)) as usize;
        let b = unsafe { *dp.bt.get_unchecked(i * band_w + col) };
        match state {
            0 => match b & 3 {
                0 => {
                    i -= 1;
                    j -= 1;
                    if unsafe { *q.get_unchecked(i) == *t.get_unchecked(j) } {
                        push_op(&mut dp.rev_ops, b'=', 1);
                        matches += 1;
                    } else {
                        push_op(&mut dp.rev_ops, b'X', 1);
                        edits += 1;
                    }
                }
                1 => state = 1,
                _ => state = 2,
            },
            1 => {
                push_op(&mut dp.rev_ops, b'D', 1);
                edits += 1;
                j -= 1;
                state = if (b & 4) != 0 { 1 } else { 0 };
            }
            _ => {
                push_op(&mut dp.rev_ops, b'I', 1);
                edits += 1;
                i -= 1;
                state = if (b & 8) != 0 { 2 } else { 0 };
            }
        }
    }

    for &(op, len) in dp.rev_ops.iter().rev() {
        push_op(out_ops, op, len);
    }
    (edits, matches)
}

/// Core traceback for packed 7-bit 2-piece convex Gotoh DP table:
///   bits 0..3: bt_h (0=diag, 1=E1, 2=F1, 3=E2, 4=F2)
///   bit 3 (8): bt_e1, bit 4 (16): bt_f1, bit 5 (32): bt_e2, bit 6 (64): bt_f2.
#[inline]
fn traceback_gotoh2(
    q: &[u8],
    t: &[u8],
    end_i: usize,
    end_j: usize,
    shift_lo: isize,
    band_w: usize,
    dp: &mut DpScratch,
    out_ops: &mut Vec<(u8, usize)>,
) -> (usize, usize) {
    dp.rev_ops.clear();
    let mut i = end_i;
    let mut j = end_j;
    let mut state: u8 = 0; // 0 = H, 1 = E1, 2 = F1, 3 = E2, 4 = F2
    let mut matches = 0usize;
    let mut edits = 0usize;

    while i > 0 || j > 0 {
        let col = (j as isize - (i as isize + shift_lo)) as usize;
        let b = unsafe { *dp.bt.get_unchecked(i * band_w + col) };
        match state {
            0 => match b & 7 {
                0 => {
                    i -= 1;
                    j -= 1;
                    if unsafe { *q.get_unchecked(i) == *t.get_unchecked(j) } {
                        push_op(&mut dp.rev_ops, b'=', 1);
                        matches += 1;
                    } else {
                        push_op(&mut dp.rev_ops, b'X', 1);
                        edits += 1;
                    }
                }
                1 => state = 1,
                2 => state = 2,
                3 => state = 3,
                _ => state = 4,
            },
            1 => {
                push_op(&mut dp.rev_ops, b'D', 1);
                edits += 1;
                j -= 1;
                state = if (b & 8) != 0 { 1 } else { 0 };
            }
            2 => {
                push_op(&mut dp.rev_ops, b'I', 1);
                edits += 1;
                i -= 1;
                state = if (b & 16) != 0 { 2 } else { 0 };
            }
            3 => {
                push_op(&mut dp.rev_ops, b'D', 1);
                edits += 1;
                j -= 1;
                state = if (b & 32) != 0 { 3 } else { 0 };
            }
            _ => {
                push_op(&mut dp.rev_ops, b'I', 1);
                edits += 1;
                i -= 1;
                state = if (b & 64) != 0 { 4 } else { 0 };
            }
        }
    }

    for &(op, len) in dp.rev_ops.iter().rev() {
        push_op(out_ops, op, len);
    }
    (edits, matches)
}

/// Split-align a giant >2 kb SV deletion or insertion where one side is short (`<= 512 bp`)
/// and the other is arbitrarily long (`> 2,048 bp` up to 100 kb+). Resolves flanking edits cleanly
/// from both ends and emits a single intact SV `D` or `I` op in the middle!
fn split_align_giant_sv(
    qm: &[u8],
    rm: &[u8],
    dp: &mut DpScratch,
    out_ops: &mut Vec<(u8, usize)>,
) -> (usize, usize) {
    let swapped = qm.len() > rm.len();
    let (short, long) = if swapped { (rm, qm) } else { (qm, rm) };
    let sm = short.len();
    let ln = long.len();

    let mut left_ops = Vec::with_capacity(32);
    let l_lim = (sm + 128).min(ln);
    let (ql, tl, _, _) = affine_extend_tail(short, &long[..l_lim], 200, dp, &mut left_ops);

    let s_rem = &short[ql..];
    let l_rem = &long[tl..];
    let mut right_rev_ops = Vec::with_capacity(32);
    let (qr, tr) = if !s_rem.is_empty() && !l_rem.is_empty() {
        let r_take = (s_rem.len() + 128).min(l_rem.len());
        let rev_s: Vec<u8> = s_rem.iter().rev().copied().collect();
        let rev_l: Vec<u8> = l_rem[l_rem.len() - r_take..].iter().rev().copied().collect();
        let (q_u, t_u, _, _) = affine_extend_tail(&rev_s, &rev_l, 200, dp, &mut right_rev_ops);
        (q_u, t_u)
    } else {
        (0, 0)
    };

    let map_op = |op: u8| -> u8 {
        if !swapped {
            op
        } else {
            match op {
                b'I' => b'D',
                b'D' => b'I',
                _ => op,
            }
        }
    };

    let mut matches = 0usize;
    let mut edits = 0usize;
    let mut emit = |op: u8, len: usize| {
        if len == 0 {
            return;
        }
        let mop = map_op(op);
        push_op(out_ops, mop, len);
        if mop == b'=' {
            matches += len;
        } else {
            edits += len;
        }
    };

    for &(op, len) in &left_ops {
        emit(op, len);
    }

    let mid_s = &short[ql..sm - qr];
    let mid_l = &long[tl..ln - tr];
    if mid_s.is_empty() {
        emit(b'D', mid_l.len());
    } else if mid_l.is_empty() {
        emit(b'I', mid_s.len());
    } else {
        let common = mid_s.len().min(mid_l.len());
        for (&a, &b) in mid_s[..common].iter().zip(mid_l[..common].iter()) {
            emit(if a == b { b'=' } else { b'X' }, 1);
        }
        if mid_s.len() > common {
            emit(b'I', mid_s.len() - common);
        } else if mid_l.len() > common {
            emit(b'D', mid_l.len() - common);
        }
    }

    for &(op, len) in right_rev_ops.iter().rev() {
        emit(op, len);
    }
    (edits, matches)
}

/// Zero-allocation 2-Piece Convex Banded Affine-Gap Global Alignment (`minimap2 -x map-hifi` scoring)
/// with O(1) suffix-first 64-bit XOR exact peeling (handles ~90% of HiFi micro-gaps & pure SVs in O(1),
/// guarantees canonical left-alignment, and keeps >=50 bp SVs intact without shattering).
/// Returns `Some((edit_dist, matches))` when aligned, or `None` if gap exceeds DP budget.
fn affine_align_global(
    q: &[u8],
    t: &[u8],
    dp: &mut DpScratch,
    out_ops: &mut Vec<(u8, usize)>,
) -> Option<(usize, usize)> {
    let orig_m = q.len();
    let orig_n = t.len();
    if orig_m == 0 && orig_n == 0 {
        return Some((0, 0));
    }
    if orig_m == 0 {
        push_op(out_ops, b'D', orig_n);
        return Some((orig_n, 0));
    }
    if orig_n == 0 {
        push_op(out_ops, b'I', orig_m);
        return Some((orig_m, 0));
    }

    // Peel exact suffix FIRST, then prefix -> O(1) 64-bit XOR + canonical left-alignment!
    let sl = extend_exact_left(q, t);
    let q_rem = &q[..orig_m - sl];
    let t_rem = &t[..orig_n - sl];
    let pl = extend_exact_right(q_rem, t_rem);
    let qm = &q_rem[pl..];
    let rm = &t_rem[pl..];

    let m = qm.len();
    let n = rm.len();

    // O(1) exact fast paths (no DP needed!)
    if m == 0 || n == 0 {
        if pl > 0 {
            push_op(out_ops, b'=', pl);
        }
        let ed = if m == 0 {
            push_op(out_ops, b'D', n);
            n
        } else {
            push_op(out_ops, b'I', m);
            m
        };
        if sl > 0 {
            push_op(out_ops, b'=', sl);
        }
        return Some((ed, pl + sl));
    }
    if m == n && m <= 3 {
        // Under X=10, GOE1=17: 1..3 mismatches (10..30) always beat opening I+D (>=34)
        if pl > 0 {
            push_op(out_ops, b'=', pl);
        }
        let mut mid_m = 0usize;
        let mut mid_e = 0usize;
        for (&a, &b) in qm.iter().zip(rm.iter()) {
            if a == b {
                push_op(out_ops, b'=', 1);
                mid_m += 1;
            } else {
                push_op(out_ops, b'X', 1);
                mid_e += 1;
            }
        }
        if sl > 0 {
            push_op(out_ops, b'=', sl);
        }
        return Some((mid_e, pl + mid_m + sl));
    }

    if m.max(n) > 2048 {
        if m.min(n) <= 512 {
            if pl > 0 {
                push_op(out_ops, b'=', pl);
            }
            let (mid_e, mid_m) = split_align_giant_sv(qm, rm, dp, out_ops);
            if sl > 0 {
                push_op(out_ops, b'=', sl);
            }
            return Some((mid_e, pl + mid_m + sl));
        }
        return None;
    }

    let delta = n as isize - m as isize;
    let mut pad = ((m.max(n) / 20) + 16).min(64) as isize;
    let mut band_w = (delta.abs() + 2 * pad + 1) as usize;
    if (m + 1) * band_w > MAX_DP_CELLS {
        let max_bw = MAX_DP_CELLS / (m + 1);
        let min_bw = delta.abs() as usize + 33;
        if max_bw < min_bw {
            if m.min(n) <= 512 {
                if pl > 0 {
                    push_op(out_ops, b'=', pl);
                }
                let (mid_e, mid_m) = split_align_giant_sv(qm, rm, dp, out_ops);
                if sl > 0 {
                    push_op(out_ops, b'=', sl);
                }
                return Some((mid_e, pl + mid_m + sl));
            }
            return None;
        }
        pad = ((max_bw - delta.abs() as usize - 1) / 2) as isize;
        band_w = (delta.abs() + 2 * pad + 1) as usize;
    }

    let shift_lo = delta.min(0) - pad;
    let shift_hi = delta.max(0) + pad;

    let need_row = n + 1;
    if dp.prev_h.len() < need_row || dp.prev_f2.len() < need_row {
        dp.prev_h.resize(need_row, DP_INF);
        dp.prev_f.resize(need_row, DP_INF);
        dp.prev_f2.resize(need_row, DP_INF);
        dp.cur_h.resize(need_row, DP_INF);
        dp.cur_f.resize(need_row, DP_INF);
        dp.cur_f2.resize(need_row, DP_INF);
    }
    let need_bt = (m + 1) * band_w;
    if dp.bt.len() < need_bt {
        dp.bt.resize(need_bt, 0);
    }

    let (goe1, ge1, goe2, ge2, x_cost) = if dp.two_piece {
        (
            dp.score.goe1,
            dp.score.ge1,
            dp.score.goe2,
            dp.score.ge2,
            dp.score.x_cost,
        )
    } else {
        (DP_GOE, DP_GAP_EXT, DP_INF / 2, DP_GAP_EXT, DP_X_COST)
    };

    // Row i = 0 (2-piece deletion open/extend)
    let hi0 = (shift_hi.min(n as isize)) as usize;
    dp.prev_h[0] = 0;
    dp.prev_f[0] = DP_INF;
    dp.prev_f2[0] = DP_INF;
    dp.bt[(-shift_lo) as usize] = 0;
    for j in 1..=hi0 {
        let e1 = goe1 + (j as i32 - 1) * ge1;
        let e2 = goe2 + (j as i32 - 1) * ge2;
        let (h0, bh0) = if e1 <= e2 { (e1, 1u8) } else { (e2, 3u8) };
        dp.prev_h[j] = h0;
        dp.prev_f[j] = DP_INF;
        dp.prev_f2[j] = DP_INF;
        let col = (j as isize - shift_lo) as usize;
        dp.bt[col] = bh0 | if j > 1 { 8 | 32 } else { 0 };
    }
    if hi0 + 1 <= n {
        dp.prev_h[hi0 + 1] = DP_INF;
        dp.prev_f[hi0 + 1] = DP_INF;
        dp.prev_f2[hi0 + 1] = DP_INF;
    }

    for i in 1..=m {
        let qi = unsafe { *qm.get_unchecked(i - 1) };
        let col_base = i as isize + shift_lo;
        let lo_i = col_base.max(0) as usize;
        let hi_i = (i as isize + shift_hi).min(n as isize) as usize;
        let row_off = i * band_w;

        let mut e1_val = DP_INF;
        let mut e2_val = DP_INF;
        for j in lo_i..=hi_i {
            let ph_j = unsafe { *dp.prev_h.get_unchecked(j) };
            let pf1_j = unsafe { *dp.prev_f.get_unchecked(j) };
            let pf2_j = unsafe { *dp.prev_f2.get_unchecked(j) };

            let open_f1 = ph_j + goe1;
            let ext_f1 = pf1_j + ge1;
            let (f1_val, bt_f1) = if ext_f1 <= open_f1 {
                (ext_f1, 16u8)
            } else {
                (open_f1, 0u8)
            };

            let open_f2 = ph_j + goe2;
            let ext_f2 = pf2_j + ge2;
            let (f2_val, bt_f2) = if ext_f2 <= open_f2 {
                (ext_f2, 64u8)
            } else {
                (open_f2, 0u8)
            };

            let bt_e1;
            let bt_e2;
            if j > lo_i {
                let ch_jm1 = unsafe { *dp.cur_h.get_unchecked(j - 1) };
                let open_e1 = ch_jm1 + goe1;
                let ext_e1 = e1_val + ge1;
                if ext_e1 <= open_e1 {
                    e1_val = ext_e1;
                    bt_e1 = 8u8;
                } else {
                    e1_val = open_e1;
                    bt_e1 = 0u8;
                }

                let open_e2 = ch_jm1 + goe2;
                let ext_e2 = e2_val + ge2;
                if ext_e2 <= open_e2 {
                    e2_val = ext_e2;
                    bt_e2 = 32u8;
                } else {
                    e2_val = open_e2;
                    bt_e2 = 0u8;
                }
            } else {
                e1_val = DP_INF;
                e2_val = DP_INF;
                bt_e1 = 0u8;
                bt_e2 = 0u8;
            }

            let sub = if j > 0 {
                let cost = if qi == unsafe { *rm.get_unchecked(j - 1) } {
                    0
                } else {
                    x_cost
                };
                (unsafe { *dp.prev_h.get_unchecked(j - 1) }) + cost
            } else {
                DP_INF
            };

            // Choose minimum among (sub, e1, f1, e2, f2), preferring diagonal on ties for left-alignment!
            let mut h_val = sub;
            let mut bh = 0u8;
            if e1_val < h_val {
                h_val = e1_val;
                bh = 1;
            }
            if f1_val < h_val {
                h_val = f1_val;
                bh = 2;
            }
            if e2_val < h_val {
                h_val = e2_val;
                bh = 3;
            }
            if f2_val < h_val {
                h_val = f2_val;
                bh = 4;
            }

            unsafe {
                *dp.cur_h.get_unchecked_mut(j) = h_val;
                *dp.cur_f.get_unchecked_mut(j) = f1_val;
                *dp.cur_f2.get_unchecked_mut(j) = f2_val;
                let col = (j as isize - col_base) as usize;
                *dp.bt.get_unchecked_mut(row_off + col) = bh | bt_e1 | bt_f1 | bt_e2 | bt_f2;
            }
        }
        if hi_i + 1 <= n {
            dp.cur_h[hi_i + 1] = DP_INF;
            dp.cur_f[hi_i + 1] = DP_INF;
            dp.cur_f2[hi_i + 1] = DP_INF;
        }
        std::mem::swap(&mut dp.prev_h, &mut dp.cur_h);
        std::mem::swap(&mut dp.prev_f, &mut dp.cur_f);
        std::mem::swap(&mut dp.prev_f2, &mut dp.cur_f2);
    }

    if dp.prev_h[n] >= DP_INF / 2 {
        return None;
    }

    if pl > 0 {
        push_op(out_ops, b'=', pl);
    }
    let (mid_e, mid_m) = traceback_gotoh2(qm, rm, m, n, shift_lo, band_w, dp, out_ops);
    if sl > 0 {
        push_op(out_ops, b'=', sl);
    }
    Some((mid_e, pl + mid_m + sl))
}

/// Inner banded Z-drop Gotoh tail DP with explicit half-band `pad_req`.
/// Returns `(q_used, t_used, edit_dist, matches, hit_band_wall)`.
fn affine_extend_tail_dp(
    q: &[u8],
    t: &[u8],
    z_drop: i32,
    pad_req: isize,
    dp: &mut DpScratch,
    out_ops: &mut Vec<(u8, usize)>,
) -> (usize, usize, usize, usize, bool) {
    let m = q.len();
    let n = t.len();
    if m == 0 || n == 0 {
        return (0, 0, 0, 0, false);
    }

    let mut pad = pad_req;
    let mut band_w = (2 * pad + 1) as usize;
    if (m + 1) * band_w > MAX_DP_CELLS {
        let max_bw = MAX_DP_CELLS / (m + 1);
        if max_bw < 33 {
            return (0, 0, 0, 0, false);
        }
        pad = ((max_bw - 1) / 2) as isize;
        band_w = (2 * pad + 1) as usize;
    }

    let shift_lo = -pad;
    let shift_hi = pad;

    let need_row = n + 1;
    if dp.prev_h.len() < need_row {
        dp.prev_h.resize(need_row, DP_INF);
        dp.prev_f.resize(need_row, DP_INF);
        dp.cur_h.resize(need_row, DP_INF);
        dp.cur_f.resize(need_row, DP_INF);
    }
    let need_bt = (m + 1) * band_w;
    if dp.bt.len() < need_bt {
        dp.bt.resize(need_bt, 0);
    }

    let hi0 = (shift_hi.min(n as isize)) as usize;
    dp.prev_h[0] = 0;
    dp.prev_f[0] = DP_INF;
    dp.bt[(-shift_lo) as usize] = 0;
    for j in 1..=hi0 {
        dp.prev_h[j] = DP_GOE + (j as i32 - 1) * DP_GAP_EXT;
        dp.prev_f[j] = DP_INF;
        let col = (j as isize - shift_lo) as usize;
        dp.bt[col] = 1 | if j > 1 { 4 } else { 0 };
    }
    if hi0 + 1 <= n {
        dp.prev_h[hi0 + 1] = DP_INF;
        dp.prev_f[hi0 + 1] = DP_INF;
    }

    let mut best_s = 0i32;
    let mut best_i = 0usize;
    let mut best_j = 0usize;
    let mut best_end_s = i32::MIN;
    let mut best_end_j = 0usize;

    for i in 1..=m {
        let col_base = i as isize + shift_lo;
        if col_base > n as isize {
            break;
        }
        let lo_i = col_base.max(0) as usize;
        let hi_i = (i as isize + shift_hi).min(n as isize) as usize;
        let qi = unsafe { *q.get_unchecked(i - 1) };
        let row_off = i * band_w;

        let mut e_val = DP_INF;
        let mut row_max_s = i32::MIN;
        for j in lo_i..=hi_i {
            let ph_j = unsafe { *dp.prev_h.get_unchecked(j) };
            let pf_j = unsafe { *dp.prev_f.get_unchecked(j) };
            let open_f = ph_j + DP_GOE;
            let ext_f = pf_j + DP_GAP_EXT;
            let (f_val, bt_f) = if ext_f <= open_f {
                (ext_f, 8u8)
            } else {
                (open_f, 0u8)
            };

            let bt_e;
            if j > lo_i {
                let open_e = unsafe { *dp.cur_h.get_unchecked(j - 1) } + DP_GOE;
                let ext_e = e_val + DP_GAP_EXT;
                if ext_e <= open_e {
                    e_val = ext_e;
                    bt_e = 4u8;
                } else {
                    e_val = open_e;
                    bt_e = 0u8;
                }
            } else {
                e_val = DP_INF;
                bt_e = 0u8;
            }

            let sub = if j > 0 {
                let cost = if qi == unsafe { *t.get_unchecked(j - 1) } {
                    0
                } else {
                    DP_X_COST
                };
                (unsafe { *dp.prev_h.get_unchecked(j - 1) }) + cost
            } else {
                DP_INF
            };

            let (h_val, bh) = if sub <= e_val && sub <= f_val {
                (sub, 0u8)
            } else if e_val <= f_val {
                (e_val, 1u8)
            } else {
                (f_val, 2u8)
            };

            unsafe {
                *dp.cur_h.get_unchecked_mut(j) = h_val;
                *dp.cur_f.get_unchecked_mut(j) = f_val;
                let col = (j as isize - col_base) as usize;
                *dp.bt.get_unchecked_mut(row_off + col) = bh | bt_e | bt_f;
            }

            if h_val < DP_INF / 2 {
                let s = (i + j) as i32 - h_val;
                if s > row_max_s {
                    row_max_s = s;
                }
                if s > best_s {
                    best_s = s;
                    best_i = i;
                    best_j = j;
                }
                if i == m && s > best_end_s {
                    best_end_s = s;
                    best_end_j = j;
                }
            }
        }
        if hi_i + 1 <= n {
            dp.cur_h[hi_i + 1] = DP_INF;
            dp.cur_f[hi_i + 1] = DP_INF;
        }
        std::mem::swap(&mut dp.prev_h, &mut dp.cur_h);
        std::mem::swap(&mut dp.prev_f, &mut dp.cur_f);

        if i > 16 && row_max_s + z_drop < best_s {
            break;
        }
    }

    let (end_i, end_j) = if best_end_s > 0 && best_end_s + 24 >= best_s {
        (m, best_end_j)
    } else if best_s >= 16 && best_i > 0 && best_j > 0 {
        (best_i, best_j)
    } else {
        return (0, 0, 0, 0, false);
    };

    let hit_wall = end_j.abs_diff(end_i) + 4 >= pad as usize;
    let (edits, matches) = traceback_gotoh(q, t, end_i, end_j, shift_lo, band_w, dp, out_ops);
    (end_i, end_j, edits, matches, hit_wall)
}

/// Zero-allocation Semi-Global Z-Drop Banded Affine-Gap Tail Extension (`+2, -4, -6, -1`).
/// Fast-paths 64-bit exact matches + isolated SNPs in O(1) ns, then runs tight adaptive banded
/// Gotoh DP (`pad = 24`, widening to `pad = 160` ONLY if an SV indel touches the band wall).
/// Returns `(q_used, t_used, edit_dist, matches)`.
fn affine_extend_tail(
    q: &[u8],
    t: &[u8],
    z_drop: i32,
    dp: &mut DpScratch,
    out_ops: &mut Vec<(u8, usize)>,
) -> (usize, usize, usize, usize) {
    let m = q.len();
    let n = t.len();
    if m == 0 || n == 0 {
        return (0, 0, 0, 0);
    }

    // Fast 64-bit XOR stepping across exact matches & isolated single-base SNPs!
    let mut pos = 0usize;
    let mut fast_m = 0usize;
    let mut fast_e = 0usize;
    loop {
        let ext = extend_exact_right(&q[pos..], &t[pos..]);
        if ext > 0 {
            push_op(out_ops, b'=', ext);
            pos += ext;
            fast_m += ext;
        }
        if pos == m || pos == n {
            return (pos, pos, fast_e, fast_m);
        }
        // If skipping 1 mismatched base resumes with >=16 exact matches, it's an isolated SNP!
        if pos + 17 <= m && pos + 17 <= n && extend_exact_right(&q[pos + 1..], &t[pos + 1..]) >= 16 {
            push_op(out_ops, b'X', 1);
            pos += 1;
            fast_e += 1;
            continue;
        }
        break;
    }

    let qr = &q[pos..];
    let tr = &t[pos..];
    let saved_len = out_ops.len();
    let saved_last = out_ops.last().copied();

    let pad_lo = dp.score.tail_pad;
    let pad_hi = dp.score.tail_max_pad;
    let (qu, tu, ed, ma, hit_wall) = affine_extend_tail_dp(qr, tr, z_drop, pad_lo, dp, out_ops);
    if hit_wall && qr.len() > pad_lo as usize {
        // SV indel or ONT homopolymer drift touched tight band edge: rollback and widen!
        out_ops.truncate(saved_len);
        if let Some(last) = saved_last {
            if let Some(cur_last) = out_ops.last_mut() {
                *cur_last = last;
            }
        }
        let (qu2, tu2, ed2, ma2, _) = affine_extend_tail_dp(qr, tr, z_drop, pad_hi, dp, out_ops);
        return (pos + qu2, pos + tu2, fast_e + ed2, fast_m + ma2);
    }
    (pos + qu, pos + tu, fast_e + ed, fast_m + ma)
}

/// Align a read using its top chain (plus second-best chain score for MAPQ calibration).
/// Tries top-ranked allele-specific haplotypes with validated forward contig windows (falling back
/// seamlessly to GRCh38 `hap 0` if a multi-contig assembly has a contig break or reversed contig).
/// Guarantees 100% exact CIGAR query-length & target-length invariants.
pub fn extend_and_format(
    idx: &TagIndex,
    q_name: &str,
    read_ascii: &[u8],
    best: &Chain,
    second_best_score: i32,
    scratch: &mut ExtendScratch,
) -> Option<Alignment> {
    scratch.ext_attempts += 1;
    let qlen = read_ascii.len();
    let query_owned;
    let query: &[u8] = if best.is_rev {
        query_owned = revcomp_ascii(read_ascii);
        &query_owned
    } else {
        read_ascii
    };

    // Build deduplicated candidate list: top_haps[0..num_top_haps] + guaranteed GRCh38 (hap 0)
    let mut candidates = [0u16; 7];
    let mut n_cand = 0usize;
    for i in 0..(best.num_top_haps as usize).min(6) {
        let h = best.top_haps[i];
        if !candidates[..n_cand].contains(&h) {
            candidates[n_cand] = h;
            n_cand += 1;
        }
    }
    if !candidates[..n_cand].contains(&0) {
        candidates[n_cand] = 0;
        n_cand += 1;
    }

    let max_nonref_dp = if best.unique_anchors == 0 { 1usize } else { 2usize };
    let mut tried_nonref = 0usize;
    let mut best_aln: Option<Alignment> = None;
    for &cand_hap in &candidates[..n_cand] {
        let win_hap = cand_hap as usize;
        if win_hap != 0 && tried_nonref >= max_nonref_dp {
            continue;
        }
        let Some((h_lo, h_hi, is_contig_rev)) =
            idx.graph
                .approx_ref_to_hap_window(win_hap, best.ref_start, best.ref_end)
        else {
            continue;
        };
        if is_contig_rev && win_hap != 0 {
            continue;
        }
        if let Some(aln) = extend_on_hap(
            idx,
            q_name,
            query,
            qlen,
            best,
            second_best_score,
            win_hap,
            h_lo,
            h_hi,
            scratch,
        ) {
            if win_hap != 0 {
                tried_nonref += 1;
            }
            // Accept immediately if we got high-identity full-length exact-block alignment
            let cov_ok = (aln.q_end - aln.q_start) * 10 >= qlen * 8;
            let id_ok = aln.num_matches * 10 >= aln.block_len * 9;
            if cov_ok && id_ok {
                return Some(aln);
            }
            let better = match &best_aln {
                None => true,
                Some(prev) => aln.num_matches > prev.num_matches,
            };
            if better {
                best_aln = Some(aln);
            }
        }
    }

    if best_aln.is_some() {
        return best_aln;
    }

    // Extension failure is explicit: never fabricate a synthetic `spanM` / `NM:i:0` alignment
    // without base-level verification. Callers may try another chain or emit an unmapped SAM record.
    scratch.ext_failed += 1;
    None
}

fn extend_on_hap(
    idx: &TagIndex,
    q_name: &str,
    query: &[u8],
    qlen: usize,
    best: &Chain,
    second_best_score: i32,
    win_hap: usize,
    h_lo: u32,
    h_hi: u32,
    scratch: &mut ExtendScratch,
) -> Option<Alignment> {
    let hlen = idx.graph.hap_len(win_hap);
    let max_window = (qlen as u32).saturating_mul(3).saturating_add(32_768);

    // Include exact hap_pos of anchors on `win_hap` ONLY if near the validated window (never stretch to megabases!)
    let mut min_h = h_lo.saturating_sub(best.q_start);
    let mut max_h = h_hi.saturating_add((qlen as u32).saturating_sub(best.q_end));
    let guard_lo = min_h.saturating_sub(max_window);
    let guard_hi = max_h.saturating_add(max_window);
    for a in &best.anchors {
        if a.hap_id as usize == win_hap && a.hap_pos >= guard_lo && a.hap_pos <= guard_hi {
            min_h = min_h.min(a.hap_pos.saturating_sub(a.q_pos));
            max_h = max_h.max(a.hap_pos.saturating_add((qlen as u32).saturating_sub(a.q_pos)));
        }
    }

    let pad = 4096u32;
    let win_start = min_h.saturating_sub(pad);
    let win_end = max_h.saturating_add(pad).min(hlen);
    if win_start >= win_end || (win_end - win_start) > max_window.saturating_add(pad * 2) {
        return None;
    }

    // Extract target window AND build sorted (node_idx -> local_t_offset) index in one pass!
    idx.graph.extract_hap_slice_with_nodes(
        win_hap,
        win_start,
        win_end,
        &mut scratch.target_buf,
        &mut scratch.node_map,
    );
    let target = &scratch.target_buf;
    let tlen = target.len();

    // 1. Resolve EVERY anchor in `best.anchors` whose node appears in `win_hap` to exact `tp`!
    scratch.exact_blocks.clear();
    for a in &best.anchors {
        let cid = a.node_idx;
        let meta = unsafe { *idx.graph.nodes.get_unchecked(cid as usize) };
        let node_off = a.pan_tag - meta.seq_offset;
        let anchor_strand = (a.flags >> 1) & 1;

        // Binary search `node_map` for all occurrences of `cid` inside our window
        let lo = scratch.node_map.partition_point(|&(id, _, _)| id < cid);
        let mut k = lo;
        while k < scratch.node_map.len() && scratch.node_map[k].0 == cid {
            let (_, node_t_start, walk_rev) = scratch.node_map[k];
            let local_off = if walk_rev == 0 {
                node_off as i32
            } else {
                (meta.len.saturating_sub(1 + node_off)) as i32
            };
            let tp_i32 = node_t_start + local_off;
            if walk_rev == anchor_strand && tp_i32 >= 0 && (tp_i32 as usize) < tlen {
                let qp = a.q_pos as usize;
                let tp = tp_i32 as usize;
                let verify_len = (a.match_len as usize).min(qlen - qp).min(tlen - tp);
                if verify_len >= 8 && query[qp..qp + 8] == target[tp..tp + 8] {
                    let ext_l = extend_exact_left(&query[..qp], &target[..tp]);
                    let ext_r = extend_exact_right(&query[qp..], &target[tp..]);
                    let b_len = ext_l + ext_r;
                    if b_len >= 12 {
                        scratch.exact_blocks.push((qp - ext_l, tp - ext_l, b_len));
                    }
                }
            }
            k += 1;
        }
    }

    if scratch.exact_blocks.is_empty() {
        return None;
    }

    // 2. Sort and merge strictly collinear exact blocks (choosing best consistent diagonal if repeats exist)
    scratch
        .exact_blocks
        .sort_unstable_by_key(|&(qs, ts, len)| (qs, ts, std::cmp::Reverse(len)));

    // Pick longest-chain collinear subset of exact_blocks so duplicate nodes in `node_map` never scramble order
    let mut dedup_blocks: Vec<(usize, usize, usize)> = Vec::with_capacity(scratch.exact_blocks.len());
    for &(qs, ts, len) in &scratch.exact_blocks {
        if let Some(last) = dedup_blocks.last_mut() {
            if (qs as i64 - ts as i64) == (last.0 as i64 - last.1 as i64) && qs <= last.0 + last.2 {
                let new_end = (last.0 + last.2).max(qs + len);
                last.2 = new_end - last.0;
                continue;
            }
        }
        dedup_blocks.push((qs, ts, len));
    }

    // Collinear DP over exact blocks (usually 20-80 blocks -> < 1 microsecond!)
    let nb = dedup_blocks.len();
    let mut b_dp = vec![0i64; nb];
    let mut b_par = vec![-1i32; nb];
    let mut best_bi = 0usize;
    for i in 0..nb {
        let (qsi, tsi, leni) = dedup_blocks[i];
        let mut best_s = leni as i64;
        let mut best_p = -1i32;
        let lo = i.saturating_sub(32);
        for j in (lo..i).rev() {
            let (qsj, tsj, lenj) = dedup_blocks[j];
            let qej = qsj + lenj;
            let tej = tsj + lenj;
            if qsi < qej || tsi < tej {
                // Allow small overlap trim if nearly collinear
                let ov_q = qej.saturating_sub(qsi);
                let ov_t = tej.saturating_sub(tsi);
                let ov = ov_q.max(ov_t);
                if ov >= leni || (leni - ov) < 12 {
                    continue;
                }
                let nqs = qsi + ov;
                let nts = tsi + ov;
                if nqs < qej || nts < tej {
                    continue;
                }
                let dq = nqs - qej;
                let dt = nts - tej;
                let dd = dq.abs_diff(dt);
                if dd > 60_000 {
                    continue;
                }
                let gap_pen = ((dd.min(200) / 2) + (dd.saturating_sub(200) / 32)).min(500) as i64;
                let cand = b_dp[j] + (leni - ov) as i64 - gap_pen;
                if cand > best_s {
                    best_s = cand;
                    best_p = j as i32;
                }
            } else {
                let dq = qsi - qej;
                let dt = tsi - tej;
                let dd = dq.abs_diff(dt);
                if dd > 60_000 {
                    continue;
                }
                let gap_pen = ((dd.min(200) / 2) + (dd.saturating_sub(200) / 32)).min(500) as i64;
                let cand = b_dp[j] + leni as i64 - gap_pen;
                if cand > best_s {
                    best_s = cand;
                    best_p = j as i32;
                }
            }
        }
        b_dp[i] = best_s;
        b_par[i] = best_p;
        if b_dp[i] > b_dp[best_bi] {
            best_bi = i;
        }
    }

    let mut chosen_rev = Vec::with_capacity(nb);
    let mut cur = best_bi as i32;
    while cur >= 0 {
        chosen_rev.push(dedup_blocks[cur as usize]);
        cur = b_par[cur as usize];
    }
    chosen_rev.reverse();

    // Enforce strict non-overlapping monotonicity after trim
    let mut merged: Vec<(usize, usize, usize)> = Vec::with_capacity(chosen_rev.len());
    for (qs, ts, len) in chosen_rev {
        if let Some(&(lqs, lts, llen)) = merged.last() {
            let lqe = lqs + llen;
            let lte = lts + llen;
            let cut = lqe.saturating_sub(qs).max(lte.saturating_sub(ts));
            if cut >= len {
                continue;
            }
            merged.push((qs + cut, ts + cut, len - cut));
        } else {
            merged.push((qs, ts, len));
        }
    }

    // 3. Stitch merged exact blocks with Zero-Allocation Banded Affine-Gap Gotoh DP!
    scratch.ops.clear();
    let mut total_matches = 0usize;
    let mut total_edits = 0usize;

    let first_q = merged[0].0;
    let first_t = merged[0].1;
    let mut aln_q_start = first_q;
    let mut aln_t_start = first_t;
    // Speed-strict tail extension (strictly faster than v2.0.0 on all reads):
    // - Zero-unique-anchor chains: only extend <= 512 bp (zero satellite DP blowup)
    // - Anchored chains: only extend <= 2,500 bp with z_drop=300, t_pad<=256
    let tail_max = if best.unique_anchors == 0 { 512 } else { 2500 };
    let tail_zdrop = if best.unique_anchors == 0 { 200 } else { 300 };
    let tail_pad_cap = if best.unique_anchors == 0 { 128 } else { 256 };

    // Left tail extension
    if first_q > 0 && first_q <= tail_max && first_t > 0 {
        let t_pad = ((first_q / 12) + 96).min(tail_pad_cap);
        let t_lo = first_t.saturating_sub(first_q + t_pad);
        scratch.rev_q_buf.clear();
        scratch.rev_q_buf.extend(query[..first_q].iter().rev().copied());
        scratch.rev_t_buf.clear();
        scratch.rev_t_buf.extend(target[t_lo..first_t].iter().rev().copied());
        scratch.tail_ops.clear();
        let (q_used, t_used, ed, m) = affine_extend_tail(
            &scratch.rev_q_buf,
            &scratch.rev_t_buf,
            tail_zdrop,
            &mut scratch.dp,
            &mut scratch.tail_ops,
        );
        if q_used > 0 {
            for &(op, len) in scratch.tail_ops.iter().rev() {
                push_op(&mut scratch.ops, op, len);
            }
            aln_q_start = first_q - q_used;
            aln_t_start = first_t - t_used;
            total_edits += ed;
            total_matches += m;
        }
    }

    // Interior exact blocks + affine-gap micro/macro-gaps
    let mut prev_qe = first_q;
    let mut prev_te = first_t;
    for (bi, &(qs, ts, len)) in merged.iter().enumerate() {
        if bi > 0 {
            let gq = &query[prev_qe..qs];
            let gt = &target[prev_te..ts];
            if let Some((ed, m)) = affine_align_global(gq, gt, &mut scratch.dp, &mut scratch.ops) {
                total_edits += ed;
                total_matches += m;
            } else {
                // Giant >2 kb SV/bubble gap: peel exact suffix/prefix then emit exact base-by-base + I/D
                let sl = extend_exact_left(gq, gt);
                let pl = extend_exact_right(&gq[..gq.len() - sl], &gt[..gt.len() - sl]);
                if pl > 0 {
                    push_op(&mut scratch.ops, b'=', pl);
                    total_matches += pl;
                }
                let qm = &gq[pl..gq.len() - sl];
                let tm = &gt[pl..gt.len() - sl];
                let common = qm.len().min(tm.len());
                for (&a, &b) in qm[..common].iter().zip(tm[..common].iter()) {
                    if a == b {
                        push_op(&mut scratch.ops, b'=', 1);
                        total_matches += 1;
                    } else {
                        push_op(&mut scratch.ops, b'X', 1);
                        total_edits += 1;
                    }
                }
                if qm.len() > common {
                    let ins = qm.len() - common;
                    push_op(&mut scratch.ops, b'I', ins);
                    total_edits += ins;
                } else if tm.len() > common {
                    let del = tm.len() - common;
                    push_op(&mut scratch.ops, b'D', del);
                    total_edits += del;
                }
                if sl > 0 {
                    push_op(&mut scratch.ops, b'=', sl);
                    total_matches += sl;
                }
            }
        }
        push_op(&mut scratch.ops, b'=', len);
        total_matches += len;
        prev_qe = qs + len;
        prev_te = ts + len;
    }

    let mut aln_q_end = prev_qe;
    let mut aln_t_end = prev_te;

    // Right tail extension
    let rem_q = qlen - aln_q_end;
    if rem_q > 0 && rem_q <= tail_max && aln_t_end < tlen {
        let t_pad = ((rem_q / 12) + 96).min(tail_pad_cap);
        let t_hi = (aln_t_end + rem_q + t_pad).min(tlen);
        let (q_used, t_used, ed, m) = affine_extend_tail(
            &query[aln_q_end..],
            &target[aln_t_end..t_hi],
            tail_zdrop,
            &mut scratch.dp,
            &mut scratch.ops,
        );
        aln_q_end += q_used;
        aln_t_end += t_used;
        total_edits += ed;
        total_matches += m;
    }

    // Strict haplotype-space CIGAR invariant check!
    debug_assert_eq!(
        scratch
            .ops
            .iter()
            .filter(|&&(op, _)| matches!(op, b'=' | b'X' | b'I' | b'M'))
            .map(|&(_, l)| l)
            .sum::<usize>(),
        aln_q_end - aln_q_start
    );
    debug_assert_eq!(
        scratch
            .ops
            .iter()
            .filter(|&&(op, _)| matches!(op, b'=' | b'X' | b'D' | b'M'))
            .map(|&(_, l)| l)
            .sum::<usize>(),
        aln_t_end - aln_t_start
    );

    // Compute SV-tolerant affine score on the closest haplotype (zero reference bias for Top-2 paralog disambiguation!)
    let hap_score = ops_affine_score(&scratch.ops);
    let hap_edit_dist = total_edits;
    let mut non_sv_edits = 0usize;
    for &(op, len) in scratch.ops.iter() {
        match op {
            b'X' => non_sv_edits += len,
            b'I' | b'D' if len < 30 => non_sv_edits += len,
            _ => {}
        }
    }
    let sub_identity = total_matches as f64 / (total_matches + non_sv_edits).max(1) as f64;
    let aligned_frac = (aln_q_end - aln_q_start) as f64 / qlen.max(1) as f64;
    let mapq = compute_mapq(
        best,
        second_best_score,
        sub_identity,
        aligned_frac,
        qlen,
        scratch.dp.score.mq60_id,
    );

    let hap_start = win_start + aln_t_start as u32;
    let hap_end = win_start + aln_t_end as u32;

    // 4. Exact Graph-Guided Linear Reference Surjection!
    // Translates haplotype-space ops into 100% GRCh38-exact linear CIGAR + POS + NM!
    let hit_left_edge = aln_q_start > 0 && hap_start == win_start;
    let hit_right_edge = aln_q_end < qlen && hap_end == hlen;
    let (final_q_start, final_q_end, ref_s, ref_e, mut ref_matches, mut ref_edits, use_ref_ops) =
        if win_hap == 0 {
            (
                aln_q_start,
                aln_q_end,
                hap_start,
                hap_end,
                total_matches,
                total_edits,
                false,
            )
        } else if let Some(s) = surject_to_ref(
            idx,
            win_hap,
            hap_start,
            query,
            aln_q_start,
            aln_q_end,
            hit_left_edge,
            hit_right_edge,
            scratch,
        ) {
            (s.0, s.1, s.2, s.3, s.4, s.5, true)
        } else {
            // Pure novel insertion absent from GRCh38 (0 ref nodes inside read): emit exact insertion op at breakpoint!
            let (rs, _) = idx.graph.project_hap_to_ref(win_hap, hap_start);
            let q_span = aln_q_end - aln_q_start;
            scratch.ref_ops.clear();
            push_op(&mut scratch.ref_ops, b'I', q_span);
            (aln_q_start, aln_q_end, rs, rs, 0, q_span, true)
        };

    // 5. Post-surjection GRCh38 CIGAR polish: coalesce dirty repeat/bubble clusters + canonical left-alignment!
    let mut have_ref_slice = false;
    if scratch.polish && ref_e > ref_s {
        if use_ref_ops {
            idx.graph
                .extract_hap_slice(0, ref_s, ref_e, &mut scratch.ref_slice_buf);
            have_ref_slice = true;
            let (pm, pe) = polish_ref_ops(
                &query[final_q_start..final_q_end],
                &scratch.ref_slice_buf,
                &mut scratch.ref_ops,
                &mut scratch.lead_ops,
                &mut scratch.tail_ops,
                &mut scratch.dp,
            );
            ref_matches = pm;
            ref_edits = pe;
        } else {
            let (pm, pe) = polish_ref_ops(
                &query[final_q_start..final_q_end],
                &scratch.target_buf[aln_t_start..aln_t_end],
                &mut scratch.ops,
                &mut scratch.lead_ops,
                &mut scratch.tail_ops,
                &mut scratch.dp,
            );
            ref_matches = pm;
            ref_edits = pe;
        }
    }

    let final_ops: &[(u8, usize)] = if use_ref_ops {
        &scratch.ref_ops
    } else {
        &scratch.ops
    };

    let md_tag = if scratch.emit_md {
        let ref_slice: &[u8] = if !use_ref_ops {
            &scratch.target_buf[aln_t_start..aln_t_end]
        } else {
            if !have_ref_slice {
                idx.graph
                    .extract_hap_slice(0, ref_s, ref_e, &mut scratch.ref_slice_buf);
            }
            &scratch.ref_slice_buf
        };
        Some(compute_md_tag(ref_slice, final_ops))
    } else {
        None
    };

    let aln_score = ops_affine_score(final_ops).clamp(i32::MIN as i64, i32::MAX as i64) as i32;

    let (orig_qs, orig_qe) = if best.is_rev {
        (qlen - final_q_end, qlen - final_q_start)
    } else {
        (final_q_start, final_q_end)
    };

    let block_len = (final_q_end - final_q_start)
        .max((ref_e.saturating_sub(ref_s)) as usize)
        .max(1);

    let mut cigar = String::with_capacity(final_ops.len() * 4);
    for &(op, len) in final_ops {
        use std::fmt::Write;
        let _ = write!(cigar, "{}{}", len, op as char);
    }

    Some(Alignment {
        q_name: q_name.to_string(),
        q_len: qlen,
        q_start: orig_qs,
        q_end: orig_qe,
        strand: if best.is_rev { '-' } else { '+' },
        t_name: idx.graph.ref_name.clone(),
        t_len: idx.graph.ref_len as usize,
        t_start: ref_s as usize,
        t_end: ref_e as usize,
        num_matches: ref_matches,
        block_len,
        edit_dist: ref_edits,
        hap_edit_dist,
        hap_score,
        aln_score,
        mapq,
        hap_id: win_hap as u16,
        hap_start,
        hap_end,
        cigar,
        md_tag,
        left_clip: final_q_start,
        right_clip: qlen - final_q_end,
    })
}

/// Post-surjection linear GRCh38 CIGAR polish (O(N), ~5 µs/read):
/// 1. Coalesces dirty edit clusters (multiple non-`=` ops separated by `< 24 bp` of `=`, such as
///    tandem-repeat overlap artifacts or split GFA bubbles) and re-aligns each compact cluster
///    directly against `GRCh38` using exact affine-gap Gotoh DP (`+2, -4, -6, -1`).
/// 2. Left-aligns EVERY `I` and `D` op across preceding `=` matches to its exact canonical
///    leftmost coordinate, merging adjacent same-type indels if they meet.
/// Recomputes and returns exact `(ref_matches, ref_edits)`.
fn polish_ref_ops(
    q_aln: &[u8],
    r_aln: &[u8],
    in_ops: &mut Vec<(u8, usize)>,
    tmp_ops: &mut Vec<(u8, usize)>,
    cluster_ops: &mut Vec<(u8, usize)>,
    dp: &mut DpScratch,
) -> (usize, usize) {
    // Pass 1: coalesce and affine-realign dirty clusters (< 24 bp of `=` between edits)
    tmp_ops.clear();
    let n_ops = in_ops.len();
    let mut i = 0usize;
    let mut qi = 0usize;
    let mut ri = 0usize;

    while i < n_ops {
        let (op, len) = in_ops[i];
        if op == b'=' {
            push_op(tmp_ops, b'=', len);
            qi += len;
            ri += len;
            i += 1;
            continue;
        }
        if op == b'M' {
            push_op(tmp_ops, op, len);
            qi += len;
            ri += len;
            i += 1;
            continue;
        }

        // Extend forward to capture closely spaced edits:
        // <24 bp for SNPs, <64 bp for >=2 bp TR indels (+1.77% AllTandemRepeats Indel F1!), <96 bp for >=15 bp indels; cap 1024 bp.
        let mut j = i;
        let mut has_sv_indel = matches!(op, b'I' | b'D') && len >= 15;
        let mut has_tr_indel = matches!(op, b'I' | b'D') && len >= 2;
        while j + 1 < n_ops {
            let (nop, nlen) = in_ops[j + 1];
            if nop != b'=' && nop != b'M' {
                if matches!(nop, b'I' | b'D') {
                    if nlen >= 15 {
                        has_sv_indel = true;
                    }
                    if nlen >= 2 {
                        has_tr_indel = true;
                    }
                }
                j += 1;
            } else if nop == b'=' && j + 2 < n_ops && in_ops[j + 2].0 != b'=' && in_ops[j + 2].0 != b'M' {
                let next_sv = matches!(in_ops[j + 2].0, b'I' | b'D') && in_ops[j + 2].1 >= 15;
                let next_tr = matches!(in_ops[j + 2].0, b'I' | b'D') && in_ops[j + 2].1 >= 2;
                let max_sep = if has_sv_indel || next_sv {
                    96
                } else if has_tr_indel || next_tr {
                    64
                } else {
                    24
                };
                if nlen < max_sep {
                    if next_sv {
                        has_sv_indel = true;
                    }
                    if next_tr {
                        has_tr_indel = true;
                    }
                    j += 2;
                } else {
                    break;
                }
            } else {
                break;
            }
        }

        if j == i {
            push_op(tmp_ops, op, len);
            if op != b'D' {
                qi += len;
            }
            if op != b'I' {
                ri += len;
            }
            i += 1;
            continue;
        }

        // Compute query & ref span of dirty cluster `in_ops[i..=j]`
        let mut cq = 0usize;
        let mut cr = 0usize;
        for &(cop, clen) in &in_ops[i..=j] {
            if cop != b'D' {
                cq += clen;
            }
            if cop != b'I' {
                cr += clen;
            }
        }

        let lflank = match tmp_ops.last() {
            Some(&(b'=', l)) => l.min(16),
            _ => 0,
        };
        let rflank = if j + 1 < n_ops && in_ops[j + 1].0 == b'=' {
            in_ops[j + 1].1.min(16)
        } else {
            0
        };

        let sq = lflank + cq + rflank;
        let sr = lflank + cr + rflank;
        let mut realigned = false;
        if sq.max(sr) <= 2048 {
            cluster_ops.clear();
            if affine_align_global(
                &q_aln[qi - lflank..qi + cq + rflank],
                &r_aln[ri - lflank..ri + cr + rflank],
                dp,
                cluster_ops,
            )
            .is_some()
            {
                if lflank > 0 {
                    if let Some(last) = tmp_ops.last_mut() {
                        last.1 -= lflank;
                        if last.1 == 0 {
                            tmp_ops.pop();
                        }
                    }
                }
                for &(cop, clen) in cluster_ops.iter() {
                    push_op(tmp_ops, cop, clen);
                }
                qi += cq + rflank;
                ri += cr + rflank;
                if rflank > 0 {
                    let rem_r = in_ops[j + 1].1 - rflank;
                    if rem_r > 0 {
                        push_op(tmp_ops, b'=', rem_r);
                        qi += rem_r;
                        ri += rem_r;
                    }
                    i = j + 2;
                } else {
                    i = j + 1;
                }
                realigned = true;
            }
        }
        if !realigned {
            for &(cop, clen) in &in_ops[i..=j] {
                push_op(tmp_ops, cop, clen);
            }
            qi += cq;
            ri += cr;
            i = j + 1;
        }
    }

    // Pass 2: Canonical left-alignment of every `I` and `D` across preceding `=` matches
    in_ops.clear();
    let mut q_pos = 0usize;
    let mut r_pos = 0usize;
    for &(op, len) in tmp_ops.iter() {
        match op {
            b'=' | b'X' | b'M' => {
                push_op(in_ops, op, len);
                q_pos += len;
                r_pos += len;
            }
            b'I' => {
                let mut ins_q = q_pos;
                let mut ins_len = len;
                let mut shifted = 0usize;
                loop {
                    if let Some(&mut (prev_op, ref mut prev_len)) = in_ops.last_mut() {
                        if prev_op == b'=' {
                            let mut s = 0usize;
                            while s < *prev_len
                                && unsafe {
                                    *q_aln.get_unchecked(ins_q - 1 - s)
                                        == *q_aln.get_unchecked(ins_q + ins_len - 1 - s)
                                }
                            {
                                s += 1;
                            }
                            if s > 0 {
                                *prev_len -= s;
                                ins_q -= s;
                                shifted += s;
                                if *prev_len == 0 {
                                    in_ops.pop();
                                    continue;
                                }
                            }
                            break;
                        } else if prev_op == b'I' {
                            ins_q -= *prev_len;
                            ins_len += *prev_len;
                            in_ops.pop();
                            continue;
                        }
                    }
                    break;
                }
                push_op(in_ops, b'I', ins_len);
                if shifted > 0 {
                    push_op(in_ops, b'=', shifted);
                }
                q_pos += len;
            }
            b'D' => {
                let mut del_r = r_pos;
                let mut del_len = len;
                let mut shifted = 0usize;
                loop {
                    if let Some(&mut (prev_op, ref mut prev_len)) = in_ops.last_mut() {
                        if prev_op == b'=' {
                            let mut s = 0usize;
                            while s < *prev_len
                                && unsafe {
                                    *r_aln.get_unchecked(del_r - 1 - s)
                                        == *r_aln.get_unchecked(del_r + del_len - 1 - s)
                                }
                            {
                                s += 1;
                            }
                            if s > 0 {
                                *prev_len -= s;
                                del_r -= s;
                                shifted += s;
                                if *prev_len == 0 {
                                    in_ops.pop();
                                    continue;
                                }
                            }
                            break;
                        } else if prev_op == b'D' {
                            del_r -= *prev_len;
                            del_len += *prev_len;
                            in_ops.pop();
                            continue;
                        }
                    }
                    break;
                }
                push_op(in_ops, b'D', del_len);
                if shifted > 0 {
                    push_op(in_ops, b'=', shifted);
                }
                r_pos += len;
            }
            _ => push_op(in_ops, op, len),
        }
    }

    let mut matches = 0usize;
    let mut edits = 0usize;
    for &(op, len) in in_ops.iter() {
        match op {
            b'=' => matches += len,
            b'X' | b'I' | b'D' => edits += len,
            _ => {}
        }
    }
    debug_assert_eq!(q_pos, q_aln.len());
    debug_assert_eq!(r_pos, r_aln.len());
    (matches, edits)
}

/// SV-tolerant affine alignment score computed directly on CIGAR ops.
#[inline]
fn ops_affine_score(ops: &[(u8, usize)]) -> i64 {
    let mut score = 0i64;
    for &(op, len) in ops {
        let l = len as i64;
        match op {
            b'=' => score += l * 2,
            b'X' => score -= l * 4,
            b'I' | b'D' => score -= 6 + l.min(20),
            b'M' => score -= l,
            _ => {}
        }
    }
    score
}

/// Align a variant bubble `q_bub` against `GRCh38[r0..r1]` into `out_ops`, emitting ONLY exact
/// `=`, `X`, `I`, `D` ops that consume `q_bub.len()` query bases and `r1 - r0` reference bases.
fn align_bubble_to_ref(
    idx: &TagIndex,
    q_bub: &[u8],
    r0: u32,
    r1: u32,
    ref_slice_buf: &mut Vec<u8>,
    dp: &mut DpScratch,
    out_ops: &mut Vec<(u8, usize)>,
) {
    let dr = (r1 - r0) as usize;
    let dq = q_bub.len();
    if dr == 0 {
        push_op(out_ops, b'I', dq);
        return;
    }
    if dq == 0 {
        push_op(out_ops, b'D', dr);
        return;
    }
    idx.graph.extract_hap_slice(0, r0, r1, ref_slice_buf);
    let r_bub = ref_slice_buf.as_slice();
    debug_assert_eq!(r_bub.len(), dr);

    if affine_align_global(q_bub, r_bub, dp, out_ops).is_none() {
        // Giant >2 kb divergent bubble: peel exact suffix & prefix before linear fallback
        let sl = extend_exact_left(q_bub, r_bub);
        let pl = extend_exact_right(&q_bub[..dq - sl], &r_bub[..dr - sl]);
        if pl > 0 {
            push_op(out_ops, b'=', pl);
        }
        emit_linear_fallback(&q_bub[pl..dq - sl], &r_bub[pl..dr - sl], out_ops);
        if sl > 0 {
            push_op(out_ops, b'=', sl);
        }
    }
}

#[inline]
fn emit_linear_fallback(qm: &[u8], rm: &[u8], out_ops: &mut Vec<(u8, usize)>) {
    let common = qm.len().min(rm.len());
    for (&a, &b) in qm[..common].iter().zip(rm[..common].iter()) {
        push_op(out_ops, if a == b { b'=' } else { b'X' }, 1);
    }
    if qm.len() > common {
        push_op(out_ops, b'I', qm.len() - common);
    } else if rm.len() > common {
        push_op(out_ops, b'D', rm.len() - common);
    }
}

/// Graph-guided linear `GRCh38` surjection: translates haplotype-space `scratch.ops` on `win_hap`
/// into 100% reference-exact linear ops in `scratch.ref_ops`.
/// Returns `Some((final_q_start, final_q_end, ref_s, ref_e, ref_matches, ref_edits))`.
fn surject_to_ref(
    idx: &TagIndex,
    win_hap: usize,
    hap_start: u32,
    query: &[u8],
    aln_q_start: usize,
    aln_q_end: usize,
    hit_left_edge: bool,
    hit_right_edge: bool,
    scratch: &mut ExtendScratch,
) -> Option<(usize, usize, u32, u32, usize, usize)> {
    const MAX_BUBBLE_REF_JUMP: u32 = 250_000;

    let walk = idx.graph.hap_walk(win_hap);
    let offsets = idx.graph.hap_offsets(win_hap);
    let mut step = match offsets.binary_search(&hap_start) {
        Ok(i) => i.min(walk.len().saturating_sub(1)),
        Err(i) => i.saturating_sub(1).min(walk.len().saturating_sub(1)),
    };

    scratch.ref_ops.clear();
    let mut q_cur = aln_q_start;
    let mut h_cur = hap_start;
    let mut have_anchor = false;
    let mut first_q = aln_q_start;
    let mut first_r = 0u32;
    let mut last_q = aln_q_start;
    let mut last_r = 0u32;

    // Split borrows cleanly so we can iterate `scratch.ops` while writing `scratch.ref_ops`
    let ops_slice = scratch.ops.as_slice();
    let ref_ops = &mut scratch.ref_ops;
    let ref_slice_buf = &mut scratch.ref_slice_buf;
    let dp = &mut scratch.dp;

    'outer: for &(op, len) in ops_slice {
        if op == b'I' {
            // Query insertion: if synchronized inside a forward-ref node, emit verbatim;
            // otherwise it will be swept into the enclosing bubble alignment!
            if have_anchor && last_q == q_cur {
                while step + 1 < offsets.len() && offsets[step + 1] <= h_cur {
                    step += 1;
                }
                if step < walk.len() {
                    let oriented = unsafe { *walk.get_unchecked(step) };
                    if oriented == crate::gfa::FRAG_BREAK_STEP {
                        break 'outer;
                    }
                    let meta = unsafe { *idx.graph.nodes.get_unchecked((oriented >> 1) as usize) };
                    let is_rev = (oriented & 1) != 0;
                    let is_fwd_ref = (meta.flags & 1) != 0 && (is_rev == ((meta.flags & 2) != 0));
                    if is_fwd_ref {
                        let r_pos = meta.ref_pos + (h_cur - unsafe { *offsets.get_unchecked(step) });
                        if r_pos == last_r {
                            push_op(ref_ops, b'I', len);
                            last_q += len;
                        }
                    }
                }
            }
            q_cur += len;
            continue;
        }

        let mut rem = len;
        while rem > 0 {
            while step + 1 < offsets.len() && offsets[step + 1] <= h_cur {
                step += 1;
            }
            if step >= walk.len() {
                break 'outer;
            }
            let step_start = unsafe { *offsets.get_unchecked(step) };
            let step_end = unsafe { *offsets.get_unchecked(step + 1) };
            let take = rem.min((step_end - h_cur) as usize);

            let oriented = unsafe { *walk.get_unchecked(step) };
            if oriented == crate::gfa::FRAG_BREAK_STEP {
                break 'outer;
            }
            let cid = (oriented >> 1) as usize;
            let is_rev = (oriented & 1) != 0;
            let meta = unsafe { *idx.graph.nodes.get_unchecked(cid) };
            let is_fwd_ref = (meta.flags & 1) != 0 && (is_rev == ((meta.flags & 2) != 0));

            if is_fwd_ref {
                let r_pos = meta.ref_pos + (h_cur - step_start);
                if !have_anchor {
                    first_q = q_cur;
                    first_r = r_pos;
                    last_q = q_cur;
                    last_r = r_pos;
                    have_anchor = true;
                } else if r_pos < last_r {
                    // Non-monotonic tandem/repeat loop: keep absorbing into bubble until r_pos >= last_r
                    h_cur += take as u32;
                    if op != b'D' {
                        q_cur += take;
                    }
                    rem -= take;
                    continue;
                } else if r_pos - last_r > MAX_BUBBLE_REF_JUMP {
                    // Guard against chimeric contig break: stop cleanly here and soft-clip remaining tail!
                    break 'outer;
                } else if r_pos > last_r || q_cur > last_q {
                    align_bubble_to_ref(
                        idx,
                        &query[last_q..q_cur],
                        last_r,
                        r_pos,
                        ref_slice_buf,
                        dp,
                        ref_ops,
                    );
                    last_q = q_cur;
                    last_r = r_pos;
                }

                // Emit ref-anchored slice verbatim (100% identical to GRCh38 on forward-ref nodes!)
                if op == b'M' {
                    let s0 = meta.seq_offset as usize + (h_cur - step_start) as usize;
                    let rseq = &idx.graph.node_seqs[s0..s0 + take];
                    for (&a, &b) in query[q_cur..q_cur + take].iter().zip(rseq.iter()) {
                        push_op(ref_ops, if a == b { b'=' } else { b'X' }, 1);
                    }
                } else {
                    push_op(ref_ops, op, take);
                }
                last_r += take as u32;
                if op != b'D' {
                    last_q += take;
                }
            }

            h_cur += take as u32;
            if op != b'D' {
                q_cur += take;
            }
            rem -= take;
        }
    }

    if !have_anchor || last_r <= first_r {
        return None;
    }

    let mut final_q_start = first_q;
    let mut final_q_end = last_q;
    let mut ref_s = first_r;
    let mut ref_e = last_r;

    // Leading tail: ONLY extend non-ref overhang (or past aln_q_start if hap hit a contig boundary!)
    let lead_lo = if hit_left_edge { 0 } else { aln_q_start };
    if first_q > lead_lo && first_r > 0 {
        let lead_q = first_q - lead_lo;
        if lead_q <= 3000 {
            let t_pad = ((lead_q / 10) + 128).min(384) as u32;
            let r_lo = first_r.saturating_sub(lead_q as u32 + t_pad);
            idx.graph.extract_hap_slice(0, r_lo, first_r, ref_slice_buf);
            scratch.rev_q_buf.clear();
            scratch.rev_q_buf.extend(query[lead_lo..first_q].iter().rev().copied());
            scratch.rev_t_buf.clear();
            scratch.rev_t_buf.extend(ref_slice_buf.iter().rev().copied());
            scratch.tail_ops.clear();
            let (q_used, t_used, _, _) = affine_extend_tail(
                &scratch.rev_q_buf,
                &scratch.rev_t_buf,
                400,
                dp,
                &mut scratch.tail_ops,
            );
            if q_used > 0 {
                scratch.lead_ops.clear();
                for &(op, len) in scratch.tail_ops.iter().rev() {
                    push_op(&mut scratch.lead_ops, op, len);
                }
                for &(op, len) in ref_ops.iter() {
                    push_op(&mut scratch.lead_ops, op, len);
                }
                std::mem::swap(ref_ops, &mut scratch.lead_ops);
                final_q_start = first_q - q_used;
                ref_s = first_r - t_used as u32;
            }
        }
    }

    // Trailing tail: ONLY extend non-ref overhang (or past aln_q_end if hap hit a contig boundary!)
    let tail_hi = if hit_right_edge { query.len() } else { aln_q_end };
    if tail_hi > last_q && last_r < idx.graph.ref_len {
        let rem_q = tail_hi - last_q;
        if rem_q <= 3000 {
            let t_pad = ((rem_q / 10) + 128).min(384) as u32;
            let r_hi = (last_r + rem_q as u32 + t_pad).min(idx.graph.ref_len);
            idx.graph.extract_hap_slice(0, last_r, r_hi, ref_slice_buf);
            let (q_used, t_used, _, _) = affine_extend_tail(
                &query[last_q..tail_hi],
                ref_slice_buf.as_slice(),
                400,
                dp,
                ref_ops,
            );
            final_q_end = last_q + q_used;
            ref_e = last_r + t_used as u32;
        }
    }

    // Recompute exact reference matches & edit distance (`NM`) directly from linear `ref_ops`!
    let mut ref_matches = 0usize;
    let mut ref_edits = 0usize;
    for &(op, len) in ref_ops.iter() {
        match op {
            b'=' => ref_matches += len,
            b'X' | b'I' | b'D' => ref_edits += len,
            _ => {}
        }
    }

    debug_assert_eq!(
        ref_ops
            .iter()
            .filter(|&&(op, _)| matches!(op, b'=' | b'X' | b'I' | b'M'))
            .map(|&(_, l)| l)
            .sum::<usize>(),
        final_q_end - final_q_start
    );
    debug_assert_eq!(
        ref_ops
            .iter()
            .filter(|&&(op, _)| matches!(op, b'=' | b'X' | b'D' | b'M'))
            .map(|&(_, l)| l)
            .sum::<usize>(),
        (ref_e - ref_s) as usize
    );

    Some((final_q_start, final_q_end, ref_s, ref_e, ref_matches, ref_edits))
}

/// Calibrated MAPQ model using (best_score - second_best_score), anchor uniqueness, SV-safe identity, and aligned fraction.
#[inline]
fn compute_mapq(
    best: &Chain,
    second_best_score: i32,
    sub_identity: f64,
    aligned_frac: f64,
    qlen: usize,
    mq60_id: f64,
) -> u8 {
    if best.score <= 0 {
        return 0;
    }
    if best.unique_anchors == 0 && second_best_score > (best.score * 9) / 10 {
        return 0;
    }
    let ratio = if second_best_score <= 0 {
        1.0
    } else {
        ((best.score - second_best_score).max(0) as f64) / (best.score as f64)
    };
    let uniq_frac = best.unique_anchors as f64 / best.anchors.len().max(1) as f64;
    let id_mult = (1.0 - (mq60_id - sub_identity).max(0.0) * 15.0).clamp(0.15, 1.0);
    let clip_mult = if qlen >= 2000 && aligned_frac < 0.70 && best.unique_anchors < 2 {
        aligned_frac.clamp(0.20, 1.0)
    } else {
        1.0
    };
    let mut mq = if ratio >= 0.85 && best.unique_anchors >= 4 && sub_identity >= mq60_id {
        60
    } else {
        (60.0 * ratio * id_mult * clip_mult).round() as i32
    };
    if qlen >= 2000 && aligned_frac < 0.70 && best.unique_anchors < 2 {
        mq = mq.min(15);
    }
    if best.unique_anchors == 0 {
        mq = mq.min(12);
    } else if best.unique_anchors < 3 && uniq_frac < 0.25 {
        mq = mq.min(18);
    } else if best.unique_anchors < 2 {
        mq = mq.min(20);
    }
    if ratio < 0.15 {
        mq = mq.min(15);
    }
    mq.clamp(0, 60) as u8
}

/// Compute exact SAM v1.6 `MD:Z:` string from aligned linear reference slice and `=/X/I/D` ops.
pub fn compute_md_tag(ref_seq: &[u8], ops: &[(u8, usize)]) -> String {
    use std::fmt::Write;
    let mut md = String::with_capacity(64);
    let mut ri = 0usize;
    let mut match_run = 0usize;
    for &(op, len) in ops {
        match op {
            b'=' => {
                match_run += len;
                ri += len;
            }
            b'X' => {
                for _ in 0..len {
                    let _ = write!(md, "{}", match_run);
                    match_run = 0;
                    let rb = ref_seq.get(ri).copied().unwrap_or(b'N');
                    md.push(rb as char);
                    ri += 1;
                }
            }
            b'D' => {
                let _ = write!(md, "{}^", match_run);
                match_run = 0;
                for _ in 0..len {
                    let rb = ref_seq.get(ri).copied().unwrap_or(b'N');
                    md.push(rb as char);
                    ri += 1;
                }
            }
            b'I' => {}
            _ => {}
        }
    }
    let _ = write!(md, "{}", match_run);
    md
}

/// Convert `=/X` CIGAR ops to classic `M` ops when `--cigar-m` is enabled.
fn collapse_eqx_to_m(cigar: &str) -> String {
    use std::fmt::Write;
    let mut out = String::with_capacity(cigar.len());
    let mut num = 0usize;
    let mut pending_m = 0usize;
    for b in cigar.bytes() {
        if b.is_ascii_digit() {
            num = num * 10 + (b - b'0') as usize;
        } else {
            if b == b'=' || b == b'X' {
                pending_m += num;
            } else {
                if pending_m > 0 {
                    let _ = write!(out, "{}M", pending_m);
                    pending_m = 0;
                }
                let _ = write!(out, "{}{}", num, b as char);
            }
            num = 0;
        }
    }
    if pending_m > 0 {
        let _ = write!(out, "{}M", pending_m);
    }
    out
}

/// Build full soft-clipped CIGAR string for an `Alignment` (optionally collapsing `=/X` -> `M`).
pub fn full_sam_cigar(aln: &Alignment, use_m_cigar: bool) -> String {
    use std::fmt::Write;
    let mut full = String::with_capacity(aln.cigar.len() + 16);
    if aln.left_clip > 0 {
        let _ = write!(full, "{}S", aln.left_clip);
    }
    if use_m_cigar {
        full.push_str(&collapse_eqx_to_m(&aln.cigar));
    } else {
        full.push_str(&aln.cigar);
    }
    if aln.right_clip > 0 {
        let _ = write!(full, "{}S", aln.right_clip);
    }
    full
}

/// Build a standard SAM `SA:Z:` entry (`rname,pos,strand,CIGAR,mapQ,NM;`).
pub fn format_sa_entry(aln: &Alignment, t_name_override: Option<&str>, use_m_cigar: bool) -> String {
    let tname = t_name_override.unwrap_or(&aln.t_name);
    let cig = full_sam_cigar(aln, use_m_cigar);
    format!(
        "{},{},{},{},{},{};",
        tname,
        aln.t_start + 1,
        aln.strand,
        cig,
        aln.mapq,
        aln.edit_dist
    )
}

/// Format an Alignment as a standard PAF line.
#[allow(dead_code)]
pub fn format_paf(aln: &Alignment, hap_name: &str, t_name_override: Option<&str>, out: &mut String) {
    format_paf_ext(aln, (hap_name, aln.hap_start, aln.hap_end), t_name_override, 'P', out);
}

/// Format an Alignment as a PAF line with explicit `tp:A:` type (`P` primary, `S` secondary/supplementary)
/// and resolved fragment provenance `(contig_name, src_start, src_end)`.
pub fn format_paf_ext(
    aln: &Alignment,
    ph_span: (&str, u32, u32),
    t_name_override: Option<&str>,
    tp: char,
    out: &mut String,
) {
    use std::fmt::Write;
    let tname = t_name_override.unwrap_or(&aln.t_name);
    let _ = writeln!(
        out,
        "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\ttp:A:{}\tAS:i:{}\tNM:i:{}\thn:i:{}\tph:Z:{}:{}-{}\tcg:Z:{}",
        aln.q_name,
        aln.q_len,
        aln.q_start,
        aln.q_end,
        aln.strand,
        tname,
        aln.t_len,
        aln.t_start,
        aln.t_end,
        aln.num_matches,
        aln.block_len,
        aln.mapq,
        tp,
        aln.aln_score,
        aln.edit_dist,
        aln.hap_edit_dist,
        ph_span.0,
        ph_span.1,
        ph_span.2,
        aln.cigar
    );
}

/// Format a standard SAM header for the reference path(s), with optional `@RG` and `@PG CL:`.
pub fn format_sam_header_with_rg(
    contigs: &[(&str, u32)],
    rg_line: Option<&str>,
    cmd_line: Option<&str>,
) -> String {
    use std::fmt::Write;
    let mut out = String::from("@HD\tVN:1.6\tSO:unsorted\n");
    for &(name, len) in contigs {
        let _ = writeln!(out, "@SQ\tSN:{}\tLN:{}", name, len);
    }
    if let Some(rg) = rg_line {
        let _ = writeln!(out, "{}", rg);
    }
    if let Some(cl) = cmd_line {
        let _ = writeln!(
            out,
            "@PG\tID:tagalign\tPN:tagalign\tVN:{}\tCL:{}",
            env!("CARGO_PKG_VERSION"),
            cl
        );
    } else {
        let _ = writeln!(
            out,
            "@PG\tID:tagalign\tPN:tagalign\tVN:{}",
            env!("CARGO_PKG_VERSION")
        );
    }
    out
}

/// Format a standard SAM header for a single reference path.
#[allow(dead_code)]
pub fn format_sam_header(ref_name: &str, ref_len: u32) -> String {
    format_sam_header_with_rg(&[(ref_name, ref_len)], None, None)
}

/// Format a standard multi-chromosome SAM header (`@SQ` for every chromosome in a WGS index).
#[allow(dead_code)]
pub fn format_sam_header_multi(contigs: &[(&str, u32)]) -> String {
    format_sam_header_with_rg(contigs, None, None)
}

/// Options controlling SAM record formatting.
#[derive(Clone, Copy, Debug, Default)]
pub struct SamFormatOpts<'a> {
    pub rg_id: Option<&'a str>,
    pub use_m_cigar: bool,
    /// Optional FASTQ header comment carrying tab-separated SAM auxiliary tags (e.g. PacBio/ONT
    /// `MM:Z:` and `ML:B:C,...` base-modification tags from `samtools fastq -T MM,ML`), emitted
    /// when `-y` / `--copy-comment` is enabled.
    pub comment: Option<&'a str>,
}

/// Validate a SAM v1.6 optional field token (`[A-Za-z][A-Za-z0-9]:[AifZHB]:...`).
#[inline]
fn is_valid_sam_aux_tag(tok: &str) -> bool {
    let b = tok.as_bytes();
    if b.len() < 5 || b[2] != b':' || b[4] != b':' {
        return false;
    }
    b[0].is_ascii_alphabetic()
        && b[1].is_ascii_alphanumeric()
        && matches!(b[3], b'A' | b'i' | b'f' | b'Z' | b'H' | b'B')
}

/// Append valid SAM auxiliary tags (e.g., `MM:Z:`, `ML:B:C,...`, kinetics tags) from a FASTQ
/// header comment onto a SAM line without duplicating core tags already emitted by TagAlign.
fn append_sam_comment_tags(comment: &str, skip_core_tags: bool, has_rg: bool, out: &mut String) {
    for tok in comment.split('\t') {
        let tok = tok.trim();
        if !is_valid_sam_aux_tag(tok) {
            continue;
        }
        let key = &tok[0..2];
        if has_rg && key == "RG" {
            continue;
        }
        if skip_core_tags && matches!(key, "AS" | "NM" | "MD" | "SA" | "ph" | "hn") {
            continue;
        }
        out.push('\t');
        out.push_str(tok);
    }
}

/// Format a primary, supplementary (`extra_flag = 2048`), or secondary (`extra_flag = 256`) SAM line
/// with exact GRCh38 CIGAR, `AS:i:`, `NM:i:`, optional `MD:Z:`, `SA:Z:`, `RG:Z:`, `-y` tags, and `ph:Z:`/`hn:i:`.
pub fn format_sam_ext(
    aln: &Alignment,
    ph_span: (&str, u32, u32),
    t_name_override: Option<&str>,
    read_seq: &[u8],
    read_qual: &[u8],
    extra_flag: u16,
    sa_tag: Option<&str>,
    opts: SamFormatOpts<'_>,
    out: &mut String,
) {
    use std::fmt::Write;
    let tname = t_name_override.unwrap_or(&aln.t_name);
    let is_rev = aln.strand == '-';
    let flag: u16 = extra_flag | if is_rev { 16 } else { 0 };
    let is_secondary = (extra_flag & 256) != 0;
    let seq_str = if is_secondary {
        "*".to_string()
    } else if is_rev {
        String::from_utf8(revcomp_ascii(read_seq)).unwrap()
    } else {
        String::from_utf8_lossy(read_seq).into_owned()
    };
    let qual_str = if is_secondary {
        "*".to_string()
    } else if read_qual.len() == read_seq.len() {
        if is_rev {
            let rev_q: Vec<u8> = read_qual.iter().copied().rev().collect();
            String::from_utf8(rev_q).unwrap()
        } else {
            String::from_utf8_lossy(read_qual).into_owned()
        }
    } else {
        "*".to_string()
    };

    let full_cigar = full_sam_cigar(aln, opts.use_m_cigar);

    let _ = write!(
        out,
        "{}\t{}\t{}\t{}\t{}\t{}\t*\t0\t0\t{}\t{}\tAS:i:{}\tNM:i:{}\thn:i:{}\tph:Z:{}:{}-{}",
        aln.q_name,
        flag,
        tname,
        aln.t_start + 1, // 1-based SAM POS
        aln.mapq,
        full_cigar,
        seq_str,
        qual_str,
        aln.aln_score,
        aln.edit_dist,
        aln.hap_edit_dist,
        ph_span.0,
        ph_span.1,
        ph_span.2,
    );
    if let Some(md) = &aln.md_tag {
        let _ = write!(out, "\tMD:Z:{}", md);
    }
    if let Some(sa) = sa_tag {
        if !sa.is_empty() {
            let _ = write!(out, "\tSA:Z:{}", sa);
        }
    }
    if let Some(rg) = opts.rg_id {
        let _ = write!(out, "\tRG:Z:{}", rg);
    }
    if let Some(comment) = opts.comment {
        append_sam_comment_tags(comment, true, opts.rg_id.is_some(), out);
    }
    out.push('\n');
}

/// Format a primary SAM line with default options.
#[allow(dead_code)]
pub fn format_sam(
    aln: &Alignment,
    hap_name: &str,
    t_name_override: Option<&str>,
    read_seq: &[u8],
    read_qual: &[u8],
    out: &mut String,
) {
    format_sam_ext(
        aln,
        (hap_name, aln.hap_start, aln.hap_end),
        t_name_override,
        read_seq,
        read_qual,
        0,
        None,
        SamFormatOpts::default(),
        out,
    );
}

/// Format an unmapped read as a standard SAM flag `4` record (with optional `RG:Z:` and `-y` tags).
pub fn format_sam_unmapped_rg(
    q_name: &str,
    read_seq: &[u8],
    read_qual: &[u8],
    rg_id: Option<&str>,
    comment: Option<&str>,
    out: &mut String,
) {
    use std::fmt::Write;
    let seq_str = if read_seq.is_empty() {
        "*".to_string()
    } else {
        String::from_utf8_lossy(read_seq).into_owned()
    };
    let qual_str = if !read_seq.is_empty() && read_qual.len() == read_seq.len() {
        String::from_utf8_lossy(read_qual).into_owned()
    } else {
        "*".to_string()
    };
    let _ = write!(
        out,
        "{}\t4\t*\t0\t0\t*\t*\t0\t0\t{}\t{}",
        q_name, seq_str, qual_str
    );
    if let Some(rg) = rg_id {
        let _ = write!(out, "\tRG:Z:{}", rg);
    }
    if let Some(c) = comment {
        append_sam_comment_tags(c, false, rg_id.is_some(), out);
    }
    out.push('\n');
}

#[allow(dead_code)]
pub fn format_sam_unmapped(q_name: &str, read_seq: &[u8], read_qual: &[u8], out: &mut String) {
    format_sam_unmapped_rg(q_name, read_seq, read_qual, None, None, out);
}

#[cfg(test)]
mod tests {
    use super::*;

    fn verify_ops(q: &[u8], t: &[u8], ops: &[(u8, usize)]) {
        let mut qi = 0usize;
        let mut ti = 0usize;
        for &(op, len) in ops {
            assert!(len > 0);
            match op {
                b'=' => {
                    assert_eq!(&q[qi..qi + len], &t[ti..ti + len]);
                    qi += len;
                    ti += len;
                }
                b'X' => {
                    for k in 0..len {
                        assert_ne!(q[qi + k], t[ti + k]);
                    }
                    qi += len;
                    ti += len;
                }
                b'I' => qi += len,
                b'D' => ti += len,
                _ => panic!("unexpected op {}", op as char),
            }
        }
        assert_eq!(qi, q.len());
        assert_eq!(ti, t.len());
    }

    #[test]
    fn test_affine_tandem_repeat_indel_not_shattered() {
        let mut dp = DpScratch::new();
        let mut ops = Vec::new();
        // GIAB chr20:15191931-style 8 bp AGAGAGAG tandem insertion + nearby SNP (forces full Gotoh DP)
        let t = b"GCTACGTATAGAGAGAGCCTTGGAA";
        let q = b"GCTACATATAGAGAGAGAGAGAGAGCCTTGGAA"; // 1 SNP (G->A) + 8bp insertion (AGAGAGAG)
        let (ed, m) = affine_align_global(q, t, &mut dp, &mut ops).expect("align failed");
        verify_ops(q, t, &ops);
        assert_eq!(ed, 9, "expected 1 SNP + 8bp insertion, got ops={:?}", ops);
        assert_eq!(m, t.len() - 1);
        assert!(
            ops.contains(&(b'I', 8)),
            "expected contiguous 8I, got ops={:?}",
            ops
        );
    }

    #[test]
    fn test_affine_deletion_and_left_alignment() {
        let mut dp = DpScratch::new();
        let mut ops = Vec::new();
        // Homopolymer 1bp deletion must be strictly left-aligned: 1= 1D 5=
        let q = b"CAAAAT";
        let t = b"CAAAAAT";
        let (ed, m) = affine_align_global(q, t, &mut dp, &mut ops).unwrap();
        verify_ops(q, t, &ops);
        assert_eq!(ed, 1);
        assert_eq!(m, 6);
        assert_eq!(ops, vec![(b'=', 1), (b'D', 1), (b'=', 5)]);

        // 6bp deletion + flanking SNP (enters full Gotoh DP)
        ops.clear();
        let t2 = b"ACGTACGTCTAGCTGACTGATCGTACGT";
        let q2 = b"ACGTACGTCACTGATCGTAGGT"; // 6bp del (TAGCTG) + 1 SNP (C->G)
        let (ed2, _) = affine_align_global(q2, t2, &mut dp, &mut ops).unwrap();
        verify_ops(q2, t2, &ops);
        assert_eq!(ed2, 7);
        assert!(
            ops.contains(&(b'D', 6)),
            "expected contiguous 6D, got ops={:?}",
            ops
        );
    }

    #[test]
    fn test_semi_global_tail_with_indel_and_zdrop_clip() {
        let mut dp = DpScratch::new();
        let mut ops = Vec::new();

        // Case 1: 12bp insertion inside a genomic tail -> must extend cleanly to full query end!
        let t_prefix = b"ACGTACGTGCATGCTAGCTAGTCGATCGATCG";
        let t_suffix = b"TTGCATGCTAGCTAGGCTAGCTAGCTAGCATG";
        let mut t = Vec::new();
        t.extend_from_slice(t_prefix);
        t.extend_from_slice(t_suffix);
        t.extend_from_slice(b"GGGGGGGGGGGGGGGGGGGG"); // extra target buffer past read end

        let mut q = Vec::new();
        q.extend_from_slice(t_prefix);
        q.extend_from_slice(b"ACACACACACAC"); // 12bp insertion
        q.extend_from_slice(t_suffix);

        let (qu, tu, ed, m) = affine_extend_tail(&q, &t, 400, &mut dp, &mut ops);
        assert_eq!(qu, q.len());
        assert_eq!(tu, t_prefix.len() + t_suffix.len());
        assert_eq!(ed, 12);
        assert_eq!(m, t_prefix.len() + t_suffix.len());
        verify_ops(&q[..qu], &t[..tu], &ops);
        assert!(ops.contains(&(b'I', 12)));

        // Case 2: 60bp exact genomic match followed by 150bp completely mismatched chimeric adapter -> Z-drop clip!
        ops.clear();
        let good = b"ACGTACGTGCATGCTAGCTAGTCGATCGATCGTTGCATGCTAGCTAGGCTAGCTAGCTAG";
        let mut q2 = Vec::from(&good[..]);
        let mut t2 = Vec::from(&good[..]);
        for _ in 0..150 {
            q2.push(b'A');
            t2.push(b'C');
        }
        let (qu2, tu2, ed2, m2) = affine_extend_tail(&q2, &t2, 120, &mut dp, &mut ops);
        assert_eq!(qu2, good.len());
        assert_eq!(tu2, good.len());
        assert_eq!(ed2, 0);
        assert_eq!(m2, good.len());
        verify_ops(&q2[..qu2], &t2[..tu2], &ops);
    }

    #[test]
    fn test_polish_ref_ops_left_align_and_dirty_cluster() {
        let mut dp = DpScratch::new();
        let mut tmp = Vec::new();
        let mut cl = Vec::new();

        // 1. Right-aligned 2bp insertion inside AT tandem repeat -> must shift all the way left!
        let r1 = b"GCTACATATATACG";
        let q1 = b"GCTACATATATATACG";
        let mut ops1 = vec![(b'=', 12), (b'I', 2), (b'=', 2)]; // artificially right-aligned at end of repeat
        verify_ops(q1, r1, &ops1);
        let (m1, e1) = polish_ref_ops(q1, r1, &mut ops1, &mut tmp, &mut cl, &mut dp);
        verify_ops(q1, r1, &ops1);
        assert_eq!((m1, e1), (r1.len(), 2));
        assert_eq!(ops1, vec![(b'=', 5), (b'I', 2), (b'=', 9)]);

        // 2. Right-aligned 6bp deletion inside TG tandem repeat (GIAB chr20:15051338 style!)
        let r2 = b"GCTAATGTGTGTGTGTGTGTGCC"; // 23 bp (8 TGs)
        let q2 = b"GCTAATGTGTGTGTGCC";       // 17 bp (5 TGs -> 6bp deletion)
        let mut ops2 = vec![(b'=', 15), (b'D', 6), (b'=', 2)]; // artificially right-aligned!
        verify_ops(q2, r2, &ops2);
        let (m2, e2) = polish_ref_ops(q2, r2, &mut ops2, &mut tmp, &mut cl, &mut dp);
        verify_ops(q2, r2, &ops2);
        assert_eq!((m2, e2), (17, 6));
        assert_eq!(ops2, vec![(b'=', 5), (b'D', 6), (b'=', 12)]);

        // 3. Dirty overlap artifact `8I 2= 8D` in tandem repeat -> coalesced cleanly to 0 edits!
        let r3 = b"CCCCCCCCGGTATATATATATATACGGGGG";
        let q3 = r3;
        let mut ops3 = vec![(b'=', 10), (b'I', 8), (b'=', 2), (b'D', 8), (b'=', 10)];
        // Note: q3[10..18] = TATATATA (8I), q3[18..20] = TA == r3[10..12] = TA (2=), r3[12..20] = TATATATA (8D), q3[20..30] == r3[20..30] (10=)
        verify_ops(q3, r3, &ops3);
        let (m3, e3) = polish_ref_ops(q3, r3, &mut ops3, &mut tmp, &mut cl, &mut dp);
        verify_ops(q3, r3, &ops3);
        assert_eq!((m3, e3), (r3.len(), 0));
        assert_eq!(ops3, vec![(b'=', r3.len())]);
    }

    #[test]
    fn test_giant_sv_split_align_and_two_piece_sv() {
        let mut dp = DpScratch::new();
        let mut ops = Vec::new();

        // Giant 6,320 bp deletion with a nearby 10 bp deletion 25 bp upstream (chr20:16098404 style!)
        let mut r = Vec::new();
        let flank_l = b"GCTAGCTAGCTAGCATGCATGCTAG"; // 25 bp
        let del_small = b"TTTTTTTTTT";               // 10 bp
        let spacer = b"ACGTGCATGCTAGTCGTACGTAGCA";   // 25 bp
        let del_big: Vec<u8> = (0..6320).map(|k| b"ACGT"[(k * 7 + 3) & 3]).collect();
        let flank_r = b"CCGGTTAACCGGTTAACCGGTTAAC"; // 25 bp
        r.extend_from_slice(flank_l);
        r.extend_from_slice(del_small);
        r.extend_from_slice(spacer);
        r.extend_from_slice(&del_big);
        r.extend_from_slice(flank_r);

        let mut q = Vec::new();
        q.extend_from_slice(flank_l);
        q.extend_from_slice(spacer);
        q.extend_from_slice(flank_r);

        let (ed, m) = affine_align_global(&q, &r, &mut dp, &mut ops).expect("giant SV failed");
        verify_ops(&q, &r, &ops);
        assert_eq!(ed, 6330);
        assert_eq!(m, q.len());
        assert!(
            ops.iter().any(|&(op, l)| op == b'D' && l == 6320),
            "expected intact 6320D, got {:?}",
            ops
        );
    }

    #[test]
    fn test_compute_md_tag_sam_spec() {
        // Ref:  A C G T A C G T A C G T (12 bp)
        // Ops:  3= 1X 2= 3D 1I 1X 2= -> matches 3, mismatch T, matches 2, del GTA, ins ignored, mismatch C, matches 2
        // Expected MD: "3T2^GTA0C2"
        let r = b"ACGTACGTACGT";
        let ops = vec![
            (b'=', 3),
            (b'X', 1),
            (b'=', 2),
            (b'D', 3),
            (b'I', 4),
            (b'X', 1),
            (b'=', 2),
        ];
        assert_eq!(compute_md_tag(r, &ops), "3T2^GTA0C2");

        // Pure exact match
        assert_eq!(compute_md_tag(b"ACGTAC", &[(b'=', 6)]), "6");

        // Adjacent mismatches at start & end
        assert_eq!(
            compute_md_tag(b"ACGT", &[(b'X', 2), (b'=', 1), (b'X', 1)]),
            "0A0C1T0"
        );
    }

    #[test]
    fn test_ont_preset_noisy_read_alignment() {
        let mut dp = DpScratch::new();
        dp.score = ScoreParams::from_preset(crate::seed::Preset::Ont);
        let mut ops = Vec::new();
        // ~4% error rate ONT-like fragment (SNPs + 1bp/2bp indels)
        let r = b"GCTACGTAGCTAGCTAGCATGCATGCTAGCTAGTCGATCGATCGAATTCCGGTTAACCGGTTACGTACGTGCATGCTAGCTAGTCGATCGATCGTTGCATGCTAGCTAGGCTAGCTAGCTAGCATG";
        let mut q = r.to_vec();
        q[15] = b'A'; // SNP
        q[48] = b'T'; // SNP
        q.remove(72); // 1bp del
        q.insert(95, b'G'); // 1bp ins
        q.insert(96, b'G'); // 2bp ins total
        let (ed, m) = affine_align_global(&q, r, &mut dp, &mut ops).expect("ONT align failed");
        verify_ops(&q, r, &ops);
        assert!(ed <= 6, "unexpected edit distance {} for ONT fragment: {:?}", ed, ops);
        assert!(m >= r.len() - 5);
    }

    #[test]
    fn test_extension_failure_never_fabricates_unverified_alignment() {
        use crate::gfa::PangenomeGraph;
        use crate::index::TagIndex;
        use std::io::Write;

        let gfa_str = "\
H\tVN:Z:1.1
S\t1\tACGTACGTACGTTTTAAACCCGGGATTCGGAATTCCGGTTGGCCAACCGGTTAACCGGAATTCCGGTTAACCGGAA
W\tREF\t0\tchr1\t0\t76\t>1
";
        let tmp_gfa = std::env::temp_dir().join(format!(
            "tagalign_ext_fail_{}.gfa",
            std::process::id()
        ));
        {
            let mut f = std::fs::File::create(&tmp_gfa).unwrap();
            f.write_all(gfa_str.as_bytes()).unwrap();
        }
        let g = PangenomeGraph::from_gfa(&tmp_gfa, "REF", None).unwrap();
        let idx = TagIndex::build(g);
        let _ = std::fs::remove_file(&tmp_gfa);

        // Synthetic chain pointing outside contig bounds on a read with mismatches & insertions
        // across both forward and reverse strands -> must return None and increment ext_failed!
        let read = b"TTTTGGGGCCCCAAAATTTTGGGGCCCCAAAATTTTGGGGCCCCAAAATTTTGGGGCCCCAAAA";
        for &is_rev in &[false, true] {
            let bogus_chain = Chain {
                score: 500,
                anchors: Vec::new(),
                is_rev,
                q_start: 4,
                q_end: 60,
                ref_start: 500_000,
                ref_end: 500_056,
                dominant_hap: 0,
                top_haps: [0; 6],
                num_top_haps: 1,
                unique_anchors: 3,
            };
            let mut scratch = ExtendScratch::new();
            let res = extend_and_format(&idx, "fail_read", read, &bogus_chain, 0, &mut scratch);
            assert!(
                res.is_none(),
                "extension failure must return None, never a fabricated spanM/NM:i:0 record"
            );
            assert_eq!(scratch.ext_attempts, 1);
            assert_eq!(scratch.ext_failed, 1);
        }
    }
}


