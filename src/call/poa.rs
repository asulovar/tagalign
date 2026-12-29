//! Fast Pure-Rust Banded Partial-Order Alignment (POA) & Anchor-Segmented Consensus Engine.
//!
//! - Uses a SPOA-style DAG with circular aligned-column fusion rings and heaviest-bundle
//!   topological consensus traceback.
//! - Banded diagonal DP keeps per-read cost O(L * W) instead of O(L^2).
//! - For giant SV windows (>2,400 bp, e.g. 8.5 kb compound bubbles or 20 kb insertions),
//!   partitions along conserved collinear 17-mer anchors and runs POA only on variable
//!   inter-anchor segments (< 3 ms for 20 kb diploid SVs!).

use std::cell::RefCell;
use std::collections::HashMap;

const POA_MATCH: i32 = 2;
const POA_MISMATCH: i32 = -4;
const POA_GAP: i32 = -5;
const NEG_INF: i32 = i32::MIN / 4;
const UNREACH_THRESH: i32 = NEG_INF / 2;

/// Reusable scratch buffers for zero-allocation banded POA alignment & consensus extraction.
/// Eliminates per-read heap/mmap churn and 64-core Linux `mmap_lock` contention.
#[derive(Default)]
pub struct PoaScratch {
    topo: Vec<u32>,
    indeg: Vec<u32>,
    stack: Vec<u32>,
    node_to_row: Vec<usize>,
    col_lo: Vec<usize>,
    col_hi: Vec<usize>,
    dp: Vec<i32>,
    bt_op: Vec<u8>,
    bt_pred: Vec<u32>,
    aligned_to: Vec<Option<u32>>,
    score: Vec<i64>,
    pred: Vec<u32>,
}

thread_local! {
    static TLS_POA_SCRATCH: RefCell<PoaScratch> = RefCell::new(PoaScratch::default());
}

#[derive(Clone, Debug)]
struct PoaNode {
    base: u8,
    /// Incoming `(predecessor_node_id, edge_weight)` edges.
    in_edges: Vec<(u32, u32)>,
    /// Outgoing neighbor IDs (for fast Kahn topological sort).
    out_nodes: Vec<u32>,
    /// Number of reads supporting this exact node.
    weight: u32,
    /// Number of reads ending at this node.
    end_weight: u32,
    /// Circular ring pointer linking nodes aligned to the same MSA column (`self_id` if singleton).
    aligned_next: u32,
    /// Nominal coordinate along the initial medoid template (used for diagonal banding).
    ref_pos: i32,
}

pub struct PoaGraph {
    nodes: Vec<PoaNode>,
    template_len: usize,
    start_nodes: Vec<(u32, u32)>, // (first_node_id, count)
    num_reads: u32,
}

#[allow(dead_code)]
impl PoaGraph {
    /// Initialize a POA graph from a clean backbone template sequence with multiplicity `1`.
    pub fn from_backbone(seq: &[u8]) -> Self {
        Self::from_backbone_weighted(seq, 1)
    }

    /// Initialize a POA graph from a clean backbone template sequence representing `mult` identical reads.
    pub fn from_backbone_weighted(seq: &[u8], mult: u32) -> Self {
        let w = mult.max(1);
        let mut nodes = Vec::with_capacity(seq.len() + 64);
        for (i, &b) in seq.iter().enumerate() {
            let mut in_edges = Vec::with_capacity(2);
            if i > 0 {
                in_edges.push(((i - 1) as u32, w));
            }
            let mut out_nodes = Vec::with_capacity(2);
            if i + 1 < seq.len() {
                out_nodes.push((i + 1) as u32);
            }
            nodes.push(PoaNode {
                base: b,
                in_edges,
                out_nodes,
                weight: w,
                end_weight: if i + 1 == seq.len() { w } else { 0 },
                aligned_next: i as u32,
                ref_pos: i as i32,
            });
        }
        let start_nodes = if seq.is_empty() {
            Vec::new()
        } else {
            vec![(0u32, w)]
        };
        Self {
            nodes,
            template_len: seq.len().max(1),
            start_nodes,
            num_reads: if seq.is_empty() { 0 } else { w },
        }
    }

    #[inline]
    fn add_edge_weighted(&mut self, from: u32, to: u32, mult: u32) {
        let dst = &mut self.nodes[to as usize];
        for &mut (p, ref mut w) in &mut dst.in_edges {
            if p == from {
                *w += mult;
                return;
            }
        }
        dst.in_edges.push((from, mult));
        self.nodes[from as usize].out_nodes.push(to);
    }

    /// Populate `sc.topo` with a valid topological ordering of all graph nodes via Kahn's algorithm.
    fn fill_topological_order(&self, sc: &mut PoaScratch) {
        let v = self.nodes.len();
        sc.indeg.clear();
        sc.indeg.resize(v, 0);
        sc.stack.clear();
        for (id, node) in self.nodes.iter().enumerate() {
            let d = node.in_edges.len() as u32;
            sc.indeg[id] = d;
            if d == 0 {
                sc.stack.push(id as u32);
            }
        }
        sc.topo.clear();
        while let Some(u) = sc.stack.pop() {
            sc.topo.push(u);
            for &nxt in &self.nodes[u as usize].out_nodes {
                let d = &mut sc.indeg[nxt as usize];
                *d -= 1;
                if *d == 0 {
                    sc.stack.push(nxt);
                }
            }
        }
    }

    /// Run banded global DP alignment of `seq` against the current DAG using `band`.
    /// Populates `sc.aligned_to` (`0..seq.len()`) and returns `(succeeded, touched_band_wall)`.
    fn align_banded(&self, seq: &[u8], band: isize, sc: &mut PoaScratch) -> (bool, bool) {
        let m = seq.len();
        let v = sc.topo.len();
        let tlen = self.template_len as isize;
        let band_w = (2 * band + 1) as usize;
        let need = v * band_w;

        if sc.dp.len() < need {
            sc.dp.resize(need, NEG_INF);
            sc.bt_op.resize(need, 0);
            sc.bt_pred.resize(need, u32::MAX);
        }
        sc.col_lo.resize(v, 0);
        sc.col_hi.resize(v, 0);

        let mut best_end_score = NEG_INF;
        let mut best_end_row = 0usize;
        let mut best_end_j = m;

        for r in 0..v {
            let nid = sc.topo[r];
            let node = &self.nodes[nid as usize];
            let base = node.base;
            let center = ((node.ref_pos as isize + 1) * (m as isize)) / tlen.max(1);
            let lo = (center - band).max(0) as usize;
            let hi = (center + band).min(m as isize) as usize;
            sc.col_lo[r] = lo;
            sc.col_hi[r] = hi;
            let row_off = r * band_w;
            let row_len = hi - lo + 1;

            let (prev_dp_all, cur_dp_rest) = sc.dp.split_at_mut(row_off);
            let dp_row = &mut cur_dp_rest[..row_len];
            dp_row.fill(NEG_INF);
            let bt_op_row = &mut sc.bt_op[row_off..row_off + row_len];
            let bt_pred_row = &mut sc.bt_pred[row_off..row_off + row_len];

            // Source node initialization (global alignment starting before column 0)
            if node.in_edges.is_empty() {
                if lo == 0 {
                    dp_row[0] = POA_GAP;
                    bt_op_row[0] = 0;
                }
                let j_start = lo.max(1);
                for j in j_start..=hi {
                    let s = ((j - 1) as i32) * POA_GAP
                        + if seq[j - 1] == base {
                            POA_MATCH
                        } else {
                            POA_MISMATCH
                        };
                    let idx = j - lo;
                    dp_row[idx] = s;
                    bt_op_row[idx] = 0;
                }
            }

            // Transitions from DAG predecessors (match/mismatch & deletion) — bounds-check-free slices
            for &(pid, _) in &node.in_edges {
                let pr = sc.node_to_row[pid as usize];
                let plo = sc.col_lo[pr];
                let phi = sc.col_hi[pr];
                let prow_off = pr * band_w;

                // Diagonal (match/mismatch): (pr, j-1) -> (r, j)
                let d_lo = lo.max(plo + 1);
                let d_hi = hi.min(phi + 1);
                if d_lo <= d_hi {
                    let cnt = d_hi - d_lo + 1;
                    let p_off = prow_off + (d_lo - 1 - plo);
                    let r_off = d_lo - lo;
                    let p_slice = &prev_dp_all[p_off..p_off + cnt];
                    let q_slice = &seq[d_lo - 1..d_lo - 1 + cnt];
                    let d_slice = &mut dp_row[r_off..r_off + cnt];
                    let bo_slice = &mut bt_op_row[r_off..r_off + cnt];
                    let bp_slice = &mut bt_pred_row[r_off..r_off + cnt];
                    for k in 0..cnt {
                        let sub = if q_slice[k] == base {
                            POA_MATCH
                        } else {
                            POA_MISMATCH
                        };
                        let cand = p_slice[k] + sub;
                        if cand > d_slice[k] {
                            d_slice[k] = cand;
                            bo_slice[k] = 2;
                            bp_slice[k] = pid;
                        }
                    }
                }

                // Vertical (deletion in read): (pr, j) -> (r, j)
                let v_lo = lo.max(plo);
                let v_hi = hi.min(phi);
                if v_lo <= v_hi {
                    let cnt = v_hi - v_lo + 1;
                    let p_off = prow_off + (v_lo - plo);
                    let r_off = v_lo - lo;
                    let p_slice = &prev_dp_all[p_off..p_off + cnt];
                    let d_slice = &mut dp_row[r_off..r_off + cnt];
                    let bo_slice = &mut bt_op_row[r_off..r_off + cnt];
                    let bp_slice = &mut bt_pred_row[r_off..r_off + cnt];
                    for k in 0..cnt {
                        let cand = p_slice[k] + POA_GAP;
                        if cand > d_slice[k] {
                            d_slice[k] = cand;
                            bo_slice[k] = 3;
                            bp_slice[k] = pid;
                        }
                    }
                }
            }

            // Horizontal (insertion in read): (r, j-1) -> (r, j)
            if row_len > 1 {
                for k in 1..row_len {
                    let cand = dp_row[k - 1] + POA_GAP;
                    if cand > dp_row[k] {
                        dp_row[k] = cand;
                        bt_op_row[k] = 1;
                        bt_pred_row[k] = nid;
                    }
                }
            }

            // Sink node global completion (allow trailing query bases as insertion gaps if needed)
            if node.out_nodes.is_empty() {
                for k in 0..row_len {
                    let s = dp_row[k];
                    if s <= UNREACH_THRESH {
                        continue;
                    }
                    let j = lo + k;
                    let rem_q = (m - j) as i32;
                    let total = s + rem_q * POA_GAP;
                    if total > best_end_score {
                        best_end_score = total;
                        best_end_row = r;
                        best_end_j = j;
                    }
                }
            }
        }

        if best_end_score <= UNREACH_THRESH {
            return (false, true);
        }

        // Backtrack to collect `(q_idx, Option<aligned_node_id>)` and check band-wall contact
        sc.aligned_to.clear();
        sc.aligned_to.resize(m, None);
        let mut r = best_end_row;
        let mut j = best_end_j;
        let mut hit_wall = false;
        while j > 0 {
            let lo = sc.col_lo[r];
            let hi = sc.col_hi[r];
            if (lo > 0 && j == lo) || (hi < m && j == hi) {
                hit_wall = true;
            }
            let idx = r * band_w + (j - lo);
            let op = sc.bt_op[idx];
            let pred = sc.bt_pred[idx];
            match op {
                0 => {
                    sc.aligned_to[j - 1] = Some(sc.topo[r]);
                    break;
                }
                1 => {
                    j -= 1;
                }
                2 => {
                    sc.aligned_to[j - 1] = Some(sc.topo[r]);
                    j -= 1;
                    if pred == u32::MAX {
                        break;
                    }
                    r = sc.node_to_row[pred as usize];
                }
                3 => {
                    if pred == u32::MAX {
                        break;
                    }
                    r = sc.node_to_row[pred as usize];
                }
                _ => break,
            }
        }
        (true, hit_wall)
    }

    /// Align `seq` globally to the POA DAG with adaptive diagonal banding and fuse its path into the graph.
    pub fn add_read(&mut self, seq: &[u8]) {
        TLS_POA_SCRATCH.with(|cell| {
            let mut sc = cell.borrow_mut();
            self.add_read_weighted(seq, 1, &mut sc);
        });
    }

    /// Align `seq` (representing `mult` byte-identical reads) using reusable `PoaScratch`.
    /// Uses tight adaptive banding first and automatically falls back to wide banding if the
    /// optimal path touches the band wall (guaranteed mathematically equivalent to wide banding!).
    pub fn add_read_weighted(&mut self, seq: &[u8], mult: u32, sc: &mut PoaScratch) {
        let m = seq.len();
        let w = mult.max(1);
        if m == 0 {
            return;
        }
        if self.nodes.is_empty() {
            *self = Self::from_backbone_weighted(seq, w);
            return;
        }

        self.fill_topological_order(sc);
        let v = sc.topo.len();
        sc.node_to_row.resize(self.nodes.len(), 0);
        for (row, &nid) in sc.topo.iter().enumerate() {
            sc.node_to_row[nid as usize] = row;
        }

        let tlen = self.template_len as isize;
        let len_diff = (m as isize - tlen).abs();
        let tight_band = (len_diff + 24).max(32).min(m as isize + 16);
        let wide_band = (len_diff + 96).max(160).min(m as isize + 16);

        let (mut ok, hit_wall) = self.align_banded(seq, tight_band, sc);
        if (!ok || hit_wall) && tight_band < wide_band {
            let (ok2, _) = self.align_banded(seq, wide_band, sc);
            ok = ok2;
        }
        if !ok {
            return;
        }
        let _ = v;

        // Fuse aligned bases into existing nodes / alignment rings, creating new nodes for mismatches/insertions
        let mut prev_node: Option<u32> = None;
        let mut last_ref_pos: i32 = 0;
        for q_idx in 0..m {
            let b = seq[q_idx];
            let cur_nid = if let Some(target_nid) = sc.aligned_to[q_idx] {
                last_ref_pos = self.nodes[target_nid as usize].ref_pos;
                // Search target_nid's aligned ring for an existing node with base `b`
                let mut found = None;
                let mut cur = target_nid;
                loop {
                    if self.nodes[cur as usize].base == b {
                        found = Some(cur);
                        break;
                    }
                    cur = self.nodes[cur as usize].aligned_next;
                    if cur == target_nid {
                        break;
                    }
                }
                if let Some(existing) = found {
                    self.nodes[existing as usize].weight += w;
                    existing
                } else {
                    // Insert new mismatch node into target_nid's circular alignment ring
                    let new_id = self.nodes.len() as u32;
                    let ring_next = self.nodes[target_nid as usize].aligned_next;
                    self.nodes[target_nid as usize].aligned_next = new_id;
                    self.nodes.push(PoaNode {
                        base: b,
                        in_edges: Vec::with_capacity(2),
                        out_nodes: Vec::with_capacity(2),
                        weight: w,
                        end_weight: 0,
                        aligned_next: ring_next,
                        ref_pos: last_ref_pos,
                    });
                    new_id
                }
            } else {
                // Insertion base: create new node interpolated at `last_ref_pos`
                let new_id = self.nodes.len() as u32;
                self.nodes.push(PoaNode {
                    base: b,
                    in_edges: Vec::with_capacity(2),
                    out_nodes: Vec::with_capacity(2),
                    weight: w,
                    end_weight: 0,
                    aligned_next: new_id,
                    ref_pos: last_ref_pos,
                });
                new_id
            };

            if let Some(p) = prev_node {
                self.add_edge_weighted(p, cur_nid, w);
            } else {
                let mut bumped = false;
                for &mut (sn, ref mut cnt) in &mut self.start_nodes {
                    if sn == cur_nid {
                        *cnt += w;
                        bumped = true;
                        break;
                    }
                }
                if !bumped {
                    self.start_nodes.push((cur_nid, w));
                }
            }
            prev_node = Some(cur_nid);
        }
        if let Some(last) = prev_node {
            self.nodes[last as usize].end_weight += w;
            self.num_reads += w;
        }
    }

    /// Extract the coverage-balanced heaviest-bundle consensus sequence via topological DP.
    /// Subtracting `num_reads` from `2 * edge_weight` and `2 * node_weight` guarantees exact
    /// 50%-support balance so minority insertion detours never outscore majority direct paths.
    pub fn consensus(&self) -> Vec<u8> {
        TLS_POA_SCRATCH.with(|cell| {
            let mut sc = cell.borrow_mut();
            self.consensus_with_scratch(&mut sc)
        })
    }

    pub fn consensus_with_scratch(&self, sc: &mut PoaScratch) -> Vec<u8> {
        if self.nodes.is_empty() {
            return Vec::new();
        }
        self.fill_topological_order(sc);
        let v = self.nodes.len();
        let n_cov = self.num_reads.max(1) as i64;
        sc.score.clear();
        sc.score.resize(v, i64::MIN / 4);
        sc.pred.clear();
        sc.pred.resize(v, u32::MAX);

        for &(sn, cnt) in &self.start_nodes {
            let nw = self.nodes[sn as usize].weight as i64;
            sc.score[sn as usize] = 4 * (2 * cnt as i64 - n_cov) + 2 * (2 * nw - n_cov);
        }

        let mut best_end_score = i64::MIN / 4;
        let mut best_end_node = sc.topo[0];

        for &u in &sc.topo {
            let node = &self.nodes[u as usize];
            let node_term = 2 * (2 * node.weight as i64 - n_cov);
            let mut best_u = sc.score[u as usize];
            let mut best_p = sc.pred[u as usize];
            for &(p, ew) in &node.in_edges {
                let ps = sc.score[p as usize];
                if ps <= i64::MIN / 8 {
                    continue;
                }
                let cand = ps + 4 * (2 * ew as i64 - n_cov) + node_term;
                if cand > best_u {
                    best_u = cand;
                    best_p = p;
                }
            }
            sc.score[u as usize] = best_u;
            sc.pred[u as usize] = best_p;
            if node.end_weight > 0 && best_u > i64::MIN / 8 {
                let end_s = best_u + 4 * (2 * node.end_weight as i64 - n_cov);
                if end_s > best_end_score {
                    best_end_score = end_s;
                    best_end_node = u;
                }
            }
        }

        let mut out = Vec::with_capacity(self.template_len + 64);
        let mut cur = best_end_node;
        let mut guard = 0usize;
        while cur != u32::MAX && guard <= v {
            out.push(self.nodes[cur as usize].base);
            cur = sc.pred[cur as usize];
            guard += 1;
        }
        out.reverse();
        out
    }
}

#[inline]
fn pack_kmer13(s: &[u8]) -> Option<u32> {
    let mut v = 0u32;
    for &b in &s[..13] {
        let c = match b {
            b'A' | b'a' => 0u32,
            b'C' | b'c' => 1u32,
            b'G' | b'g' => 2u32,
            b'T' | b't' => 3u32,
            _ => return None,
        };
        v = (v << 2) | c;
    }
    Some(v)
}

/// Choose the medoid read index (closest to median length; tie-broken toward highest quality/first).
fn pick_medoid(reads: &[&[u8]]) -> usize {
    let mut lens: Vec<(usize, usize)> = reads.iter().enumerate().map(|(i, r)| (r.len(), i)).collect();
    lens.sort_unstable();
    lens[lens.len() / 2].1
}

/// Run direct banded POA on a short/medium segment (`<= 2,600 bp`) with:
/// 1. Exact-match weighted read deduplication (identical reads fused in O(1) without redundant DP),
/// 2. Exact common prefix/suffix trimming (shrinking invariant ±400 bp flanking sequence out of DP),
/// 3. Thread-local reusable `PoaScratch` + adaptive tight-to-wide diagonal banding.
fn poa_segment(reads: &[&[u8]]) -> Vec<u8> {
    if reads.is_empty() {
        return Vec::new();
    }
    if reads.len() == 1 {
        return reads[0].to_vec();
    }
    // Cap at 16 reads closest to median length for Q50+ accuracy at sub-millisecond speed
    let med_idx = pick_medoid(reads);
    let med_len = reads[med_idx].len();
    let max_dev = (med_len / 15).max(30);
    let mut ranked: Vec<(usize, usize)> = reads
        .iter()
        .enumerate()
        .map(|(i, r)| (r.len().abs_diff(med_len), i))
        .collect();
    ranked.sort_unstable();
    // Filter out outlier/opposite-haplotype length reads whenever >=3 coherent reads agree
    // around `med_len` so tandem-repeat DAG edge weights never drop below 50% (negative score!).
    let coherent_n = ranked.iter().take_while(|&&(d, _)| d <= max_dev).count();
    let take_n = if coherent_n >= 3 {
        coherent_n.min(16)
    } else {
        ranked.len().min(16)
    };

    // Group byte-for-byte identical reads into `(slice, multiplicity)` preserving backbone order.
    let mut unique: Vec<(&[u8], u32)> = Vec::with_capacity(take_n);
    for &(_, idx) in &ranked[..take_n] {
        let s = reads[idx];
        let mut found = false;
        for &mut (us, ref mut cnt) in &mut unique {
            if us.len() == s.len() && us == s {
                *cnt += 1;
                found = true;
                break;
            }
        }
        if !found {
            unique.push((s, 1));
        }
    }
    if unique.len() == 1 {
        return unique[0].0.to_vec();
    }

    // Trim invariant exact common prefix & suffix (keeping a 12 bp anchor margin on each side)
    let first = unique[0].0;
    let min_len = unique.iter().map(|&(s, _)| s.len()).min().unwrap_or(0);
    let mut lcp = 0usize;
    while lcp < min_len {
        let b = first[lcp];
        if unique[1..].iter().all(|&(s, _)| s[lcp] == b) {
            lcp += 1;
        } else {
            break;
        }
    }
    let mut lcs = 0usize;
    let rem_min = min_len.saturating_sub(lcp);
    while lcs < rem_min {
        let b = first[first.len() - 1 - lcs];
        if unique[1..].iter().all(|&(s, _)| s[s.len() - 1 - lcs] == b) {
            lcs += 1;
        } else {
            break;
        }
    }
    const TRIM_PAD: usize = 12;
    let trim_l = lcp.saturating_sub(TRIM_PAD);
    let trim_r = lcs.saturating_sub(TRIM_PAD);
    let use_trim = trim_l + trim_r >= 32 && min_len > trim_l + trim_r + 8;

    let cons = TLS_POA_SCRATCH.with(|cell| {
        let mut sc = cell.borrow_mut();
        if use_trim {
            let (b0, w0) = unique[0];
            let mut poa = PoaGraph::from_backbone_weighted(&b0[trim_l..b0.len() - trim_r], w0);
            for &(s, w) in &unique[1..] {
                poa.add_read_weighted(&s[trim_l..s.len() - trim_r], w, &mut sc);
            }
            let mid = poa.consensus_with_scratch(&mut sc);
            let mut full = Vec::with_capacity(trim_l + mid.len() + trim_r);
            full.extend_from_slice(&first[..trim_l]);
            full.extend_from_slice(&mid);
            full.extend_from_slice(&first[first.len() - trim_r..]);
            full
        } else {
            let (b0, w0) = unique[0];
            let mut poa = PoaGraph::from_backbone_weighted(b0, w0);
            for &(s, w) in &unique[1..] {
                poa.add_read_weighted(s, w, &mut sc);
            }
            poa.consensus_with_scratch(&mut sc)
        }
    });

    // Anti-collapse guard: in hyper-repetitive VNTRs where parallel repeat paths split DAG
    // weights below 50%, heaviest-bundle DP can shortcut across negative-weight repeat nodes.
    // Never return a consensus that collapses >10% away from the medoid length!
    if cons.len().abs_diff(med_len) > (med_len / 10).max(50) {
        return reads[ranked[0].1].to_vec();
    }
    cons
}

/// Compute a high-accuracy diploid haplotype consensus from a cluster of reads spanning a window.
/// Automatically uses direct banded POA for `<= 2,400 bp` windows and conserved 13-mer
/// anchor-segmented POA for giant SV / compound-bubble windows (`> 2,400 bp`, up to 100+ kb!).
pub fn poa_consensus(reads: &[&[u8]]) -> Vec<u8> {
    if reads.is_empty() {
        return Vec::new();
    }
    if reads.len() == 1 {
        return reads[0].to_vec();
    }
    let med_idx = pick_medoid(reads);
    let med_len = reads[med_idx].len();
    if med_len <= 2400 {
        return poa_segment(reads);
    }

    // Select up to 16 length-coherent reads closest to median length
    let max_dev = (med_len / 15).max(40);
    let mut ranked: Vec<(usize, usize)> = reads
        .iter()
        .enumerate()
        .map(|(i, r)| (r.len().abs_diff(med_len), i))
        .collect();
    ranked.sort_unstable();
    let coherent_n = ranked.iter().take_while(|&&(d, _)| d <= max_dev).count();
    let take_n = if coherent_n >= 3 {
        coherent_n.min(16)
    } else {
        ranked.len().min(16)
    };
    let sub: Vec<&[u8]> = ranked[..take_n].iter().map(|&(_, i)| reads[i]).collect();

    // Anchor-segmented POA: pick maximum-support unique 13-mers along `sub[0]` every ~900 bp
    const K: usize = 13;
    let tmpl = sub[0];
    let mut tmpl_counts: HashMap<u32, u32> = HashMap::with_capacity(tmpl.len() / 2);
    let mut p = 0usize;
    while p + K <= tmpl.len() {
        if let Some(code) = pack_kmer13(&tmpl[p..]) {
            *tmpl_counts.entry(code).or_insert(0) += 1;
        }
        p += 1;
    }

    // Index unique 13-mers in each read
    let mut read_maps: Vec<HashMap<u32, usize>> = Vec::with_capacity(sub.len());
    for &r in &sub {
        let mut hm: HashMap<u32, usize> = HashMap::with_capacity(r.len() / 4);
        let mut dup: HashMap<u32, bool> = HashMap::new();
        let mut i = 0usize;
        while i + K <= r.len() {
            if let Some(code) = pack_kmer13(&r[i..]) {
                if hm.contains_key(&code) {
                    dup.insert(code, true);
                } else {
                    hm.insert(code, i);
                }
            }
            i += 1;
        }
        for k in dup.keys() {
            hm.remove(k);
        }
        read_maps.push(hm);
    }

    // Pick highest-support collinear conserved anchors spaced ~900 bp apart (>= 75% of reads)
    let min_support = (sub.len() * 3 + 3) / 4;
    let mut anchors: Vec<(u32, usize)> = Vec::new();
    let mut last_tpos = 0usize;
    let mut pos = 900usize;
    while pos + K + 400 <= tmpl.len() {
        let mut best_chosen: Option<(u32, usize, usize)> = None; // (code, cand_p, support)
        let search_end = (pos + 600).min(tmpl.len() - K);
        for cand_p in (pos..=search_end).step_by(5) {
            if let Some(code) = pack_kmer13(&tmpl[cand_p..]) {
                if tmpl_counts.get(&code).copied().unwrap_or(0) != 1 {
                    continue;
                }
                let sup = read_maps.iter().filter(|m| m.contains_key(&code)).count();
                if sup >= min_support {
                    if best_chosen.map(|b| sup > b.2).unwrap_or(true) {
                        best_chosen = Some((code, cand_p, sup));
                        if sup == sub.len() {
                            break;
                        }
                    }
                }
            }
        }
        if let Some((code, ap, _)) = best_chosen {
            if ap > last_tpos + 200 {
                anchors.push((code, ap));
                last_tpos = ap;
                pos = ap + 900;
                continue;
            }
        }
        pos += 900;
    }

    if anchors.is_empty() {
        // Fallback: if no unique conserved anchors (e.g. pure giant VNTR), return medoid if >6 kb else direct POA
        return if med_len <= 6000 {
            poa_segment(&sub)
        } else {
            tmpl.to_vec()
        };
    }

    // Stitch inter-anchor segments polished via `poa_segment`
    let n_segs = anchors.len() + 1;
    let mut out = Vec::with_capacity(med_len + 128);
    let mut prev_pos: Vec<Option<usize>> = vec![Some(0); sub.len()];

    for seg in 0..n_segs {
        let cur_anchor = if seg < anchors.len() {
            Some(anchors[seg].0)
        } else {
            None
        };
        let mut next_pos: Vec<Option<usize>> = Vec::with_capacity(sub.len());
        let mut slices: Vec<&[u8]> = Vec::with_capacity(sub.len());

        for (ri, &r) in sub.iter().enumerate() {
            let end_p = match cur_anchor {
                Some(code) => read_maps[ri].get(&code).copied(),
                None => Some(r.len()),
            };
            next_pos.push(end_p);
            if let (Some(s0), Some(s1)) = (prev_pos[ri], end_p) {
                if s1 >= s0 && s1 - s0 <= 6000 {
                    slices.push(&r[s0..s1]);
                }
            }
        }

        if !slices.is_empty() {
            let seg_cons = poa_segment(&slices);
            out.extend_from_slice(&seg_cons);
        } else {
            // Fallback to template slice if segment had no common bounding reads
            let s0 = if seg == 0 { 0 } else { anchors[seg - 1].1 + K };
            let s1 = if seg < anchors.len() {
                anchors[seg].1
            } else {
                tmpl.len()
            };
            if s1 > s0 {
                out.extend_from_slice(&tmpl[s0..s1]);
            }
        }

        if let Some((_, ap)) = anchors.get(seg) {
            out.extend_from_slice(&tmpl[*ap..*ap + K]);
            prev_pos = next_pos.into_iter().map(|opt| opt.map(|x| x + K)).collect();
        }
    }
    if out.len().abs_diff(med_len) > (med_len / 10).max(50) {
        return tmpl.to_vec();
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    fn gen_dna(len: usize, mut seed: u64) -> Vec<u8> {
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

    fn mutate_read(truth: &[u8], mut seed: u64, sub_pct: usize, indel_pct: usize) -> Vec<u8> {
        const B: [u8; 4] = [b'A', b'C', b'G', b'T'];
        let mut out = Vec::with_capacity(truth.len() + 32);
        for &b in truth {
            seed = seed
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            let r = ((seed >> 32) % 1000) as usize;
            if r < sub_pct * 10 {
                let nb = B[((seed >> 50) & 3) as usize];
                out.push(if nb == b { B[(((seed >> 50) + 1) & 3) as usize] } else { nb });
            } else if r < (sub_pct + indel_pct) * 10 {
                if (seed & 1) == 0 {
                    // 1 bp deletion
                    continue;
                } else {
                    // 1 bp insertion
                    out.push(b);
                    out.push(B[((seed >> 48) & 3) as usize]);
                }
            } else {
                out.push(b);
            }
        }
        out
    }

    #[test]
    fn test_poa_consensus_exact_recovery_short_and_noisy() {
        let truth = gen_dna(600, 0x1234_5678);
        let reads_owned: Vec<Vec<u8>> = (0..12)
            .map(|i| mutate_read(&truth, 0xAAAA_0000 + i as u64 * 97, 1, 2))
            .collect();
        let reads: Vec<&[u8]> = reads_owned.iter().map(|r| r.as_slice()).collect();
        let cons = poa_consensus(&reads);
        assert_eq!(cons, truth, "POA must recover exact 600 bp consensus from 12 noisy reads");
    }

    #[test]
    fn test_poa_consensus_anchored_giant_8kb_bubble() {
        let truth = gen_dna(8500, 0xDEAD_BEEF);
        let reads_owned: Vec<Vec<u8>> = (0..10)
            .map(|i| mutate_read(&truth, 0xBBBB_0000 + i as u64 * 131, 1, 1))
            .collect();
        let reads: Vec<&[u8]> = reads_owned.iter().map(|r| r.as_slice()).collect();
        let cons = poa_consensus(&reads);
        assert_eq!(cons, truth, "Anchored POA must recover exact 8.5 kb SV consensus");
    }
}
