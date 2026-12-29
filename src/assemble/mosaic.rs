//! Stage 2 — Module 1: Diploid Read Phasing, Walk-Equivalence Li-Stephens Viterbi Mosaic,
//! and Exact Shared-Node Pangenome Stitching (`hap1_draft.fa` / `hap2_draft.fa`).
//!
//! Core scientific invariants (anti-hallucination & zero-seam-error guarantees):
//! 1. **Honest Phase Blocks (`PS`):** Connected components of the read-read heterozygous-SNP
//!    graph define exact read-backed phase blocks. Unbridged homozygous deserts (ROH) NEVER
//!    receive guessed phase links, keeping switch and Hamming error near zero.
//! 2. **Walk-Equivalence Emissions:** In every genomic bin, all HPRC haplotypes traversing the
//!    same pangenome node walk share emission credit, eliminating tie-breaking churn onto GRCh38
//!    across conserved blocks and recovering genuine meiotic-recombination-scale donor tracts.
//! 3. **Exact Shared-Node Stitching:** Every mosaic switch `h_prev -> h_next` is joined at the
//!    closest shared oriented GFA node `(cid, is_rev)` inside a `±4 kb` (up to `±20 kb`) collar
//!    — zero duplicated bases, zero dropped bases, zero synthetic seam indels.
//! 4. **Zero-Hallucination Support Floor:** Any bin with total read depth `< min_depth` triggers
//!    a clean contig break so no unbacked HPRC donor sequence is ever fabricated.

use std::collections::{HashMap, HashSet};
use std::io;
use std::time::Instant;

use rayon::prelude::*;

use crate::bam::BamRecord;
use crate::gfa::{PangenomeGraph, FRAG_BREAK_STEP};

/// Tunable parameters for Module 1 diploid mosaic assembly.
#[derive(Clone, Debug)]
pub struct MosaicConfig {
    /// Genomic bin size for Li-Stephens Viterbi HMM (bp). Default: 5000.
    pub bin_size: u32,
    /// Minimum primary alignment MAPQ to contribute to phasing/emissions. Default: 1.
    pub min_mapq: u8,
    /// Minimum read depth covering a bin to emit sequence (hard anti-hallucination floor). Default: 2.
    pub min_depth: u32,
    /// Minimum per-haplotype phased depth to consider a bin strongly phase-resolved. Default: 2.
    #[allow(dead_code)]
    pub min_hap_depth: u32,
    /// Li-Stephens recombination switch penalty in Viterbi score units. Default: 8.0.
    pub switch_penalty: f64,
    /// Soft-clip length threshold (bp) for flagging candidate private-SV breakpoints. Default: 400.
    pub clip_min_len: u32,
    /// Minimum clipped/split reads in a bin to flag `BREAKPOINT_CLIP`. Default: 3.
    pub clip_min_reads: u32,
    /// Relative depth threshold (`dp / median_dp`) to flag `COLLAPSED_CANDIDATE`. Default: 1.75.
    pub collapse_depth_ratio: f64,
    /// Mean `hn / kb` above which a bin is flagged `HIGH_DIVERGENCE`. Default: 3.5 (HiFi) / 25.0 (ONT).
    pub high_div_hn_per_kb: f64,
}

impl Default for MosaicConfig {
    fn default() -> Self {
        Self {
            bin_size: 5_000,
            min_mapq: 1,
            min_depth: 2,
            min_hap_depth: 2,
            switch_penalty: 8.0,
            clip_min_len: 400,
            clip_min_reads: 3,
            collapse_depth_ratio: 1.75,
            high_div_hn_per_kb: 3.5,
        }
    }
}

/// Diagnostic classification of a genomic bin prior to self-realignment (In-Loop Flagger preview).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PreFlaggerClass {
    CleanHaploid,
    ZeroSupport,
    BreakpointClip,
    CollapsedCandidate,
    HighDivergence,
}

impl PreFlaggerClass {
    pub fn as_str(&self) -> &'static str {
        match self {
            Self::CleanHaploid => "CLEAN_HAPLOID",
            Self::ZeroSupport => "ZERO_SUPPORT",
            Self::BreakpointClip => "BREAKPOINT_CLIP",
            Self::CollapsedCandidate => "COLLAPSED_CANDIDATE",
            Self::HighDivergence => "HIGH_DIVERGENCE",
        }
    }
}

/// Read-backed diploid phase block (one connected component of the het-SNP read graph).
#[derive(Clone, Debug)]
pub struct PhaseBlock {
    pub block_id: usize,
    pub ref_start: u32,
    pub ref_end: u32,
    pub n_hets: usize,
    pub n_hp1_reads: usize,
    pub n_hp2_reads: usize,
    /// Fraction of signed het-SNP read-pair edges satisfied by the final 2-coloring.
    pub cut_agreement: f64,
}

/// One stitched mosaic donor segment inside an emitted haploid contig.
#[derive(Clone, Debug)]
pub struct MosaicSegment {
    pub contig_name: String,
    pub hap_slot: u8, // 1 or 2
    pub block_id: usize,
    pub ref_start: u32,
    pub ref_end: u32,
    pub donor_hap_idx: usize,
    pub donor_hap_name: String,
    pub hap_start: u32,
    pub hap_end: u32,
    pub seq_len: usize,
    pub mean_depth: f64,
    pub mean_hn_per_kb: f64,
    pub seamless_node_stitch: bool,
}

/// One assembled haploid draft contig (either HP1 or HP2).
#[derive(Clone, Debug)]
pub struct DraftContig {
    pub name: String,
    pub chrom: String,
    pub hap_slot: u8, // 1 or 2
    pub block_id: usize,
    pub ref_start: u32,
    pub ref_end: u32,
    pub n_switches: usize,
    pub n_seamless_switches: usize,
    pub mean_depth: f64,
    pub seq: Vec<u8>,
}

/// One flagged genomic bin for downstream Module 2/3 surgery & de-collapsing.
#[derive(Clone, Debug)]
pub struct FlaggerBin {
    pub chrom: String,
    pub ref_start: u32,
    pub ref_end: u32,
    pub class: PreFlaggerClass,
    pub total_dp: f64,
    pub hp1_dp: f64,
    pub hp2_dp: f64,
    pub depth_ratio: f64,
    pub clip_reads: u32,
    pub mean_hn_per_kb: f64,
}

/// Full output of Module 1 mosaic assembly on one chromosome / genomic region.
#[derive(Clone, Debug)]
pub struct MosaicResult {
    pub chrom: String,
    #[allow(dead_code)]
    pub region_start: u32,
    #[allow(dead_code)]
    pub region_end: u32,
    pub median_diploid_dp: f64,
    pub total_reads_used: usize,
    pub phased_reads: usize,
    pub n_het_anchors: usize,
    pub phase_blocks: Vec<PhaseBlock>,
    pub hap1_contigs: Vec<DraftContig>,
    pub hap2_contigs: Vec<DraftContig>,
    pub segments: Vec<MosaicSegment>,
    pub flagger_bins: Vec<FlaggerBin>,
    /// Per-input-record diploid phase assignment (`0=unphased, 1=HP1, 2=HP2`) for Round-1 symmetry breaking.
    pub read_hp: Vec<u8>,
    #[allow(dead_code)]
    pub elapsed_secs: f64,
}

/// Result of whole-region diploid read phasing across connected het-SNP components.
struct PhasingOut {
    /// Per-read `(phase_block_id_plus_1, hp)` where `hp in {0, 1, 2}`.
    /// `block_id_plus_1 == 0` means the read was not attached to any het phase block.
    read_phase: Vec<(usize, u8)>,
    blocks: Vec<PhaseBlock>,
    n_hets: usize,
}

/// Build lookup maps from `ph:Z:` contig/sample#hap prefixes to `PangenomeGraph` haplotype index.
fn build_hap_name_lookup(graph: &PangenomeGraph) -> (HashMap<String, usize>, HashMap<String, usize>) {
    let mut exact = HashMap::with_capacity(graph.hap_names.len() * 2);
    let mut sample_hap = HashMap::with_capacity(graph.hap_names.len() * 2);
    for (hi, name) in graph.hap_names.iter().enumerate() {
        exact.insert(name.clone(), hi);
        let sh = canonical_sample_hap(name);
        sample_hap.entry(sh.to_string()).or_insert(hi);
    }
    (exact, sample_hap)
}

#[inline]
fn canonical_sample_hap(name: &str) -> &str {
    let mut hashes = 0usize;
    for (i, b) in name.bytes().enumerate() {
        if b == b'#' {
            hashes += 1;
            if hashes == 2 {
                return &name[..i];
            }
        } else if b == b':' {
            return &name[..i];
        }
    }
    name
}

#[inline]
fn resolve_ph_hap_idx(
    rec: &BamRecord,
    exact: &HashMap<String, usize>,
    sample_hap: &HashMap<String, usize>,
) -> Option<usize> {
    let ph = rec.ph_tag.as_deref()?;
    let prefix = ph.split(':').next().unwrap_or(ph);
    if let Some(&hi) = exact.get(prefix) {
        return Some(hi);
    }
    let sh = canonical_sample_hap(prefix);
    sample_hap.get(sh).copied()
}

#[inline]
fn base_idx(b: u8) -> Option<usize> {
    match b {
        b'A' | b'a' => Some(0),
        b'C' | b'c' => Some(1),
        b'G' | b'g' => Some(2),
        b'T' | b't' => Some(3),
        _ => None,
    }
}

/// Whole-region connected-component diploid read phaser with Kernighan-Lin 2-coloring polish.
/// Never links reads across unbridged homozygous deserts (ROH).
fn phase_region_reads(
    region_start: u32,
    region_end: u32,
    records: &[&BamRecord],
    min_mapq: u8,
) -> PhasingOut {
    let span = region_end.saturating_sub(region_start) as usize;
    let n_rec = records.len();
    if span == 0 || n_rec < 4 {
        return PhasingOut {
            read_phase: vec![(0, 0); n_rec],
            blocks: Vec::new(),
            n_hets: 0,
        };
    }

    // 1. Compact streaming base pileup to discover clean heterozygous SNP anchors (ACGT counts + indel + MAPQ)
    #[derive(Clone, Copy, Default)]
    struct LiteCol {
        acgt: [u16; 4],
        indel: u16,
        dp: u16,
        mq_sum: u32,
    }
    let mut cols = vec![LiteCol::default(); span];
    let mut active: Vec<usize> = Vec::with_capacity(n_rec);

    for (ri, rec) in records.iter().enumerate() {
        if rec.is_unmapped() || rec.is_secondary() || rec.is_supplementary() {
            continue;
        }
        if rec.mapq < min_mapq || rec.ref_end <= region_start || rec.pos >= region_end {
            continue;
        }
        active.push(ri);

        let mut rpos = rec.pos;
        let mut qpos = 0usize;
        let mq = rec.mapq as u32;
        for &(op, len) in &rec.cigar {
            match op {
                b'M' | b'=' | b'X' => {
                    let op_end = rpos.saturating_add(len);
                    let lo = rpos.max(region_start);
                    let hi = op_end.min(region_end);
                    if lo < hi {
                        let q_off = qpos + (lo - rpos) as usize;
                        let count = (hi - lo) as usize;
                        let col_off = (lo - region_start) as usize;
                        for k in 0..count {
                            let c = &mut cols[col_off + k];
                            c.dp = c.dp.saturating_add(1);
                            c.mq_sum = c.mq_sum.saturating_add(mq);
                            if q_off + k < rec.seq.len() {
                                if let Some(bi) = base_idx(rec.seq[q_off + k]) {
                                    c.acgt[bi] = c.acgt[bi].saturating_add(1);
                                }
                            }
                        }
                    }
                    rpos = op_end;
                    qpos += len as usize;
                }
                b'I' => {
                    if rpos >= region_start && rpos < region_end {
                        let c = &mut cols[(rpos - region_start) as usize];
                        c.indel = c.indel.saturating_add(1);
                    }
                    qpos += len as usize;
                }
                b'S' => qpos += len as usize,
                b'D' | b'N' => {
                    if rpos >= region_start && rpos < region_end {
                        let c = &mut cols[(rpos - region_start) as usize];
                        c.indel = c.indel.saturating_add(1);
                    }
                    rpos = rpos.saturating_add(len);
                }
                _ => {}
            }
        }
    }

    const IDX_TO_BASE: [u8; 4] = *b"ACGT";
    let mut het_pos: Vec<u32> = Vec::new();
    let mut het_alleles: Vec<(u8, u8)> = Vec::new();
    for (idx, c) in cols.iter().enumerate() {
        if c.dp < 8 {
            continue;
        }
        if (c.mq_sum / c.dp as u32) < 20 {
            continue;
        }
        if c.indel * 8 >= c.dp {
            continue;
        }
        let mut pairs = [(0u16, 0usize); 4];
        for bi in 0..4 {
            pairs[bi] = (c.acgt[bi], bi);
        }
        pairs.sort_unstable_by(|a, b| b.0.cmp(&a.0));
        let top1 = pairs[0].0;
        let top2 = pairs[1].0;
        if top2 >= 3
            && (top2 as u32) * 4 >= (c.dp as u32)
            && ((top1 + top2) as u32) * 10 >= (c.dp as u32) * 9
        {
            het_pos.push(region_start + idx as u32);
            het_alleles.push((IDX_TO_BASE[pairs[0].1], IDX_TO_BASE[pairs[1].1]));
        }
    }
    drop(cols);

    let n_hets = het_pos.len();
    if n_hets == 0 || active.len() < 4 {
        return PhasingOut {
            read_phase: vec![(0, 0); n_rec],
            blocks: Vec::new(),
            n_hets,
        };
    }

    // 2. Collect per-SNP read observations
    let n_act = active.len();
    let mut obs_per_snp: Vec<Vec<(usize, u8)>> = vec![Vec::new(); n_hets];
    for (ai, &ri) in active.iter().enumerate() {
        let rec = records[ri];
        let mut rpos = rec.pos;
        let mut qpos = 0usize;
        for &(op, len) in &rec.cigar {
            match op {
                b'M' | b'=' | b'X' => {
                    let op_end = rpos.saturating_add(len);
                    let mut hi = het_pos.partition_point(|&p| p < rpos);
                    while hi < n_hets && het_pos[hi] < op_end {
                        let p = het_pos[hi];
                        let qp = qpos + (p - rpos) as usize;
                        if qp < rec.seq.len() {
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

    // 3. Build sparse signed read-read graph ONLY from het-SNP co-observations (strict read-backed links!)
    let mut adj: Vec<HashMap<usize, i32>> = vec![HashMap::new(); n_act];
    let mut snp_covered_by_read: Vec<Vec<usize>> = vec![Vec::new(); n_act];
    for (hi, obs) in obs_per_snp.iter().enumerate() {
        if obs.len() < 2 || obs.len() > 200 {
            continue;
        }
        for i in 0..obs.len() {
            let (u, au) = obs[i];
            snp_covered_by_read[u].push(hi);
            for &(v, av) in &obs[i + 1..] {
                let w = if au == av { 2 } else { -2 };
                *adj[u].entry(v).or_insert(0) += w;
                *adj[v].entry(u).or_insert(0) += w;
            }
        }
    }

    // Gentle pangenome tie-breaker (+1) ONLY between reads already linked by >= 1 het SNP (never bridges ROH!)
    for u in 0..n_act {
        if adj[u].is_empty() {
            continue;
        }
        let ru = records[active[u]];
        if !ru.is_alt_haplotype() {
            continue;
        }
        let Some(shu) = ru.ph_sample_hap() else { continue };
        let nbrs: Vec<usize> = adj[u].keys().copied().collect();
        for v in nbrs {
            if v <= u {
                continue;
            }
            let rv = records[active[v]];
            if rv.is_alt_haplotype() && rv.ph_sample_hap() == Some(shu) {
                let cur = *adj[u].get(&v).unwrap_or(&0);
                if cur >= 0 {
                    *adj[u].entry(v).or_insert(0) += 1;
                    *adj[v].entry(u).or_insert(0) += 1;
                }
            }
        }
    }

    // 4. Connected components = honest phase blocks!
    let mut comp_of = vec![0usize; n_act];
    let mut raw_comps: Vec<Vec<usize>> = Vec::new();
    let mut queue: Vec<usize> = Vec::new();
    for start in 0..n_act {
        if comp_of[start] != 0 || adj[start].is_empty() {
            continue;
        }
        let cid = raw_comps.len() + 1;
        let mut members = Vec::new();
        comp_of[start] = cid;
        queue.clear();
        queue.push(start);
        let mut qi = 0;
        while qi < queue.len() {
            let u = queue[qi];
            qi += 1;
            members.push(u);
            for (&v, &w) in &adj[u] {
                if w != 0 && comp_of[v] == 0 {
                    comp_of[v] = cid;
                    queue.push(v);
                }
            }
        }
        // Sort members by genomic start coordinate so greedy seeding walks deterministically left->right
        members.sort_unstable_by_key(|&ai| (records[active[ai]].pos, records[active[ai]].ref_end));
        raw_comps.push(members);
    }

    // Sort phase blocks left-to-right by genomic start coordinate
    raw_comps.sort_unstable_by_key(|m| records[active[m[0]]].pos);

    let mut read_phase = vec![(0usize, 0u8); n_rec];
    let mut blocks: Vec<PhaseBlock> = Vec::with_capacity(raw_comps.len());
    let mut spin = vec![0i8; n_act];

    for (bi, members) in raw_comps.into_iter().enumerate() {
        let block_id = bi + 1;

        // Deterministic BFS-seeded greedy 2-coloring starting from highest-degree member
        let seed = *members
            .iter()
            .max_by_key(|&&u| adj[u].values().map(|w| w.abs()).sum::<i32>())
            .unwrap();
        spin[seed] = 1;
        let mut frontier: Vec<usize> = vec![seed];
        let mut fi = 0;
        while fi < frontier.len() {
            let u = frontier[fi];
            fi += 1;
            let mut nbrs: Vec<(usize, i32)> = adj[u].iter().map(|(&v, &w)| (v, w)).collect();
            nbrs.sort_unstable_by(|a, b| b.1.abs().cmp(&a.1.abs()).then_with(|| a.0.cmp(&b.0)));
            for (v, _) in nbrs {
                if spin[v] != 0 {
                    continue;
                }
                let mut score: i32 = 0;
                for (&nb, &w) in &adj[v] {
                    if spin[nb] != 0 {
                        score += w * (spin[nb] as i32);
                    }
                }
                spin[v] = if score >= 0 { 1 } else { -1 };
                frontier.push(v);
            }
        }
        // Catch any isolated zero-weight fallback
        for &u in &members {
            if spin[u] == 0 {
                spin[u] = 1;
            }
        }

        // 6-pass coordinate-ascent flip refinement (maximizes satisfied signed het-SNP edges)
        for _ in 0..6 {
            let mut flipped = 0usize;
            for &u in &members {
                let mut score: i32 = 0;
                for (&v, &w) in &adj[u] {
                    score += w * (spin[v] as i32);
                }
                let desired = if score >= 0 { 1i8 } else { -1i8 };
                if desired != spin[u] && score.abs() > 0 {
                    spin[u] = desired;
                    flipped += 1;
                }
            }
            if flipped == 0 {
                break;
            }
        }

        // Canonicalize orientation: ensure HP1 has >= HP2 reads (or earliest read is HP1)
        let mut n1 = 0usize;
        let mut n2 = 0usize;
        for &u in &members {
            if spin[u] > 0 {
                n1 += 1;
            } else {
                n2 += 1;
            }
        }
        if n2 > n1 {
            for &u in &members {
                spin[u] = -spin[u];
            }
            std::mem::swap(&mut n1, &mut n2);
        }

        // Compute phase-block span, het count, and signed-edge agreement
        let mut b_start = u32::MAX;
        let mut b_end = 0u32;
        let mut blk_hets: HashSet<usize> = HashSet::new();
        let mut sat_w: i64 = 0;
        let mut tot_w: i64 = 0;
        for &u in &members {
            let rec = records[active[u]];
            b_start = b_start.min(rec.pos.max(region_start));
            b_end = b_end.max(rec.ref_end.min(region_end));
            for &hi in &snp_covered_by_read[u] {
                blk_hets.insert(hi);
            }
            let hp = if spin[u] > 0 { 1u8 } else { 2u8 };
            read_phase[active[u]] = (block_id, hp);
            for (&v, &w) in &adj[u] {
                if v > u && w != 0 {
                    let aw = (w as i64).abs();
                    tot_w += aw;
                    if (w > 0 && spin[u] == spin[v]) || (w < 0 && spin[u] != spin[v]) {
                        sat_w += aw;
                    }
                }
            }
        }
        let agreement = if tot_w > 0 {
            sat_w as f64 / tot_w as f64
        } else {
            1.0
        };
        blocks.push(PhaseBlock {
            block_id,
            ref_start: b_start,
            ref_end: b_end,
            n_hets: blk_hets.len(),
            n_hp1_reads: n1,
            n_hp2_reads: n2,
            cut_agreement: agreement,
        });
    }

    PhasingOut {
        read_phase,
        blocks,
        n_hets,
    }
}

/// Fast 64-bit FNV-1a hash of the exact pangenome oriented-node walk for haplotype `h_idx`
/// across validated `[h_lo, h_hi)`. Two HPRC haplotypes traversing the exact same graph nodes
/// across a genomic bin produce an identical hash, allowing conserved-block emission sharing!
fn hash_hap_walk_slice(graph: &PangenomeGraph, h_idx: usize, h_lo: u32, h_hi: u32) -> u64 {
    let mut hash: u64 = 0xcbf29ce484222325;
    let mut cur = graph.walk_cursor_at(h_idx, h_lo);
    while let Some((oriented, step_start, step_end)) = cur.current() {
        if step_start >= h_hi || oriented == FRAG_BREAK_STEP {
            break;
        }
        let lo = h_lo.max(step_start) - step_start;
        let hi = h_hi.min(step_end) - step_start;
        hash ^= oriented as u64;
        hash = hash.wrapping_mul(0x100000001b3);
        hash ^= ((lo as u64) << 32) | (hi as u64);
        hash = hash.wrapping_mul(0x100000001b3);
        cur.bump();
    }
    hash
}

/// Exact `O(B * H)` Li-Stephens Viterbi HMM decoding with uniform switch penalty `switch_penalty`.
/// Invalid haplotype bins (`valid[b][h] == false`) receive `-1e9` so paths never step across
/// HPRC contig breaks unless NO valid haplotype exists.
fn viterbi_mosaic_path(
    emissions: &[Vec<f64>],
    valid: &[Vec<bool>],
    switch_penalty: f64,
) -> Vec<usize> {
    let n_bins = emissions.len();
    if n_bins == 0 {
        return Vec::new();
    }
    let n_haps = emissions[0].len();
    if n_haps == 0 {
        return vec![0; n_bins];
    }

    let mut dp = vec![f64::NEG_INFINITY; n_haps];
    let mut next_dp = vec![f64::NEG_INFINITY; n_haps];
    let mut backptr: Vec<Vec<u32>> = vec![vec![0u32; n_haps]; n_bins];

    // Bin 0 initialization (tiny tie-break favoring lower hap_idx for deterministic reproducibility)
    for h in 0..n_haps {
        let pen = if valid[0][h] { 0.0 } else { -1e6 };
        dp[h] = emissions[0][h] + pen - (h as f64) * 1e-6;
    }

    // O(B * H) forward pass using global best previous state!
    for b in 1..n_bins {
        let mut best_prev_h = 0usize;
        let mut best_prev_v = f64::NEG_INFINITY;
        for h in 0..n_haps {
            if dp[h] > best_prev_v {
                best_prev_v = dp[h];
                best_prev_h = h;
            }
        }
        let switch_v = best_prev_v - switch_penalty;
        for h in 0..n_haps {
            let stay_v = dp[h];
            let (base_v, prev_h) = if stay_v >= switch_v {
                (stay_v, h)
            } else {
                (switch_v, best_prev_h)
            };
            let pen = if valid[b][h] { 0.0 } else { -1e6 };
            next_dp[h] = base_v + emissions[b][h] + pen;
            backptr[b][h] = prev_h as u32;
        }
        std::mem::swap(&mut dp, &mut next_dp);
    }

    // Backtrace optimal haplotype path
    let mut path = vec![0usize; n_bins];
    let mut cur_h = 0usize;
    let mut cur_best = f64::NEG_INFINITY;
    for h in 0..n_haps {
        if dp[h] > cur_best {
            cur_best = dp[h];
            cur_h = h;
        }
    }
    path[n_bins - 1] = cur_h;
    for b in (1..n_bins).rev() {
        cur_h = backptr[b][cur_h] as usize;
        path[b - 1] = cur_h;
    }
    path
}

/// Find the closest shared oriented GFA node `(cid, is_rev)` between haplotype `h_prev` and
/// `h_next` within a collar around `ref_cut`, returning exact `(prev_hap_cut_pos, next_hap_cut_pos)`.
/// Joining `h_prev[..prev_cut]` with `h_next[next_cut..]` is guaranteed 0-bp frameshift & 0-bp seam indel!
pub fn find_shared_node_stitch(
    graph: &PangenomeGraph,
    h_prev: usize,
    h_next: usize,
    ref_cut: u32,
    collar_bp: u32,
) -> Option<(u32, u32)> {
    let r_lo = ref_cut.saturating_sub(collar_bp);
    let r_hi = ref_cut.saturating_add(collar_bp).min(graph.ref_len);
    let (p_lo, p_hi, p_rev) = graph.approx_ref_to_hap_window(h_prev, r_lo, r_hi)?;
    let (n_lo, n_hi, n_rev) = graph.approx_ref_to_hap_window(h_next, r_lo, r_hi)?;
    if p_rev || n_rev || p_lo >= p_hi || n_lo >= n_hi {
        return None;
    }

    let p_target = graph.approx_ref_to_hap(h_prev, ref_cut);
    let mut tmp_seq = Vec::new();
    let mut p_nodes: Vec<(u32, i32, u8)> = Vec::new();
    let mut n_nodes: Vec<(u32, i32, u8)> = Vec::new();
    graph.extract_hap_slice_with_nodes(h_prev, p_lo, p_hi, &mut tmp_seq, &mut p_nodes);
    graph.extract_hap_slice_with_nodes(h_next, n_lo, n_hi, &mut tmp_seq, &mut n_nodes);

    // Map (cid, is_rev) -> absolute hap_pos on `h_next` (only unique nodes in collar to avoid tandem ambiguity!)
    let mut n_counts: HashMap<(u32, u8), u32> = HashMap::with_capacity(n_nodes.len());
    for &(cid, _, is_rev) in &n_nodes {
        *n_counts.entry((cid, is_rev)).or_insert(0) += 1;
    }
    let mut p_counts: HashMap<(u32, u8), u32> = HashMap::with_capacity(p_nodes.len());
    for &(cid, _, is_rev) in &p_nodes {
        *p_counts.entry((cid, is_rev)).or_insert(0) += 1;
    }

    let mut n_pos_map: HashMap<(u32, u8), u32> = HashMap::with_capacity(n_nodes.len());
    for &(cid, rel_off, is_rev) in &n_nodes {
        if rel_off >= 0 && n_counts.get(&(cid, is_rev)).copied().unwrap_or(0) == 1 {
            n_pos_map.insert((cid, is_rev), n_lo.saturating_add(rel_off as u32));
        }
    }

    let mut best: Option<(u32, u32, u32)> = None; // (dist_to_target, p_abs, n_abs)
    for &(cid, rel_off, is_rev) in &p_nodes {
        if rel_off < 0 || p_counts.get(&(cid, is_rev)).copied().unwrap_or(0) != 1 {
            continue;
        }
        if let Some(&n_abs) = n_pos_map.get(&(cid, is_rev)) {
            let p_abs = p_lo.saturating_add(rel_off as u32);
            let dist = p_abs.abs_diff(p_target);
            if best.map_or(true, |(bd, _, _)| dist < bd) {
                best = Some((dist, p_abs, n_abs));
            }
        }
    }
    best.map(|(_, p_abs, n_abs)| (p_abs, n_abs))
}

/// Assemble diploid `hap1_draft` and `hap2_draft` contigs across `[region_start, region_end)`
/// directly from `graph` (`.tidx` pangenome walks + `node_seqs`) and aligned TagAlign reads.
pub fn assemble_mosaic_region(
    graph: &PangenomeGraph,
    chrom: &str,
    region_start: u32,
    region_end: u32,
    records: &[&BamRecord],
    cfg: &MosaicConfig,
) -> io::Result<MosaicResult> {
    let t0 = Instant::now();
    let region_end = region_end.min(graph.ref_len);
    let region_start = region_start.min(region_end);
    let span = region_end.saturating_sub(region_start);
    let bin_sz = cfg.bin_size.max(500);
    let n_bins = ((span + bin_sz - 1) / bin_sz) as usize;
    let n_haps = graph.num_haps();

    if n_bins == 0 || n_haps == 0 {
        return Ok(MosaicResult {
            chrom: chrom.to_string(),
            region_start,
            region_end,
            median_diploid_dp: 0.0,
            total_reads_used: 0,
            phased_reads: 0,
            n_het_anchors: 0,
            phase_blocks: Vec::new(),
            hap1_contigs: Vec::new(),
            hap2_contigs: Vec::new(),
            segments: Vec::new(),
            flagger_bins: Vec::new(),
            read_hp: vec![0; records.len()],
            elapsed_secs: t0.elapsed().as_secs_f64(),
        });
    }

    // 1. Honest connected-component diploid read phasing
    let phasing = phase_region_reads(region_start, region_end, records, cfg.min_mapq);
    let (exact_map, sh_map) = build_hap_name_lookup(graph);

    // 2. Accumulate per-bin coverage, clip/split counts, divergence, phase-block votes, and per-hap scores
    let mut tot_bp_bin = vec![0u64; n_bins];
    let mut hp1_bp_bin = vec![0u64; n_bins];
    let mut hp2_bp_bin = vec![0u64; n_bins];
    let mut clip_reads_bin = vec![0u32; n_bins];
    let mut hn_num_bin = vec![0f64; n_bins];
    let mut hn_den_bin = vec![0f64; n_bins];
    let mut blk_votes_bin: Vec<HashMap<usize, u64>> = vec![HashMap::new(); n_bins];

    let mut raw_em_hp1: Vec<Vec<f64>> = vec![vec![0.0; n_haps]; n_bins];
    let mut raw_em_hp2: Vec<Vec<f64>> = vec![vec![0.0; n_haps]; n_bins];

    let mut total_reads_used = 0usize;
    let mut phased_reads = 0usize;

    for (ri, rec) in records.iter().enumerate() {
        if rec.is_unmapped() || rec.is_secondary() || rec.is_supplementary() {
            continue;
        }
        if rec.ref_end <= region_start || rec.pos >= region_end {
            continue;
        }
        let aln_len_kb = (rec.ref_end.saturating_sub(rec.pos).max(1) as f64) / 1000.0;
        let hn_val = rec.hn_tag.or(rec.nm_tag).unwrap_or(0).max(0) as f64;
        let hn_per_kb = hn_val / aln_len_kb;

        // Keep phasing anchors strict (`cfg.min_mapq`), but include MAPQ-weighted SegDup reads
        // (`MQ 1..9` and high-identity `MQ 0` with `hn <= 3/kb`) so SegDup regions never starve at 0x!
        let mq_weight = if rec.mapq >= cfg.min_mapq {
            1.0
        } else if rec.mapq >= 1 {
            0.65
        } else if hn_per_kb <= 3.0 {
            0.30
        } else {
            continue;
        };
        total_reads_used += 1;
        let (blk_id, hp) = phasing.read_phase[ri];
        if hp == 1 || hp == 2 {
            phased_reads += 1;
        }

        let ov_start = rec.pos.max(region_start);
        let ov_end = rec.ref_end.min(region_end);
        let b0 = ((ov_start - region_start) / bin_sz) as usize;
        let b1 = ((ov_end.saturating_sub(1) - region_start) / bin_sz) as usize;

        // Check large soft-clips or split-read SA:Z: tags at left/right boundaries
        let left_clip = rec
            .cigar
            .first()
            .filter(|&&(op, _)| op == b'S' || op == b'H')
            .map_or(0, |&(_, l)| l);
        let right_clip = rec
            .cigar
            .last()
            .filter(|&&(op, _)| op == b'S' || op == b'H')
            .map_or(0, |&(_, l)| l);
        if left_clip >= cfg.clip_min_len && rec.pos >= region_start && rec.pos < region_end {
            let cb = ((rec.pos - region_start) / bin_sz) as usize;
            if cb < n_bins {
                clip_reads_bin[cb] = clip_reads_bin[cb].saturating_add(1);
            }
        }
        if right_clip >= cfg.clip_min_len && rec.ref_end > region_start && rec.ref_end <= region_end
        {
            let cb = ((rec.ref_end - 1 - region_start) / bin_sz) as usize;
            if cb < n_bins {
                clip_reads_bin[cb] = clip_reads_bin[cb].saturating_add(1);
            }
        }

        let h_idx = resolve_ph_hap_idx(rec, &exact_map, &sh_map).unwrap_or(0);
        // High-confidence reads (low hn/kb) give strong positive votes; diverged reads give weaker votes
        let quality_factor = (4.0 - (hn_per_kb * 1.5).min(3.5)).max(0.25) * mq_weight;

        for b in b0..=b1.min(n_bins - 1) {
            let bs = region_start + (b as u32) * bin_sz;
            let be = (bs + bin_sz).min(region_end);
            let bp = ov_end.min(be).saturating_sub(ov_start.max(bs)) as u64;
            if bp == 0 {
                continue;
            }
            tot_bp_bin[b] += bp;
            hn_num_bin[b] += hn_per_kb * (bp as f64);
            hn_den_bin[b] += bp as f64;
            let vote = (bp as f64 / 1000.0) * quality_factor;

            if blk_id > 0 && rec.mapq >= cfg.min_mapq {
                *blk_votes_bin[b].entry(blk_id).or_insert(0) += bp;
            }
            match hp {
                1 => {
                    hp1_bp_bin[b] += bp;
                    raw_em_hp1[b][h_idx] += vote;
                }
                2 => {
                    hp2_bp_bin[b] += bp;
                    raw_em_hp2[b][h_idx] += vote;
                }
                _ => {
                    // Unphased read (e.g. inside homozygous bin) splits weight equally across both haplotypes
                    raw_em_hp1[b][h_idx] += vote * 0.5;
                    raw_em_hp2[b][h_idx] += vote * 0.5;
                }
            }
        }
    }

    // 3. Compute median diploid depth across covered bins & build In-Loop Flagger diagnostics
    let mut covered_dps: Vec<f64> = Vec::with_capacity(n_bins);
    let mut bin_dp = vec![0.0f64; n_bins];
    let mut bin_hp1_dp = vec![0.0f64; n_bins];
    let mut bin_hp2_dp = vec![0.0f64; n_bins];
    let mut bin_hn = vec![0.0f64; n_bins];
    let mut bin_blk = vec![0usize; n_bins];

    for b in 0..n_bins {
        let bs = region_start + (b as u32) * bin_sz;
        let be = (bs + bin_sz).min(region_end);
        let blen = (be - bs).max(1) as f64;
        bin_dp[b] = tot_bp_bin[b] as f64 / blen;
        bin_hp1_dp[b] = hp1_bp_bin[b] as f64 / blen;
        bin_hp2_dp[b] = hp2_bp_bin[b] as f64 / blen;
        bin_hn[b] = if hn_den_bin[b] > 0.0 {
            hn_num_bin[b] / hn_den_bin[b]
        } else {
            0.0
        };
        if bin_dp[b] >= cfg.min_depth as f64 {
            covered_dps.push(bin_dp[b]);
        }
        if let Some((&best_blk, _)) = blk_votes_bin[b].iter().max_by_key(|&(_, &v)| v) {
            bin_blk[b] = best_blk;
        }
    }

    covered_dps.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    let median_diploid_dp = if covered_dps.is_empty() {
        0.0
    } else {
        covered_dps[covered_dps.len() / 2]
    };

    let mut flagger_bins: Vec<FlaggerBin> = Vec::with_capacity(n_bins);
    for b in 0..n_bins {
        let bs = region_start + (b as u32) * bin_sz;
        let be = (bs + bin_sz).min(region_end);
        let ratio = if median_diploid_dp > 0.0 {
            bin_dp[b] / median_diploid_dp
        } else {
            0.0
        };
        let class = if bin_dp[b] < cfg.min_depth as f64 {
            PreFlaggerClass::ZeroSupport
        } else if ratio >= cfg.collapse_depth_ratio {
            PreFlaggerClass::CollapsedCandidate
        } else if clip_reads_bin[b] >= cfg.clip_min_reads {
            PreFlaggerClass::BreakpointClip
        } else if bin_hn[b] > cfg.high_div_hn_per_kb {
            PreFlaggerClass::HighDivergence
        } else {
            PreFlaggerClass::CleanHaploid
        };
        flagger_bins.push(FlaggerBin {
            chrom: chrom.to_string(),
            ref_start: bs,
            ref_end: be,
            class,
            total_dp: bin_dp[b],
            hp1_dp: bin_hp1_dp[b],
            hp2_dp: bin_hp2_dp[b],
            depth_ratio: ratio,
            clip_reads: clip_reads_bin[b],
            mean_hn_per_kb: bin_hn[b],
        });
    }

    // 4. Parallel walk-equivalence-class emission propagation across all HPRC haplotypes!
    //    Any two HPRC haplotypes traversing the exact same graph nodes in bin `b` share full emission credit!
    let bin_meta: Vec<(Vec<bool>, Vec<f64>, Vec<f64>)> = (0..n_bins)
        .into_par_iter()
        .map(|b| {
            let bs = region_start + (b as u32) * bin_sz;
            let be = (bs + bin_sz).min(region_end);
            let mut valid = vec![false; n_haps];
            let mut hashes = vec![0u64; n_haps];
            let mut eq_hp1: HashMap<u64, f64> = HashMap::new();
            let mut eq_hp2: HashMap<u64, f64> = HashMap::new();

            for h in 0..n_haps {
                if let Some((h_lo, h_hi, is_rev)) = graph.approx_ref_to_hap_window(h, bs, be) {
                    if !is_rev && h_lo < h_hi {
                        valid[h] = true;
                        let hh = hash_hap_walk_slice(graph, h, h_lo, h_hi);
                        hashes[h] = hh;
                        let v1 = raw_em_hp1[b][h];
                        let v2 = raw_em_hp2[b][h];
                        if v1 > 0.0 {
                            *eq_hp1.entry(hh).or_insert(0.0) += v1;
                        }
                        if v2 > 0.0 {
                            *eq_hp2.entry(hh).or_insert(0.0) += v2;
                        }
                    }
                }
            }

            let mut em1 = vec![0.0f64; n_haps];
            let mut em2 = vec![0.0f64; n_haps];
            for h in 0..n_haps {
                if valid[h] {
                    let hh = hashes[h];
                    em1[h] = eq_hp1.get(&hh).copied().unwrap_or(0.0);
                    em2[h] = eq_hp2.get(&hh).copied().unwrap_or(0.0);
                }
            }
            (valid, em1, em2)
        })
        .collect();

    // 5. Partition bins into contiguous read-backed segments broken ONLY at:
    //    (a) `ZERO_SUPPORT` (`depth < min_depth` — hard anti-hallucination break!), OR
    //    (b) Transition between two distinct non-zero phase blocks (`bin_blk[b] != prev_blk` — honest ROH phase break!).
    let mut contig_runs: Vec<(usize, usize, usize)> = Vec::new(); // (b_start, b_end_excl, block_id)
    let mut b = 0usize;
    while b < n_bins {
        if bin_dp[b] < cfg.min_depth as f64 {
            b += 1;
            continue;
        }
        let run_start = b;
        let mut active_blk = bin_blk[b];
        b += 1;
        while b < n_bins {
            if bin_dp[b] < cfg.min_depth as f64 {
                break;
            }
            let nb = bin_blk[b];
            if nb != 0 && active_blk != 0 && nb != active_blk {
                // Honest phase-block boundary between two unbridged het components!
                break;
            }
            if active_blk == 0 && nb != 0 {
                active_blk = nb;
            }
            b += 1;
        }
        contig_runs.push((run_start, b, active_blk));
    }

    // 6. For each contiguous run, run O(B * H) Viterbi HMM for HP1 & HP2 and stitch seamlessly on shared GFA nodes!
    let mut hap1_contigs: Vec<DraftContig> = Vec::with_capacity(contig_runs.len());
    let mut hap2_contigs: Vec<DraftContig> = Vec::with_capacity(contig_runs.len());
    let mut segments: Vec<MosaicSegment> = Vec::new();

    for (run_idx, &(r_b0, r_b1, blk_id)) in contig_runs.iter().enumerate() {
        let len = r_b1 - r_b0;
        let mut valid_slice: Vec<Vec<bool>> = Vec::with_capacity(len);
        let mut em1_slice: Vec<Vec<f64>> = Vec::with_capacity(len);
        let mut em2_slice: Vec<Vec<f64>> = Vec::with_capacity(len);
        for bi in r_b0..r_b1 {
            valid_slice.push(bin_meta[bi].0.clone());
            em1_slice.push(bin_meta[bi].1.clone());
            em2_slice.push(bin_meta[bi].2.clone());
        }

        let path1 = viterbi_mosaic_path(&em1_slice, &valid_slice, cfg.switch_penalty);
        let path2 = viterbi_mosaic_path(&em2_slice, &valid_slice, cfg.switch_penalty);

        for (hap_slot, path, out_contigs) in [
            (1u8, &path1, &mut hap1_contigs),
            (2u8, &path2, &mut hap2_contigs),
        ] {
            let mut sub_idx = 0usize;
            // Compress consecutive bins with the same donor haplotype into spans `(h_idx, b_lo, b_hi_excl)`
            let mut spans: Vec<(usize, usize, usize)> = Vec::new();
            let mut k = 0;
            while k < path.len() {
                let h = path[k];
                let s0 = k;
                while k < path.len() && path[k] == h {
                    k += 1;
                }
                spans.push((h, r_b0 + s0, r_b0 + k));
            }

            // Walk spans left-to-right, stitching consecutive spans at exact shared GFA nodes!
            let mut cur_seq: Vec<u8> = Vec::new();
            let mut cur_start_ref = region_start + (spans[0].1 as u32) * bin_sz;
            let mut cur_switches = 0usize;
            let mut cur_seamless = 0usize;
            let mut cur_dp_sum = 0.0f64;
            let mut cur_dp_bins = 0usize;
            let mut pending_segs: Vec<MosaicSegment> = Vec::new();
            let mut forced_hap_start: Option<u32> = None;
            let mut tmp_slice: Vec<u8> = Vec::new();

            let flush_contig = |sub_idx: &mut usize,
                                cur_seq: &mut Vec<u8>,
                                cur_start_ref: u32,
                                cur_end_ref: u32,
                                cur_switches: &mut usize,
                                cur_seamless: &mut usize,
                                cur_dp_sum: &mut f64,
                                cur_dp_bins: &mut usize,
                                pending_segs: &mut Vec<MosaicSegment>,
                                out_contigs: &mut Vec<DraftContig>,
                                segments: &mut Vec<MosaicSegment>| {
                if cur_seq.is_empty() {
                    pending_segs.clear();
                    return;
                }
                *sub_idx += 1;
                let cname = format!(
                    "{}_pb{:04}_s{:02}_hp{}",
                    chrom,
                    if blk_id > 0 { blk_id } else { run_idx + 1 },
                    *sub_idx,
                    hap_slot
                );
                for seg in pending_segs.iter_mut() {
                    seg.contig_name = cname.clone();
                }
                segments.append(pending_segs);
                out_contigs.push(DraftContig {
                    name: cname,
                    chrom: chrom.to_string(),
                    hap_slot,
                    block_id: blk_id,
                    ref_start: cur_start_ref,
                    ref_end: cur_end_ref,
                    n_switches: *cur_switches,
                    n_seamless_switches: *cur_seamless,
                    mean_depth: if *cur_dp_bins > 0 {
                        *cur_dp_sum / (*cur_dp_bins as f64)
                    } else {
                        0.0
                    },
                    seq: std::mem::take(cur_seq),
                });
                *cur_switches = 0;
                *cur_seamless = 0;
                *cur_dp_sum = 0.0;
                *cur_dp_bins = 0;
            };

            for si in 0..spans.len() {
                let (h_idx, sb0, sb1) = spans[si];
                let seg_ref_start = region_start + (sb0 as u32) * bin_sz;
                let seg_ref_end = (region_start + (sb1 as u32) * bin_sz).min(region_end);

                let Some((win_lo, win_hi, is_rev)) =
                    graph.approx_ref_to_hap_window(h_idx, seg_ref_start, seg_ref_end)
                else {
                    // Fallback to linear reference haplotype 0 ONLY if non-ref hap had a fragment gap
                    if let Some((r_lo, r_hi, false)) =
                        graph.approx_ref_to_hap_window(0, seg_ref_start, seg_ref_end)
                    {
                        flush_contig(
                            &mut sub_idx,
                            &mut cur_seq,
                            cur_start_ref,
                            seg_ref_start,
                            &mut cur_switches,
                            &mut cur_seamless,
                            &mut cur_dp_sum,
                            &mut cur_dp_bins,
                            &mut pending_segs,
                            out_contigs,
                            &mut segments,
                        );
                        cur_start_ref = seg_ref_start;
                        graph.extract_hap_slice(0, r_lo, r_hi, &mut tmp_slice);
                        cur_seq.extend_from_slice(&tmp_slice);
                        forced_hap_start = None;
                        let seg_dp: f64 = (sb0..sb1).map(|i| bin_dp[i]).sum::<f64>()
                            / (sb1 - sb0).max(1) as f64;
                        let seg_hn: f64 = (sb0..sb1).map(|i| bin_hn[i]).sum::<f64>()
                            / (sb1 - sb0).max(1) as f64;
                        cur_dp_sum += seg_dp * (sb1 - sb0) as f64;
                        cur_dp_bins += sb1 - sb0;
                        pending_segs.push(MosaicSegment {
                            contig_name: String::new(),
                            hap_slot,
                            block_id: blk_id,
                            ref_start: seg_ref_start,
                            ref_end: seg_ref_end,
                            donor_hap_idx: 0,
                            donor_hap_name: graph.hap_names[0].clone(),
                            hap_start: r_lo,
                            hap_end: r_hi,
                            seq_len: tmp_slice.len(),
                            mean_depth: seg_dp,
                            mean_hn_per_kb: seg_hn,
                            seamless_node_stitch: false,
                        });
                    }
                    continue;
                };
                if is_rev {
                    continue;
                }

                let h_start = forced_hap_start.take().unwrap_or(win_lo);
                let mut h_end = win_hi;
                let mut stitched_next = false;
                let mut next_forced_start: Option<u32> = None;

                if si + 1 < spans.len() {
                    let (h_next, _, _) = spans[si + 1];
                    let stitch = find_shared_node_stitch(graph, h_idx, h_next, seg_ref_end, 4_000)
                        .or_else(|| {
                            find_shared_node_stitch(graph, h_idx, h_next, seg_ref_end, 20_000)
                        });
                    if let Some((p_cut, n_cut)) = stitch {
                        if p_cut > h_start {
                            h_end = p_cut;
                            next_forced_start = Some(n_cut);
                            stitched_next = true;
                        }
                    }
                }

                if h_end > h_start {
                    graph.extract_hap_slice(h_idx, h_start, h_end, &mut tmp_slice);
                    cur_seq.extend_from_slice(&tmp_slice);
                    let seg_dp: f64 =
                        (sb0..sb1).map(|i| bin_dp[i]).sum::<f64>() / (sb1 - sb0).max(1) as f64;
                    let seg_hn: f64 =
                        (sb0..sb1).map(|i| bin_hn[i]).sum::<f64>() / (sb1 - sb0).max(1) as f64;
                    cur_dp_sum += seg_dp * (sb1 - sb0) as f64;
                    cur_dp_bins += sb1 - sb0;
                    pending_segs.push(MosaicSegment {
                        contig_name: String::new(),
                        hap_slot,
                        block_id: blk_id,
                        ref_start: seg_ref_start,
                        ref_end: seg_ref_end,
                        donor_hap_idx: h_idx,
                        donor_hap_name: graph.hap_names[h_idx].clone(),
                        hap_start: h_start,
                        hap_end: h_end,
                        seq_len: tmp_slice.len(),
                        mean_depth: seg_dp,
                        mean_hn_per_kb: seg_hn,
                        seamless_node_stitch: stitched_next,
                    });
                }

                if si + 1 < spans.len() {
                    if stitched_next {
                        cur_switches += 1;
                        cur_seamless += 1;
                        forced_hap_start = next_forced_start;
                    } else {
                        // Honest break when no shared pangenome anchor exists across a recombination boundary!
                        flush_contig(
                            &mut sub_idx,
                            &mut cur_seq,
                            cur_start_ref,
                            seg_ref_end,
                            &mut cur_switches,
                            &mut cur_seamless,
                            &mut cur_dp_sum,
                            &mut cur_dp_bins,
                            &mut pending_segs,
                            out_contigs,
                            &mut segments,
                        );
                        cur_start_ref = seg_ref_end;
                        forced_hap_start = None;
                    }
                }
            }

            let run_end_ref = (region_start + (r_b1 as u32) * bin_sz).min(region_end);
            flush_contig(
                &mut sub_idx,
                &mut cur_seq,
                cur_start_ref,
                run_end_ref,
                &mut cur_switches,
                &mut cur_seamless,
                &mut cur_dp_sum,
                &mut cur_dp_bins,
                &mut pending_segs,
                out_contigs,
                &mut segments,
            );
        }
    }

    Ok(MosaicResult {
        chrom: chrom.to_string(),
        region_start,
        region_end,
        median_diploid_dp,
        total_reads_used,
        phased_reads,
        n_het_anchors: phasing.n_hets,
        phase_blocks: phasing.blocks,
        hap1_contigs,
        hap2_contigs,
        segments,
        flagger_bins,
        read_hp: phasing.read_phase.into_iter().map(|(_, hp)| hp).collect(),
        elapsed_secs: t0.elapsed().as_secs_f64(),
    })
}

/// Compute N50 from a slice of contig/block lengths.
pub fn compute_n50(mut lens: Vec<usize>) -> usize {
    if lens.is_empty() {
        return 0;
    }
    lens.sort_unstable_by(|a, b| b.cmp(a));
    let total: usize = lens.iter().sum();
    let half = (total + 1) / 2;
    let mut acc = 0usize;
    for l in lens {
        acc += l;
        if acc >= half {
            return l;
        }
    }
    0
}

#[cfg(test)]
mod tests {
    use super::*;

    fn make_rec(
        name: &str,
        pos: u32,
        seq: &[u8],
        ph: &str,
        hn: i32,
        cigar: Vec<(u8, u32)>,
    ) -> BamRecord {
        let mut rlen = 0u32;
        for &(op, l) in &cigar {
            if matches!(op, b'M' | b'=' | b'X' | b'D' | b'N') {
                rlen += l;
            }
        }
        BamRecord {
            qname: name.to_string(),
            ref_id: 0,
            pos,
            ref_end: pos + rlen,
            flag: 0,
            mapq: 60,
            cigar,
            seq: seq.to_vec(),
            qual: vec![40; seq.len()],
            ph_tag: Some(ph.to_string()),
            hn_tag: Some(hn),
            nm_tag: Some(hn),
            as_tag: Some((seq.len() as i32) * 2),
            hp_tag: None,
            sa_tag: None,
        }
    }

    #[test]
    fn test_mosaic_diploid_separation_seamless_stitch_and_zero_cov_break() {
        // Synthesize a 3-haplotype GFA (REF + HAP_A with 120bp INS + HAP_B with SNPs) spanning 16 kb!
        let mut rng: u64 = 0x517c_c1b7_2722_0a95;
        let bases = [b'A', b'C', b'G', b'T'];
        let mut gen_seq = |n: usize| -> String {
            let mut s = String::with_capacity(n);
            for _ in 0..n {
                rng = rng
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                s.push(bases[((rng >> 33) & 3) as usize] as char);
            }
            s
        };
        let s1 = gen_seq(4000); // shared flank 1
        let s2_ref = gen_seq(1000);
        let mut s2_a = s2_ref.clone();
        s2_a.push_str(&gen_seq(120)); // HAP_A has 120bp insertion!
        let s3 = gen_seq(3000); // shared conserved bridge (stitch anchor!)
        let s4_ref = gen_seq(3000);
        let mut s4_b_bytes = s4_ref.as_bytes().to_vec();
        for p in (200..2800).step_by(300) {
            s4_b_bytes[p] = if s4_b_bytes[p] == b'A' { b'G' } else { b'A' };
        }
        let s4_b = String::from_utf8(s4_b_bytes).unwrap();
        let s5 = gen_seq(5000); // shared tail (positions 11000..16000)

        let gfa_txt = format!(
            "H\tVN:Z:1.1\n\
             S\t1\t{s1}\n\
             S\t2\t{s2_ref}\n\
             S\t3\t{s2_a}\n\
             S\t4\t{s3}\n\
             S\t5\t{s4_ref}\n\
             S\t6\t{s4_b}\n\
             S\t7\t{s5}\n\
             W\tREF\t0\tchrT\t0\t16000\t>1>2>4>5>7\n\
             W\tHAPA\t1\tchrT\t0\t16120\t>1>3>4>5>7\n\
             W\tHAPB\t1\tchrT\t0\t16000\t>1>2>4>6>7\n"
        );
        let tmp = std::env::temp_dir().join(format!("tagalign_asm_m1_{}.gfa", std::process::id()));
        std::fs::write(&tmp, gfa_txt).unwrap();
        let graph = PangenomeGraph::from_gfa(&tmp, "REF", None).unwrap();
        let _ = std::fs::remove_file(&tmp);

        // Verify seamless shared-node stitch between HAPA (idx 1) and HAPB (idx 2) across shared node 4 (pos 5000..8000)!
        let stitch = find_shared_node_stitch(&graph, 1, 2, 6500, 3000);
        assert!(stitch.is_some(), "expected exact shared-node stitch on conserved node 4");
        let (p_cut, n_cut) = stitch.unwrap();
        // Because HAPA has a +120 bp insertion before node 4, p_cut MUST equal n_cut + 120!
        assert_eq!(p_cut, n_cut + 120, "shared-node stitch must preserve exact +120bp SV offset!");

        // Now simulate a chimeric diploid donor:
        //   HP1 = HAPA on [0..6000) recombined into HAPB on [6000..11000)
        //   HP2 = REF across [0..11000)
        //   AND leave [11000..16000) at 0x coverage to prove hard anti-hallucination break!
        let mut ref_full = Vec::new();
        graph.extract_hap_slice(0, 0, 16000, &mut ref_full);
        let mut hp1_seq = Vec::new();
        graph.extract_hap_slice(1, 0, p_cut, &mut hp1_seq);
        let mut hp1_tail = Vec::new();
        graph.extract_hap_slice(2, n_cut, 11000, &mut hp1_tail);
        hp1_seq.extend_from_slice(&hp1_tail);

        // Build 12 reads (6 HP1 carrying HAPA->HAPB, 6 HP2 carrying REF) covering [0..11000)
        // plus 6 het SNPs in s4_b vs s4_ref so the phaser cleanly splits HP1 vs HP2!
        let mut recs: Vec<BamRecord> = Vec::new();
        for k in 0..6 {
            // Left reads [500..6500) on HAPA vs REF
            let st = 500 + (k as u32) * 50;
            let len = 5500u32;
            recs.push(make_rec(
                &format!("hp1_L{k}"),
                st,
                &ref_full[st as usize..(st + len) as usize],
                "HAPA#1#chrT:500-6120",
                0,
                vec![(b'=', len)],
            ));
            recs.push(make_rec(
                &format!("hp2_L{k}"),
                st,
                &ref_full[st as usize..(st + len) as usize],
                "REF#0#chrT:500-6000",
                0,
                vec![(b'=', len)],
            ));

            // Right reads [5000..10900) carrying HAPB het SNPs vs REF
            let rst = 5000 + (k as u32) * 40;
            let rlen = 5600u32;
            let mut hapb_full = Vec::new();
            graph.extract_hap_slice(2, 0, 16000, &mut hapb_full);
            recs.push(make_rec(
                &format!("hp1_R{k}"),
                rst,
                &hapb_full[rst as usize..(rst + rlen) as usize],
                "HAPB#1#chrT:5000-10600",
                0,
                vec![(b'M', rlen)],
            ));
            recs.push(make_rec(
                &format!("hp2_R{k}"),
                rst,
                &ref_full[rst as usize..(rst + rlen) as usize],
                "REF#0#chrT:5000-10600",
                0,
                vec![(b'=', rlen)],
            ));
        }

        let refs: Vec<&BamRecord> = recs.iter().collect();
        let cfg = MosaicConfig {
            bin_size: 2_000,
            min_depth: 2,
            switch_penalty: 2.0,
            ..MosaicConfig::default()
        };
        let res = assemble_mosaic_region(&graph, "chrT", 0, 16_000, &refs, &cfg).unwrap();

        assert!(res.n_het_anchors >= 6, "expected >=6 het SNPs, got {}", res.n_het_anchors);
        assert_eq!(res.phase_blocks.len(), 1, "expected 1 clean phase block");
        assert!(
            res.phase_blocks[0].cut_agreement >= 0.99,
            "expected >=99% phase agreement, got {}",
            res.phase_blocks[0].cut_agreement
        );
        // Anti-hallucination check: bins covering [12000..16000) have 0x depth -> MUST NOT be emitted!
        let max_emitted_end = res
            .hap1_contigs
            .iter()
            .map(|c| c.ref_end)
            .max()
            .unwrap_or(0);
        assert!(
            max_emitted_end <= 12_000,
            "anti-hallucination violated: emitted up to {} into 0x desert!",
            max_emitted_end
        );
        let zero_bins = res
            .flagger_bins
            .iter()
            .filter(|fb| fb.class == PreFlaggerClass::ZeroSupport)
            .count();
        assert!(zero_bins >= 2, "expected >=2 ZERO_SUPPORT bins in 0x desert, got {}", zero_bins);
        // Verify the two haplotypes actually diverged in sequence (HAPB vs REF on right!)
        assert!(!res.hap1_contigs.is_empty() && !res.hap2_contigs.is_empty());
        assert_ne!(
            res.hap1_contigs[0].seq, res.hap2_contigs[0].seq,
            "HP1 and HP2 draft contigs must resolve distinct diploid haplotypes!"
        );
    }
}
