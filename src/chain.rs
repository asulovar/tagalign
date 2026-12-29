//! Direct-coordinate SV-aware sparse DP chainer with true closest-haplotype voting
//! via 128-haplotype node bitmasks.

use crate::gfa::PangenomeGraph;
use crate::seed::Anchor;

#[derive(Clone, Debug)]
pub struct Chain {
    pub is_rev: bool,
    pub score: i32,
    pub anchors: Vec<Anchor>,
    pub q_start: u32,
    pub q_end: u32,
    pub ref_start: u32,
    pub ref_end: u32,
    /// True closest indexed haplotype carrying the chain's specific variant alleles.
    #[allow(dead_code)]
    pub dominant_hap: u16,
    /// Top-ranked candidate haplotypes by allele-specificity vote (for multi-contig fallback).
    pub top_haps: [u16; 6],
    pub num_top_haps: u8,
    /// Number of unique (multiplicity == 1) anchors in chain.
    pub unique_anchors: u32,
}

/// Chain anchors on a single strand in direct topological pangenome coordinate space.
/// Returns up to `max_chains` non-overlapping chains sorted by descending score.
pub fn chain_anchors(
    graph: &PangenomeGraph,
    anchors: &mut [Anchor],
    is_rev: bool,
    max_chains: usize,
) -> Vec<Chain> {
    let n = anchors.len();
    if n == 0 {
        return Vec::new();
    }

    anchors.sort_unstable_by_key(|a| (a.ref_pos, a.pan_tag, a.q_pos));

    const MAX_LOOKBACK: usize = 64;
    const MAX_DIST_Q: i64 = 25_000;
    const MAX_DIST_R: i64 = 120_000;

    let mut dp = vec![0i32; n];
    let mut parent = vec![-1i32; n];

    for i in 0..n {
        let ai = anchors[i];
        let base_w = anchor_weight(&ai);
        let mut best_score = base_w;
        let mut best_p = -1i32;

        let lo = i.saturating_sub(MAX_LOOKBACK);
        for j in (lo..i).rev() {
            let aj = anchors[j];
            let dq = ai.q_pos as i64 - aj.q_pos as i64;
            if dq <= 0 || dq > MAX_DIST_Q {
                continue;
            }
            let dr = ai.ref_pos as i64 - aj.ref_pos as i64;
            if dr < -500 || dr > MAX_DIST_R {
                if dr > MAX_DIST_R {
                    break;
                }
                continue;
            }

            let dd = if ai.hap_id == aj.hap_id && ai.hap_pos >= aj.hap_pos {
                let dh = ai.hap_pos as i64 - aj.hap_pos as i64;
                if dh > 0 && dh <= MAX_DIST_R {
                    (dh - dq).abs()
                } else {
                    (dr - dq).abs()
                }
            } else {
                let dp_tag = (ai.pan_tag as i64 - aj.pan_tag as i64).abs();
                let dd_ref = (dr - dq).abs();
                let dd_tag = (dp_tag - dq).abs();
                dd_ref.min(dd_tag)
            };

            if dd > 60_000 {
                continue;
            }

            let gap_pen = if dd == 0 {
                0
            } else {
                let lin = (dd as f32 * 0.008) as i32;
                let log_term = (32 - (dd as u32).leading_zeros()) as i32 * 4;
                (lin + log_term).min(base_w * 3)
            };

            let hap_bonus = if ai.hap_id == aj.hap_id { 4 } else { 0 };
            let overlap = (aj.match_len as i64 - dq).max(0) as i32;
            let gain = (base_w - overlap.min(base_w / 2)) + hap_bonus - gap_pen;
            let cand = dp[j] + gain;
            if cand > best_score {
                best_score = cand;
                best_p = j as i32;
            }
        }

        dp[i] = best_score;
        parent[i] = best_p;
    }

    let mut order: Vec<usize> = (0..n).collect();
    order.sort_unstable_by(|&a, &b| dp[b].cmp(&dp[a]));

    let mut used = vec![false; n];
    let mut chains: Vec<Chain> = Vec::new();
    let num_haps = graph.hap_names.len().min(crate::gfa::MAX_SUPPORTED_HAPS);

    for &end_idx in &order {
        if chains.len() >= max_chains {
            break;
        }
        if used[end_idx] || dp[end_idx] < 40 {
            continue;
        }

        let mut path_indices = Vec::new();
        let mut cur = end_idx as i32;
        let mut conflict = false;
        while cur >= 0 {
            let ci = cur as usize;
            if used[ci] {
                conflict = true;
                break;
            }
            path_indices.push(ci);
            cur = parent[ci];
        }
        if conflict && path_indices.len() < 3 {
            continue;
        }
        for &ci in &path_indices {
            used[ci] = true;
        }
        path_indices.reverse();

        let chain_anchors: Vec<Anchor> = path_indices.iter().map(|&ci| anchors[ci]).collect();
        let q_start = chain_anchors.first().unwrap().q_pos;
        let q_end = chain_anchors.last().unwrap().q_pos + chain_anchors.last().unwrap().match_len as u32;
        let ref_start = chain_anchors.iter().map(|a| a.ref_pos).min().unwrap();
        let ref_end = chain_anchors
            .iter()
            .map(|a| a.ref_pos + a.match_len as u32)
            .max()
            .unwrap();

        let mut overlaps_existing_same_locus = false;
        for c in &chains {
            let ref_ov = ref_end.min(c.ref_end).saturating_sub(ref_start.max(c.ref_start));
            if ref_ov > (ref_end.saturating_sub(ref_start)) / 2 && ref_ov > 0 {
                overlaps_existing_same_locus = true;
                break;
            }
        }
        if overlaps_existing_same_locus {
            continue;
        }

        // True closest-haplotype selection using 512-bit `hap_mask`!
        // Weight each anchor inversely by `hap_count` (variant/bubble alleles carry much stronger signal
        // than universally shared backbone nodes!).
        let mut hap_votes = [0u32; crate::gfa::MAX_SUPPORTED_HAPS];
        let mut uniq_cnt = 0u32;
        // A node on most haplotypes votes for all of them here and is taken back from the few
        // that lack it, so the loop below visits the shorter side of every mask.
        let mut votes_for_all = 0u32;
        let vote_scale = if num_haps > 128 { 512u32 } else { 128u32 };
        for a in &chain_anchors {
            if a.multiplicity == 1 {
                uniq_cnt += 1;
            }
            let meta = unsafe { graph.nodes.get_unchecked(a.node_idx as usize) };
            let hc = meta.hap_count.max(1) as u32;
            // Allele specificity weight: high for private/rare alleles, 1 for universally shared backbone
            let w = if (hc as usize) < num_haps {
                (vote_scale / hc).max(8)
            } else {
                1 // universally shared node still keeps valid haplotypes in play
            };
            let mostly_shared = hc as usize * 2 > num_haps;
            let delta = if mostly_shared { w.wrapping_neg() } else { w };
            if mostly_shared {
                votes_for_all = votes_for_all.wrapping_add(w);
            }
            for (word, votes) in hap_votes[..num_haps].chunks_mut(64).enumerate() {
                let mut m = meta.hap_mask[word];
                if mostly_shared {
                    m = !m;
                }
                if votes.len() < 64 {
                    m &= (1u64 << votes.len()) - 1;
                }
                while m != 0 {
                    let v = &mut votes[m.trailing_zeros() as usize];
                    *v = v.wrapping_add(delta);
                    m &= m - 1;
                }
            }
        }
        for v in &mut hap_votes[..num_haps] {
            *v = v.wrapping_add(votes_for_all);
        }

        let mut ranked: [(u32, u16); 6] = [(0, 0); 6];
        for h in 0..num_haps {
            let w = hap_votes[h];
            if w > ranked[5].0 {
                let mut pos = 5;
                while pos > 0 && w > ranked[pos - 1].0 {
                    ranked[pos] = ranked[pos - 1];
                    pos -= 1;
                }
                ranked[pos] = (w, h as u16);
            }
        }
        let mut top_haps = [0u16; 6];
        let mut num_top_haps = 0u8;
        for &(w, h) in &ranked {
            if w > 0 {
                top_haps[num_top_haps as usize] = h;
                num_top_haps += 1;
            }
        }
        let dom_hap = if num_top_haps > 0 { top_haps[0] } else { 0 };

        chains.push(Chain {
            is_rev,
            score: dp[end_idx],
            anchors: chain_anchors,
            q_start,
            q_end,
            ref_start,
            ref_end,
            dominant_hap: dom_hap,
            top_haps,
            num_top_haps,
            unique_anchors: uniq_cnt,
        });
    }

    chains
}

#[inline(always)]
fn anchor_weight(a: &Anchor) -> i32 {
    let len_w = (a.match_len as i32).min(64);
    match a.multiplicity {
        1 => len_w * 2,
        2 => (len_w * 3) / 2,
        3..=4 => len_w,
        _ => (len_w / 2).max(8),
    }
}
