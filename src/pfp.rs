//! Exact Prefix-Free Parsing (PFP) builder for Sampled Move-TAG RLBWT (Boucher et al. 2019).
//! Compresses repetitive multi-haplotype pangenomes (e.g. 88 chr20 haplotypes = 5.5 Gb) into
//! a small phrase dictionary (~200 MB) + phrase parse (~220 MB), emitting exact BWT+Sampled-TAG
//! runs and k-mer BWT intervals without ever allocating an O(N) suffix array!
//!
//! Includes 100% exact locus-unique phrase bulk emission: phrases that map to a single
//! oriented node path across all haplotypes emit their entire IL multiplicity in ONE run push
//! with O(1) walk-step tag resolution instead of O(N) binary searches!

use crate::dna::{comp_ascii, encode_base, ALPHABET_SIZE, SYM_EOF, SYM_SEP};
use crate::gfa::PangenomeGraph;
use crate::index::NO_TAG;
use crate::sais::{build_sa_u32, build_sa_u8};
use std::collections::HashMap;
use std::time::Instant;

const PFP_W: usize = 10;
const PFP_MOD: u64 = 100;
const KR_BASE: u64 = 131;
const DICT_DELIM: u8 = 7; // strictly greater than DNA symbols 0..=6
const MAX_RUN_LEN: u64 = u16::MAX as u64;

/// Compact 16-byte intermediate run (uses u64 `lf_start` so >4.29B bases works cleanly;
/// `bwt_start` is implicit as prefix sum of `len`!).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[repr(C)]
pub struct PfpRawRun {
    pub lf_start: u64,
    pub pan_tag: u32,
    pub len: u16,
    pub ch: u8,
    pub strand: u8,
}

pub struct PfpOutput {
    pub total_len: u64,
    pub raw_runs: Vec<PfpRawRun>,
    pub kmer_bwt_lo: Vec<u64>,
    pub kmer_bwt_hi: Vec<u64>,
}

#[derive(Debug, Clone, Copy, Default)]
struct CanonLoc {
    hap_id: u16, // u16::MAX = special (SYM_EOF or SYM_SEP)
    step: u32,
    off_in_node: u32,
}

/// Deterministic, zero-hash-collision check that two intra-haplotype occurrences of the same
/// phrase body (`0..body_len`) traverse the exact same oriented node sequence at the exact same offsets.
#[inline]
fn same_node_path(
    graph: &PangenomeGraph,
    c0: CanonLoc,
    c1: CanonLoc,
    body_len: u32,
) -> bool {
    if c0.off_in_node != c1.off_in_node {
        return false;
    }
    let w0 = graph.hap_walk(c0.hap_id as usize);
    let w1 = graph.hap_walk(c1.hap_id as usize);
    let mut s0 = c0.step as usize;
    let mut s1 = c1.step as usize;
    let mut rem = body_len;
    let mut first_off = c0.off_in_node;
    while rem > 0 {
        if s0 >= w0.len() || s1 >= w1.len() {
            return false;
        }
        let o0 = unsafe { *w0.get_unchecked(s0) };
        let o1 = unsafe { *w1.get_unchecked(s1) };
        if o0 == crate::gfa::FRAG_BREAK_STEP || o1 == crate::gfa::FRAG_BREAK_STEP || o0 != o1 {
            return false;
        }
        let nlen = unsafe { graph.nodes.get_unchecked((o0 >> 1) as usize).len };
        let take = nlen - first_off;
        if take >= rem {
            return true;
        }
        rem -= take;
        first_off = 0;
        s0 += 1;
        s1 += 1;
    }
    true
}

/// O(1)-amortized (~1.5 node hops) sampled tag lookup starting from an exact `CanonLoc` + `delta`.
/// Bit-for-bit identical to `PangenomeGraph::hap_pos_to_sampled_tag`!
#[inline]
fn resolve_from_loc(
    graph: &PangenomeGraph,
    loc: CanonLoc,
    delta: u32,
    sample_rate: u32,
) -> (u32, u8) {
    let walk = graph.hap_walk(loc.hap_id as usize);
    let mut s = loc.step as usize;
    let mut rem = loc.off_in_node + delta;
    loop {
        if s >= walk.len() {
            return (NO_TAG, 0);
        }
        let oriented = unsafe { *walk.get_unchecked(s) };
        if oriented == crate::gfa::FRAG_BREAK_STEP {
            if rem == 0 {
                return (NO_TAG, 0);
            }
            rem -= 1;
            s += 1;
            continue;
        }
        let cid = (oriented >> 1) as usize;
        let meta = unsafe { *graph.nodes.get_unchecked(cid) };
        if rem < meta.len {
            if rem % sample_rate != 0 {
                return (NO_TAG, 0);
            }
            let is_rev = (oriented & 1) as u8;
            let pan_tag = if is_rev == 0 {
                meta.seq_offset + rem
            } else {
                meta.seq_offset + meta.len - 1 - rem
            };
            return (pan_tag, is_rev);
        }
        rem -= meta.len;
        s += 1;
    }
}

/// Build exact Sampled Move-TAG raw runs and `kmer_k` BWT intervals via Prefix-Free Parsing.
/// Requires `kmer_k <= PFP_W + 1` (so kmer_k = 10 or 11 is 100% resolved directly from the dictionary!).
pub fn build_pfp_runs(
    graph: &PangenomeGraph,
    kmer_k: usize,
    sample_rate: u32,
) -> PfpOutput {
    build_pfp_runs_with_mod(graph, kmer_k, sample_rate, PFP_MOD)
}

pub fn build_pfp_runs_with_mod(
    graph: &PangenomeGraph,
    kmer_k: usize,
    sample_rate: u32,
    pfp_mod: u64,
) -> PfpOutput {
    assert!(
        kmer_k <= PFP_W + 1,
        "kmer_k ({}) must be <= PFP_W + 1 ({})",
        kmer_k,
        PFP_W + 1
    );
    assert!(
        graph.num_haps() < u16::MAX as usize,
        "PFP supports up to 65,534 logical haplotypes"
    );
    let t_all = Instant::now();

    // -------------------------------------------------------------------------
    // Stage 1: Streaming node-by-node Prefix-Free Parse over all haplotypes
    //          (never allocates the 5.5 Gb text AND tracks exact locus uniqueness!)
    // Circular text T_pfp = [0; W] + hap_0 + SEP + hap_1 + SEP + ... + hap_{H-1} + SEP
    // -------------------------------------------------------------------------
    let mut hap_text_starts: Vec<u64> = Vec::with_capacity(graph.num_haps() + 1);
    let mut dict_map: HashMap<Vec<u8>, u32> = HashMap::with_capacity(512_000);
    let mut dict_phrases: Vec<Vec<u8>> = Vec::with_capacity(512_000);
    let mut dict_canon: Vec<CanonLoc> = Vec::with_capacity(512_000);
    let mut dict_unique: Vec<bool> = Vec::with_capacity(512_000);

    let mut parse_raw: Vec<u32> = Vec::with_capacity(4_000_000);
    let mut occ_hap: Vec<u16> = Vec::with_capacity(4_000_000);
    let mut occ_step: Vec<u32> = Vec::with_capacity(4_000_000);
    let mut occ_off: Vec<u16> = Vec::with_capacity(4_000_000);
    let mut special_occ_tpos: HashMap<u32, u64> = HashMap::new();

    let mut pow_w = 1u64;
    for _ in 0..(PFP_W - 1) {
        pow_w = pow_w.wrapping_mul(KR_BASE);
    }

    let sentinel_loc = CanonLoc {
        hap_id: u16::MAX,
        step: 0,
        off_in_node: 0,
    };
    let mut cur_phrase: Vec<u8> = vec![SYM_EOF; PFP_W];
    let mut cur_locs: Vec<CanonLoc> = vec![sentinel_loc; PFP_W];
    let mut cur_start: u64 = 0;
    let mut pos: u64 = PFP_W as u64;
    let mut win_hash: u64 = 0;
    let mut non_zero_run: usize = 0;
    let mut counts = [0u64; ALPHABET_SIZE];
    counts[SYM_EOF as usize] += PFP_W as u64;

    let mut emit_phrase = |phrase: &Vec<u8>, locs: &[CanonLoc], start_pos: u64| {
        let body_len = phrase.len() - PFP_W;
        let loc0 = locs[0];
        let loc_end = locs[body_len - 1];
        let pure_intra_hap = loc0.hap_id != u16::MAX
            && loc0.hap_id == loc_end.hap_id
            && !phrase[..body_len].iter().any(|&b| b == SYM_SEP || b == SYM_EOF);

        let pid = if let Some(&id) = dict_map.get(phrase.as_slice()) {
            let idx = id as usize;
            if dict_unique[idx] {
                if !pure_intra_hap || !same_node_path(graph, dict_canon[idx], loc0, body_len as u32)
                {
                    dict_unique[idx] = false;
                }
            }
            id
        } else {
            let id = dict_phrases.len() as u32;
            let owned = phrase.clone();
            dict_phrases.push(owned.clone());
            dict_map.insert(owned, id);
            dict_canon.push(loc0);
            dict_unique.push(pure_intra_hap);
            id
        };

        let occ_id = parse_raw.len() as u32;
        parse_raw.push(pid);
        if pure_intra_hap && loc0.off_in_node < u16::MAX as u32 {
            occ_hap.push(loc0.hap_id);
            occ_step.push(loc0.step);
            occ_off.push(loc0.off_in_node as u16);
        } else {
            occ_hap.push(u16::MAX);
            occ_step.push(0);
            occ_off.push(0);
            special_occ_tpos.insert(occ_id, start_pos);
        }
    };

    #[inline(always)]
    fn step_hash(win_hash: u64, old: u8, sym: u8, pow_w: u64) -> u64 {
        win_hash
            .wrapping_sub((old as u64).wrapping_mul(pow_w))
            .wrapping_mul(KR_BASE)
            .wrapping_add(sym as u64)
    }

    for h in 0..graph.num_haps() {
        hap_text_starts.push(pos);
        let h_u16 = h as u16;
        let walk = graph.hap_walk(h);
        for (step_idx, &oriented) in walk.iter().enumerate() {
            if oriented == crate::gfa::FRAG_BREAK_STEP {
                // Emit SYM_SEP between discontiguous W fragments so synthetic junctions never match!
                counts[SYM_SEP as usize] += 1;
                let old = cur_phrase[cur_phrase.len() - PFP_W];
                win_hash = step_hash(win_hash, old, SYM_SEP, pow_w);
                cur_phrase.push(SYM_SEP);
                cur_locs.push(sentinel_loc);
                pos += 1;
                non_zero_run += 1;

                if cur_phrase.len() > PFP_W && non_zero_run >= PFP_W && (win_hash % pfp_mod) == 0 {
                    emit_phrase(&cur_phrase, &cur_locs, cur_start);
                    let tail_start = cur_phrase.len() - PFP_W;
                    cur_start += tail_start as u64;
                    cur_phrase.copy_within(tail_start.., 0);
                    cur_phrase.truncate(PFP_W);
                    cur_locs.copy_within(tail_start.., 0);
                    cur_locs.truncate(PFP_W);
                }
                continue;
            }
            let cid = (oriented >> 1) as usize;
            let is_rev = (oriented & 1) != 0;
            let meta = unsafe { *graph.nodes.get_unchecked(cid) };
            let s0 = meta.seq_offset as usize;
            let nlen = meta.len as usize;
            let nseq = &graph.node_seqs[s0..s0 + nlen];
            let step_u32 = step_idx as u32;

            for local_off in 0..nlen {
                let sym = if !is_rev {
                    encode_base(unsafe { *nseq.get_unchecked(local_off) })
                } else {
                    encode_base(comp_ascii(unsafe {
                        *nseq.get_unchecked(nlen - 1 - local_off)
                    }))
                };
                counts[sym as usize] += 1;
                let old = cur_phrase[cur_phrase.len() - PFP_W];
                win_hash = step_hash(win_hash, old, sym, pow_w);
                cur_phrase.push(sym);
                cur_locs.push(CanonLoc {
                    hap_id: h_u16,
                    step: step_u32,
                    off_in_node: local_off as u32,
                });
                pos += 1;
                non_zero_run += 1;

                if cur_phrase.len() > PFP_W && non_zero_run >= PFP_W && (win_hash % pfp_mod) == 0 {
                    emit_phrase(&cur_phrase, &cur_locs, cur_start);
                    let tail_start = cur_phrase.len() - PFP_W;
                    cur_start += tail_start as u64;
                    cur_phrase.copy_within(tail_start.., 0);
                    cur_phrase.truncate(PFP_W);
                    cur_locs.copy_within(tail_start.., 0);
                    cur_locs.truncate(PFP_W);
                }
            }
        }

        // Push SYM_SEP between haplotypes
        counts[SYM_SEP as usize] += 1;
        let old = cur_phrase[cur_phrase.len() - PFP_W];
        win_hash = step_hash(win_hash, old, SYM_SEP, pow_w);
        cur_phrase.push(SYM_SEP);
        cur_locs.push(sentinel_loc);
        pos += 1;
        non_zero_run += 1;

        if cur_phrase.len() > PFP_W && non_zero_run >= PFP_W && (win_hash % pfp_mod) == 0 {
            emit_phrase(&cur_phrase, &cur_locs, cur_start);
            let tail_start = cur_phrase.len() - PFP_W;
            cur_start += tail_start as u64;
            cur_phrase.copy_within(tail_start.., 0);
            cur_phrase.truncate(PFP_W);
            cur_locs.copy_within(tail_start.., 0);
            cur_locs.truncate(PFP_W);
        }
    }
    hap_text_starts.push(pos);

    // Close circular text by appending the trailing trigger [SYM_EOF; PFP_W]
    for _ in 0..PFP_W {
        cur_phrase.push(SYM_EOF);
        cur_locs.push(sentinel_loc);
    }
    emit_phrase(&cur_phrase, &cur_locs, cur_start);
    let total_len: u64 = pos;

    drop(dict_map);
    let num_phrases = dict_phrases.len();
    let parse_len = parse_raw.len();
    let dict_bytes: usize = dict_phrases.iter().map(|p| p.len()).sum();
    let unique_phrases = dict_unique.iter().filter(|&&u| u).count();
    eprintln!(
        "[tagalign pfp] Parsed {:.2} Mbp -> {} unique phrases ({:.2} MB dict, {:.1}% locus-unique), {} parse entries ({:.2} MB) in {:.2}s",
        total_len as f64 / 1e6,
        num_phrases,
        dict_bytes as f64 / 1e6,
        100.0 * unique_phrases as f64 / num_phrases.max(1) as f64,
        parse_len,
        (parse_len * 4) as f64 / 1e6,
        t_all.elapsed().as_secs_f64()
    );

    // -------------------------------------------------------------------------
    // Stage 2: Lexicographically sort dictionary phrases -> ranks 1..=num_phrases
    // -------------------------------------------------------------------------
    let t2 = Instant::now();
    let mut order: Vec<u32> = (0..num_phrases as u32).collect();
    order.sort_unstable_by(|&a, &b| dict_phrases[a as usize].cmp(&dict_phrases[b as usize]));

    let mut old_to_rank = vec![0u32; num_phrases];
    let mut sorted_phrases: Vec<Vec<u8>> = Vec::with_capacity(num_phrases);
    let mut rank_canon: Vec<CanonLoc> = Vec::with_capacity(num_phrases + 1);
    let mut rank_unique: Vec<bool> = Vec::with_capacity(num_phrases + 1);
    rank_canon.push(sentinel_loc);
    rank_unique.push(false);
    for (new_idx, &old_id) in order.iter().enumerate() {
        let oid = old_id as usize;
        old_to_rank[oid] = (new_idx + 1) as u32;
        sorted_phrases.push(std::mem::take(&mut dict_phrases[oid]));
        rank_canon.push(dict_canon[oid]);
        rank_unique.push(dict_unique[oid]);
    }
    drop(dict_phrases);
    drop(dict_canon);
    drop(dict_unique);
    drop(order);

    let mut parse: Vec<u32> = Vec::with_capacity(parse_len + 1);
    for &raw_id in &parse_raw {
        parse.push(old_to_rank[raw_id as usize]);
    }
    parse.push(0);
    drop(parse_raw);
    drop(old_to_rank);

    // -------------------------------------------------------------------------
    // Stage 3: Build SA_P on the parse, construct Inverted Lists IL[rank],
    //          and record `isa_p_next[occ]` for exact tie-group merging!
    // -------------------------------------------------------------------------
    let sa_p = build_sa_u32(&parse, num_phrases + 1);

    let mut il_counts = vec![0u32; num_phrases + 1];
    for &r in &parse[..parse_len] {
        il_counts[r as usize] += 1;
    }
    let mut il_offsets = vec![0u32; num_phrases + 2];
    let mut acc = 0u32;
    for r in 1..=num_phrases {
        il_offsets[r] = acc;
        acc += il_counts[r];
    }
    il_offsets[num_phrases + 1] = acc;
    drop(il_counts);

    let mut il_cursor = il_offsets.clone();
    let mut il_data = vec![0u32; parse_len];
    let mut isa_p_next = vec![0u32; parse_len];

    for (sa_rank, &next_occ_u32) in sa_p[1..].iter().enumerate() {
        let next_occ = next_occ_u32 as usize;
        let prev_occ = if next_occ == 0 {
            parse_len - 1
        } else {
            next_occ - 1
        };
        let r = parse[prev_occ] as usize;
        let dst = il_cursor[r] as usize;
        il_data[dst] = prev_occ as u32;
        il_cursor[r] += 1;
        isa_p_next[prev_occ] = sa_rank as u32;
    }
    drop(sa_p);
    drop(il_cursor);
    eprintln!(
        "[tagalign pfp] Built SA_P + inverted lists in {:.2}s",
        t2.elapsed().as_secs_f64()
    );

    // Precompute BWT char at offset 0 (from preceding phrase's `len - W - 1`) and phrase lengths
    let mut phrase_bwt_at_zero = vec![0u8; num_phrases + 1];
    let mut phrase_lens = vec![0u32; num_phrases + 1];
    for r in 1..=num_phrases {
        let p = &sorted_phrases[r - 1];
        phrase_lens[r] = p.len() as u32;
        phrase_bwt_at_zero[r] = p[p.len() - PFP_W - 1];
    }

    // -------------------------------------------------------------------------
    // Stage 4: Concatenate dictionary shifted by +1 (1..=7) separated by DICT_DELIM_ENC (8),
    //          terminated by strictly unique 0 sentinel for SA-IS, then build SA_D & u16 LCP_D.
    // -------------------------------------------------------------------------
    const DICT_DELIM_ENC: u8 = DICT_DELIM + 1; // 8 (strictly > all shifted symbols 1..=7)
    let t4 = Instant::now();
    let mut dict_concat = Vec::with_capacity(dict_bytes + num_phrases + 1);
    let mut dict_phrase_starts = Vec::with_capacity(num_phrases + 1);
    dict_phrase_starts.push(0u32);
    for r in 1..=num_phrases {
        dict_phrase_starts.push(dict_concat.len() as u32);
        for &b in &sorted_phrases[r - 1] {
            dict_concat.push(b + 1);
        }
        dict_concat.push(DICT_DELIM_ENC);
    }
    dict_concat.push(0); // strictly unique 0 sentinel for SA-IS!
    drop(sorted_phrases);

    let dn = dict_concat.len();
    let sa_d = build_sa_u8(&dict_concat, (DICT_DELIM_ENC as usize) + 1);

    let mut isa_d = vec![0u32; dn];
    for (i, &s) in sa_d.iter().enumerate() {
        isa_d[s as usize] = i as u32;
    }
    let mut lcp_d = vec![0u16; dn];
    let mut h_lcp = 0usize;
    for i in 0..dn {
        let rank = isa_d[i] as usize;
        if rank > 0 {
            let j = sa_d[rank - 1] as usize;
            while i + h_lcp < dn
                && j + h_lcp < dn
                && dict_concat[i + h_lcp] == dict_concat[j + h_lcp]
            {
                h_lcp += 1;
            }
            lcp_d[rank] = h_lcp.min(u16::MAX as usize) as u16;
            h_lcp = h_lcp.saturating_sub(1);
        } else {
            h_lcp = 0;
        }
    }
    drop(isa_d);
    eprintln!(
        "[tagalign pfp] Built SA_D + u16 LCP_D ({:.2} MB dict) in {:.2}s",
        dn as f64 / 1e6,
        t4.elapsed().as_secs_f64()
    );

    // -------------------------------------------------------------------------
    // Stage 5: Stream exact Sampled Move-TAG runs & k-mer BWT intervals!
    // -------------------------------------------------------------------------
    let t5 = Instant::now();
    let mut c_arr = [0u64; ALPHABET_SIZE];
    let mut csum = 0u64;
    for sym in 0..ALPHABET_SIZE {
        c_arr[sym] = csum;
        csum += counts[sym];
    }
    debug_assert_eq!(csum, total_len);
    let mut occ_counts = [0u64; ALPHABET_SIZE];

    let kmer_table_len = 1usize << (2 * kmer_k);
    let mut kmer_bwt_lo = vec![u64::MAX; kmer_table_len];
    let mut kmer_bwt_hi = vec![0u64; kmer_table_len];

    let mut raw_runs: Vec<PfpRawRun> = Vec::with_capacity(graph.node_seqs.len());
    let mut cur_bwt_pos: u64 = 0;

    #[inline(always)]
    fn push_bwt(
        raw_runs: &mut Vec<PfpRawRun>,
        c_arr: &[u64; ALPHABET_SIZE],
        occ_counts: &mut [u64; ALPHABET_SIZE],
        cur_bwt_pos: &mut u64,
        ch: u8,
        pan_tag: u32,
        strand: u8,
        mut count: u64,
    ) {
        while count > 0 {
            let chunk = count.min(MAX_RUN_LEN);
            let lf_start = c_arr[ch as usize] + occ_counts[ch as usize];
            let can_merge = if let Some(last) = raw_runs.last_mut() {
                last.ch == ch
                    && last.pan_tag == pan_tag
                    && last.strand == strand
                    && (last.len as u64) + chunk <= MAX_RUN_LEN
            } else {
                false
            };
            if can_merge {
                raw_runs.last_mut().unwrap().len += chunk as u16;
            } else {
                raw_runs.push(PfpRawRun {
                    lf_start,
                    pan_tag,
                    len: chunk as u16,
                    ch,
                    strand,
                });
            }
            occ_counts[ch as usize] += chunk;
            *cur_bwt_pos += chunk;
            count -= chunk;
        }
    }

    // O(1) 64-byte block rank table for `decode_dict_pos` (~20 MB on 333 MB dict -> eliminates 333M binary searches!)
    let num_dblocks = (dn + 63) >> 6;
    let mut dict_blk_rank = vec![1u32; num_dblocks];
    let mut cur_r = 1usize;
    for blk in 0..num_dblocks {
        let bpos = blk << 6;
        while cur_r < num_phrases && (dict_phrase_starts[cur_r + 1] as usize) <= bpos {
            cur_r += 1;
        }
        dict_blk_rank[blk] = cur_r as u32;
    }

    let resolve_occ_sampled = |occ: u32, off: u32| -> (u32, u8) {
        let h_u16 = unsafe { *occ_hap.get_unchecked(occ as usize) };
        if h_u16 != u16::MAX {
            let loc = CanonLoc {
                hap_id: h_u16,
                step: unsafe { *occ_step.get_unchecked(occ as usize) },
                off_in_node: unsafe { *occ_off.get_unchecked(occ as usize) } as u32,
            };
            return resolve_from_loc(graph, loc, off, sample_rate);
        }
        let tpos = special_occ_tpos[&occ] + off as u64;
        if tpos < PFP_W as u64 || tpos >= total_len {
            return (NO_TAG, 0);
        }
        let h = hap_text_starts
            .partition_point(|&s| s <= tpos)
            .saturating_sub(1);
        let local = (tpos - hap_text_starts[h]) as u32;
        let hlen = graph.hap_len(h);
        if local >= hlen {
            return (NO_TAG, 0);
        }
        match graph.hap_pos_to_sampled_tag(h, local, sample_rate) {
            Some((ptag, st)) => (ptag, st),
            None => (NO_TAG, 0),
        }
    };

    let dict_kmer_code = |dpos: usize| -> Option<usize> {
        if dpos + kmer_k > dn {
            return None;
        }
        let mut code = 0usize;
        for d in 0..kmer_k {
            // Shifted symbols: A=3, C=4, G=5, T=6
            let sym = unsafe { *dict_concat.get_unchecked(dpos + d) };
            if (3..=6).contains(&sym) {
                code = (code << 2) | ((sym - 3) as usize);
            } else {
                return None;
            }
        }
        Some(code)
    };

    // O(1) decode of dict_concat position -> Some((phrase_rank 1..=num_phrases, off, slen)) ONLY for proper suffixes (slen > W)
    let decode_dict_pos = |dpos: usize| -> Option<(usize, usize, usize)> {
        if dpos + 1 >= dn || unsafe { *dict_concat.get_unchecked(dpos) } == DICT_DELIM_ENC {
            return None;
        }
        let mut rank = unsafe { *dict_blk_rank.get_unchecked(dpos >> 6) } as usize;
        while rank < num_phrases
            && (unsafe { *dict_phrase_starts.get_unchecked(rank + 1) } as usize) <= dpos
        {
            rank += 1;
        }
        let pstart = unsafe { *dict_phrase_starts.get_unchecked(rank) } as usize;
        let plen = unsafe { *phrase_lens.get_unchecked(rank) } as usize;
        let off = dpos - pstart;
        if off >= plen {
            return None;
        }
        let slen = plen - off;
        if slen <= PFP_W {
            return None;
        }
        Some((rank, off, slen))
    };

    // Reusable scratch for co-lexicographic tie groups: (sa_p_next_rank, ch, ptag, strand)
    let mut tie_items: Vec<(u32, u8, u32, u8)> = Vec::with_capacity(256);
    let mut group_ranks_offs: Vec<(usize, usize, usize)> = Vec::with_capacity(16);

    let mut i = 0usize;
    while i < dn {
        let dpos = sa_d[i] as usize;
        let Some((rank0, off0, slen0)) = decode_dict_pos(dpos) else {
            i += 1;
            continue;
        };

        // Find end of contiguous co-lexicographic tie group sharing exact proper suffix `dict_concat[dpos..dpos+slen0]`
        let mut j = i + 1;
        group_ranks_offs.clear();
        group_ranks_offs.push((rank0, off0, dpos));
        while j < dn {
            if lcp_d[j] < u16::MAX && (lcp_d[j] as usize) < slen0 {
                break;
            }
            let dpos_j = sa_d[j] as usize;
            let Some((rj, offj, slenj)) = decode_dict_pos(dpos_j) else {
                break;
            };
            if slenj != slen0 {
                break;
            }
            if lcp_d[j] == u16::MAX
                && !(dpos + slen0 <= dn
                    && dpos_j + slen0 <= dn
                    && dict_concat[dpos..dpos + slen0] == dict_concat[dpos_j..dpos_j + slen0])
            {
                break;
            }
            group_ranks_offs.push((rj, offj, dpos_j));
            j += 1;
        }

        let bwt_group_start = cur_bwt_pos;

        if group_ranks_offs.len() == 1 {
            // Fast path (~95%+ of suffixes!): single phrase -> IL[rank0] is ALREADY in exact SA_P order!
            let il_lo = il_offsets[rank0] as usize;
            let il_hi = il_offsets[rank0 + 1] as usize;
            let cnt = (il_hi - il_lo) as u64;
            let is_uniq = unsafe { *rank_unique.get_unchecked(rank0) };

            if off0 > 0 {
                let ch = unsafe { *dict_concat.get_unchecked(dpos - 1) } - 1;
                if is_uniq {
                    // ULTRA-FAST BULK PATH: resolve tag ONCE in ~1.5 hops and emit all `cnt` copies in O(1)!
                    let (ptag, strand) =
                        resolve_from_loc(graph, rank_canon[rank0], off0 as u32, sample_rate);
                    push_bwt(
                        &mut raw_runs,
                        &c_arr,
                        &mut occ_counts,
                        &mut cur_bwt_pos,
                        ch,
                        ptag,
                        strand,
                        cnt,
                    );
                } else {
                    for &occ in &il_data[il_lo..il_hi] {
                        let (ptag, strand) = resolve_occ_sampled(occ, off0 as u32);
                        push_bwt(
                            &mut raw_runs,
                            &c_arr,
                            &mut occ_counts,
                            &mut cur_bwt_pos,
                            ch,
                            ptag,
                            strand,
                            1,
                        );
                    }
                }
            } else if is_uniq {
                // off0 == 0, locus-unique: tag is identical across all occurrences!
                let (ptag, strand) = resolve_from_loc(graph, rank_canon[rank0], 0, sample_rate);
                for &occ in &il_data[il_lo..il_hi] {
                    let prev_occ = if occ == 0 {
                        parse_len - 1
                    } else {
                        occ as usize - 1
                    };
                    let prev_rank = unsafe { *parse.get_unchecked(prev_occ) } as usize;
                    let ch = unsafe { *phrase_bwt_at_zero.get_unchecked(prev_rank) };
                    push_bwt(
                        &mut raw_runs,
                        &c_arr,
                        &mut occ_counts,
                        &mut cur_bwt_pos,
                        ch,
                        ptag,
                        strand,
                        1,
                    );
                }
            } else {
                for &occ in &il_data[il_lo..il_hi] {
                    let prev_occ = if occ == 0 {
                        parse_len - 1
                    } else {
                        occ as usize - 1
                    };
                    let prev_rank = unsafe { *parse.get_unchecked(prev_occ) } as usize;
                    let ch = unsafe { *phrase_bwt_at_zero.get_unchecked(prev_rank) };
                    let (ptag, strand) = resolve_occ_sampled(occ, 0);
                    push_bwt(
                        &mut raw_runs,
                        &c_arr,
                        &mut occ_counts,
                        &mut cur_bwt_pos,
                        ch,
                        ptag,
                        strand,
                        1,
                    );
                }
            }
        } else {
            // Co-lexicographic tie across multiple phrases: merge their IL entries by `isa_p_next[occ]`!
            tie_items.clear();
            for &(rk, ok, dp) in &group_ranks_offs {
                let il_lo = il_offsets[rk] as usize;
                let il_hi = il_offsets[rk + 1] as usize;
                let is_uniq = unsafe { *rank_unique.get_unchecked(rk) };
                let uniq_tag = if is_uniq {
                    resolve_from_loc(graph, rank_canon[rk], ok as u32, sample_rate)
                } else {
                    (NO_TAG, 0)
                };
                if ok > 0 {
                    let ch = unsafe { *dict_concat.get_unchecked(dp - 1) } - 1;
                    if is_uniq {
                        for &occ in &il_data[il_lo..il_hi] {
                            tie_items.push((
                                unsafe { *isa_p_next.get_unchecked(occ as usize) },
                                ch,
                                uniq_tag.0,
                                uniq_tag.1,
                            ));
                        }
                    } else {
                        for &occ in &il_data[il_lo..il_hi] {
                            let (ptag, strand) = resolve_occ_sampled(occ, ok as u32);
                            tie_items.push((
                                unsafe { *isa_p_next.get_unchecked(occ as usize) },
                                ch,
                                ptag,
                                strand,
                            ));
                        }
                    }
                } else if is_uniq {
                    for &occ in &il_data[il_lo..il_hi] {
                        let prev_occ = if occ == 0 {
                            parse_len - 1
                        } else {
                            occ as usize - 1
                        };
                        let ch = unsafe {
                            *phrase_bwt_at_zero
                                .get_unchecked(*parse.get_unchecked(prev_occ) as usize)
                        };
                        tie_items.push((
                            unsafe { *isa_p_next.get_unchecked(occ as usize) },
                            ch,
                            uniq_tag.0,
                            uniq_tag.1,
                        ));
                    }
                } else {
                    for &occ in &il_data[il_lo..il_hi] {
                        let prev_occ = if occ == 0 {
                            parse_len - 1
                        } else {
                            occ as usize - 1
                        };
                        let ch = unsafe {
                            *phrase_bwt_at_zero
                                .get_unchecked(*parse.get_unchecked(prev_occ) as usize)
                        };
                        let (ptag, strand) = resolve_occ_sampled(occ, 0);
                        tie_items.push((
                            unsafe { *isa_p_next.get_unchecked(occ as usize) },
                            ch,
                            ptag,
                            strand,
                        ));
                    }
                }
            }
            tie_items.sort_unstable_by_key(|&(sa_rk, _, _, _)| sa_rk);
            for &(_, ch, ptag, strand) in &tie_items {
                push_bwt(
                    &mut raw_runs,
                    &c_arr,
                    &mut occ_counts,
                    &mut cur_bwt_pos,
                    ch,
                    ptag,
                    strand,
                    1,
                );
            }
        }

        // Update k-mer BWT range in O(1) for the entire emitted BWT block `[bwt_group_start..cur_bwt_pos)`!
        if cur_bwt_pos > bwt_group_start {
            if let Some(code) = dict_kmer_code(dpos) {
                if kmer_bwt_lo[code] == u64::MAX {
                    kmer_bwt_lo[code] = bwt_group_start;
                }
                kmer_bwt_hi[code] = cur_bwt_pos - 1;
            }
        }

        i = j;
    }

    assert_eq!(
        cur_bwt_pos, total_len,
        "PFP emitted {} BWT positions, expected {}",
        cur_bwt_pos, total_len
    );
    eprintln!(
        "[tagalign pfp] Streamed {} Sampled Move-TAG raw runs ({:.2} avg run) in {:.2}s (PFP total {:.2}s)",
        raw_runs.len(),
        total_len as f64 / raw_runs.len().max(1) as f64,
        t5.elapsed().as_secs_f64(),
        t_all.elapsed().as_secs_f64()
    );

    PfpOutput {
        total_len,
        raw_runs,
        kmer_bwt_lo,
        kmer_bwt_hi,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::index::TagIndex;
    use std::fs::File;
    use std::io::Write;

    #[test]
    fn test_pfp_exact_equivalence_vs_sais() {
        // Synthetic 4-haplotype pangenome with SNPs, indels, repeats, AND a reverse-oriented node!
        let gfa_str = "\
H\tVN:Z:1.1
S\t1\tACGTACGTACGTTTTAAACCCGGGATTCGGAATTCCGGTTAACCGGAATTCCGGTTAACCGGTTAACCGGAATTCCGG
S\t2\tACTGACTGACTGACTGACTG
S\t3\tACTGGCTGACTGACTGACTG
S\t4\tTTGGCCAACCGGTTAACCGGAATTCCGGTTAACCGGAAAACCCCGGGGTTTTACGTACGTACGTACGTAAAACCCCGG
S\t5\tGGAATTCCGGTTAACCGGAATTCCGGTTAACCGGAATTCCGGTTAACCGGAATTCCGG
S\t6\tGGAATTCCGGTTAACCGGAATTCCGG
S\t7\tCGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACG
W\tREF\t0\tchr1\t0\t276\t>1>2>4>5>7
W\tHAP1\t1\tchr1\t0\t276\t>1>3>4>5>7
W\tHAP2\t2\tchr1\t0\t244\t>1>2<4>6>7
W\tHAP3\t3\tchr1\t0\t244\t>1>3>4>6>7
";
        let tmp = std::env::temp_dir().join("tagalign_pfp_equiv.gfa");
        {
            let mut f = File::create(&tmp).unwrap();
            f.write_all(gfa_str.as_bytes()).unwrap();
        }
        let g1 = PangenomeGraph::from_gfa(&tmp, "REF", None).unwrap();
        let g2 = PangenomeGraph::from_gfa(&tmp, "REF", None).unwrap();

        let idx_sais = TagIndex::build_sais(g1);
        let idx_pfp = TagIndex::build_pfp_with_mod(g2, 17); // smaller mod on tiny test text so many phrases form!

        // Exhaustively verify EVERY 15-mer, 22-mer, and 35-mer across all 4 haplotypes
        // (including SNPs, deletion junctions, repeats, and reverse-oriented node `<4`)!
        let query_idx = |idx: &TagIndex, q: &[u8]| -> Vec<(u32, u8)> {
            let tail = &q[q.len() - idx.kmer_k..];
            let mut code = 0usize;
            for &b in tail {
                code = (code << 2) | ((b - 2) as usize);
            }
            let mut iv = idx.kmer_table[code];
            if iv.is_empty() {
                return Vec::new();
            }
            for &b in q[..q.len() - idx.kmer_k].iter().rev() {
                match idx.backward_step(iv, b) {
                    Some(next) => iv = next,
                    None => return Vec::new(),
                }
            }
            let mut out = Vec::new();
            idx.collect_tags(iv, 32, &mut out);
            out.sort_unstable();
            out
        };

        let mut checked = 0usize;
        for h in 0..idx_sais.graph.num_haps() {
            let mut hseq = Vec::new();
            idx_sais.graph.append_haplotype_encoded(h, &mut hseq);
            for &qlen in &[15usize, 22, 35] {
                for start in 0..=hseq.len().saturating_sub(qlen) {
                    let q = &hseq[start..start + qlen];
                    let res_sais = query_idx(&idx_sais, q);
                    let res_pfp = query_idx(&idx_pfp, q);
                    assert!(
                        !res_sais.is_empty(),
                        "Substring h={} start={} len={} should exist",
                        h,
                        start,
                        qlen
                    );
                    assert_eq!(
                        res_pfp, res_sais,
                        "Mismatch between PFP and SA-IS at h={} start={} len={}",
                        h, start, qlen
                    );
                    checked += 1;
                }
            }
        }
        assert!(checked > 2500);
        eprintln!(
            "[pfp test] Verified {} exhaustive k-mer queries across all 4 haplotypes: 100% BIT-FOR-BIT EXACT!",
            checked
        );
    }
}
