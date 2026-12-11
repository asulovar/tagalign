//! Leapfrog Stride Seeder (v1.0) with 16-way batched software prefetching,
//! adaptive k-mer prefix jump, fast strand screening + rescue, and adaptive gap densification.

use crate::index::{KmerInterval, TagIndex};

/// An exact pangenome seed anchor resolved via Sampled Move-TAG.
#[derive(Clone, Copy, Debug)]
pub struct Anchor {
    /// Start position on the (strand-oriented) read.
    pub q_pos: u32,
    /// Exact unique pangenome base ID (`node.seq_offset + local_off`).
    pub pan_tag: u32,
    /// Monotonic topological reference coordinate (`node.ref_pos + local_off` or bubble anchor).
    pub ref_pos: u32,
    /// Compact node index.
    pub node_idx: u32,
    /// Representative haplotype carrying this node.
    pub hap_id: u16,
    /// Exact base position on `hap_id`.
    pub hap_pos: u32,
    /// Exact seed match length in bp.
    pub match_len: u16,
    /// Number of distinct pangenome tags in the BWT interval (1 = unique).
    pub multiplicity: u16,
    /// Bit flags: bit 0 = node is on linear reference; bit 1 = node walk strand.
    pub flags: u8,
}

/// Sequencing technology alignment preset (`-x hifi`, `-x ont`, `-x ont-duplex`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Preset {
    Hifi,
    Ont,
    OntDuplex,
}

impl Preset {
    pub fn from_str(s: &str) -> Option<Self> {
        match s.to_ascii_lowercase().as_str() {
            "hifi" | "map-hifi" | "ccs" => Some(Self::Hifi),
            "ont" | "map-ont" | "r10" | "ont-r10" => Some(Self::Ont),
            "ont-duplex" | "duplex" | "r10-duplex" => Some(Self::OntDuplex),
            _ => None,
        }
    }

    pub fn as_str(self) -> &'static str {
        match self {
            Self::Hifi => "hifi",
            Self::Ont => "ont",
            Self::OntDuplex => "ont-duplex",
        }
    }
}

#[derive(Clone, Copy, Debug)]
pub struct SeedParams {
    pub preset: Preset,
    pub stride: usize,
    pub min_seed_len: usize,
    pub max_walk: usize,
    pub max_multi: usize,
    pub densify_gap: usize,
    pub densify_step: usize,
}

impl SeedParams {
    pub fn from_preset(preset: Preset) -> Self {
        match preset {
            Preset::Hifi => Self {
                preset,
                stride: 300,
                min_seed_len: 19,
                max_walk: 52,
                max_multi: 16,
                densify_gap: 1200,
                densify_step: 180,
            },
            Preset::OntDuplex => Self {
                preset,
                stride: 180,
                min_seed_len: 17,
                max_walk: 44,
                max_multi: 8,
                densify_gap: 800,
                densify_step: 120,
            },
            Preset::Ont => Self {
                preset,
                stride: 80,
                min_seed_len: 15,
                max_walk: 36,
                max_multi: 12,
                densify_gap: 350,
                densify_step: 50,
            },
        }
    }
}

impl Default for SeedParams {
    fn default() -> Self {
        Self::from_preset(Preset::Hifi)
    }
}

/// Scratch buffers reused across reads on each worker thread (zero per-read heap churn!).
pub struct SeedScratch {
    pub enc_fwd: Vec<u8>,
    pub enc_rev: Vec<u8>,
    pub probes: Vec<usize>,
    pub anchors_fwd: Vec<Anchor>,
    pub anchors_rev: Vec<Anchor>,
    pub tmp_tags: Vec<(u32, u8)>,
    pub seeded_fwd: bool,
    pub seeded_rev: bool,
}

impl SeedScratch {
    pub fn new() -> Self {
        Self {
            enc_fwd: Vec::with_capacity(32768),
            enc_rev: Vec::with_capacity(32768),
            probes: Vec::with_capacity(512),
            anchors_fwd: Vec::with_capacity(512),
            anchors_rev: Vec::with_capacity(512),
            tmp_tags: Vec::with_capacity(32),
            seeded_fwd: false,
            seeded_rev: false,
        }
    }
}

/// Active probe state for 16-way interleaved Memory-Level Parallelism (MLP).
#[derive(Clone, Copy)]
struct ProbeState {
    cur_pos: usize,
    min_pos: usize,
    match_len: usize,
    iv: KmerInterval,
    active: bool,
}

/// Run 16-way batched, software-prefetched Leapfrog Sampled Move-TAG queries at all `probe_starts`.
pub fn seed_probes_batched(
    idx: &TagIndex,
    enc: &[u8],
    probe_starts: &[usize],
    min_seed_len: usize,
    max_walk: usize,
    max_multi: usize,
    tmp_tags: &mut Vec<(u32, u8)>,
    out_anchors: &mut Vec<Anchor>,
) {
    const BATCH: usize = 16;
    let kmer_k = idx.kmer_k;
    let extra_steps = max_walk.saturating_sub(kmer_k);
    let n = enc.len();

    let mut chunk_start = 0usize;
    while chunk_start < probe_starts.len() {
        let chunk_end = (chunk_start + BATCH).min(probe_starts.len());
        let bsize = chunk_end - chunk_start;

        let mut codes = [usize::MAX; BATCH];
        // Step 0: compute kmer_k codes and prefetch kmer_table entries
        for b in 0..bsize {
            let p = probe_starts[chunk_start + b];
            if p + kmer_k > n {
                continue;
            }
            let mut code = 0usize;
            let mut ok = true;
            for d in 0..kmer_k {
                let sym = unsafe { *enc.get_unchecked(p + d) };
                if (2..=5).contains(&sym) {
                    code = (code << 2) | ((sym - 2) as usize);
                } else {
                    ok = false;
                    break;
                }
            }
            if ok {
                codes[b] = code;
                #[cfg(target_arch = "x86_64")]
                unsafe {
                    let ptr = idx.kmer_table.as_ptr().add(code) as *const i8;
                    core::arch::x86_64::_mm_prefetch(ptr, core::arch::x86_64::_MM_HINT_T0);
                }
            }
        }

        // Step 1: initialize ProbeStates from kmer_table and prefetch initial MoveTagRows
        let mut states = [ProbeState {
            cur_pos: 0,
            min_pos: 0,
            match_len: 0,
            iv: KmerInterval::EMPTY,
            active: false,
        }; BATCH];
        let mut num_active = 0usize;

        for b in 0..bsize {
            let code = codes[b];
            if code == usize::MAX {
                continue;
            }
            let iv = unsafe { *idx.kmer_table.get_unchecked(code) };
            if iv.is_empty() {
                continue;
            }
            let p = probe_starts[chunk_start + b];
            states[b] = ProbeState {
                cur_pos: p,
                min_pos: p.saturating_sub(extra_steps),
                match_len: kmer_k,
                iv,
                active: true,
            };
            idx.prefetch_row(iv.lo_run);
            if iv.hi_run != iv.lo_run {
                idx.prefetch_row(iv.hi_run);
            }
            num_active += 1;
        }

        // Step 2: lockstep backward Move-TAG walk across all 16 active probes
        while num_active > 0 {
            for b in 0..bsize {
                if !states[b].active {
                    continue;
                }
                let st = &mut states[b];

                // Ride-the-Walk Sampled Tag (ZERO unprefetched locate_tag calls!):
                // Once match_len >= min_seed_len and interval is in a single run, the moment the
                // backward walk steps onto a forward-oriented sampled tag (`pan_tag != NO_TAG && strand == 0`),
                // we have an EXACT unique pangenome locus with 0 extra DRAM misses!
                if st.match_len >= min_seed_len && st.iv.lo_run == st.iv.hi_run {
                    let row = unsafe { *idx.rows.get_unchecked(st.iv.lo_run as usize) };
                    if row.pan_tag != crate::index::NO_TAG {
                        if row.strand == 0 {
                            emit_anchor(
                                idx,
                                st.cur_pos as u32,
                                row.pan_tag,
                                0,
                                st.match_len as u16,
                                1,
                                out_anchors,
                            );
                        }
                        st.active = false;
                        num_active -= 1;
                        continue;
                    }
                }

                // Reached walk limit or read start?
                // If we are on a single unsampled run and have read room left, allow up to 15 extra
                // prefetched Ride-the-Walk steps to hit a sampled tag with ZERO unprefetched locate_tag calls!
                let soft_done = st.cur_pos == 0
                    || (st.cur_pos <= st.min_pos
                        && (st.iv.lo_run != st.iv.hi_run
                            || st.cur_pos <= st.min_pos.saturating_sub(15)));
                if soft_done {
                    if st.match_len >= min_seed_len {
                        if st.iv.lo_run == st.iv.hi_run {
                            if let Some((ptag, tstrand)) = idx.unique_tag(st.iv) {
                                if tstrand == 0 {
                                    emit_anchor(idx, st.cur_pos as u32, ptag, 0, st.match_len as u16, 1, out_anchors);
                                }
                            } else if idx.collect_tags(st.iv, max_multi, tmp_tags) {
                                tmp_tags.retain(|&(_, ts)| ts == 0);
                                let mult = tmp_tags.len() as u16;
                                if mult > 0 {
                                    for &(ptag, _) in tmp_tags.iter() {
                                        emit_anchor(idx, st.cur_pos as u32, ptag, 0, st.match_len as u16, mult, out_anchors);
                                    }
                                }
                            }
                        } else if idx.collect_tags(st.iv, max_multi, tmp_tags) {
                            tmp_tags.retain(|&(_, ts)| ts == 0);
                            let mult = tmp_tags.len() as u16;
                            if mult > 0 {
                                for &(ptag, _) in tmp_tags.iter() {
                                    emit_anchor(
                                        idx,
                                        st.cur_pos as u32,
                                        ptag,
                                        0,
                                        st.match_len as u16,
                                        mult,
                                        out_anchors,
                                    );
                                }
                            }
                        }
                    }
                    st.active = false;
                    num_active -= 1;
                    continue;
                }

                // Advance one backward Move step
                let next_sym = unsafe { *enc.get_unchecked(st.cur_pos - 1) };
                match idx.backward_step(st.iv, next_sym) {
                    Some(next_iv) => {
                        st.cur_pos -= 1;
                        st.match_len += 1;
                        st.iv = next_iv;
                        idx.prefetch_row(next_iv.lo_run);
                        if next_iv.hi_run != next_iv.lo_run {
                            idx.prefetch_row(next_iv.hi_run);
                        }
                    }
                    None => {
                        if st.match_len >= min_seed_len
                            && idx.collect_tags(st.iv, max_multi, tmp_tags)
                        {
                            tmp_tags.retain(|&(_, ts)| ts == 0);
                            let mult = tmp_tags.len() as u16;
                            if mult > 0 {
                                for &(ptag, _) in tmp_tags.iter() {
                                    emit_anchor(
                                        idx,
                                        st.cur_pos as u32,
                                        ptag,
                                        0,
                                        st.match_len as u16,
                                        mult,
                                        out_anchors,
                                    );
                                }
                            }
                        }
                        st.active = false;
                        num_active -= 1;
                    }
                }
            }
        }

        chunk_start = chunk_end;
    }
}

#[inline(always)]
fn emit_anchor(
    idx: &TagIndex,
    q_pos: u32,
    pan_tag: u32,
    tag_strand: u8,
    match_len: u16,
    multiplicity: u16,
    out: &mut Vec<Anchor>,
) {
    let (node_idx, node_off) = idx.graph.decode_pan_tag(pan_tag);
    let meta = unsafe { *idx.graph.nodes.get_unchecked(node_idx as usize) };
    let is_ref = (meta.flags & 1) != 0;
    let ref_pos = if is_ref {
        meta.ref_pos + node_off
    } else {
        meta.ref_pos
    };
    let hap_pos = if tag_strand == 0 {
        meta.rep_hap_pos + node_off
    } else {
        meta.rep_hap_pos + meta.len.saturating_sub(1 + node_off)
    };
    let flags = (is_ref as u8) | ((tag_strand & 1) << 1);
    out.push(Anchor {
        q_pos,
        pan_tag,
        ref_pos,
        node_idx,
        hap_id: meta.rep_hap,
        hap_pos,
        match_len,
        multiplicity,
        flags,
    });
}

/// Build the full Leapfrog probe list for a read of length `qlen`.
fn build_full_probes(qlen: usize, kmer_k: usize, stride: usize, probes: &mut Vec<usize>) {
    probes.clear();
    let mut p = 45usize;
    while p + kmer_k <= qlen {
        probes.push(p);
        p += stride;
    }
    if qlen > kmer_k + 25 {
        probes.push(25);
        probes.push(qlen - kmer_k);
    }
}

/// Smart two-stage Leapfrog seeding for a HiFi read.
pub fn seed_read(
    idx: &TagIndex,
    seq_ascii: &[u8],
    params: &SeedParams,
    scratch: &mut SeedScratch,
) {
    let qlen = seq_ascii.len();
    let kmer_k = idx.kmer_k;
    scratch.anchors_fwd.clear();
    scratch.anchors_rev.clear();
    scratch.seeded_fwd = false;
    scratch.seeded_rev = false;
    if qlen < params.min_seed_len + 2 {
        return;
    }

    crate::dna::encode_seq_into(seq_ascii, &mut scratch.enc_fwd);
    crate::dna::revcomp_encoded_into(&scratch.enc_fwd, &mut scratch.enc_rev);

    // Stage 1: Fast strand screen (denser for ONT simplex to handle higher indel/homopolymer noise)
    scratch.probes.clear();
    let screen_count = match params.preset {
        Preset::Hifi => 8usize,
        Preset::OntDuplex => 12usize,
        Preset::Ont => 24usize,
    };
    let span = qlen.saturating_sub(kmer_k + 40);
    if span > 0 {
        for i in 0..screen_count {
            let p = 30 + (span * i) / screen_count.max(1);
            if p + kmer_k <= qlen {
                scratch.probes.push(p);
            }
        }
    }

    seed_probes_batched(
        idx,
        &scratch.enc_fwd,
        &scratch.probes,
        params.min_seed_len,
        params.max_walk,
        params.max_multi,
        &mut scratch.tmp_tags,
        &mut scratch.anchors_fwd,
    );
    seed_probes_batched(
        idx,
        &scratch.enc_rev,
        &scratch.probes,
        params.min_seed_len,
        params.max_walk,
        params.max_multi,
        &mut scratch.tmp_tags,
        &mut scratch.anchors_rev,
    );

    let fwd_uniq = scratch.anchors_fwd.iter().filter(|a| a.multiplicity == 1).count();
    let rev_uniq = scratch.anchors_rev.iter().filter(|a| a.multiplicity == 1).count();
    let fwd_tot = scratch.anchors_fwd.len();
    let rev_tot = scratch.anchors_rev.len();

    let run_fwd = fwd_uniq + 2 >= rev_uniq || fwd_tot >= rev_tot || rev_uniq < 4;
    let run_rev = rev_uniq + 2 >= fwd_uniq || rev_tot >= fwd_tot || fwd_uniq < 4;

    build_full_probes(qlen, kmer_k, params.stride, &mut scratch.probes);

    if run_fwd {
        scratch.anchors_fwd.clear();
        seed_probes_batched(
            idx,
            &scratch.enc_fwd,
            &scratch.probes,
            params.min_seed_len,
            params.max_walk,
            params.max_multi,
            &mut scratch.tmp_tags,
            &mut scratch.anchors_fwd,
        );
        densify_if_sparse(
            idx,
            &scratch.enc_fwd,
            params,
            &mut scratch.probes,
            &mut scratch.tmp_tags,
            &mut scratch.anchors_fwd,
        );
        scratch.seeded_fwd = true;
    } else {
        scratch.anchors_fwd.clear();
    }

    if run_rev {
        scratch.anchors_rev.clear();
        seed_probes_batched(
            idx,
            &scratch.enc_rev,
            &scratch.probes,
            params.min_seed_len,
            params.max_walk,
            params.max_multi,
            &mut scratch.tmp_tags,
            &mut scratch.anchors_rev,
        );
        densify_if_sparse(
            idx,
            &scratch.enc_rev,
            params,
            &mut scratch.probes,
            &mut scratch.tmp_tags,
            &mut scratch.anchors_rev,
        );
        scratch.seeded_rev = true;
    } else {
        scratch.anchors_rev.clear();
    }
}

/// Rescue-seed the unseeded opposite strand if the initial primary chain looks weak or truncated!
pub fn rescue_other_strand(
    idx: &TagIndex,
    params: &SeedParams,
    scratch: &mut SeedScratch,
) -> bool {
    let qlen = scratch.enc_fwd.len();
    let kmer_k = idx.kmer_k;
    if !scratch.seeded_fwd {
        build_full_probes(qlen, kmer_k, params.stride, &mut scratch.probes);
        scratch.anchors_fwd.clear();
        seed_probes_batched(
            idx,
            &scratch.enc_fwd,
            &scratch.probes,
            params.min_seed_len,
            72,
            params.max_multi * 2,
            &mut scratch.tmp_tags,
            &mut scratch.anchors_fwd,
        );
        densify_if_sparse(
            idx,
            &scratch.enc_fwd,
            params,
            &mut scratch.probes,
            &mut scratch.tmp_tags,
            &mut scratch.anchors_fwd,
        );
        scratch.seeded_fwd = true;
        return true;
    }
    if !scratch.seeded_rev {
        build_full_probes(qlen, kmer_k, params.stride, &mut scratch.probes);
        scratch.anchors_rev.clear();
        seed_probes_batched(
            idx,
            &scratch.enc_rev,
            &scratch.probes,
            params.min_seed_len,
            72,
            params.max_multi * 2,
            &mut scratch.tmp_tags,
            &mut scratch.anchors_rev,
        );
        densify_if_sparse(
            idx,
            &scratch.enc_rev,
            params,
            &mut scratch.probes,
            &mut scratch.tmp_tags,
            &mut scratch.anchors_rev,
        );
        scratch.seeded_rev = true;
        return true;
    }
    false
}

/// Adaptive local densification: if any gap > `params.densify_gap` lacks anchors, probe densely inside that gap ONLY!
fn densify_if_sparse(
    idx: &TagIndex,
    enc: &[u8],
    params: &SeedParams,
    probes: &mut Vec<usize>,
    tmp_tags: &mut Vec<(u32, u8)>,
    anchors: &mut Vec<Anchor>,
) {
    let qlen = enc.len();
    let kmer_k = idx.kmer_k;
    let gap_thresh = params.densify_gap;
    let step = params.densify_step.max(20);
    if qlen < gap_thresh + 200 {
        return;
    }
    let mut q_hits: Vec<usize> = anchors.iter().map(|a| a.q_pos as usize).collect();
    q_hits.sort_unstable();
    q_hits.dedup();

    probes.clear();
    let mut prev = 0usize;
    for &qh in &q_hits {
        if qh > prev + gap_thresh {
            let mut p = (prev + step).max(40);
            while p + kmer_k < qh && p + kmer_k <= qlen {
                probes.push(p);
                p += step;
            }
        }
        prev = qh;
    }
    if qlen > prev + gap_thresh {
        let mut p = (prev + step).max(40);
        while p + kmer_k <= qlen {
            probes.push(p);
            p += step;
        }
    }

    if !probes.is_empty() {
        seed_probes_batched(
            idx,
            enc,
            probes,
            params.min_seed_len,
            84, // deeper walk to escape segmental duplications/repeats
            params.max_multi * 2,
            tmp_tags,
            anchors,
        );
    }
}
