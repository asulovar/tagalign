//! GFA pangenome parser with logical-haplotype grouping (handling multi-contig HPRC walks),
//! topological node ordering, 512-haplotype bitmasks (covering HPRC Release 2), and exact reference projection.

use crate::index::PodBuf;
use bytemuck::{Pod, Zeroable};
use rayon::prelude::*;
use std::collections::HashMap;
use std::fs::File;
use std::io::{self, BufRead, BufReader};
use std::path::Path;

/// Number of `u64` words in each node's haplotype membership bitmask (8 * 64 = 512 haplotypes).
pub const MAX_HAP_MASK_WORDS: usize = 8;
/// Maximum number of logical haplotypes supported per index (covers HPRC Release 2's 464 haplotypes).
pub const MAX_SUPPORTED_HAPS: usize = MAX_HAP_MASK_WORDS * 64;
/// Sentinel entry inside `hap_walk_data` marking a discontiguous fragment break between two `W` records
/// of the same logical haplotype (`sample#hap`). Emits `SYM_SEP` in both PFP and SA-IS BWT streams and
/// occupies 1 virtual separator coordinate in `hap_offset_data` so offsets remain strictly monotonic.
pub const FRAG_BREAK_STEP: u32 = u32::MAX;

/// Source contig metadata for one contiguous walk fragment within a logical haplotype.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct FragMeta {
    /// Full GFA walk contig identifier (`sample#hap#seq_id` or `P` path name).
    pub contig_name: String,
    /// Original 0-based `seq_start` from GFA `W` column 5 (0 if `*` or `P` line).
    pub seq_start: u32,
    /// Start coordinate of this fragment in the logical haplotype's flattened `hap_pos` space.
    pub hap_start: u32,
    /// Exclusive end coordinate of this fragment in `hap_pos` space.
    pub hap_end: u32,
    /// True if orientation canonicalization reversed this fragment relative to its input GFA walk.
    pub is_rev: bool,
}

/// Legacy `TAGIDX04` node metadata (128-haplotype bitmask), kept for backwards-compatible loading.
#[repr(C)]
#[derive(Clone, Copy, Debug, Default, Pod, Zeroable)]
pub struct NodeMetaV4 {
    pub seq_offset: u32,
    pub len: u32,
    pub ref_pos: u32,
    pub rep_hap: u16,
    pub flags: u16,
    pub rep_hap_pos: u32,
    pub hap_count: u16,
    pub _pad: u16,
    pub hap_mask: [u64; 2],
}

/// Per-node compact metadata (sorted in topological reference order, 88 bytes, 512-haplotype bitmask).
#[repr(C)]
#[derive(Clone, Copy, Debug, Default, Pod, Zeroable)]
pub struct NodeMeta {
    /// Start offset of this node's sequence in `node_seqs` (also its base `pan_tag`!).
    pub seq_offset: u32,
    /// Sequence length in bases.
    pub len: u32,
    /// Projected linear reference coordinate (exact if `is_ref == 1`, interpolated anchor otherwise).
    pub ref_pos: u32,
    /// Representative haplotype index carrying this node.
    pub rep_hap: u16,
    /// Flags: bit 0 = node is on reference path; bit 1 = ref orientation is reverse.
    pub flags: u16,
    /// Offset of this node's start inside `rep_hap` sequence.
    pub rep_hap_pos: u32,
    /// Number of logical haplotypes traversing this node.
    pub hap_count: u16,
    pub _pad: u16,
    /// Bitmask of logical haplotypes (0..512) traversing this node!
    pub hap_mask: [u64; MAX_HAP_MASK_WORDS],
}

impl From<NodeMetaV4> for NodeMeta {
    #[inline]
    fn from(v: NodeMetaV4) -> Self {
        let mut hap_mask = [0u64; MAX_HAP_MASK_WORDS];
        hap_mask[0] = v.hap_mask[0];
        hap_mask[1] = v.hap_mask[1];
        Self {
            seq_offset: v.seq_offset,
            len: v.len,
            ref_pos: v.ref_pos,
            rep_hap: v.rep_hap,
            flags: v.flags,
            rep_hap_pos: v.rep_hap_pos,
            hap_count: v.hap_count,
            _pad: v._pad,
            hap_mask,
        }
    }
}

/// Sparse checkpoint mapping linear `ref_pos` -> `hap_pos` on a haplotype (8 bytes).
#[repr(C)]
#[derive(Clone, Copy, Debug, Default, Pod, Zeroable)]
pub struct RefHapCkpt {
    pub ref_pos: u32,
    pub hap_pos: u32,
}

/// Random-access block checkpoint inside a compressed haplotype walk stream (`TAGIDX07`, 8 bytes).
#[repr(C)]
#[derive(Clone, Copy, Debug, Default, Pod, Zeroable)]
pub struct WalkBlock {
    /// Cumulative base offset (`hap_pos`) at the first step of this block.
    pub hap_pos: u32,
    /// Relative byte offset into this haplotype's compressed stream (`stream_data[stream_starts[h]..]`).
    pub byte_off: u32,
}

/// Target base span per compressed walk random-access checkpoint block (16 kb => ~8 kb avg skip).
pub const WALK_BLOCK_TARGET_BP: u32 = 16_384;

/// Storage backend for per-haplotype oriented node walks and cumulative base offsets.
pub enum WalkStorage {
    /// Uncompressed CSR arrays (used during GFA parsing + PFP/SA-IS build, and legacy `TAGIDX03`–`TAGIDX06`).
    Raw {
        hap_walk_data: PodBuf<u32>,
        hap_walk_starts: Vec<u64>,
        hap_offset_data: PodBuf<u32>,
        hap_offset_starts: Vec<u64>,
    },
    /// Zero-copy mmap-backed compressed storage (`TAGIDX07`):
    /// - `hap 0` (reference walk) stays uncompressed (`ref_walk`, `ref_offsets`) for O(1) GRCh38 slicing
    ///   and O(1) `COPY_REF` span arithmetic (`ref_offsets[rs + len] - ref_offsets[rs]`).
    /// - `hap 1..H` are stored as 16 kb block-checkpointed `COPY_REF` + delta-varint byte streams.
    Compressed {
        ref_walk: PodBuf<u32>,
        ref_offsets: PodBuf<u32>,
        hap_lens: Vec<u32>,
        stream_data: PodBuf<u8>,
        stream_starts: Vec<u64>,
        block_data: PodBuf<WalkBlock>,
        block_starts: Vec<u64>,
    },
}

/// Parsed pangenome graph backed by zero-copy mmap-capable `PodBuf`s.
pub struct PangenomeGraph {
    pub ref_name: String,
    pub ref_len: u32,
    /// Flat concatenated unique node sequences (uppercase ASCII A/C/G/T/N).
    pub node_seqs: PodBuf<u8>,
    /// Per-node metadata indexed by compact topological `node_idx`.
    pub nodes: PodBuf<NodeMeta>,
    /// Logical haplotype names (`sample#hap_idx#first_contig` or `P` path name).
    pub hap_names: Vec<String>,
    /// Haplotype walk & offset storage (uncompressed during build / legacy load, compressed in `TAGIDX07`).
    pub walks: WalkStorage,
    /// Flat CSR array of sparse sorted `(ref_pos, hap_pos)` checkpoints per haplotype.
    pub hap_ckpt_data: PodBuf<RefHapCkpt>,
    /// Start indices into `hap_ckpt_data` (len = num_haps + 1).
    pub hap_ckpt_starts: Vec<u64>,
    /// Per-fragment source contig metadata (ordered by `hap_pos` within each haplotype).
    pub frag_meta: Vec<FragMeta>,
    /// Start indices into `frag_meta` (len = num_haps + 1, or empty for legacy `TAGIDX03–05` files).
    pub hap_frag_starts: Vec<u64>,
}

struct RawFrag {
    contig_name: String,
    seq_start: u32,
    is_rev: bool,
    steps: Vec<(u64, bool)>,
}

impl PangenomeGraph {
    /// Parse a GFA with default contig/node orientation canonicalization enabled.
    #[allow(dead_code)]
    pub fn from_gfa(path: &Path, ref_prefix: &str, max_haps: Option<usize>) -> io::Result<Self> {
        Self::from_gfa_opts(path, ref_prefix, max_haps, true)
    }

    /// Parse a GFA (S, P, W lines), group multi-contig `W` lines by logical haplotype (`sample#hap_idx`),
    /// preserve explicit fragment boundaries and per-fragment source coordinates, optionally canonicalize
    /// reverse-oriented contigs and bubble nodes to the reference frame, assign reference coordinates to
    /// all nodes, and sort nodes in topological reference order.
    pub fn from_gfa_opts(
        path: &Path,
        ref_prefix: &str,
        max_haps: Option<usize>,
        canonicalize: bool,
    ) -> io::Result<Self> {
        let f = File::open(path)?;
        let reader = BufReader::with_capacity(8 << 20, f);

        let mut raw_nodes: HashMap<u64, Vec<u8>> = HashMap::new();
        // Map logical haplotype key -> (display name, list of walk fragments with source metadata)
        let mut hap_order: Vec<String> = Vec::new();
        let mut hap_frags: HashMap<String, (String, Vec<RawFrag>)> = HashMap::new();
        let mut ref_key: Option<String> = None;

        for line_res in reader.lines() {
            let line = line_res?;
            if line.is_empty() {
                continue;
            }
            let bytes = line.as_bytes();
            match bytes[0] {
                b'S' => {
                    let mut it = line.split('\t');
                    let _ = it.next();
                    let id_str = it.next().unwrap();
                    let seq_str = it.next().unwrap();
                    let orig_id: u64 = id_str.parse().expect("numeric GFA node ID");
                    raw_nodes.insert(orig_id, seq_str.as_bytes().to_ascii_uppercase());
                }
                b'P' => {
                    let mut it = line.split('\t');
                    let _ = it.next();
                    let pname = it.next().unwrap().to_string();
                    let segs_str = it.next().unwrap();
                    let mut steps = Vec::new();
                    for seg in segs_str.split(',') {
                        if seg.is_empty() {
                            continue;
                        }
                        let sb = seg.as_bytes();
                        let is_rev = *sb.last().unwrap() == b'-';
                        let id: u64 = seg[..seg.len() - 1].parse().expect("numeric path node ID");
                        steps.push((id, is_rev));
                    }
                    let key = pname.clone();
                    if ref_key.is_none() && pname.contains(ref_prefix) {
                        ref_key = Some(key.clone());
                    }
                    let frag = RawFrag {
                        contig_name: pname.clone(),
                        seq_start: 0,
                        is_rev: false,
                        steps,
                    };
                    if !hap_frags.contains_key(&key) {
                        hap_order.push(key.clone());
                        hap_frags.insert(key, (pname, vec![frag]));
                    } else {
                        hap_frags.get_mut(&key).unwrap().1.push(frag);
                    }
                }
                b'W' => {
                    let parts: Vec<&str> = line.split('\t').collect();
                    if parts.len() < 7 {
                        continue;
                    }
                    let key = format!("{}#{}", parts[1], parts[2]);
                    let full_name = format!("{}#{}#{}", parts[1], parts[2], parts[3]);
                    let seq_start: u32 = parts[4].parse().unwrap_or(0);
                    let walk_bytes = parts[6].as_bytes();
                    let mut steps = Vec::new();
                    let mut i = 0usize;
                    let n = walk_bytes.len();
                    while i < n {
                        let is_rev = walk_bytes[i] == b'<';
                        i += 1;
                        let start = i;
                        while i < n && walk_bytes[i].is_ascii_digit() {
                            i += 1;
                        }
                        let id_str = std::str::from_utf8(&walk_bytes[start..i]).unwrap();
                        let id: u64 = id_str.parse().expect("numeric walk node ID");
                        steps.push((id, is_rev));
                    }
                    if ref_key.is_none() && full_name.contains(ref_prefix) {
                        ref_key = Some(key.clone());
                    }
                    let frag = RawFrag {
                        contig_name: full_name.clone(),
                        seq_start,
                        is_rev: false,
                        steps,
                    };
                    if !hap_frags.contains_key(&key) {
                        hap_order.push(key.clone());
                        hap_frags.insert(key, (full_name, vec![frag]));
                    } else {
                        hap_frags.get_mut(&key).unwrap().1.push(frag);
                    }
                }
                _ => {}
            }
        }

        let ref_key = match ref_key {
            Some(k) => k,
            None => {
                // Tell the user which names exist so they can pick the reference.
                const SHOW: usize = 12;
                let names: Vec<&str> = hap_order.iter().take(SHOW).map(|s| s.as_str()).collect();
                let msg = if hap_order.is_empty() {
                    format!(
                        "'{}' has no P (path) or W (walk) lines, so there is no reference to index",
                        path.display()
                    )
                } else {
                    format!(
                        "no path or walk in '{}' has a name containing '{}'. \
                         Pass --ref-prefix with text from the reference path's name. \
                         Names in this GFA: {}{}",
                        path.display(),
                        ref_prefix,
                        names.join(", "),
                        if hap_order.len() > SHOW {
                            format!(" ... ({} in total)", hap_order.len())
                        } else {
                            String::new()
                        }
                    )
                };
                return Err(io::Error::new(io::ErrorKind::InvalidInput, msg));
            }
        };

        // Build ordered logical haplotypes: reference first (h_idx = 0), then up to max_haps
        let mut ordered_haps: Vec<(String, Vec<RawFrag>)> = Vec::new();
        let ref_entry = hap_frags.remove(&ref_key).unwrap();
        ordered_haps.push(ref_entry);
        for key in hap_order {
            if key == ref_key {
                continue;
            }
            if let Some(lim) = max_haps {
                if ordered_haps.len() >= lim {
                    break;
                }
            }
            if let Some(entry) = hap_frags.remove(&key) {
                ordered_haps.push(entry);
            }
        }

        // Step 1: Compute exact ref_pos for every node on reference path (hap 0).
        let mut ref_node_info: HashMap<u64, (u32, bool)> = HashMap::new();
        let mut ref_pos: u32 = 0;
        for frag in &ordered_haps[0].1 {
            for &(orig_id, is_rev) in &frag.steps {
                let len = raw_nodes[&orig_id].len() as u32;
                ref_node_info.entry(orig_id).or_insert((ref_pos, is_rev));
                ref_pos += len;
            }
        }
        let ref_len = ref_pos;
        if ordered_haps.len() > MAX_SUPPORTED_HAPS {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!(
                    "GFA contains {} logical haplotypes, exceeding TagAlign's maximum of {} (use --max-haps {} to cap)",
                    ordered_haps.len(),
                    MAX_SUPPORTED_HAPS,
                    MAX_SUPPORTED_HAPS
                ),
            ));
        }

        let ref_name = ordered_haps[0].0.clone();

        // Canonicalize reverse-assembled HPRC contigs (e.g., 51.5% of chr20 W-lines!) to forward
        // reference orientation! Track per-fragment `is_rev` so source coordinates remain exact.
        let mut canon_contigs = 0usize;
        for (_, frags) in ordered_haps.iter_mut().skip(1) {
            if canonicalize {
                for frag in frags.iter_mut() {
                    let mut fwd_ref = 0usize;
                    let mut rev_ref = 0usize;
                    for &(nid, is_rev) in frag.steps.iter() {
                        if let Some(&(_, ref_is_rev)) = ref_node_info.get(&nid) {
                            if is_rev == ref_is_rev {
                                fwd_ref += 1;
                            } else {
                                rev_ref += 1;
                            }
                        }
                    }
                    if rev_ref > fwd_ref {
                        frag.steps.reverse();
                        for (_, is_rev) in frag.steps.iter_mut() {
                            *is_rev = !*is_rev;
                        }
                        frag.is_rev = !frag.is_rev;
                        canon_contigs += 1;
                    }
                }
            }
            // Sort each haplotype's multi-contig fragments deterministically by first reference anchor
            // (breaking ties by contig_name + seq_start so input order never alters output!).
            frags.sort_by(|a, b| {
                let ra = a
                    .steps
                    .iter()
                    .find_map(|&(nid, _)| ref_node_info.get(&nid).map(|&(rp, _)| rp))
                    .unwrap_or(u32::MAX);
                let rb = b
                    .steps
                    .iter()
                    .find_map(|&(nid, _)| ref_node_info.get(&nid).map(|&(rp, _)| rp))
                    .unwrap_or(u32::MAX);
                ra.cmp(&rb)
                    .then_with(|| a.contig_name.cmp(&b.contig_name))
                    .then_with(|| a.seq_start.cmp(&b.seq_start))
            });
        }

        // Collect used nodes and optionally canonicalize non-reference nodes traversed predominantly in reverse
        let mut used_orig: HashMap<u64, ()> = HashMap::with_capacity(raw_nodes.len());
        let mut nonref_orient: HashMap<u64, (u32, u32)> = HashMap::new();
        for (_, frags) in &ordered_haps {
            for frag in frags {
                for &(nid, is_rev) in &frag.steps {
                    used_orig.insert(nid, ());
                    if canonicalize && !ref_node_info.contains_key(&nid) {
                        let e = nonref_orient.entry(nid).or_insert((0, 0));
                        if is_rev {
                            e.1 += 1;
                        } else {
                            e.0 += 1;
                        }
                    }
                }
            }
        }
        let mut flipped_nodes: std::collections::HashSet<u64> = std::collections::HashSet::new();
        if canonicalize {
            for (nid, (fc, rc)) in nonref_orient {
                if rc > fc {
                    if let Some(seq) = raw_nodes.get_mut(&nid) {
                        *seq = crate::dna::revcomp_ascii(seq);
                        flipped_nodes.insert(nid);
                    }
                }
            }
            if !flipped_nodes.is_empty() {
                for (_, frags) in ordered_haps.iter_mut().skip(1) {
                    for frag in frags.iter_mut() {
                        for (nid, is_rev) in frag.steps.iter_mut() {
                            if flipped_nodes.contains(nid) {
                                *is_rev = !*is_rev;
                            }
                        }
                    }
                }
            }
            if canon_contigs > 0 || !flipped_nodes.is_empty() {
                eprintln!(
                    "[tagalign gfa] Canonicalized {} reverse-assembled contigs and {} non-ref nodes to forward orientation",
                    canon_contigs,
                    flipped_nodes.len()
                );
            }
        }

        // Step 2: Propagate interpolated ref_pos to non-reference bubble nodes.
        let mut node_proj_ref: HashMap<u64, u32> = HashMap::with_capacity(used_orig.len());
        for (&orig_id, &(rpos, _)) in &ref_node_info {
            node_proj_ref.insert(orig_id, rpos);
        }

        for (_, frags) in &ordered_haps {
            for frag in frags {
                let steps = &frag.steps;
                let mut last_ref_step: Option<(usize, u32)> = None;
                let mut walk_cum: Vec<u32> = Vec::with_capacity(steps.len() + 1);
                let mut acc = 0u32;
                walk_cum.push(0);
                for &(nid, _) in steps {
                    acc += raw_nodes[&nid].len() as u32;
                    walk_cum.push(acc);
                }

                for (si, &(nid, _)) in steps.iter().enumerate() {
                    if let Some(&(rpos, _)) = ref_node_info.get(&nid) {
                        if let Some((prev_si, prev_rpos)) = last_ref_step {
                            if si > prev_si + 1 {
                                let h0 = walk_cum[prev_si + 1];
                                let h1 = walk_cum[si];
                                let hspan = h1.saturating_sub(h0).max(1) as f64;
                                let r0 = prev_rpos as f64;
                                let r1 = rpos as f64;
                                for k in (prev_si + 1)..si {
                                    let knid = steps[k].0;
                                    node_proj_ref.entry(knid).or_insert_with(|| {
                                        let frac = (walk_cum[k].saturating_sub(h0)) as f64 / hspan;
                                        (r0 + frac * (r1 - r0)).clamp(0.0, ref_len as f64) as u32
                                    });
                                }
                            }
                        } else if si > 0 {
                            for k in 0..si {
                                node_proj_ref.entry(steps[k].0).or_insert(rpos);
                            }
                        }
                        last_ref_step = Some((si, rpos));
                    }
                }
                if let Some((prev_si, prev_rpos)) = last_ref_step {
                    for k in (prev_si + 1)..steps.len() {
                        node_proj_ref.entry(steps[k].0).or_insert(prev_rpos);
                    }
                }
            }
        }

        // Step 3: Sort used graph nodes in topological reference order.
        let mut sorted_ids: Vec<(u32, u8, u64)> = used_orig
            .keys()
            .map(|&orig_id| {
                let is_ref = if ref_node_info.contains_key(&orig_id) { 0u8 } else { 1u8 };
                let rpos = *node_proj_ref.get(&orig_id).unwrap_or(&ref_len);
                (rpos, is_ref, orig_id)
            })
            .collect();
        sorted_ids.sort_unstable();

        let mut orig_to_compact: HashMap<u64, u32> = HashMap::with_capacity(sorted_ids.len());
        let mut node_seqs = Vec::new();
        let mut nodes = Vec::with_capacity(sorted_ids.len());

        for (compact_idx, &(rpos, non_ref_flag, orig_id)) in sorted_ids.iter().enumerate() {
            orig_to_compact.insert(orig_id, compact_idx as u32);
            let seq = &raw_nodes[&orig_id];
            let seq_offset = node_seqs.len() as u32;
            node_seqs.extend_from_slice(seq);
            let flags = if non_ref_flag == 0 {
                let ref_rev = ref_node_info[&orig_id].1;
                1u16 | if ref_rev { 2u16 } else { 0u16 }
            } else {
                0u16
            };
            nodes.push(NodeMeta {
                seq_offset,
                len: seq.len() as u32,
                ref_pos: rpos,
                rep_hap: u16::MAX,
                flags,
                rep_hap_pos: 0,
                hap_count: 0,
                _pad: 0,
                hap_mask: [0u64; MAX_HAP_MASK_WORDS],
            });
        }
        drop(raw_nodes);
        drop(node_proj_ref);
        drop(ref_node_info);

        // Step 4: Flatten each logical haplotype's sorted fragments into CSR flat buffers,
        // inserting `FRAG_BREAK_STEP` sentinels (1 virtual separator coordinate each) between
        // discontiguous `W` fragments so synthetic cross-contig junctions can never match!
        let mut hap_names = Vec::with_capacity(ordered_haps.len());
        let mut hap_walk_data = Vec::new();
        let mut hap_walk_starts = Vec::with_capacity(ordered_haps.len() + 1);
        let mut hap_offset_data = Vec::new();
        let mut hap_offset_starts = Vec::with_capacity(ordered_haps.len() + 1);
        let mut hap_ckpt_data = Vec::new();
        let mut hap_ckpt_starts = Vec::with_capacity(ordered_haps.len() + 1);
        let mut frag_meta = Vec::new();
        let mut hap_frag_starts = Vec::with_capacity(ordered_haps.len() + 1);
        hap_walk_starts.push(0u64);
        hap_offset_starts.push(0u64);
        hap_ckpt_starts.push(0u64);
        hap_frag_starts.push(0u64);

        for (h_idx, (hname, frags)) in ordered_haps.into_iter().enumerate() {
            hap_names.push(hname);
            let n_frags = frags.len();
            let total_steps: usize =
                frags.iter().map(|f| f.steps.len()).sum::<usize>() + n_frags.saturating_sub(1);
            hap_walk_data.reserve(total_steps);
            hap_offset_data.reserve(total_steps + 1);
            let mut ckpts: Vec<RefHapCkpt> = Vec::with_capacity(total_steps / 64 + 16);
            let mut hpos = 0u32;
            let mut last_ckpt_ref = 0u32;
            let mut have_ckpt = false;
            hap_offset_data.push(0);

            for (f_idx, frag) in frags.into_iter().enumerate() {
                if f_idx > 0 {
                    // Explicit fragment break sentinel (matches SYM_SEP in both PFP and SA-IS!)
                    hap_walk_data.push(FRAG_BREAK_STEP);
                    hpos += 1;
                    hap_offset_data.push(hpos);
                    have_ckpt = false; // Force fresh checkpoint at start of next fragment
                }
                let frag_hap_start = hpos;
                for (orig_id, is_rev) in frag.steps {
                    let cid = orig_to_compact[&orig_id];
                    let oriented = (cid << 1) | (is_rev as u32);
                    hap_walk_data.push(oriented);
                    let meta = &mut nodes[cid as usize];
                    if meta.rep_hap == u16::MAX {
                        meta.rep_hap = h_idx as u16;
                        meta.rep_hap_pos = hpos;
                    }
                    let word = h_idx >> 6;
                    let bit = 1u64 << (h_idx & 63);
                    if (meta.hap_mask[word] & bit) == 0 {
                        meta.hap_mask[word] |= bit;
                        meta.hap_count = meta.hap_count.saturating_add(1);
                    }
                    if (meta.flags & 1) != 0
                        && (!have_ckpt || meta.ref_pos.abs_diff(last_ckpt_ref) >= 2048)
                    {
                        ckpts.push(RefHapCkpt {
                            ref_pos: meta.ref_pos,
                            hap_pos: hpos,
                        });
                        last_ckpt_ref = meta.ref_pos;
                        have_ckpt = true;
                    }
                    hpos += meta.len;
                    hap_offset_data.push(hpos);
                }
                frag_meta.push(FragMeta {
                    contig_name: frag.contig_name,
                    seq_start: frag.seq_start,
                    hap_start: frag_hap_start,
                    hap_end: hpos,
                    is_rev: frag.is_rev,
                });
            }
            ckpts.sort_unstable_by_key(|c| c.ref_pos);
            hap_ckpt_data.extend_from_slice(&ckpts);
            hap_walk_starts.push(hap_walk_data.len() as u64);
            hap_offset_starts.push(hap_offset_data.len() as u64);
            hap_ckpt_starts.push(hap_ckpt_data.len() as u64);
            hap_frag_starts.push(frag_meta.len() as u64);
        }

        Ok(Self {
            ref_name,
            ref_len,
            node_seqs: PodBuf::Owned(node_seqs),
            nodes: PodBuf::Owned(nodes),
            hap_names,
            walks: WalkStorage::Raw {
                hap_walk_data: PodBuf::Owned(hap_walk_data),
                hap_walk_starts,
                hap_offset_data: PodBuf::Owned(hap_offset_data),
                hap_offset_starts,
            },
            hap_ckpt_data: PodBuf::Owned(hap_ckpt_data),
            hap_ckpt_starts,
            frag_meta,
            hap_frag_starts,
        })
    }

    #[inline(always)]
    pub fn num_haps(&self) -> usize {
        self.hap_names.len()
    }

    #[inline(always)]
    pub fn is_walks_compressed(&self) -> bool {
        matches!(self.walks, WalkStorage::Compressed { .. })
    }

    /// Bytes occupied by walk node storage (`hap_walk_data` in Raw, `ref_walk + stream_data` in Compressed).
    #[inline]
    pub fn walk_bytes(&self) -> u64 {
        match &self.walks {
            WalkStorage::Raw { hap_walk_data, .. } => {
                (hap_walk_data.len() * std::mem::size_of::<u32>()) as u64
            }
            WalkStorage::Compressed {
                ref_walk,
                stream_data,
                ..
            } => (ref_walk.len() * std::mem::size_of::<u32>() + stream_data.len()) as u64,
        }
    }

    /// Bytes occupied by offset / block index storage (`hap_offset_data` in Raw, `ref_offsets + block_data` in Compressed).
    #[inline]
    pub fn offset_bytes(&self) -> u64 {
        match &self.walks {
            WalkStorage::Raw { hap_offset_data, .. } => {
                (hap_offset_data.len() * std::mem::size_of::<u32>()) as u64
            }
            WalkStorage::Compressed {
                ref_offsets,
                block_data,
                ..
            } => (ref_offsets.len() * std::mem::size_of::<u32>()
                + block_data.len() * std::mem::size_of::<WalkBlock>()) as u64,
        }
    }

    /// Raw uncompressed walk slice (available during GFA parsing + PFP build and on legacy `TAGIDX03`–`TAGIDX06`).
    #[inline(always)]
    pub fn hap_walk(&self, h: usize) -> &[u32] {
        match &self.walks {
            WalkStorage::Raw {
                hap_walk_data,
                hap_walk_starts,
                ..
            } => {
                let s = hap_walk_starts[h] as usize;
                let e = hap_walk_starts[h + 1] as usize;
                &hap_walk_data[s..e]
            }
            WalkStorage::Compressed { ref_walk, .. } if h == 0 => ref_walk,
            WalkStorage::Compressed { .. } => {
                panic!("hap_walk({h}) called on compressed WalkStorage; use walk_cursor_at()")
            }
        }
    }

    /// Raw uncompressed offset slice (available during build, on `hap 0`, or on legacy `TAGIDX03`–`TAGIDX06`).
    #[inline(always)]
    #[allow(dead_code)]
    pub fn hap_offsets(&self, h: usize) -> &[u32] {
        match &self.walks {
            WalkStorage::Raw {
                hap_offset_data,
                hap_offset_starts,
                ..
            } => {
                let s = hap_offset_starts[h] as usize;
                let e = hap_offset_starts[h + 1] as usize;
                &hap_offset_data[s..e]
            }
            WalkStorage::Compressed { ref_offsets, .. } if h == 0 => ref_offsets,
            WalkStorage::Compressed { .. } => {
                panic!("hap_offsets({h}) called on compressed WalkStorage; use walk_cursor_at()")
            }
        }
    }

    #[inline(always)]
    pub fn hap_ckpts(&self, h: usize) -> &[RefHapCkpt] {
        let s = self.hap_ckpt_starts[h] as usize;
        let e = self.hap_ckpt_starts[h + 1] as usize;
        &self.hap_ckpt_data[s..e]
    }

    #[inline(always)]
    pub fn hap_frags(&self, h: usize) -> &[FragMeta] {
        if self.hap_frag_starts.len() <= h + 1 {
            return &[];
        }
        let s = self.hap_frag_starts[h] as usize;
        let e = self.hap_frag_starts[h + 1] as usize;
        &self.frag_meta[s..e]
    }

    /// Look up the fragment containing `hap_pos` on haplotype `h`.
    #[inline]
    pub fn frag_containing(&self, h: usize, hap_pos: u32) -> Option<&FragMeta> {
        let frags = self.hap_frags(h);
        if frags.is_empty() {
            return None;
        }
        let i = frags.partition_point(|f| f.hap_start <= hap_pos);
        if i == 0 {
            return None;
        }
        let f = &frags[i - 1];
        if hap_pos < f.hap_end || (hap_pos == f.hap_end && f.hap_start == f.hap_end) {
            Some(f)
        } else {
            None
        }
    }

    /// Resolve a flattened `(h_idx, hap_start, hap_end)` alignment interval back to its original
    /// GFA fragment contig name and source coordinates (accounting for `seq_start` and canonicalized polarity).
    #[inline]
    pub fn resolve_hap_source(&self, h_idx: usize, hap_start: u32, hap_end: u32) -> (&str, u32, u32) {
        if let Some(f) = self.frag_containing(h_idx, hap_start) {
            let clamped_end = hap_end.min(f.hap_end).max(hap_start);
            let flen = f.hap_end - f.hap_start;
            let rel_s = hap_start - f.hap_start;
            let rel_e = clamped_end - f.hap_start;
            if !f.is_rev {
                return (
                    &f.contig_name,
                    f.seq_start.saturating_add(rel_s),
                    f.seq_start.saturating_add(rel_e),
                );
            } else {
                let orig_s = f.seq_start.saturating_add(flen.saturating_sub(rel_e));
                let orig_e = f.seq_start.saturating_add(flen.saturating_sub(rel_s));
                return (&f.contig_name, orig_s, orig_e);
            }
        }
        (&self.hap_names[h_idx], hap_start, hap_end)
    }

    #[inline(always)]
    pub fn hap_len(&self, h: usize) -> u32 {
        match &self.walks {
            WalkStorage::Raw {
                hap_offset_data,
                hap_offset_starts,
                ..
            } => {
                let e = hap_offset_starts[h + 1] as usize;
                hap_offset_data[e - 1]
            }
            WalkStorage::Compressed { hap_lens, .. } => hap_lens[h],
        }
    }

    /// Losslessly compress all non-reference haplotype walks & offsets (`h >= 1`) into `WalkStorage::Compressed`
    /// (`TAGIDX07`: 16 kb block-checkpointed `COPY_REF` + delta-varint streams), freeing the raw arrays immediately.
    pub fn compress_walks(&mut self) {
        let WalkStorage::Raw {
            hap_walk_data,
            hap_walk_starts,
            hap_offset_data,
            hap_offset_starts,
        } = &self.walks
        else {
            return;
        };

        let t0 = std::time::Instant::now();
        let nh = self.num_haps();
        let raw_bytes = (hap_walk_data.len() + hap_offset_data.len()) * std::mem::size_of::<u32>();

        let ref_walk_vec: Vec<u32> =
            hap_walk_data[hap_walk_starts[0] as usize..hap_walk_starts[1] as usize].to_vec();
        let ref_offsets_vec: Vec<u32> =
            hap_offset_data[hap_offset_starts[0] as usize..hap_offset_starts[1] as usize].to_vec();

        // Build flat lookup: oriented -> first step index in `ref_walk` (`u32::MAX` if non-ref).
        let mut ref_step_of = vec![u32::MAX; self.nodes.len().saturating_mul(2).max(1)];
        for (s, &v) in ref_walk_vec.iter().enumerate().rev() {
            if v != FRAG_BREAK_STEP && (v as usize) < ref_step_of.len() {
                ref_step_of[v as usize] = s as u32;
            }
        }

        let mut hap_lens = Vec::with_capacity(nh);
        hap_lens.push(*ref_offsets_vec.last().unwrap_or(&0));
        for h in 1..nh {
            let oe = hap_offset_starts[h + 1] as usize;
            hap_lens.push(hap_offset_data[oe - 1]);
        }

        let encoded: Vec<(Vec<u8>, Vec<WalkBlock>)> = (1..nh)
            .into_par_iter()
            .map(|h| {
                let ws = hap_walk_starts[h] as usize;
                let we = hap_walk_starts[h + 1] as usize;
                let os = hap_offset_starts[h] as usize;
                let oe = hap_offset_starts[h + 1] as usize;
                encode_hap_walk_compressed(
                    &hap_walk_data[ws..we],
                    &hap_offset_data[os..oe],
                    &ref_walk_vec,
                    &ref_step_of,
                )
            })
            .collect();

        let total_stream: usize = encoded.iter().map(|(s, _)| s.len()).sum();
        let total_blocks: usize = encoded.iter().map(|(_, b)| b.len()).sum();
        let mut stream_data = Vec::with_capacity(total_stream);
        let mut stream_starts = Vec::with_capacity(nh + 1);
        let mut block_data = Vec::with_capacity(total_blocks);
        let mut block_starts = Vec::with_capacity(nh + 1);

        // hap 0 uses uncompressed `ref_walk` / `ref_offsets` directly (empty compressed stream/blocks)
        stream_starts.push(0u64);
        stream_starts.push(0u64);
        block_starts.push(0u64);
        block_starts.push(0u64);

        for (st, blks) in encoded {
            stream_data.extend_from_slice(&st);
            block_data.extend_from_slice(&blks);
            stream_starts.push(stream_data.len() as u64);
            block_starts.push(block_data.len() as u64);
        }

        let comp_bytes = ref_walk_vec.len() * std::mem::size_of::<u32>()
            + ref_offsets_vec.len() * std::mem::size_of::<u32>()
            + stream_data.len()
            + block_data.len() * std::mem::size_of::<WalkBlock>();

        self.walks = WalkStorage::Compressed {
            ref_walk: PodBuf::Owned(ref_walk_vec),
            ref_offsets: PodBuf::Owned(ref_offsets_vec),
            hap_lens,
            stream_data: PodBuf::Owned(stream_data),
            stream_starts,
            block_data: PodBuf::Owned(block_data),
            block_starts,
        };

        if nh > 1 && raw_bytes > 0 {
            eprintln!(
                "[tagalign walks] Compressed {} haplotypes: {:.2} MB -> {:.2} MB ({:.1}x smaller) in {:.2}s",
                nh,
                raw_bytes as f64 / 1e6,
                comp_bytes as f64 / 1e6,
                raw_bytes as f64 / comp_bytes.max(1) as f64,
                t0.elapsed().as_secs_f64(),
            );
        }
    }

    /// Create a zero-allocation cursor positioned at the step containing `target_pos` on haplotype `h_idx`
    /// (or at EOF if `target_pos >= hap_len(h_idx)`). Works seamlessly on both `Raw` and `Compressed` storage.
    #[inline]
    pub fn walk_cursor_at(&self, h_idx: usize, target_pos: u32) -> WalkCursor<'_> {
        WalkCursor::new(self, h_idx, target_pos)
    }

    /// Rebuild dense 2 kb `(ref_pos, hap_pos)` checkpoints from walks (used only when upgrading
    /// legacy `.tidx` v0.3 files; `.tidx` v0.4+ files already have zero-copy mmap checkpoints!).
    pub fn rebuild_ckpts(&mut self) {
        let n_haps = self.num_haps();
        let mut flat_ckpts: Vec<RefHapCkpt> = Vec::new();
        let mut flat_starts: Vec<u64> = Vec::with_capacity(n_haps + 1);
        flat_starts.push(0);
        for h_idx in 0..n_haps {
            let mut ckpts: Vec<RefHapCkpt> = Vec::with_capacity(1024);
            let mut last_ckpt_ref = 0u32;
            let mut have_ckpt = false;
            let mut cur = self.walk_cursor_at(h_idx, 0);
            while let Some((oriented, step_start, _)) = cur.current() {
                if oriented == FRAG_BREAK_STEP {
                    have_ckpt = false;
                    cur.bump();
                    continue;
                }
                let cid = (oriented >> 1) as usize;
                let meta = unsafe { *self.nodes.get_unchecked(cid) };
                if (meta.flags & 1) != 0
                    && (!have_ckpt || meta.ref_pos.abs_diff(last_ckpt_ref) >= 2048)
                {
                    ckpts.push(RefHapCkpt {
                        ref_pos: meta.ref_pos,
                        hap_pos: step_start,
                    });
                    last_ckpt_ref = meta.ref_pos;
                    have_ckpt = true;
                }
                cur.bump();
            }
            ckpts.sort_unstable_by_key(|c| c.ref_pos);
            flat_ckpts.extend_from_slice(&ckpts);
            flat_starts.push(flat_ckpts.len() as u64);
        }
        self.hap_ckpt_data = PodBuf::Owned(flat_ckpts);
        self.hap_ckpt_starts = flat_starts;
    }

    /// Estimate `hap_pos` on haplotype `h_idx` corresponding to linear `ref_pos` in O(log C).
    /// Guards against linear interpolation across multi-contig jumps!
    #[inline]
    pub fn approx_ref_to_hap(&self, h_idx: usize, ref_pos: u32) -> u32 {
        let ckpts = self.hap_ckpts(h_idx);
        let hlen = self.hap_len(h_idx);
        if ckpts.is_empty() {
            return ref_pos.min(hlen);
        }
        let i = ckpts.partition_point(|c| c.ref_pos <= ref_pos);
        if i == 0 {
            let c0 = ckpts[0];
            c0.hap_pos.saturating_sub(c0.ref_pos.saturating_sub(ref_pos))
        } else if i >= ckpts.len() {
            let cl = *ckpts.last().unwrap();
            (cl.hap_pos + ref_pos.saturating_sub(cl.ref_pos)).min(hlen)
        } else {
            let c0 = ckpts[i - 1];
            let c1 = ckpts[i];
            let dr = (c1.ref_pos - c0.ref_pos).max(1);
            let abs_dh = c1.hap_pos.abs_diff(c0.hap_pos);
            let cross_frag = match (
                self.frag_containing(h_idx, c0.hap_pos),
                self.frag_containing(h_idx, c1.hap_pos),
            ) {
                (Some(f0), Some(f1)) => f0.hap_start != f1.hap_start,
                _ => false,
            };
            if cross_frag || abs_dh > dr.saturating_mul(4).saturating_add(16_384) {
                if ref_pos - c0.ref_pos <= c1.ref_pos - ref_pos {
                    return c0.hap_pos;
                } else {
                    return c1.hap_pos;
                }
            }
            let dh = (c1.hap_pos as f64) - (c0.hap_pos as f64);
            let est = c0.hap_pos as f64 + dh * ((ref_pos - c0.ref_pos) as f64 / dr as f64);
            (est.clamp(0.0, hlen as f64)) as u32
        }
    }

    /// Map a linear reference span `[ref_start, ref_end]` onto a validated, contiguous window
    /// `(h_lo, h_hi, is_contig_rev)` on haplotype `h_idx`, returning `None` if `h_idx` has a
    /// contig break or missing coverage across this span.
    #[inline]
    pub fn approx_ref_to_hap_window(
        &self,
        h_idx: usize,
        ref_start: u32,
        ref_end: u32,
    ) -> Option<(u32, u32, bool)> {
        let ckpts = self.hap_ckpts(h_idx);
        if ckpts.is_empty() {
            return None;
        }
        let i0 = ckpts.partition_point(|c| c.ref_pos <= ref_start);
        let d0 = {
            let dl = if i0 > 0 { ref_start - ckpts[i0 - 1].ref_pos } else { u32::MAX };
            let dr = if i0 < ckpts.len() { ckpts[i0].ref_pos - ref_start } else { u32::MAX };
            dl.min(dr)
        };
        if d0 > 65_536 {
            return None;
        }
        let h0 = self.approx_ref_to_hap(h_idx, ref_start);
        let h1 = self.approx_ref_to_hap(h_idx, ref_end);
        let ref_span = ref_end.saturating_sub(ref_start);
        let hap_span = h0.abs_diff(h1);
        if hap_span > ref_span.saturating_mul(3).saturating_add(32_768) {
            return None;
        }
        let (lo, hi) = (h0.min(h1), h0.max(h1));
        // Enforce single-fragment contiguity: never return a window spanning a FRAG_BREAK_STEP!
        if !self.hap_frags(h_idx).is_empty() {
            let f_lo = self.frag_containing(h_idx, lo)?;
            let f_hi = self.frag_containing(h_idx, hi.saturating_sub(1).max(lo))?;
            if f_lo.hap_start != f_hi.hap_start {
                return None;
            }
        }
        Some((lo, hi, h0 > h1))
    }

    /// Append encoded DNA symbols (2..=6) of haplotype `h_idx` directly into `out`,
    /// emitting `SYM_SEP` (`1u8`) at every `FRAG_BREAK_STEP` boundary!
    pub fn append_haplotype_encoded(&self, h_idx: usize, out: &mut Vec<u8>) {
        let mut cur = self.walk_cursor_at(h_idx, 0);
        while let Some((oriented, _, _)) = cur.current() {
            if oriented == FRAG_BREAK_STEP {
                out.push(crate::dna::SYM_SEP);
                cur.bump();
                continue;
            }
            let cid = (oriented >> 1) as usize;
            let is_rev = (oriented & 1) != 0;
            let meta = &self.nodes[cid];
            let s0 = meta.seq_offset as usize;
            let len = meta.len as usize;
            let nseq = &self.node_seqs[s0..s0 + len];
            if !is_rev {
                for &b in nseq {
                    out.push(crate::dna::encode_base(b));
                }
            } else {
                for &b in nseq.iter().rev() {
                    out.push(crate::dna::encode_base(crate::dna::comp_ascii(b)));
                }
            }
            cur.bump();
        }
    }

    /// Look up `(pan_tag, strand)` on-the-fly for position `hap_pos` on haplotype `h_idx`.
    #[allow(dead_code)]
    #[inline]
    pub fn hap_pos_to_tag(&self, h_idx: usize, hap_pos: u32) -> (u32, u8) {
        let Some((oriented, step_start, _)) = self.walk_cursor_at(h_idx, hap_pos).current() else {
            return (crate::index::NO_TAG, 0);
        };
        if oriented == FRAG_BREAK_STEP {
            return (crate::index::NO_TAG, 0);
        }
        let local_off = hap_pos - step_start;
        let cid = (oriented >> 1) as usize;
        let is_rev = (oriented & 1) as u8;
        let meta = unsafe { *self.nodes.get_unchecked(cid) };
        let pan_tag = if is_rev == 0 {
            meta.seq_offset + local_off
        } else {
            meta.seq_offset + meta.len.saturating_sub(1 + local_off)
        };
        (pan_tag, is_rev)
    }

    /// Sampled tag lookup: returns `Some((pan_tag, strand))` ONLY when `local_off % sample_rate == 0`.
    #[inline]
    pub fn hap_pos_to_sampled_tag(
        &self,
        h_idx: usize,
        hap_pos: u32,
        sample_rate: u32,
    ) -> Option<(u32, u8)> {
        let (oriented, step_start, _) = self.walk_cursor_at(h_idx, hap_pos).current()?;
        if oriented == FRAG_BREAK_STEP {
            return None;
        }
        let local_off = hap_pos - step_start;
        if local_off % sample_rate != 0 {
            return None;
        }
        let cid = (oriented >> 1) as usize;
        let is_rev = (oriented & 1) as u8;
        let meta = unsafe { *self.nodes.get_unchecked(cid) };
        let pan_tag = if is_rev == 0 {
            meta.seq_offset + local_off
        } else {
            meta.seq_offset + meta.len.saturating_sub(1 + local_off)
        };
        Some((pan_tag, is_rev))
    }

    /// Extract DNA slice `[start..end)` of haplotype `h_idx` into `out` (stops cleanly at fragment boundaries).
    pub fn extract_hap_slice(&self, h_idx: usize, start: u32, end: u32, out: &mut Vec<u8>) {
        out.clear();
        let hlen = self.hap_len(h_idx);
        let start = start.min(hlen);
        let end = end.min(hlen);
        if start >= end {
            return;
        }
        out.reserve((end - start) as usize);

        let mut cur = self.walk_cursor_at(h_idx, start);
        while let Some((oriented, step_start, step_end)) = cur.current() {
            if step_start >= end || oriented == FRAG_BREAK_STEP {
                break;
            }
            let lo = start.max(step_start) - step_start;
            let hi = end.min(step_end) - step_start;
            let cid = (oriented >> 1) as usize;
            let is_rev = (oriented & 1) != 0;
            let meta = unsafe { *self.nodes.get_unchecked(cid) };
            let s0 = meta.seq_offset as usize;
            let len = meta.len as usize;
            let nseq = &self.node_seqs[s0..s0 + len];
            if !is_rev {
                out.extend_from_slice(&nseq[lo as usize..hi as usize]);
            } else {
                for pos in lo..hi {
                    let orig_b = nseq[len - 1 - pos as usize];
                    out.push(crate::dna::comp_ascii(orig_b));
                }
            }
            cur.bump();
        }
    }

    /// Extract slice `[start..end)` of haplotype `h_idx` into `out`, AND populate
    /// `node_map` with `(node_idx, local_t_offset, is_rev)` for every node inside `[start..end)`.
    /// Stops cleanly at `FRAG_BREAK_STEP` so extension never crosses discontiguous contigs!
    pub fn extract_hap_slice_with_nodes(
        &self,
        h_idx: usize,
        start: u32,
        end: u32,
        out: &mut Vec<u8>,
        node_map: &mut Vec<(u32, i32, u8)>,
    ) {
        out.clear();
        node_map.clear();
        let hlen = self.hap_len(h_idx);
        let start = start.min(hlen);
        let end = end.min(hlen);
        if start >= end {
            return;
        }
        out.reserve((end - start) as usize);

        let mut cur = self.walk_cursor_at(h_idx, start);
        while let Some((oriented, step_start, step_end)) = cur.current() {
            if step_start >= end || oriented == FRAG_BREAK_STEP {
                break;
            }
            let lo = start.max(step_start) - step_start;
            let hi = end.min(step_end) - step_start;
            let cid = (oriented >> 1) as usize;
            let is_rev = (oriented & 1) != 0;
            let meta = unsafe { *self.nodes.get_unchecked(cid) };
            let s0 = meta.seq_offset as usize;
            let len = meta.len as usize;

            let node_t_start = (step_start as i64 - start as i64) as i32;
            node_map.push((cid as u32, node_t_start, is_rev as u8));

            let nseq = &self.node_seqs[s0..s0 + len];
            if !is_rev {
                out.extend_from_slice(&nseq[lo as usize..hi as usize]);
            } else {
                for pos in lo..hi {
                    let orig_b = nseq[len - 1 - pos as usize];
                    out.push(crate::dna::comp_ascii(orig_b));
                }
            }
            cur.bump();
        }
        node_map.sort_unstable_by_key(|&(cid, _, _)| cid);
    }

    /// Project a `(h_idx, hap_pos)` coordinate onto linear reference coordinates.
    #[inline]
    #[allow(dead_code)]
    pub fn project_hap_to_ref(&self, h_idx: usize, hap_pos: u32) -> (u32, bool) {
        let hlen = self.hap_len(h_idx);
        if hlen == 0 {
            return (0, false);
        }
        let hap_pos = hap_pos.min(hlen - 1);
        let Some((oriented, step_start, _)) = self.walk_cursor_at(h_idx, hap_pos).current() else {
            return (0, false);
        };
        if oriented == FRAG_BREAK_STEP {
            return (0, false);
        }
        let local_off = hap_pos - step_start;
        let cid = (oriented >> 1) as usize;
        let is_rev = (oriented & 1) != 0;
        let meta = &self.nodes[cid];
        let is_ref = (meta.flags & 1) != 0;
        let ref_pos = if is_ref {
            let ref_rev = (meta.flags & 2) != 0;
            if is_rev == ref_rev {
                meta.ref_pos + local_off
            } else {
                meta.ref_pos + meta.len.saturating_sub(1 + local_off)
            }
        } else {
            meta.ref_pos
        };
        (ref_pos, is_ref)
    }

    /// Map a `pan_tag` (`node.seq_offset + node_off`) back to `(node_idx, node_off)` in O(log |V|).
    #[inline]
    pub fn decode_pan_tag(&self, pan_tag: u32) -> (u32, u32) {
        let idx = self
            .nodes
            .partition_point(|n| n.seq_offset <= pan_tag)
            .saturating_sub(1);
        let off = pan_tag - self.nodes[idx].seq_offset;
        (idx as u32, off)
    }
}

// ==============================================================================
// TAGIDX07 Block-Checkpointed COPY_REF + Delta-Varint Walk Codec & Zero-Alloc Cursor
// ==============================================================================

const OP_COPY_DR1_BASE: u8 = 0x00; // 0x00..=0x3F: dr=+1, len=(tag)+1 (1..=64)
const OP_COPY_DR0_BASE: u8 = 0x40; // 0x40..=0x5F: dr= 0, len=(tag-0x40)+1 (1..=32)
const OP_COPY_DR2_BASE: u8 = 0x60; // 0x60..=0x7F: dr=+2, len=(tag-0x60)+1 (1..=32)
const OP_LIT_SMALL_BASE: u8 = 0x80; // 0x80..=0xBF: delta=(tag-0x80)-32 (-32..=+31)
const OP_COPY_GEN: u8 = 0xC0; // zigzag(dr) + uleb128(len-1)
const OP_COPY_LONG_DR1: u8 = 0xC1; // dr=+1, uleb128(len-1)
const OP_COPY_LONG_DR0: u8 = 0xC2; // dr= 0, uleb128(len-1)
const OP_COPY_LONG_DR2: u8 = 0xC3; // dr=+2, uleb128(len-1)
const OP_LIT_GEN: u8 = 0xC4; // zigzag(delta)
const OP_FRAG_BREAK: u8 = 0xFF; // FRAG_BREAK_STEP (+1 virtual bp)

#[inline(always)]
fn write_uleb(out: &mut Vec<u8>, mut v: u64) {
    loop {
        let mut b = (v & 0x7F) as u8;
        v >>= 7;
        if v != 0 {
            b |= 0x80;
        }
        out.push(b);
        if v == 0 {
            break;
        }
    }
}

#[inline(always)]
fn write_zleb(out: &mut Vec<u8>, d: i64) {
    let zz = ((d << 1) ^ (d >> 63)) as u64;
    write_uleb(out, zz);
}

#[inline(always)]
fn read_uleb(stream: &[u8], pos: &mut usize) -> u64 {
    let mut val = 0u64;
    let mut shift = 0u32;
    loop {
        let b = unsafe { *stream.get_unchecked(*pos) };
        *pos += 1;
        val |= ((b & 0x7F) as u64) << shift;
        if (b & 0x80) == 0 {
            return val;
        }
        shift += 7;
    }
}

#[inline(always)]
fn read_zleb(stream: &[u8], pos: &mut usize) -> i64 {
    let z = read_uleb(stream, pos);
    ((z >> 1) as i64) ^ -((z & 1) as i64)
}

fn encode_hap_walk_compressed(
    walk_h: &[u32],
    offs_h: &[u32],
    ref_walk: &[u32],
    ref_step_of: &[u32],
) -> (Vec<u8>, Vec<WalkBlock>) {
    let n = walk_h.len();
    if n == 0 {
        return (Vec::new(), Vec::new());
    }
    let mut stream = Vec::with_capacity(n / 3 + 64);
    let mut blocks = Vec::with_capacity((offs_h[n] / WALK_BLOCK_TARGET_BP) as usize + 2);
    blocks.push(WalkBlock {
        hap_pos: offs_h[0],
        byte_off: 0,
    });
    let mut blk_start_pos = offs_h[0];
    let mut prev_ref: i64 = 0;
    let mut prev_ori: i64 = 0;
    let mut i = 0usize;

    while i < n {
        if i > 0 && offs_h[i].saturating_sub(blk_start_pos) >= WALK_BLOCK_TARGET_BP {
            blocks.push(WalkBlock {
                hap_pos: offs_h[i],
                byte_off: u32::try_from(stream.len())
                    .expect("compressed haplotype walk stream exceeds 4 GiB"),
            });
            blk_start_pos = offs_h[i];
            prev_ref = 0;
            prev_ori = 0;
        }

        let v = walk_h[i];
        if v == FRAG_BREAK_STEP {
            stream.push(OP_FRAG_BREAK);
            i += 1;
            continue;
        }

        // Prefer a local match continuing right after `prev_ref` (handles GFA cycles cleanly),
        // otherwise fall back to `ref_step_of[v]`.
        let mut rs_opt: Option<usize> = None;
        if prev_ref > 0 {
            for cand_dr in [1i64, 0, 2] {
                let c = prev_ref + cand_dr;
                if c >= 0 && (c as usize) < ref_walk.len() && ref_walk[c as usize] == v {
                    rs_opt = Some(c as usize);
                    break;
                }
            }
        }
        if rs_opt.is_none() && (v as usize) < ref_step_of.len() {
            let r = ref_step_of[v as usize];
            if r != u32::MAX {
                rs_opt = Some(r as usize);
            }
        }

        if let Some(rs) = rs_opt {
            let mut rlen = 1usize;
            while i + rlen < n && rs + rlen < ref_walk.len() {
                let wv = walk_h[i + rlen];
                if wv == FRAG_BREAK_STEP || wv != ref_walk[rs + rlen] {
                    break;
                }
                if offs_h[i + rlen].saturating_sub(blk_start_pos) >= WALK_BLOCK_TARGET_BP {
                    break;
                }
                rlen += 1;
            }
            let dr = (rs as i64) - prev_ref;
            if rlen >= 2 || (0..=2).contains(&dr) {
                if dr == 1 && rlen <= 64 {
                    stream.push(OP_COPY_DR1_BASE + (rlen as u8 - 1));
                } else if dr == 0 && rlen <= 32 {
                    stream.push(OP_COPY_DR0_BASE + (rlen as u8 - 1));
                } else if dr == 2 && rlen <= 32 {
                    stream.push(OP_COPY_DR2_BASE + (rlen as u8 - 1));
                } else if dr == 1 {
                    stream.push(OP_COPY_LONG_DR1);
                    write_uleb(&mut stream, (rlen - 1) as u64);
                } else if dr == 0 {
                    stream.push(OP_COPY_LONG_DR0);
                    write_uleb(&mut stream, (rlen - 1) as u64);
                } else if dr == 2 {
                    stream.push(OP_COPY_LONG_DR2);
                    write_uleb(&mut stream, (rlen - 1) as u64);
                } else {
                    stream.push(OP_COPY_GEN);
                    write_zleb(&mut stream, dr);
                    write_uleb(&mut stream, (rlen - 1) as u64);
                }
                prev_ref = (rs + rlen) as i64;
                prev_ori = ref_walk[rs + rlen - 1] as i64;
                i += rlen;
                continue;
            }
        }

        // Literal non-ref (or 1-step remote) node delta
        let d = (v as i64) - prev_ori;
        if (-32..=31).contains(&d) {
            stream.push(OP_LIT_SMALL_BASE + (d + 32) as u8);
        } else {
            stream.push(OP_LIT_GEN);
            write_zleb(&mut stream, d);
        }
        prev_ori = v as i64;
        i += 1;
    }

    (stream, blocks)
}

/// Zero-allocation stack cursor yielding `(oriented_node, step_start_bp, step_end_bp)` over any haplotype walk.
pub struct WalkCursor<'a> {
    nodes: &'a [NodeMeta],
    mode: WalkCursorMode<'a>,
}

enum WalkCursorMode<'a> {
    Slice {
        walk: &'a [u32],
        offsets: &'a [u32],
        step: usize,
    },
    Compressed {
        stream: &'a [u8],
        blocks: &'a [WalkBlock],
        ref_walk: &'a [u32],
        ref_offsets: &'a [u32],
        blk_idx: usize,
        byte_pos: usize,
        next_blk_byte: usize,
        prev_ref: i64,
        prev_ori: i64,
        cur_pos: u32,
        ref_cur: usize,
        ref_end: usize,
        lit_cur: Option<(u32, u32, u32)>,
    },
}

enum DecodedTok {
    RefCopy(usize, usize),
    Lit(u32),
}

impl<'a> WalkCursor<'a> {
    #[inline]
    fn new(graph: &'a PangenomeGraph, h_idx: usize, target_pos: u32) -> Self {
        let nodes = &graph.nodes[..];
        match &graph.walks {
            WalkStorage::Raw {
                hap_walk_data,
                hap_walk_starts,
                hap_offset_data,
                hap_offset_starts,
            } => {
                let walk = &hap_walk_data[hap_walk_starts[h_idx] as usize..hap_walk_starts[h_idx + 1] as usize];
                let offsets = &hap_offset_data[hap_offset_starts[h_idx] as usize..hap_offset_starts[h_idx + 1] as usize];
                let step = if walk.is_empty() || target_pos >= *offsets.last().unwrap_or(&0) {
                    walk.len()
                } else {
                    match offsets.binary_search(&target_pos) {
                        Ok(mut i) => {
                            while i + 1 < offsets.len() && offsets[i + 1] <= target_pos {
                                i += 1;
                            }
                            i.min(walk.len())
                        }
                        Err(i) => i.saturating_sub(1).min(walk.len()),
                    }
                };
                Self {
                    nodes,
                    mode: WalkCursorMode::Slice { walk, offsets, step },
                }
            }
            WalkStorage::Compressed {
                ref_walk,
                ref_offsets,
                hap_lens,
                stream_data,
                stream_starts,
                block_data,
                block_starts,
            } => {
                if h_idx == 0 {
                    let walk = &ref_walk[..];
                    let offsets = &ref_offsets[..];
                    let step = if walk.is_empty() || target_pos >= *offsets.last().unwrap_or(&0) {
                        walk.len()
                    } else {
                        match offsets.binary_search(&target_pos) {
                            Ok(mut i) => {
                                while i + 1 < offsets.len() && offsets[i + 1] <= target_pos {
                                    i += 1;
                                }
                                i.min(walk.len())
                            }
                            Err(i) => i.saturating_sub(1).min(walk.len()),
                        }
                    };
                    return Self {
                        nodes,
                        mode: WalkCursorMode::Slice { walk, offsets, step },
                    };
                }
                let blocks = &block_data[block_starts[h_idx] as usize..block_starts[h_idx + 1] as usize];
                let stream = &stream_data[stream_starts[h_idx] as usize..stream_starts[h_idx + 1] as usize];
                if blocks.is_empty() || target_pos >= hap_lens[h_idx] {
                    return Self {
                        nodes,
                        mode: WalkCursorMode::Slice {
                            walk: &[],
                            offsets: &[],
                            step: 0,
                        },
                    };
                }
                let blk_idx = blocks
                    .partition_point(|b| b.hap_pos <= target_pos)
                    .saturating_sub(1);
                let byte_pos = blocks[blk_idx].byte_off as usize;
                let next_blk_byte = if blk_idx + 1 < blocks.len() {
                    blocks[blk_idx + 1].byte_off as usize
                } else {
                    stream.len()
                };
                let cur_pos = blocks[blk_idx].hap_pos;
                let mut cur = Self {
                    nodes,
                    mode: WalkCursorMode::Compressed {
                        stream,
                        blocks,
                        ref_walk: &ref_walk[..],
                        ref_offsets: &ref_offsets[..],
                        blk_idx,
                        byte_pos,
                        next_blk_byte,
                        prev_ref: 0,
                        prev_ori: 0,
                        cur_pos,
                        ref_cur: 0,
                        ref_end: 0,
                        lit_cur: None,
                    },
                };
                cur.seek_compressed(target_pos);
                cur
            }
        }
    }

    #[inline(always)]
    fn decode_next_token(
        stream: &[u8],
        blocks: &[WalkBlock],
        ref_walk: &[u32],
        blk_idx: &mut usize,
        byte_pos: &mut usize,
        next_blk_byte: &mut usize,
        prev_ref: &mut i64,
        prev_ori: &mut i64,
        cur_pos: u32,
    ) -> Option<DecodedTok> {
        if *byte_pos >= stream.len() {
            return None;
        }
        if *byte_pos == *next_blk_byte {
            *blk_idx += 1;
            debug_assert!(*blk_idx < blocks.len());
            debug_assert_eq!(cur_pos, blocks[*blk_idx].hap_pos);
            *next_blk_byte = if *blk_idx + 1 < blocks.len() {
                blocks[*blk_idx + 1].byte_off as usize
            } else {
                stream.len()
            };
            *prev_ref = 0;
            *prev_ori = 0;
        }
        let tag = unsafe { *stream.get_unchecked(*byte_pos) };
        *byte_pos += 1;
        if tag < 0x80 {
            let (dr, len) = if tag < 0x40 {
                (1i64, (tag as usize) + 1)
            } else if tag < 0x60 {
                (0i64, ((tag - 0x40) as usize) + 1)
            } else {
                (2i64, ((tag - 0x60) as usize) + 1)
            };
            let rs = (*prev_ref + dr) as usize;
            *prev_ref = (rs + len) as i64;
            *prev_ori = unsafe { *ref_walk.get_unchecked(rs + len - 1) } as i64;
            Some(DecodedTok::RefCopy(rs, len))
        } else if tag < 0xC0 {
            let d = (tag - OP_LIT_SMALL_BASE) as i64 - 32;
            let v = (*prev_ori + d) as u32;
            *prev_ori = v as i64;
            Some(DecodedTok::Lit(v))
        } else {
            match tag {
                OP_COPY_GEN => {
                    let dr = read_zleb(stream, byte_pos);
                    let len = (read_uleb(stream, byte_pos) as usize) + 1;
                    let rs = (*prev_ref + dr) as usize;
                    *prev_ref = (rs + len) as i64;
                    *prev_ori = unsafe { *ref_walk.get_unchecked(rs + len - 1) } as i64;
                    Some(DecodedTok::RefCopy(rs, len))
                }
                OP_COPY_LONG_DR1 => {
                    let len = (read_uleb(stream, byte_pos) as usize) + 1;
                    let rs = (*prev_ref + 1) as usize;
                    *prev_ref = (rs + len) as i64;
                    *prev_ori = unsafe { *ref_walk.get_unchecked(rs + len - 1) } as i64;
                    Some(DecodedTok::RefCopy(rs, len))
                }
                OP_COPY_LONG_DR0 => {
                    let len = (read_uleb(stream, byte_pos) as usize) + 1;
                    let rs = *prev_ref as usize;
                    *prev_ref = (rs + len) as i64;
                    *prev_ori = unsafe { *ref_walk.get_unchecked(rs + len - 1) } as i64;
                    Some(DecodedTok::RefCopy(rs, len))
                }
                OP_COPY_LONG_DR2 => {
                    let len = (read_uleb(stream, byte_pos) as usize) + 1;
                    let rs = (*prev_ref + 2) as usize;
                    *prev_ref = (rs + len) as i64;
                    *prev_ori = unsafe { *ref_walk.get_unchecked(rs + len - 1) } as i64;
                    Some(DecodedTok::RefCopy(rs, len))
                }
                OP_LIT_GEN => {
                    let d = read_zleb(stream, byte_pos);
                    let v = (*prev_ori + d) as u32;
                    *prev_ori = v as i64;
                    Some(DecodedTok::Lit(v))
                }
                OP_FRAG_BREAK => Some(DecodedTok::Lit(FRAG_BREAK_STEP)),
                _ => unreachable!("invalid TAGIDX07 walk opcode 0x{:02x}", tag),
            }
        }
    }

    #[inline]
    fn seek_compressed(&mut self, target_pos: u32) {
        let nodes = self.nodes;
        let WalkCursorMode::Compressed {
            stream,
            blocks,
            ref_walk,
            ref_offsets,
            blk_idx,
            byte_pos,
            next_blk_byte,
            prev_ref,
            prev_ori,
            cur_pos,
            ref_cur,
            ref_end,
            lit_cur,
        } = &mut self.mode
        else {
            return;
        };

        while let Some(tok) = Self::decode_next_token(
            stream,
            blocks,
            ref_walk,
            blk_idx,
            byte_pos,
            next_blk_byte,
            prev_ref,
            prev_ori,
            *cur_pos,
        ) {
            match tok {
                DecodedTok::RefCopy(rs, len) => {
                    let r_bp0 = unsafe { *ref_offsets.get_unchecked(rs) };
                    let r_bp1 = unsafe { *ref_offsets.get_unchecked(rs + len) };
                    let run_bp = r_bp1 - r_bp0;
                    if *cur_pos + run_bp <= target_pos {
                        *cur_pos += run_bp;
                        continue;
                    }
                    let want_ref_bp = r_bp0 + (target_pos - *cur_pos);
                    let sub = &ref_offsets[rs..=rs + len];
                    let rel = match sub.binary_search(&want_ref_bp) {
                        Ok(mut k) => {
                            while k + 1 < len && sub[k + 1] <= want_ref_bp {
                                k += 1;
                            }
                            k.min(len - 1)
                        }
                        Err(k) => k.saturating_sub(1).min(len - 1),
                    };
                    *cur_pos += sub[rel] - r_bp0;
                    *ref_cur = rs + rel;
                    *ref_end = rs + len;
                    *lit_cur = None;
                    return;
                }
                DecodedTok::Lit(v) => {
                    let slen = if v == FRAG_BREAK_STEP {
                        1
                    } else {
                        unsafe { nodes.get_unchecked((v >> 1) as usize).len }
                    };
                    if *cur_pos + slen <= target_pos {
                        *cur_pos += slen;
                        continue;
                    }
                    *lit_cur = Some((v, *cur_pos, *cur_pos + slen));
                    *ref_cur = 0;
                    *ref_end = 0;
                    return;
                }
            }
        }
        *ref_cur = 0;
        *ref_end = 0;
        *lit_cur = None;
    }

    #[inline(always)]
    fn load_next_compressed(&mut self) {
        let nodes = self.nodes;
        let WalkCursorMode::Compressed {
            stream,
            blocks,
            ref_walk,
            blk_idx,
            byte_pos,
            next_blk_byte,
            prev_ref,
            prev_ori,
            cur_pos,
            ref_cur,
            ref_end,
            lit_cur,
            ..
        } = &mut self.mode
        else {
            return;
        };

        if let Some(tok) = Self::decode_next_token(
            stream,
            blocks,
            ref_walk,
            blk_idx,
            byte_pos,
            next_blk_byte,
            prev_ref,
            prev_ori,
            *cur_pos,
        ) {
            match tok {
                DecodedTok::RefCopy(rs, len) => {
                    *ref_cur = rs;
                    *ref_end = rs + len;
                    *lit_cur = None;
                }
                DecodedTok::Lit(v) => {
                    let slen = if v == FRAG_BREAK_STEP {
                        1
                    } else {
                        unsafe { nodes.get_unchecked((v >> 1) as usize).len }
                    };
                    *lit_cur = Some((v, *cur_pos, *cur_pos + slen));
                    *ref_cur = 0;
                    *ref_end = 0;
                }
            }
        } else {
            *ref_cur = 0;
            *ref_end = 0;
            *lit_cur = None;
        }
    }

    /// Return current `(oriented, step_start_bp, step_end_bp)`, or `None` at end of walk.
    #[inline(always)]
    pub fn current(&self) -> Option<(u32, u32, u32)> {
        match &self.mode {
            WalkCursorMode::Slice { walk, offsets, step } => {
                if *step < walk.len() {
                    let s = *step;
                    Some((
                        unsafe { *walk.get_unchecked(s) },
                        unsafe { *offsets.get_unchecked(s) },
                        unsafe { *offsets.get_unchecked(s + 1) },
                    ))
                } else {
                    None
                }
            }
            WalkCursorMode::Compressed {
                ref_walk,
                ref_offsets,
                cur_pos,
                ref_cur,
                ref_end,
                lit_cur,
                ..
            } => {
                if *ref_cur < *ref_end {
                    let s = *ref_cur;
                    let slen = unsafe {
                        *ref_offsets.get_unchecked(s + 1) - *ref_offsets.get_unchecked(s)
                    };
                    Some((unsafe { *ref_walk.get_unchecked(s) }, *cur_pos, *cur_pos + slen))
                } else {
                    *lit_cur
                }
            }
        }
    }

    /// Advance cursor by exactly one walk step.
    #[inline(always)]
    pub fn bump(&mut self) {
        match &mut self.mode {
            WalkCursorMode::Slice { walk, step, .. } => {
                if *step < walk.len() {
                    *step += 1;
                }
            }
            WalkCursorMode::Compressed {
                ref_offsets,
                cur_pos,
                ref_cur,
                ref_end,
                lit_cur,
                ..
            } => {
                if *ref_cur < *ref_end {
                    let s = *ref_cur;
                    *cur_pos += unsafe {
                        *ref_offsets.get_unchecked(s + 1) - *ref_offsets.get_unchecked(s)
                    };
                    *ref_cur += 1;
                    if *ref_cur == *ref_end {
                        self.load_next_compressed();
                    }
                } else if let Some((_, _, step_end)) = *lit_cur {
                    *cur_pos = step_end;
                    *lit_cur = None;
                    self.load_next_compressed();
                }
            }
        }
    }

    /// Advance monotonically until `current().step_end > target_pos` (or EOF).
    #[inline(always)]
    pub fn advance_to(&mut self, target_pos: u32) {
        while let Some((_, _, step_end)) = self.current() {
            if step_end > target_pos {
                break;
            }
            self.bump();
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::dna::encode_base;
    use crate::index::TagIndex;
    use std::io::Write;

    fn has_exact_match(idx: &TagIndex, query: &[u8]) -> bool {
        if query.len() < idx.kmer_k {
            return false;
        }
        let tail = &query[query.len() - idx.kmer_k..];
        let mut code = 0usize;
        for &b in tail {
            let sym = encode_base(b);
            if !(2..=5).contains(&sym) {
                return false;
            }
            code = (code << 2) | ((sym - 2) as usize);
        }
        let mut iv = idx.kmer_table[code];
        if iv.is_empty() {
            return false;
        }
        for &b in query[..query.len() - idx.kmer_k].iter().rev() {
            match idx.backward_step(iv, encode_base(b)) {
                Some(next) => iv = next,
                None => return false,
            }
        }
        !iv.is_empty()
    }

    #[test]
    fn test_discontiguous_w_fragments_boundaries_and_source_coords() {
        // Reference spans nodes 1 -> 2 -> 3 -> 4 (each 40 bp, distinct sequences).
        // Sample S1#1 has TWO discontiguous W fragments:
        //   contigA covering >1>2 (seq_start=100)
        //   contigB covering >3>4 (seq_start=500, or reversed <4<3)
        // Test normal order, permuted order, and reversed second fragment across BOTH SA-IS and PFP!
        let n1 = "AAACCCGGGTTTACGTTGCATGCTAGCTAGTCGATCGATC";
        let n2 = "CCGGAATTCCGGAATTGCATGCTAGCTAGCATGCATGCTA";
        let n3 = "TTGGCCAATTGGCCAAGCTAGCTAGCATGCATGCTAGTCG";
        let n4 = "GCTAGCTAGCTAACGTACGTACGTTTTAAACCCGGGATTC";
        // Junction-only 30-mer gluing the last 15 bp of n2 to the first 15 bp of n3
        // Note: on REF, n2 IS adjacent to n3, so to test a SYNTHETIC junction absent from REF,
        // add a gap node 99 on REF between n2 and n3!
        let n99 = "ACACACACACACACACACACACACACACACACACACACAC";
        let junction_query = format!("{}{}", &n2[25..40], &n3[0..15]);

        let variants = [
            (
                "normal",
                format!(
                    "W\tS1\t1\tcontigA\t100\t180\t>1>2\nW\tS1\t1\tcontigB\t500\t580\t>3>4\n"
                ),
            ),
            (
                "permuted",
                format!(
                    "W\tS1\t1\tcontigB\t500\t580\t>3>4\nW\tS1\t1\tcontigA\t100\t180\t>1>2\n"
                ),
            ),
            (
                "reversed_second",
                format!(
                    "W\tS1\t1\tcontigA\t100\t180\t>1>2\nW\tS1\t1\tcontigB\t500\t580\t<4<3\n"
                ),
            ),
        ];

        for (label, w_lines) in variants {
            let gfa_str = format!(
                "H\tVN:Z:1.1\nS\t1\t{n1}\nS\t2\t{n2}\nS\t99\t{n99}\nS\t3\t{n3}\nS\t4\t{n4}\n\
                 W\tREF\t0\tchr1\t0\t200\t>1>2>99>3>4\n{w_lines}"
            );
            let tmp_gfa = std::env::temp_dir().join(format!(
                "tagalign_frag_{}_{}.gfa",
                label,
                std::process::id()
            ));
            let tmp_idx = std::env::temp_dir().join(format!(
                "tagalign_frag_{}_{}.tidx",
                label,
                std::process::id()
            ));
            {
                let mut f = File::create(&tmp_gfa).unwrap();
                f.write_all(gfa_str.as_bytes()).unwrap();
            }

            for use_pfp in [false, true] {
                let g = PangenomeGraph::from_gfa(&tmp_gfa, "REF", None).unwrap();
                assert_eq!(g.hap_frags(1).len(), 2, "expected 2 fragments for S1#1 ({label})");
                assert!(
                    g.hap_walk(1).contains(&FRAG_BREAK_STEP),
                    "expected FRAG_BREAK_STEP sentinel between fragments ({label})"
                );

                let idx = if use_pfp {
                    TagIndex::build_pfp_with_rate(g, 16)
                } else {
                    TagIndex::build_sais_with_rate(g, 16)
                };
                idx.save(&tmp_idx).unwrap();
                let idx = TagIndex::load(&tmp_idx).unwrap();

                // 1. Synthetic junction-only query MUST NOT match!
                assert!(
                    !has_exact_match(&idx, junction_query.as_bytes()),
                    "synthetic cross-fragment junction matched ({label}, pfp={use_pfp})!"
                );

                // 2. Real sequences inside contigA and contigB MUST match!
                assert!(has_exact_match(&idx, &n2.as_bytes()[5..35]));
                assert!(has_exact_match(&idx, &n3.as_bytes()[5..35]));

                // 3. Fragment source resolution for a slice in the second fragment resolves to contigB!
                let f1 = &idx.graph.hap_frags(1)[1];
                let (cname, src_s, src_e) =
                    idx.graph.resolve_hap_source(1, f1.hap_start + 10, f1.hap_start + 30);
                assert_eq!(cname, "S1#1#contigB", "wrong contig for second fragment ({label})");
                if label == "reversed_second" {
                    // Canonicalization flipped <4<3 (length 80, seq_start 500): [10..30) in forward frame
                    // maps to [500 + 80 - 30, 500 + 80 - 10) = [550, 570) on original contigB!
                    assert_eq!((src_s, src_e), (550, 570));
                } else {
                    assert_eq!((src_s, src_e), (510, 530));
                }

                // 4. extract_hap_slice must stop cleanly at FRAG_BREAK_STEP and never concatenate fragments
                let mut buf = Vec::new();
                idx.graph.extract_hap_slice(1, 70, 95, &mut buf);
                assert_eq!(buf.len(), 10, "extract_hap_slice crossed fragment break ({label})!");
            }

            let _ = std::fs::remove_file(&tmp_gfa);
            let _ = std::fs::remove_file(&tmp_idx);
        }
    }

    #[test]
    fn test_compressed_walks_exact_roundtrip_all_opcodes() {
        // Build a synthetic multi-block (>45 kb, spanning 3+ 16 kb WalkBlocks) GFA graph that hits
        // EVERY TAGIDX07 opcode: dr=1 short & long (>70 steps), dr=0 (insertion), dr=2 (2-node bubble),
        // dr>2 (large deletion), dr<0 (tandem duplication / backward ref jump), small & large literal
        // deltas, reversed inversion steps, and multiple FRAG_BREAK_STEP sentinels!
        let mut gfa = String::from("H\tVN:Z:1.1\n");
        let n_ref_nodes = 220usize; // 220 * 220 bp = 48,400 bp (> 3 * 16,384 bp!)
        let bases = [b'A', b'C', b'G', b'T'];
        for id in 1..=n_ref_nodes {
            let mut seq = String::with_capacity(220);
            for j in 0..220 {
                seq.push(bases[(id * 7 + j * 13 + (j / 11)) & 3] as char);
            }
            gfa.push_str(&format!("S\t{}\t{}\n", id, seq));
        }
        // Add 100 non-ref ALT / insertion / distant-ID nodes (1001..=1100) to force both LIT_SMALL & LIT_GEN
        for k in 0..100usize {
            let id = 1001 + k;
            let mut seq = String::with_capacity(60);
            for j in 0..60 {
                seq.push(bases[(id * 5 + j * 17) & 3] as char);
            }
            gfa.push_str(&format!("S\t{}\t{}\n", id, seq));
        }

        // REF walk: >1>2>...>220
        let mut ref_w = String::new();
        for id in 1..=n_ref_nodes {
            ref_w.push_str(&format!(">{}", id));
        }
        gfa.push_str(&format!("W\tREF\t0\tchr1\t0\t48400\t{}\n", ref_w));

        // HAP1: 2 discontiguous fragments covering all opcodes
        // Fragment 1:
        //   - >1..>75 (75-step COPY_REF > 64 -> hits COPY_LONG)
        //   - >1001 (insertion, next ref >76 -> dr=0!)
        //   - >76..>85 (dr=0 short copy)
        //   - >1002 (SNP replacing 86 -> next ref >87 -> dr=1!)
        //   - >87..>95 (dr=1 short copy)
        //   - >1003 (2-node bubble replacing 96,97 -> next ref >98 -> dr=2!)
        //   - >98..>105 (dr=2 short copy)
        //   - >125..>135 (large deletion skipping 106..124 -> dr=+19 COPY_GEN!)
        //   - >125..>135 (tandem duplication jumping backward -> dr=-10 COPY_GEN!)
        //   - <138<137<136 (small inversion -> reversed literals!)
        //   - >1050>1099>1010 (distant non-ref jumps -> LIT_GEN + LIT_SMALL!)
        let mut f1 = String::new();
        for id in 1..=75 { f1.push_str(&format!(">{}", id)); }
        f1.push_str(">1001");
        for id in 76..=85 { f1.push_str(&format!(">{}", id)); }
        f1.push_str(">1002");
        for id in 87..=95 { f1.push_str(&format!(">{}", id)); }
        f1.push_str(">1003");
        for id in 98..=105 { f1.push_str(&format!(">{}", id)); }
        for id in 125..=135 { f1.push_str(&format!(">{}", id)); }
        for id in 125..=135 { f1.push_str(&format!(">{}", id)); }
        f1.push_str("<138<137<136>1050>1099>1010");
        // Fragment 2 (after FRAG_BREAK_STEP): >140..>220 (81 steps across block boundaries!)
        let mut f2 = String::new();
        for id in 140..=220 { f2.push_str(&format!(">{}", id)); }

        gfa.push_str(&format!("W\tHAP1\t1\tctg1\t0\t30000\t{}\n", f1));
        gfa.push_str(&format!("W\tHAP1\t1\tctg2\t0\t18000\t{}\n", f2));

        let tmp_gfa = std::env::temp_dir().join(format!(
            "tagalign_v7_codec_{}.gfa",
            std::process::id()
        ));
        {
            let mut f = File::create(&tmp_gfa).unwrap();
            f.write_all(gfa.as_bytes()).unwrap();
        }

        let g_raw = PangenomeGraph::from_gfa(&tmp_gfa, "REF", None).unwrap();
        let mut g_cmp = PangenomeGraph::from_gfa(&tmp_gfa, "REF", None).unwrap();
        g_cmp.compress_walks();
        assert!(g_cmp.is_walks_compressed());
        assert!(g_cmp.walk_bytes() + g_cmp.offset_bytes() < g_raw.walk_bytes() + g_raw.offset_bytes());

        for h in 0..g_raw.num_haps() {
            assert_eq!(g_raw.hap_len(h), g_cmp.hap_len(h));
            // 1. Exact full sequential walk step-by-step equality
            let mut c_raw = g_raw.walk_cursor_at(h, 0);
            let mut c_cmp = g_cmp.walk_cursor_at(h, 0);
            let mut steps = 0usize;
            loop {
                let a = c_raw.current();
                let b = c_cmp.current();
                assert_eq!(a, b, "step mismatch on hap {} at step {}", h, steps);
                if a.is_none() {
                    break;
                }
                c_raw.bump();
                c_cmp.bump();
                steps += 1;
            }
            assert!(steps > 100);

            // 2. Exact append_haplotype_encoded equality
            let mut enc_raw = Vec::new();
            let mut enc_cmp = Vec::new();
            g_raw.append_haplotype_encoded(h, &mut enc_raw);
            g_cmp.append_haplotype_encoded(h, &mut enc_cmp);
            assert_eq!(enc_raw, enc_cmp);

            // 3. Exhaustive random-access seek checks across block boundaries, step boundaries, and FRAG_BREAK!
            let hlen = g_raw.hap_len(h);
            let mut s_raw = Vec::new();
            let mut s_cmp = Vec::new();
            let mut nm_raw = Vec::new();
            let mut nm_cmp = Vec::new();
            let mut pos = 0u32;
            while pos <= hlen + 5 {
                assert_eq!(
                    g_raw.walk_cursor_at(h, pos).current(),
                    g_cmp.walk_cursor_at(h, pos).current(),
                    "seek mismatch on hap {} at pos {}",
                    h,
                    pos
                );
                assert_eq!(
                    g_raw.hap_pos_to_tag(h, pos),
                    g_cmp.hap_pos_to_tag(h, pos),
                    "tag mismatch on hap {} at pos {}",
                    h,
                    pos
                );
                assert_eq!(
                    g_raw.hap_pos_to_sampled_tag(h, pos, 16),
                    g_cmp.hap_pos_to_sampled_tag(h, pos, 16),
                    "sampled tag mismatch on hap {} at pos {}",
                    h,
                    pos
                );
                assert_eq!(
                    g_raw.project_hap_to_ref(h, pos),
                    g_cmp.project_hap_to_ref(h, pos),
                    "project_hap_to_ref mismatch on hap {} at pos {}",
                    h,
                    pos
                );
                let end = (pos + 2500).min(hlen);
                g_raw.extract_hap_slice(h, pos, end, &mut s_raw);
                g_cmp.extract_hap_slice(h, pos, end, &mut s_cmp);
                assert_eq!(s_raw, s_cmp, "slice mismatch on hap {} at {}..{}", h, pos, end);

                g_raw.extract_hap_slice_with_nodes(h, pos, end, &mut s_raw, &mut nm_raw);
                g_cmp.extract_hap_slice_with_nodes(h, pos, end, &mut s_cmp, &mut nm_cmp);
                assert_eq!(s_raw, s_cmp);
                assert_eq!(nm_raw, nm_cmp);

                pos += 97; // prime stride hits block boundaries, mid-nodes, and fragment breaks!
            }
        }

        let _ = std::fs::remove_file(&tmp_gfa);
    }
}

