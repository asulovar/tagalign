//! GFA pangenome parser with logical-haplotype grouping (handling multi-contig HPRC walks),
//! topological node ordering, 512-haplotype bitmasks (covering HPRC Release 2), and exact reference projection.

use crate::index::PodBuf;
use bytemuck::{Pod, Zeroable};
use std::collections::HashMap;
use std::fs::File;
use std::io::{self, BufRead, BufReader};
use std::path::Path;

/// Number of `u64` words in each node's haplotype membership bitmask (8 * 64 = 512 haplotypes).
pub const MAX_HAP_MASK_WORDS: usize = 8;
/// Maximum number of logical haplotypes supported per index (covers HPRC Release 2's 464 haplotypes).
pub const MAX_SUPPORTED_HAPS: usize = MAX_HAP_MASK_WORDS * 64;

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

/// Parsed pangenome graph backed by zero-copy mmap-capable `PodBuf`s.
pub struct PangenomeGraph {
    pub ref_name: String,
    pub ref_len: u32,
    /// Flat concatenated unique node sequences (uppercase ASCII A/C/G/T/N).
    pub node_seqs: PodBuf<u8>,
    /// Per-node metadata indexed by compact topological `node_idx`.
    pub nodes: PodBuf<NodeMeta>,
    /// Logical haplotype names (`sample#hap_idx`).
    pub hap_names: Vec<String>,
    /// Flat CSR array of compact oriented node walks across all haplotypes: `(node_idx << 1) | is_rev`.
    pub hap_walk_data: PodBuf<u32>,
    /// Start indices into `hap_walk_data` (len = num_haps + 1).
    pub hap_walk_starts: Vec<u64>,
    /// Flat CSR array of cumulative base offsets per haplotype walk step.
    pub hap_offset_data: PodBuf<u32>,
    /// Start indices into `hap_offset_data` (len = num_haps + 1).
    pub hap_offset_starts: Vec<u64>,
    /// Flat CSR array of sparse sorted `(ref_pos, hap_pos)` checkpoints per haplotype.
    pub hap_ckpt_data: PodBuf<RefHapCkpt>,
    /// Start indices into `hap_ckpt_data` (len = num_haps + 1).
    pub hap_ckpt_starts: Vec<u64>,
}

impl PangenomeGraph {
    /// Parse a GFA with default contig/node orientation canonicalization enabled.
    #[allow(dead_code)]
    pub fn from_gfa(path: &Path, ref_prefix: &str, max_haps: Option<usize>) -> io::Result<Self> {
        Self::from_gfa_opts(path, ref_prefix, max_haps, true)
    }

    /// Parse a GFA (S, P, W lines), group multi-contig `W` lines by logical haplotype (`sample#hap_idx`),
    /// optionally canonicalize reverse-oriented contigs and bubble nodes to the reference frame,
    /// assign reference coordinates to all nodes, and sort nodes in topological reference order.
    pub fn from_gfa_opts(
        path: &Path,
        ref_prefix: &str,
        max_haps: Option<usize>,
        canonicalize: bool,
    ) -> io::Result<Self> {
        let f = File::open(path)?;
        let reader = BufReader::with_capacity(8 << 20, f);

        let mut raw_nodes: HashMap<u64, Vec<u8>> = HashMap::new();
        // Map logical haplotype key -> (full display name, list of walk fragments)
        let mut hap_order: Vec<String> = Vec::new();
        let mut hap_frags: HashMap<String, (String, Vec<Vec<(u64, bool)>>)> = HashMap::new();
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
                    if !hap_frags.contains_key(&key) {
                        hap_order.push(key.clone());
                        hap_frags.insert(key, (pname, vec![steps]));
                    } else {
                        hap_frags.get_mut(&key).unwrap().1.push(steps);
                    }
                }
                b'W' => {
                    let parts: Vec<&str> = line.split('\t').collect();
                    if parts.len() < 7 {
                        continue;
                    }
                    let key = format!("{}#{}", parts[1], parts[2]);
                    let full_name = format!("{}#{}#{}", parts[1], parts[2], parts[3]);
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
                    if !hap_frags.contains_key(&key) {
                        hap_order.push(key.clone());
                        hap_frags.insert(key, (full_name, vec![steps]));
                    } else {
                        hap_frags.get_mut(&key).unwrap().1.push(steps);
                    }
                }
                _ => {}
            }
        }

        let ref_key = ref_key.unwrap_or_else(|| {
            panic!("Reference path matching '{}' not found in GFA", ref_prefix)
        });

        // Build ordered logical haplotypes: reference first (h_idx = 0), then up to max_haps
        let mut ordered_haps: Vec<(String, Vec<Vec<(u64, bool)>>)> = Vec::new();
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
            for &(orig_id, is_rev) in frag {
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
        // reference orientation! This collapses forward + reverse-complement strands into a single
        // ~2x smaller pangenome RLBWT and eliminates spurious reverse-contig strand flips.
        let mut canon_contigs = 0usize;
        for (_, frags) in ordered_haps.iter_mut().skip(1) {
            if canonicalize {
                for steps in frags.iter_mut() {
                    let mut fwd_ref = 0usize;
                    let mut rev_ref = 0usize;
                    for &(nid, is_rev) in steps.iter() {
                        if let Some(&(_, ref_is_rev)) = ref_node_info.get(&nid) {
                            if is_rev == ref_is_rev {
                                fwd_ref += 1;
                            } else {
                                rev_ref += 1;
                            }
                        }
                    }
                    if rev_ref > fwd_ref {
                        steps.reverse();
                        for (_, is_rev) in steps.iter_mut() {
                            *is_rev = !*is_rev;
                        }
                        canon_contigs += 1;
                    }
                }
            }
            // Sort each haplotype's multi-contig fragments by their first reference anchor
            frags.sort_by_key(|steps| {
                steps
                    .iter()
                    .find_map(|&(nid, _)| ref_node_info.get(&nid).map(|&(rp, _)| rp))
                    .unwrap_or(u32::MAX)
            });
        }

        // Collect used nodes and optionally canonicalize non-reference nodes traversed predominantly in reverse
        let mut used_orig: HashMap<u64, ()> = HashMap::with_capacity(raw_nodes.len());
        let mut nonref_orient: HashMap<u64, (u32, u32)> = HashMap::new();
        for (_, frags) in &ordered_haps {
            for steps in frags {
                for &(nid, is_rev) in steps {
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
                    for steps in frags.iter_mut() {
                        for (nid, is_rev) in steps.iter_mut() {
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
            for steps in frags {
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

        // Step 4: Flatten each logical haplotype's sorted fragments into CSR flat buffers
        let mut hap_names = Vec::with_capacity(ordered_haps.len());
        let mut hap_walk_data = Vec::new();
        let mut hap_walk_starts = Vec::with_capacity(ordered_haps.len() + 1);
        let mut hap_offset_data = Vec::new();
        let mut hap_offset_starts = Vec::with_capacity(ordered_haps.len() + 1);
        let mut hap_ckpt_data = Vec::new();
        let mut hap_ckpt_starts = Vec::with_capacity(ordered_haps.len() + 1);
        hap_walk_starts.push(0u64);
        hap_offset_starts.push(0u64);
        hap_ckpt_starts.push(0u64);

        for (h_idx, (hname, frags)) in ordered_haps.into_iter().enumerate() {
            hap_names.push(hname);
            let total_steps: usize = frags.iter().map(|f| f.len()).sum();
            hap_walk_data.reserve(total_steps);
            hap_offset_data.reserve(total_steps + 1);
            let mut ckpts: Vec<RefHapCkpt> = Vec::with_capacity(total_steps / 64 + 16);
            let mut hpos = 0u32;
            let mut last_ckpt_ref = 0u32;
            let mut have_ckpt = false;
            hap_offset_data.push(0);

            for steps in frags {
                for (orig_id, is_rev) in steps {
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
            }
            ckpts.sort_unstable_by_key(|c| c.ref_pos);
            hap_ckpt_data.extend_from_slice(&ckpts);
            hap_walk_starts.push(hap_walk_data.len() as u64);
            hap_offset_starts.push(hap_offset_data.len() as u64);
            hap_ckpt_starts.push(hap_ckpt_data.len() as u64);
        }

        Ok(Self {
            ref_name,
            ref_len,
            node_seqs: PodBuf::Owned(node_seqs),
            nodes: PodBuf::Owned(nodes),
            hap_names,
            hap_walk_data: PodBuf::Owned(hap_walk_data),
            hap_walk_starts,
            hap_offset_data: PodBuf::Owned(hap_offset_data),
            hap_offset_starts,
            hap_ckpt_data: PodBuf::Owned(hap_ckpt_data),
            hap_ckpt_starts,
        })
    }

    #[inline(always)]
    pub fn num_haps(&self) -> usize {
        self.hap_names.len()
    }

    #[inline(always)]
    pub fn hap_walk(&self, h: usize) -> &[u32] {
        let s = self.hap_walk_starts[h] as usize;
        let e = self.hap_walk_starts[h + 1] as usize;
        &self.hap_walk_data[s..e]
    }

    #[inline(always)]
    pub fn hap_offsets(&self, h: usize) -> &[u32] {
        let s = self.hap_offset_starts[h] as usize;
        let e = self.hap_offset_starts[h + 1] as usize;
        &self.hap_offset_data[s..e]
    }

    #[inline(always)]
    pub fn hap_ckpts(&self, h: usize) -> &[RefHapCkpt] {
        let s = self.hap_ckpt_starts[h] as usize;
        let e = self.hap_ckpt_starts[h + 1] as usize;
        &self.hap_ckpt_data[s..e]
    }

    #[inline(always)]
    pub fn hap_len(&self, h: usize) -> u32 {
        *self.hap_offsets(h).last().unwrap()
    }

    /// Rebuild dense 2 kb `(ref_pos, hap_pos)` checkpoints from `hap_walk`s (used only when upgrading
    /// legacy `.tidx` v0.3 files; `.tidx` v0.4 files already have zero-copy mmap checkpoints!).
    pub fn rebuild_ckpts(&mut self) {
        let n_haps = self.num_haps();
        let mut flat_ckpts: Vec<RefHapCkpt> = Vec::new();
        let mut flat_starts: Vec<u64> = Vec::with_capacity(n_haps + 1);
        flat_starts.push(0);
        for h_idx in 0..n_haps {
            let walk = self.hap_walk(h_idx);
            let offsets = self.hap_offsets(h_idx);
            let mut ckpts: Vec<RefHapCkpt> = Vec::with_capacity(walk.len() / 64 + 16);
            let mut last_ckpt_ref = 0u32;
            let mut have_ckpt = false;
            for (s, &oriented) in walk.iter().enumerate() {
                let cid = (oriented >> 1) as usize;
                let meta = unsafe { *self.nodes.get_unchecked(cid) };
                if (meta.flags & 1) != 0
                    && (!have_ckpt || meta.ref_pos.abs_diff(last_ckpt_ref) >= 2048)
                {
                    ckpts.push(RefHapCkpt {
                        ref_pos: meta.ref_pos,
                        hap_pos: unsafe { *offsets.get_unchecked(s) },
                    });
                    last_ckpt_ref = meta.ref_pos;
                    have_ckpt = true;
                }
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
            if abs_dh > dr.saturating_mul(4).saturating_add(16_384) {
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
        Some((h0.min(h1), h0.max(h1), h0 > h1))
    }

    /// Append encoded DNA symbols (2..=6) of haplotype `h_idx` directly into `out` (zero extra buffers!).
    pub fn append_haplotype_encoded(&self, h_idx: usize, out: &mut Vec<u8>) {
        for &oriented in self.hap_walk(h_idx) {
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
        }
    }

    /// Look up `(pan_tag, strand)` on-the-fly for position `hap_pos` on haplotype `h_idx` in O(log(walk)).
    #[allow(dead_code)]
    #[inline]
    pub fn hap_pos_to_tag(&self, h_idx: usize, hap_pos: u32) -> (u32, u8) {
        let offsets = self.hap_offsets(h_idx);
        let walk = self.hap_walk(h_idx);
        let step = match offsets.binary_search(&hap_pos) {
            Ok(i) => i,
            Err(i) => i.saturating_sub(1),
        };
        let local_off = hap_pos - offsets[step];
        let oriented = walk[step];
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
        let offsets = self.hap_offsets(h_idx);
        let walk = self.hap_walk(h_idx);
        let step = match offsets.binary_search(&hap_pos) {
            Ok(i) => i,
            Err(i) => i.saturating_sub(1),
        };
        let local_off = hap_pos - offsets[step];
        if local_off % sample_rate != 0 {
            return None;
        }
        let oriented = walk[step];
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

    /// Extract DNA slice `[start..end)` of haplotype `h_idx` into `out` (fast path without building `node_map`).
    pub fn extract_hap_slice(&self, h_idx: usize, start: u32, end: u32, out: &mut Vec<u8>) {
        out.clear();
        let offsets = self.hap_offsets(h_idx);
        let walk = self.hap_walk(h_idx);
        let hlen = *offsets.last().unwrap();
        let start = start.min(hlen);
        let end = end.min(hlen);
        if start >= end {
            return;
        }
        out.reserve((end - start) as usize);

        let mut step = match offsets.binary_search(&start) {
            Ok(i) => i,
            Err(i) => i.saturating_sub(1),
        };
        while step < walk.len() && offsets[step] < end {
            let step_start = offsets[step];
            let step_end = offsets[step + 1];
            let lo = start.max(step_start) - step_start;
            let hi = end.min(step_end) - step_start;
            let oriented = walk[step];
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
            step += 1;
        }
    }

    /// Extract slice `[start..end)` of haplotype `h_idx` into `out`, AND populate
    /// `node_map` with `(node_idx, local_t_offset, is_rev)` for every node inside `[start..end)`.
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
        let offsets = self.hap_offsets(h_idx);
        let walk = self.hap_walk(h_idx);
        let hlen = *offsets.last().unwrap();
        let start = start.min(hlen);
        let end = end.min(hlen);
        if start >= end {
            return;
        }
        out.reserve((end - start) as usize);

        let mut step = match offsets.binary_search(&start) {
            Ok(i) => i,
            Err(i) => i.saturating_sub(1),
        };

        while step < walk.len() && offsets[step] < end {
            let step_start = offsets[step];
            let step_end = offsets[step + 1];
            let lo = start.max(step_start) - step_start;
            let hi = end.min(step_end) - step_start;
            let oriented = walk[step];
            let cid = (oriented >> 1) as usize;
            let is_rev = (oriented & 1) != 0;
            let meta = &self.nodes[cid];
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
            step += 1;
        }
        node_map.sort_unstable_by_key(|&(cid, _, _)| cid);
    }

    /// Project a `(h_idx, hap_pos)` coordinate onto linear reference coordinates via binary search.
    #[inline]
    pub fn project_hap_to_ref(&self, h_idx: usize, hap_pos: u32) -> (u32, bool) {
        let offsets = self.hap_offsets(h_idx);
        let walk = self.hap_walk(h_idx);
        let hlen = *offsets.last().unwrap();
        let hap_pos = hap_pos.min(hlen.saturating_sub(1));
        let step = match offsets.binary_search(&hap_pos) {
            Ok(i) => i.min(walk.len() - 1),
            Err(i) => i.saturating_sub(1).min(walk.len() - 1),
        };
        let local_off = hap_pos - offsets[step];
        let oriented = walk[step];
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
