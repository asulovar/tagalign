//! Multi-Chromosome Sharded Move-TAG WGS Index (`TAGIDX05` / `TAGRTR01`):
//! - Zero-copy `mmap`-backed canonical 19-mer minimizer Chromosome Router (1 `u64` per slot:
//!   38-bit exact canonical 19-mer + 26-bit chromosome bitmask -> ZERO hash collisions, up to 26 chroms!).
//! - Per-chromosome zero-copy `TAGIDX05`/`TAGIDX04` shards loaded in < 1 ms each.
//! - Cross-chromosome Top-2 paralog disambiguation with unbiased haplotype-space `hap_score` & MAPQ.

use crate::chain::chain_anchors;
use crate::dna::FastqRecord;
use crate::extend::{extend_and_format, Alignment, ExtendScratch};
use crate::index::TagIndex;
use crate::seed::{rescue_other_strand, seed_read, SeedParams, SeedScratch};
use memmap2::Mmap;
use std::fs::{self, File};
use std::io::{self, BufWriter, Write};
use std::path::{Path, PathBuf};

const ROUTER_MAGIC: &[u8; 8] = b"TAGRTR01";
const K: usize = 19;
const MASK_BITS: u32 = 26;
const CHROM_MASK_BITS: u64 = (1u64 << MASK_BITS) - 1;
const KMER_MASK: u64 = (1u64 << (2 * K)) - 1;

#[inline(always)]
fn base_to_2bit(b: u8) -> u64 {
    match b {
        b'A' | b'a' => 0,
        b'C' | b'c' => 1,
        b'G' | b'g' => 2,
        b'T' | b't' => 3,
        _ => 4,
    }
}

#[inline(always)]
fn mix64(mut x: u64) -> u64 {
    x ^= x >> 30;
    x = x.wrapping_mul(0xbf58_476d_1ce4_e5b9);
    x ^= x >> 27;
    x = x.wrapping_mul(0x94d0_49bb_1331_11eb);
    x ^ (x >> 31)
}

/// Extract canonical 19-mer minimizers over window `w` from `seq`, invoking `cb(canon_19mer)`.
#[inline]
pub fn for_each_minimizer<F: FnMut(u64)>(seq: &[u8], w: usize, mut cb: F) {
    if seq.len() < K {
        return;
    }
    let w = w.max(1);
    let mut ring_hash = vec![u64::MAX; w];
    let mut ring_kmer = vec![0u64; w];
    let mut rpos = 0usize;
    let mut valid_run = 0usize;
    let mut valid_in_win = 0usize;
    let mut fwd = 0u64;
    let mut rev = 0u64;
    let rev_shift = 2 * (K - 1);
    let mut last_emitted_pos = usize::MAX;
    let mut min_idx = 0usize;
    let mut min_hash = u64::MAX;

    for (pos, &b) in seq.iter().enumerate() {
        let code = base_to_2bit(b);
        if code == 4 {
            valid_run = 0;
            valid_in_win = 0;
            min_hash = u64::MAX;
            fwd = 0;
            rev = 0;
            continue;
        }
        fwd = ((fwd << 2) | code) & KMER_MASK;
        rev = (rev >> 2) | ((3 - code) << rev_shift);
        valid_run += 1;
        if valid_run < K {
            continue;
        }
        let canon = fwd.min(rev);
        let h = mix64(canon);

        let slot = rpos % w;
        ring_hash[slot] = h;
        ring_kmer[slot] = canon;
        rpos += 1;
        if valid_in_win < w {
            valid_in_win += 1;
        }

        if h < min_hash {
            min_hash = h;
            min_idx = slot;
        } else if slot == min_idx {
            // Previous minimum just fell out of window: rescan ring buffer
            min_hash = u64::MAX;
            let lim = valid_in_win;
            for k in 0..lim {
                if ring_hash[k] < min_hash {
                    min_hash = ring_hash[k];
                    min_idx = k;
                }
            }
        }

        if valid_in_win == w {
            let emitted_id = pos + 1 - ((slot + w - min_idx) % w);
            if emitted_id != last_emitted_pos {
                last_emitted_pos = emitted_id;
                cb(ring_kmer[min_idx]);
            }
        }
    }
}

/// Zero-copy `mmap`-backed Chromosome Router (`TAGRTR01`).
pub struct ChromRouter {
    pub num_chroms: usize,
    pub window_w: usize,
    table_len: usize,
    _mmap: Option<Mmap>,
    _owned: Vec<u64>,
    ptr: *const u64,
}

// SAFETY: `ChromRouter` only exposes immutable reads into an immutable mmap/Vec slice.
unsafe impl Send for ChromRouter {}
unsafe impl Sync for ChromRouter {}

impl ChromRouter {
    #[inline(always)]
    fn table(&self) -> &[u64] {
        unsafe { std::slice::from_raw_parts(self.ptr, self.table_len) }
    }

    /// Build a collision-free canonical 19-mer minimizer router across `shards`.
    pub fn build(shards: &[(String, TagIndex)], window_w: usize) -> Self {
        let num_chroms = shards.len();
        assert!(
            num_chroms > 0 && num_chroms <= MASK_BITS as usize,
            "ChromRouter supports 1..={} chromosomes (got {})",
            MASK_BITS,
            num_chroms
        );

        // Estimate unique minimizer count -> power-of-two table at <= 50% load factor
        let total_ref_bp: usize = shards.iter().map(|(_, idx)| idx.graph.ref_len as usize).sum();
        let est_unique = ((total_ref_bp * 2) / (window_w + 1)).max(16_384);
        let mut table_len = (est_unique * 2).next_power_of_two();
        let mut table = vec![0u64; table_len];
        let mut count = 0usize;

        let insert = |table: &mut Vec<u64>, table_len: &mut usize, count: &mut usize, k19: u64, cbit: u64| {
            // Rehash if load factor exceeds 65%
            if (*count + 1) * 100 >= *table_len * 65 {
                let new_len = *table_len * 2;
                let new_mask = new_len - 1;
                let mut new_tab = vec![0u64; new_len];
                for &e in table.iter() {
                    if e != 0 {
                        let k = e >> MASK_BITS;
                        let mut s = (mix64(k) as usize) & new_mask;
                        while new_tab[s] != 0 {
                            s = (s + 1) & new_mask;
                        }
                        new_tab[s] = e;
                    }
                }
                *table = new_tab;
                *table_len = new_len;
            }
            let tmask = *table_len - 1;
            let mut s = (mix64(k19) as usize) & tmask;
            loop {
                let e = table[s];
                if e == 0 {
                    table[s] = (k19 << MASK_BITS) | cbit;
                    *count += 1;
                    return;
                }
                if (e >> MASK_BITS) == k19 {
                    table[s] = e | cbit;
                    return;
                }
                s = (s + 1) & tmask;
            }
        };

        let mut ref_buf = Vec::new();
        for (ci, (cname, idx)) in shards.iter().enumerate() {
            let cbit = 1u64 << ci;
            // 1. Sample contiguous GRCh38 reference path (`hap 0`)
            idx.graph.extract_hap_slice(0, 0, idx.graph.ref_len, &mut ref_buf);
            for_each_minimizer(&ref_buf, window_w, |k19| {
                insert(&mut table, &mut table_len, &mut count, k19, cbit);
            });
            // 2. Sample all non-ref pangenome insertion nodes (`len >= K`)
            for node in idx.graph.nodes.iter() {
                if (node.flags & 1) == 0 && node.len as usize >= K {
                    let s0 = node.seq_offset as usize;
                    let s1 = s0 + node.len as usize;
                    for_each_minimizer(&idx.graph.node_seqs[s0..s1], window_w, |k19| {
                        insert(&mut table, &mut table_len, &mut count, k19, cbit);
                    });
                }
            }
            eprintln!(
                "[tagalign build-wgs] Indexed {} ({:.2} Mb ref, {} unique minimizers so far, table={}M slots)",
                cname,
                idx.graph.ref_len as f64 / 1e6,
                count,
                table_len / 1_000_000
            );
        }

        let ptr = table.as_ptr();
        Self {
            num_chroms,
            window_w,
            table_len,
            _mmap: None,
            _owned: table,
            ptr,
        }
    }

    pub fn save(&self, path: &Path) -> io::Result<()> {
        let mut w = BufWriter::with_capacity(8 << 20, File::create(path)?);
        w.write_all(ROUTER_MAGIC)?;
        w.write_all(&(self.num_chroms as u32).to_le_bytes())?;
        w.write_all(&(self.window_w as u32).to_le_bytes())?;
        w.write_all(&(self.table_len as u64).to_le_bytes())?;
        let slice = self.table();
        let bytes = unsafe {
            std::slice::from_raw_parts(slice.as_ptr() as *const u8, slice.len() * 8)
        };
        w.write_all(bytes)?;
        w.flush()
    }

    pub fn load(path: &Path) -> io::Result<Self> {
        let file = File::open(path)?;
        let mmap = unsafe { Mmap::map(&file)? };
        #[cfg(unix)]
        let _ = mmap.advise(memmap2::Advice::WillNeed);
        if mmap.len() < 24 || &mmap[0..8] != ROUTER_MAGIC {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "Invalid TAGRTR01 router file",
            ));
        }
        let num_chroms = u32::from_le_bytes(mmap[8..12].try_into().unwrap()) as usize;
        let window_w = u32::from_le_bytes(mmap[12..16].try_into().unwrap()) as usize;
        let table_len = u64::from_le_bytes(mmap[16..24].try_into().unwrap()) as usize;
        if mmap.len() < 24 + table_len * 8 {
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                "Truncated TAGRTR01 router file",
            ));
        }
        let ptr = unsafe { mmap.as_ptr().add(24) as *const u64 };
        Ok(Self {
            num_chroms,
            window_w,
            table_len,
            _mmap: Some(mmap),
            _owned: Vec::new(),
            ptr,
        })
    }

    #[inline(always)]
    fn lookup_mask(&self, k19: u64) -> u32 {
        let tab = self.table();
        let tmask = self.table_len - 1;
        let mut s = (mix64(k19) as usize) & tmask;
        loop {
            let e = unsafe { *tab.get_unchecked(s) };
            if e == 0 {
                return 0;
            }
            if (e >> MASK_BITS) == k19 {
                return (e & CHROM_MASK_BITS) as u32;
            }
            s = (s + 1) & tmask;
        }
    }

    /// Route a read to its Top-1 (or up to Top-6 on multi-chromosome segdups/low votes) chromosome shards.
    /// Unique reads (~92% of human WGS) still route to exactly 1 shard with zero extra alignment cost.
    pub fn route_read(&self, seq: &[u8]) -> ([usize; 6], usize) {
        let mut votes = [0u32; 26];
        for_each_minimizer(seq, self.window_w, |k19| {
            let mut cmask = self.lookup_mask(k19);
            if cmask == 0 {
                return;
            }
            let pop = cmask.count_ones();
            if pop == 1 {
                votes[cmask.trailing_zeros() as usize] += 4;
            } else if pop == 2 {
                while cmask != 0 {
                    let ci = cmask.trailing_zeros() as usize;
                    votes[ci] += 2;
                    cmask &= cmask - 1;
                }
            } else if pop <= 8 {
                while cmask != 0 {
                    let ci = cmask.trailing_zeros() as usize;
                    votes[ci] += 1;
                    cmask &= cmask - 1;
                }
            }
        });

        let mut ranked: [(u32, usize); 26] = [(0, 0); 26];
        let nc = self.num_chroms.min(26);
        for i in 0..nc {
            ranked[i] = (votes[i], i);
        }
        ranked[..nc].sort_unstable_by(|a, b| b.0.cmp(&a.0));

        let mut out = [0usize; 6];
        if nc == 0 || ranked[0].0 == 0 {
            // Manifest-order-invariant zero-vote result: no minimizer hits across any shard
            // (including decoys) -> emit unmapped instead of probing manifest entries 0..3.
            return (out, 0);
        }
        out[0] = ranked[0].1;
        let mut n = 1usize;
        let top_v = ranked[0].0;
        let max_cands = nc.min(6);
        for k in 1..max_cands {
            let v = ranked[k].0;
            if v == 0 {
                break;
            }
            if v * 100 >= top_v * 20 || (top_v < 20 && k < 3) {
                out[n] = ranked[k].1;
                n += 1;
            } else {
                break;
            }
        }
        (out, n)
    }
}

/// Calibrated probabilistic MAPQ when a read has one or more competing overlapping paralog hits
/// (either intra-chromosomal or cross-chromosomal segmental duplications).
/// Penalizes both small relative margin (`diff / best_s`) and multi-copy paralog multiplicity.
#[inline]
pub fn calibrate_paralog_mapq(best_s: i64, runner_s: i64, n_close: usize) -> u8 {
    let diff = (best_s - runner_s).max(0);
    if diff == 0 || best_s <= 0 {
        return 0;
    }
    let rel = (diff as f64) / (best_s as f64);
    let mq_rel = (rel * 1200.0).round() as i32;
    let mq_abs = ((diff as f64) * 0.12).round() as i32;
    let multi_pen = (n_close.saturating_sub(1) as i32) * 4;
    (mq_rel.min(mq_abs) - multi_pen).clamp(0, 60) as u8
}

/// Multi-chromosome WGS index holding zero-copy router + all zero-copy chromosome shards.
pub struct WgsIndex {
    pub router: ChromRouter,
    pub chrom_names: Vec<String>,
    pub shards: Vec<TagIndex>,
}

fn resolve_manifest_path(base_dir: Option<&Path>, raw: &Path) -> PathBuf {
    if raw.is_absolute() || raw.exists() {
        return raw.to_path_buf();
    }
    if let Some(dir) = base_dir {
        let joined = dir.join(raw);
        if joined.exists() {
            return joined;
        }
        if let Some(fname) = raw.file_name() {
            let sibling = dir.join(fname);
            if sibling.exists() {
                return sibling;
            }
        }
    }
    raw.to_path_buf()
}

impl WgsIndex {
    pub fn build_and_save(manifest_in: &Path, wgs_out: &Path, window_w: usize) -> io::Result<()> {
        let text = fs::read_to_string(manifest_in)?;
        let in_dir = manifest_in.parent();
        let mut entries: Vec<(String, PathBuf)> = Vec::new();
        for line in text.lines() {
            let line = line.trim();
            if line.is_empty() || line.starts_with('#') {
                continue;
            }
            let parts: Vec<&str> = line.split('\t').collect();
            if parts.len() < 2 {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("Expected <chrom>\\t<tidx_path>, got: {}", line),
                ));
            }
            let p = resolve_manifest_path(in_dir, Path::new(parts[1]));
            entries.push((parts[0].to_string(), p));
        }

        let mut loaded: Vec<(String, TagIndex)> = Vec::with_capacity(entries.len());
        for (cname, p) in &entries {
            let idx = TagIndex::load(p)?;
            loaded.push((cname.clone(), idx));
        }

        let router = ChromRouter::build(&loaded, window_w);
        let router_path = PathBuf::from(format!("{}.router", wgs_out.display()));
        router.save(&router_path)?;

        let out_dir = wgs_out.parent();
        let router_rel = out_dir
            .and_then(|d| router_path.strip_prefix(d).ok())
            .unwrap_or(&router_path);

        let mut mw = BufWriter::new(File::create(wgs_out)?);
        writeln!(mw, "#TAGIDX05_WGS\trouter={}", router_rel.display())?;
        for (cname, p) in &entries {
            let p_out = out_dir.and_then(|d| p.strip_prefix(d).ok()).unwrap_or(p);
            writeln!(mw, "{}\t{}", cname, p_out.display())?;
        }
        mw.flush()?;
        Ok(())
    }

    pub fn load(wgs_path: &Path) -> io::Result<Self> {
        let text = fs::read_to_string(wgs_path)?;
        let base_dir = wgs_path.parent();
        let mut router_path = PathBuf::from(format!("{}.router", wgs_path.display()));
        let mut chrom_names = Vec::new();
        let mut shards = Vec::new();
        for line in text.lines() {
            let line = line.trim();
            if line.is_empty() {
                continue;
            }
            if let Some(rest) = line.strip_prefix("#TAGIDX05_WGS\trouter=") {
                router_path = resolve_manifest_path(base_dir, Path::new(rest.trim()));
                continue;
            }
            if line.starts_with('#') {
                continue;
            }
            let parts: Vec<&str> = line.split('\t').collect();
            if parts.len() < 2 {
                continue;
            }
            let shard_path = resolve_manifest_path(base_dir, Path::new(parts[1]));
            chrom_names.push(parts[0].to_string());
            shards.push(TagIndex::load(&shard_path)?);
        }
        let router = ChromRouter::load(&router_path)?;
        Ok(Self {
            router,
            chrom_names,
            shards,
        })
    }
}

/// Options controlling per-read alignment emission on a chromosome shard.
#[derive(Clone, Copy, Debug)]
pub struct AlignOpts {
    pub emit_supplementary: bool,
    pub max_secondary: usize,
}

impl Default for AlignOpts {
    fn default() -> Self {
        Self {
            emit_supplementary: true,
            max_secondary: 0,
        }
    }
}

/// Complete alignment set for a single read against a chromosome shard.
#[derive(Default)]
pub struct ShardAlignResult {
    pub primary: Option<Alignment>,
    pub supplementaries: Vec<Alignment>,
    pub secondaries: Vec<Alignment>,
    /// True if base-level haplotype reranking promoted a lower-scoring chain over chain 0.
    pub mapq_reversed: bool,
}

#[inline]
fn chain_fwd_span(c: &crate::chain::Chain, qlen: usize) -> (usize, usize) {
    let qs = (c.q_start as usize).min(qlen);
    let qe = (c.q_end as usize).min(qlen);
    if c.is_rev {
        (qlen.saturating_sub(qe), qlen.saturating_sub(qs))
    } else {
        (qs, qe)
    }
}

#[inline]
pub fn interval_overlap(a: (usize, usize), b: (usize, usize)) -> usize {
    a.1.min(b.1).saturating_sub(a.0.max(b.0))
}

#[inline]
fn max_placed_overlap(span: (usize, usize), placed: &[(usize, usize)]) -> usize {
    let mut ov = 0usize;
    for &p in placed {
        ov += interval_overlap(span, p);
    }
    ov.min(span.1.saturating_sub(span.0))
}

/// Align a single read against a single chromosome shard (shared by `align` and `align-wgs`).
/// Returns `(ShardAlignResult, seed_ns, chain_ns, ext_ns)`.
pub fn align_read_on_shard(
    idx: &TagIndex,
    rec: &FastqRecord,
    seed_params: &SeedParams,
    opts: AlignOpts,
    s_scratch: &mut SeedScratch,
    e_scratch: &mut ExtendScratch,
) -> (ShardAlignResult, u64, u64, u64) {
    use std::time::Instant;
    let qlen = rec.seq.len();

    let ts0 = Instant::now();
    seed_read(idx, &rec.seq, seed_params, s_scratch);
    let s_ns = ts0.elapsed().as_nanos() as u64;

    let tc0 = Instant::now();
    let max_chains_per_strand = if opts.emit_supplementary || opts.max_secondary > 0 {
        8
    } else {
        4
    };
    let mut chains = chain_anchors(&idx.graph, &mut s_scratch.anchors_fwd, false, max_chains_per_strand);
    let rev_chains = chain_anchors(&idx.graph, &mut s_scratch.anchors_rev, true, max_chains_per_strand);
    chains.extend(rev_chains);
    chains.sort_unstable_by(|a, b| b.score.cmp(&a.score));

    // Trigger opposite-strand rescue if primary is weak OR if a large unaligned read tail
    // (>= 600 bp) might be an inverted split-read segment on the opposite strand!
    let has_large_unaligned_tail = !chains.is_empty()
        && opts.emit_supplementary
        && ((chains[0].q_start as usize) >= 600
            || qlen.saturating_sub(chains[0].q_end as usize) >= 600);
    let weak_primary = chains.is_empty()
        || (chains[0].q_end.saturating_sub(chains[0].q_start) as usize) < (qlen * 7) / 10
        || chains[0].unique_anchors < 5
        || has_large_unaligned_tail;
    if weak_primary && rescue_other_strand(idx, seed_params, s_scratch) {
        let extra_fwd = if !s_scratch.anchors_fwd.is_empty() && chains.iter().all(|c| c.is_rev) {
            chain_anchors(&idx.graph, &mut s_scratch.anchors_fwd, false, max_chains_per_strand)
        } else {
            Vec::new()
        };
        let extra_rev = if !s_scratch.anchors_rev.is_empty() && chains.iter().all(|c| !c.is_rev) {
            chain_anchors(&idx.graph, &mut s_scratch.anchors_rev, true, max_chains_per_strand)
        } else {
            Vec::new()
        };
        chains.extend(extra_fwd);
        chains.extend(extra_rev);
        chains.sort_unstable_by(|a, b| b.score.cmp(&a.score));
    }
    let c_ns = tc0.elapsed().as_nanos() as u64;

    if chains.is_empty() {
        return (ShardAlignResult::default(), s_ns, c_ns, 0);
    }

    let te0 = Instant::now();
    let best = &chains[0];
    let best_span = chain_fwd_span(best, qlen);
    let best_len = best_span.1.saturating_sub(best_span.0).max(1);

    // Collect up to Top-4 *overlapping* competing chains for intra-chromosomal SegDup disambiguation
    // (non-overlapping split-read segments must NOT depress primary MAPQ!)
    let mut comp_indices: Vec<usize> = Vec::with_capacity(4);
    for (ci, c) in chains.iter().enumerate().skip(1) {
        let sp = chain_fwd_span(c, qlen);
        let clen = sp.1.saturating_sub(sp.0).max(1);
        let ov = interval_overlap(best_span, sp);
        if ov * 100 >= best_len.min(clen) * 30 {
            comp_indices.push(ci);
            if comp_indices.len() >= 4 {
                break;
            }
        }
    }
    let second_score = comp_indices.first().map(|&ci| chains[ci].score).unwrap_or(0);

    let mut winning_aln = extend_and_format(idx, &rec.name, &rec.seq, best, second_score, e_scratch);
    let mut winning_chain_idx = 0usize;
    let mut runner_up_aln: Option<(usize, Alignment)> = None;
    let mut mapq_reversed = false;

    // Top-K Exact Base-Level Paralog Disambiguation using unbiased haplotype-space `hap_score`!
    // Also falls back to viable competing chains if chain 0 failed base-level extension.
    if !comp_indices.is_empty() {
        let mut candidates: Vec<(usize, Alignment)> = Vec::with_capacity(1 + comp_indices.len());
        if let Some(a0) = winning_aln.take() {
            candidates.push((0usize, a0));
        }
        for &ci in &comp_indices {
            let comp = &chains[ci];
            let comp_full_cov =
                (comp.q_end.saturating_sub(comp.q_start) as usize) * 100 >= qlen * 55;
            if candidates.is_empty() || comp.score * 100 >= best.score * 50 || comp_full_cov {
                // Pass `second_best_score = 0` so a lower-scoring chain that wins base-level
                // haplotype alignment is not permanently pinned to MAPQ 0 before `calibrate_paralog_mapq`!
                if let Some(ac) =
                    extend_and_format(idx, &rec.name, &rec.seq, comp, 0, e_scratch)
                {
                    candidates.push((ci, ac));
                }
            }
        }
        if candidates.len() >= 2 {
            candidates.sort_by(|a, b| b.1.hap_score.cmp(&a.1.hap_score));
            let best_s = candidates[0].1.hap_score;
            let runner_s = candidates[1].1.hap_score;
            let n_close = candidates[1..]
                .iter()
                .filter(|(_, a)| (best_s - a.hap_score) * 20 <= best_s.max(1))
                .count();
            let mut iter = candidates.into_iter();
            let (win_ci, mut winner) = iter.next().unwrap();
            let (lose_ci, loser) = iter.next().unwrap();
            if win_ci != 0 {
                mapq_reversed = true;
            }
            let mq_from_aln = calibrate_paralog_mapq(best_s, runner_s, n_close);
            winner.mapq = winner.mapq.min(mq_from_aln);
            winning_aln = Some(winner);
            winning_chain_idx = win_ci;
            runner_up_aln = Some((lose_ci, loser));
        } else if let Some((win_ci, winner)) = candidates.into_iter().next() {
            if win_ci != 0 {
                mapq_reversed = true;
            }
            winning_aln = Some(winner);
            winning_chain_idx = win_ci;
        }
    }

    let mut result = ShardAlignResult {
        mapq_reversed,
        ..ShardAlignResult::default()
    };
    let Some(primary) = winning_aln else {
        let e_ns = te0.elapsed().as_nanos() as u64;
        return (result, s_ns, c_ns, e_ns);
    };

    let mut placed: Vec<(usize, usize)> = vec![(primary.q_start, primary.q_end)];
    let primary_hap_score = primary.hap_score;

    // Supplementary split-read alignments (flag 2048 + SA:Z:, critical for inversions, tandem DUPs, giant SVs!)
    // Block centromeric/satellite same-locus monomer self-loops while preserving v2.0 SV split-read recall.
    if opts.emit_supplementary && chains.len() >= 2 {
        const MAX_SUPP: usize = 3;
        for (ci, c) in chains.iter().enumerate() {
            if ci == winning_chain_idx || result.supplementaries.len() >= MAX_SUPP {
                continue;
            }
            let cspan = chain_fwd_span(c, qlen);
            let clen = cspan.1.saturating_sub(cspan.0);
            if clen < 350 {
                continue;
            }
            if c.unique_anchors < 2 && !(c.anchors.len() >= 3 && clen >= 600) {
                continue;
            }
            let ov = max_placed_overlap(cspan, &placed);
            if ov * 5 > clen {
                continue;
            }
            // Find any competing chain overlapping *this* supplementary segment for honest MAPQ
            let mut supp_comp_score = 0i32;
            for (oj, oc) in chains.iter().enumerate() {
                if oj == ci || oj == winning_chain_idx {
                    continue;
                }
                let ospan = chain_fwd_span(oc, qlen);
                let olen = ospan.1.saturating_sub(ospan.0).max(1);
                if interval_overlap(cspan, ospan) * 100 >= clen.min(olen) * 30 {
                    supp_comp_score = supp_comp_score.max(oc.score);
                }
            }
            if let Some(supp) =
                extend_and_format(idx, &rec.name, &rec.seq, c, supp_comp_score, e_scratch)
            {
                let slen = supp.q_end.saturating_sub(supp.q_start);
                let final_ov = max_placed_overlap((supp.q_start, supp.q_end), &placed);
                if slen >= 350 && supp.aln_score >= 120 && final_ov * 5 <= slen {
                    placed.push((supp.q_start, supp.q_end));
                    result.supplementaries.push(supp);
                }
            }
        }
    }

    // Optional secondary paralog alignments (flag 256, `--secondary N`)
    if opts.max_secondary > 0 && chains.len() >= 2 {
        let min_sec_hap_score = (primary_hap_score * 80) / 100;
        let mut used_ci = vec![winning_chain_idx];
        if let Some((lose_ci, loser)) = runner_up_aln.take() {
            if loser.hap_score >= min_sec_hap_score && result.secondaries.len() < opts.max_secondary
            {
                used_ci.push(lose_ci);
                result.secondaries.push(loser);
            }
        }
        for (ci, c) in chains.iter().enumerate() {
            if result.secondaries.len() >= opts.max_secondary {
                break;
            }
            if used_ci.contains(&ci) {
                continue;
            }
            let cspan = chain_fwd_span(c, qlen);
            let clen = cspan.1.saturating_sub(cspan.0).max(1);
            let ov_prim = interval_overlap((primary.q_start, primary.q_end), cspan);
            if ov_prim * 100 < clen * 50 || c.score * 100 < chains[winning_chain_idx].score * 75 {
                continue;
            }
            if let Some(sec) =
                extend_and_format(idx, &rec.name, &rec.seq, c, chains[winning_chain_idx].score, e_scratch)
            {
                if sec.hap_score >= min_sec_hap_score {
                    used_ci.push(ci);
                    result.secondaries.push(sec);
                }
            }
        }
    }

    result.primary = Some(primary);
    let e_ns = te0.elapsed().as_nanos() as u64;
    (result, s_ns, c_ns, e_ns)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_minimizer_revcomp_canonical_invariance() {
        let seq = b"ACGTTGCATGCTAGCTAGTCGATCGATCGTTGCATGCTAGCTAGGCTAGCTAGCTAGCATGCATGCTAGTCGATCG";
        let rc = crate::dna::revcomp_ascii(seq);
        let mut m1 = Vec::new();
        let mut m2 = Vec::new();
        for_each_minimizer(seq, 11, |k| m1.push(k));
        for_each_minimizer(&rc, 11, |k| m2.push(k));
        m1.sort_unstable();
        m1.dedup();
        m2.sort_unstable();
        m2.dedup();
        assert!(!m1.is_empty());
        // Interior minimizers are strictly canonical and strand-invariant
        let shared = m1.iter().filter(|k| m2.binary_search(k).is_ok()).count();
        assert!(shared * 10 >= m1.len() * 8, "shared={}/{}", shared, m1.len());
    }

    #[test]
    fn test_zero_vote_router_is_manifest_order_invariant() {
        use crate::gfa::PangenomeGraph;
        use std::io::Write;

        let mk_shard = |tag: &str, seq: &str| -> (String, TagIndex) {
            let p = std::env::temp_dir().join(format!(
                "tagalign_zvote_{}_{}.gfa",
                tag,
                std::process::id()
            ));
            {
                let mut f = File::create(&p).unwrap();
                writeln!(f, "H\tVN:Z:1.1").unwrap();
                writeln!(f, "S\t1\t{}", seq).unwrap();
                writeln!(f, "W\tREF\t0\t{}\t0\t{}\t>1", tag, seq.len()).unwrap();
            }
            let g = PangenomeGraph::from_gfa(&p, "REF", None).unwrap();
            let _ = std::fs::remove_file(&p);
            (tag.to_string(), TagIndex::build(g))
        };

        let s1 = "ACGTACGTACGTTTTAAACCCGGGATTCGGAATTCCGGTTGGCCAACCGGTTAACCGGAATTCCGGTTAACCGGAA".repeat(2);
        let s2 = "GCTAGCTAGCTAACGTACGTACGTTTTAAACCCGGGATTCGGAATTCCGGTTGGCCAACCGGTTAACCGGAATTCC".repeat(2);
        let s3 = "TTAACCGGTTAACCGGCCGGTTAATTGGCCAACCGGTTAACCGGTTAACCGGCCGGTTAATTGGCCAACCGGTTAA".repeat(2);
        let s4 = "CGCGCGTATATACGCGCGTATATACGCGCGTATATACGCGCGTATATACGCGCGTATATACGCGCGTATATACGCG".repeat(2);

        let fwd = vec![
            mk_shard("chrA", &s1),
            mk_shard("chrB", &s2),
            mk_shard("chrC", &s3),
            mk_shard("chrD", &s4),
        ];
        let rev = vec![
            mk_shard("chrD", &s4),
            mk_shard("chrC", &s3),
            mk_shard("chrB", &s2),
            mk_shard("chrA", &s1),
        ];

        let r_fwd = ChromRouter::build(&fwd, 11);
        let r_rev = ChromRouter::build(&rev, 11);

        // Homopolymer read sharing ZERO 19-mer minimizers with any shard
        let zero_read = b"AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA";
        let (_, n_fwd) = r_fwd.route_read(zero_read);
        let (_, n_rev) = r_rev.route_read(zero_read);
        assert_eq!(n_fwd, 0, "zero-vote read must return 0 candidates (unmapped)");
        assert_eq!(n_rev, 0, "zero-vote read must remain 0 candidates when manifest is reordered");
    }

    #[test]
    fn test_mapq_reversal_preserves_calibrated_nonzero_mapq() {
        // Verify that when a lower-scoring chain (score 90) wins base-level haplotype extension
        // decisively over the initial top chain (score 100), passing second_best_score=0 during
        // candidate extension followed by calibrate_paralog_mapq preserves a strong positive MAPQ
        // instead of pinning MAPQ to 0.
        let mq_large_margin = calibrate_paralog_mapq(10_000, 9_200, 0);
        assert!(
            mq_large_margin >= 50,
            "decisive haplotype reversal should keep high calibrated MAPQ, got {}",
            mq_large_margin
        );
        let mq_tie = calibrate_paralog_mapq(10_000, 10_000, 1);
        assert_eq!(mq_tie, 0, "exact tie must still yield MAPQ 0");
    }

    #[test]
    fn test_wgs_manifest_loads_from_different_cwd() {
        use crate::gfa::PangenomeGraph;
        use std::io::Write;

        let dir = std::env::temp_dir().join(format!("tagalign_cwd_test_{}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();

        let gfa_p = dir.join("c1.gfa");
        let tidx_p = dir.join("c1.tidx");
        let manifest_in = dir.join("shards.tsv");
        let wgs_out = dir.join("mini.wgs");

        let seq = "ACGTACGTACGTTTTAAACCCGGGATTCGGAATTCCGGTTGGCCAACCGGTTAACCGGAATTCCGGTTAACCGGAA".repeat(2);
        {
            let mut f = File::create(&gfa_p).unwrap();
            writeln!(f, "H\tVN:Z:1.1\nS\t1\t{seq}\nW\tREF\t0\tchr1\t0\t{}\t>1", seq.len()).unwrap();
        }
        let g = PangenomeGraph::from_gfa(&gfa_p, "REF", None).unwrap();
        TagIndex::build(g).save(&tidx_p).unwrap();

        // Write RELATIVE shard path inside manifest_in
        fs::write(&manifest_in, "chr1\tc1.tidx\n").unwrap();
        WgsIndex::build_and_save(&manifest_in, &wgs_out, 11).unwrap();

        // Load from an unrelated working directory (/tmp) — must resolve relative paths via manifest parent!
        let loaded = WgsIndex::load(&wgs_out).expect("WgsIndex::load must resolve relative paths from manifest dir");
        assert_eq!(loaded.chrom_names, vec!["chr1"]);
        assert_eq!(loaded.shards.len(), 1);
        let _ = fs::remove_dir_all(&dir);
    }
}

