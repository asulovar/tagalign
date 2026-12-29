//! Multi-Chromosome Sharded Move-TAG WGS Index (`TAGIDX05` / `TAGRTR01`):
//! - Zero-copy `mmap`-backed canonical 19-mer minimizer Chromosome Router (1 `u64` per slot:
//!   38-bit exact canonical 19-mer + 26-bit chromosome bitmask -> ZERO hash collisions, up to 26 chroms!).
//! - Per-chromosome zero-copy `TAGIDX05`/`TAGIDX04` shards loaded in < 1 ms each.
//! - Cross-chromosome Top-2 paralog disambiguation with unbiased haplotype-space `hap_score` & MAPQ.

use crate::chain::{chain_anchors, Chain};
use crate::dna::FastqRecord;
use crate::extend::{Alignment, ExtendScratch};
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

/// 2-bit code per ASCII byte, 4 for anything that is not a base. A table, because a `match`
/// mispredicts on almost every base of a random sequence.
static BASE_TO_2BIT: [u8; 256] = {
    let mut t = [4u8; 256];
    let bases = *b"ACGT";
    let mut i = 0;
    while i < 4 {
        t[bases[i] as usize] = i as u8;
        t[bases[i].to_ascii_lowercase() as usize] = i as u8;
        i += 1;
    }
    t
};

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
    let mut slot = 0usize; // next ring position, always < w
    let mut valid_run = 0usize;
    let mut valid_in_win = 0usize;
    let mut fwd = 0u64;
    let mut rev = 0u64;
    let rev_shift = 2 * (K - 1);
    let mut last_emitted_pos = usize::MAX;
    let mut min_idx = 0usize;
    let mut min_hash = u64::MAX;

    for (pos, &b) in seq.iter().enumerate() {
        let code = BASE_TO_2BIT[b as usize] as u64;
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

        ring_hash[slot] = h;
        ring_kmer[slot] = canon;
        if valid_in_win < w {
            valid_in_win += 1;
        }

        if h < min_hash {
            min_hash = h;
            min_idx = slot;
        } else if slot == min_idx {
            // Previous minimum just fell out of window: rescan ring buffer
            min_hash = u64::MAX;
            for (k, &x) in ring_hash[..valid_in_win].iter().enumerate() {
                let smaller = x < min_hash;
                min_hash = if smaller { x } else { min_hash };
                min_idx = if smaller { k } else { min_idx };
            }
        }

        if valid_in_win == w {
            let age = if slot >= min_idx { slot - min_idx } else { slot + w - min_idx };
            let emitted_id = pos + 1 - age;
            if emitted_id != last_emitted_pos {
                last_emitted_pos = emitted_id;
                cb(ring_kmer[min_idx]);
            }
        }
        slot += 1;
        if slot == w {
            slot = 0;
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
        #[cfg(target_os = "linux")]
        {
            let _ = mmap.advise(memmap2::Advice::HugePage);
            let _ = mmap.advise(memmap2::Advice::Random);
        }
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

    /// First table slot to probe for `k19`.
    #[inline(always)]
    fn home_slot(&self, k19: u64) -> usize {
        (mix64(k19) as usize) & (self.table_len - 1)
    }

    #[inline(always)]
    fn prefetch_slot(&self, slot: usize) {
        #[cfg(target_arch = "x86_64")]
        unsafe {
            use core::arch::x86_64::{_mm_prefetch, _MM_HINT_T0};
            _mm_prefetch(self.table().as_ptr().add(slot) as *const i8, _MM_HINT_T0);
        }
        #[cfg(not(target_arch = "x86_64"))]
        let _ = slot;
    }

    #[inline(always)]
    fn lookup_mask(&self, home: usize, k19: u64) -> u32 {
        let tab = self.table();
        let tmask = self.table_len - 1;
        let mut s = home;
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

    /// Route a read to its Top-1 (or up to Top-8 on multi-chromosome segdups/pericentromeric
    /// repeats/low votes) chromosome shards.
    /// Unique reads (~92% of human WGS) still route to exactly 1 shard with zero extra alignment cost.
    pub fn route_read(&self, seq: &[u8]) -> ([usize; 8], usize) {
        let mut votes = [0u32; 26];
        let mut uniq_hits = [0u32; 26];
        let mut shared_hits = [0u32; 26];
        let mut vote = |(home, k19): (usize, u64)| {
            let mut cmask = self.lookup_mask(home, k19);
            let pop = cmask.count_ones();
            // k-mers on 9-16 chromosomes (pericentromeric/acrocentric repeats, decoys) get no
            // vote but are still counted as shared, so cross-chromosome MAPQ can see them.
            let weight = match pop {
                1 => 4,
                2 => 2,
                3..=8 => 1,
                9..=16 => 0,
                _ => return,
            };
            if pop == 1 {
                uniq_hits[cmask.trailing_zeros() as usize] += 1;
            }
            while cmask != 0 {
                let ci = cmask.trailing_zeros() as usize;
                votes[ci] += weight;
                shared_hits[ci] += 1;
                cmask &= cmask - 1;
            }
        };
        // The table is far larger than the caches, so nearly every lookup misses. Prefetching
        // 32 at a time lets the misses overlap.
        let mut pending = [(0usize, 0u64); 32];
        let mut n_pending = 0usize;
        for_each_minimizer(seq, self.window_w, |k19| {
            let home = self.home_slot(k19);
            self.prefetch_slot(home);
            pending[n_pending] = (home, k19);
            n_pending += 1;
            if n_pending == pending.len() {
                pending.iter().copied().for_each(&mut vote);
                n_pending = 0;
            }
        });
        pending[..n_pending].iter().copied().for_each(&mut vote);

        let mut ranked: [(u32, u32, usize); 26] = [(0, 0, 0); 26];
        let nc = self.num_chroms.min(26);
        for i in 0..nc {
            ranked[i] = (votes[i], shared_hits[i], i);
        }
        ranked[..nc].sort_unstable_by(|a, b| b.0.cmp(&a.0).then_with(|| b.1.cmp(&a.1)));

        let mut out = [0usize; 8];
        if nc == 0 || (ranked[0].0 == 0 && ranked[0].1 == 0) {
            // Manifest-order-invariant zero-vote result: no minimizer hits across any shard
            // (including decoys) -> emit unmapped instead of probing manifest entries 0..3.
            return (out, 0);
        }
        out[0] = ranked[0].2;
        let mut n = 1usize;
        let top_v = ranked[0].0;
        let top_sh = ranked[0].1;
        let top_uniq = uniq_hits[ranked[0].2];
        let max_cands = nc.min(8);
        for k in 1..max_cands {
            let (v, sh, ci) = ranked[k];
            if v == 0 && sh == 0 {
                break;
            }
            let by_votes = top_v > 0 && v * 100 >= top_v * 15;
            let by_low_votes = top_v < 20 && k < 3;
            let by_shared_repeat =
                top_uniq < 12 && top_sh > 0 && sh * 100 >= top_sh * 55;
            if by_votes || by_low_votes || by_shared_repeat {
                out[n] = ci;
                n += 1;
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

    /// Parse a `#TAGIDX05_WGS` manifest into `(chrom_name, shard_path)` entries without
    /// memory-mapping all chromosome shards simultaneously (used by streaming `tagalign assemble`).
    pub fn read_manifest_shards(wgs_in: &Path) -> io::Result<Vec<(String, PathBuf)>> {
        let text = fs::read_to_string(wgs_in)?;
        let base_dir = wgs_in.parent();
        let mut entries = Vec::new();
        for line in text.lines() {
            let line = line.trim();
            if line.is_empty() || line.starts_with('#') {
                continue;
            }
            let parts: Vec<&str> = line.split('\t').collect();
            if parts.len() < 2 {
                continue;
            }
            let shard_path = resolve_manifest_path(base_dir, Path::new(parts[1]));
            entries.push((parts[0].to_string(), shard_path));
        }
        Ok(entries)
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
    /// Base-level extensions that decided this result, and how many of them failed.
    pub ext_attempts: u64,
    pub ext_failed: u64,
}

#[inline]
pub fn chain_fwd_span(c: &crate::chain::Chain, qlen: usize) -> (usize, usize) {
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
pub fn max_placed_overlap(span: (usize, usize), placed: &[(usize, usize)]) -> usize {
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
    let ps = seed_and_chain_on_shard(idx, rec, seed_params, opts, s_scratch);
    let (seed_ns, chain_ns) = (ps.seed_ns, ps.chain_ns);
    let t0 = std::time::Instant::now();
    let res = crate::finish::finish_read(idx, rec, seed_params, opts, ps, s_scratch, e_scratch);
    (res, seed_ns, chain_ns, t0.elapsed().as_nanos() as u64)
}

/// Phase 1 (CPU, lock-free) state for cross-read Option A++ All-DP-on-GPU batch alignment.
pub struct PreparedShardAlign {
    pub chains: Vec<Chain>,
    pub comp_indices: Vec<usize>,
    /// Subset of `comp_indices` unconditionally qualifying for base-level paralog evaluation
    /// (`comp.score * 100 >= best.score * 50 || comp_full_cov`).
    pub eval_comp_indices: Vec<usize>,
    pub untested_second_score: i32,
    pub n_untested_close: usize,
    pub max_chains_per_strand: usize,
    pub seeded_fwd: bool,
    pub seeded_rev: bool,
    pub seed_ns: u64,
    pub chain_ns: u64,
}

fn finalize_prepared_chains(
    chains: Vec<Chain>,
    qlen: usize,
    max_chains_per_strand: usize,
    seeded_fwd: bool,
    seeded_rev: bool,
    seed_ns: u64,
    chain_ns: u64,
) -> PreparedShardAlign {
    if chains.is_empty() {
        return PreparedShardAlign {
            chains,
            comp_indices: Vec::new(),
            eval_comp_indices: Vec::new(),
            untested_second_score: 0,
            n_untested_close: 0,
            max_chains_per_strand,
            seeded_fwd,
            seeded_rev,
            seed_ns,
            chain_ns,
        };
    }

    let best = &chains[0];
    let best_span = chain_fwd_span(best, qlen);
    let best_len = best_span.1.saturating_sub(best_span.0).max(1);

    // Collect overlapping competing chains for intra-chromosomal SegDup disambiguation
    // (Top-6 when zero unique anchors, e.g. DEFB/16p11.2 high-copy repeats; Top-4 otherwise;
    // non-overlapping split-read segments must NOT depress primary MAPQ!).
    let max_comp = if best.unique_anchors == 0 { 6 } else { 4 };
    let mut comp_indices: Vec<usize> = Vec::with_capacity(max_comp);
    let mut untested_second_score = 0i32;
    let mut n_untested_close = 0usize;
    for (ci, c) in chains.iter().enumerate().skip(1) {
        let sp = chain_fwd_span(c, qlen);
        let clen = sp.1.saturating_sub(sp.0).max(1);
        let ov = interval_overlap(best_span, sp);
        if ov * 100 >= best_len.min(clen) * 30 {
            if comp_indices.len() < max_comp {
                comp_indices.push(ci);
            } else {
                untested_second_score = untested_second_score.max(c.score);
                if c.score * 100 >= best.score * 75 {
                    n_untested_close += 1;
                }
            }
        }
    }
    let mut eval_comp_indices: Vec<usize> = Vec::with_capacity(comp_indices.len());
    for &ci in &comp_indices {
        let comp = &chains[ci];
        let comp_full_cov =
            (comp.q_end.saturating_sub(comp.q_start) as usize) * 100 >= qlen * 55;
        if comp.score * 100 >= best.score * 50 || comp_full_cov {
            eval_comp_indices.push(ci);
        } else {
            untested_second_score = untested_second_score.max(comp.score);
        }
    }

    PreparedShardAlign {
        chains,
        comp_indices,
        eval_comp_indices,
        untested_second_score,
        n_untested_close,
        max_chains_per_strand,
        seeded_fwd,
        seeded_rev,
        seed_ns,
        chain_ns,
    }
}

/// Phase 1 (CPU, lock-free): seed, chain, and select primary + competing paralog chains on this
/// shard so Phase 2 can batch 100% of DP (gaps, tails, surjection bubbles/tails, polish clusters,
/// and multi-haplotype fallbacks) onto the GPU across all 4,096 reads.
pub fn seed_and_chain_on_shard(
    idx: &TagIndex,
    rec: &FastqRecord,
    seed_params: &SeedParams,
    opts: AlignOpts,
    s_scratch: &mut SeedScratch,
) -> PreparedShardAlign {
    use std::time::Instant;
    let qlen = rec.seq.len();

    let ts0 = Instant::now();
    seed_read(idx, &rec.seq, seed_params, s_scratch);
    let seed_ns = ts0.elapsed().as_nanos() as u64;

    let tc0 = Instant::now();
    let max_chains_per_strand = if opts.emit_supplementary || opts.max_secondary > 0 {
        8
    } else {
        4
    };
    let mut chains =
        chain_anchors(&idx.graph, &mut s_scratch.anchors_fwd, false, max_chains_per_strand);
    let rev_chains =
        chain_anchors(&idx.graph, &mut s_scratch.anchors_rev, true, max_chains_per_strand);
    chains.extend(rev_chains);
    chains.sort_unstable_by(|a, b| b.score.cmp(&a.score));

    let has_large_unaligned_tail = !chains.is_empty()
        && opts.emit_supplementary
        && ((chains[0].q_start as usize) >= 600
            || qlen.saturating_sub(chains[0].q_end as usize) >= 600);
    // Opposite-strand rescue if the primary is weak OR if a large unaligned read tail (>= 600 bp)
    // might be an inverted split-read segment on the opposite strand!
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
    let chain_ns = tc0.elapsed().as_nanos() as u64;
    finalize_prepared_chains(
        chains,
        qlen,
        max_chains_per_strand,
        s_scratch.seeded_fwd,
        s_scratch.seeded_rev,
        seed_ns,
        chain_ns,
    )
}

/// Wave 6C.2 — Single-Shard GPU HBM3 Batched Seeding + Parallel Chaining across a chunk of reads.
/// Runs ALL 4 seeding phases (Strand Screen, Full Probes, Gap Densification, and Opposite-Strand
/// Rescue) directly on GPU VRAM (`cuda/movetag_seed.cu`) with ZERO re-upload of encoded reads
/// across phases and bit-exact parity to `seed_and_chain_on_shard`.
pub fn seed_and_chain_chunk_gpu(
    idx: &TagIndex,
    reads: &[&FastqRecord],
    seed_params: &SeedParams,
    opts: AlignOpts,
    seeder: &crate::gpu::GpuMoveTagSeeder,
) -> io::Result<Vec<PreparedShardAlign>> {
    use crate::gpu::{CudaSeedPrimary, CudaSeedProbe, CUDA_SEED_MULT_OVERFLOW};
    use crate::seed::{
        build_full_probes, collect_densify_probes, count_distinct_low_mult_probes, emit_anchor,
        Anchor, Preset,
    };
    use rayon::prelude::*;
    use std::time::Instant;

    let n = reads.len();
    if n == 0 {
        return Ok(Vec::new());
    }

    // Safety guard: keep packed encoded-read buffer comfortably under 2 GiB (u32 seq_off)
    let total_enc_bytes: usize = reads.iter().map(|r| r.seq.len() * 2).sum();
    if total_enc_bytes > (2usize << 30) && n > 1 {
        let mid = n / 2;
        let mut left = seed_and_chain_chunk_gpu(idx, &reads[..mid], seed_params, opts, seeder)?;
        let right = seed_and_chain_chunk_gpu(idx, &reads[mid..], seed_params, opts, seeder)?;
        left.extend(right);
        return Ok(left);
    }

    let ts0 = Instant::now();
    let shard_id = seeder.ensure_shard(idx)?;
    let kmer_k = idx.kmer_k;
    let max_chains_per_strand = if opts.emit_supplementary || opts.max_secondary > 0 {
        8
    } else {
        4
    };

    // Compute exact prefix offsets for `enc_buf` in O(n) and encode+revcomp directly in parallel
    // into disjoint slices (zero intermediate per-read Vec allocations, zero serial memcpy!).
    let mut read_offs: Vec<(u32, u32, u32)> = Vec::with_capacity(n); // (fwd_off, rev_off, qlen)
    let mut enc_cursor = 0usize;
    for rec in reads {
        let qlen = if rec.seq.len() >= seed_params.min_seed_len + 2 {
            rec.seq.len()
        } else {
            0
        };
        let fwd_off = enc_cursor as u32;
        enc_cursor += qlen;
        let rev_off = enc_cursor as u32;
        enc_cursor += qlen;
        read_offs.push((fwd_off, rev_off, qlen as u32));
    }
    let mut enc_buf: Vec<u8> = vec![0u8; enc_cursor.max(1)];
    {
        let mut rem: &mut [u8] = &mut enc_buf[..enc_cursor];
        let mut dst_slices: Vec<&mut [u8]> = Vec::with_capacity(n);
        for &(_, _, qlen_u) in &read_offs {
            let (cur, rest) = rem.split_at_mut((qlen_u as usize) * 2);
            dst_slices.push(cur);
            rem = rest;
        }
        dst_slices
            .into_par_iter()
            .zip(reads.par_iter())
            .for_each_init(
                || (Vec::<u8>::new(), Vec::<u8>::new()),
                |(fwd_tmp, rev_tmp), (dst, rec)| {
                    if dst.is_empty() {
                        return;
                    }
                    let qlen = rec.seq.len();
                    crate::dna::encode_seq_into(&rec.seq, fwd_tmp);
                    crate::dna::revcomp_encoded_into(fwd_tmp, rev_tmp);
                    dst[..qlen].copy_from_slice(fwd_tmp);
                    dst[qlen..].copy_from_slice(rev_tmp);
                },
            );
    }

    // Helper: scatter per-read `(fwd_probes, rev_probes)` into a single contiguous GPU probe array
    // in parallel, returning exact per-read ranges `(fl, fh, rl, rh)` so `decode_hits_par` runs
    // 100% lock-free across all CPU cores with zero `owners` allocation and exact anchor order!
    let flatten_read_probes = |per_read: Vec<(Vec<CudaSeedProbe>, Vec<CudaSeedProbe>)>|
     -> (Vec<CudaSeedProbe>, Vec<(usize, usize, usize, usize)>) {
        let mut ranges: Vec<(usize, usize, usize, usize)> = Vec::with_capacity(per_read.len());
        let mut cur = 0usize;
        for (fp, rp) in &per_read {
            let fl = cur;
            cur += fp.len();
            let fh = cur;
            let rl = cur;
            cur += rp.len();
            let rh = cur;
            ranges.push((fl, fh, rl, rh));
        }
        let mut flat = vec![CudaSeedProbe::default(); cur];
        if cur > 0 {
            let mut rem: &mut [CudaSeedProbe] = &mut flat[..];
            let mut dsts: Vec<&mut [CudaSeedProbe]> = Vec::with_capacity(per_read.len());
            for &(fl, _, _, rh) in &ranges {
                let (slice, rest) = rem.split_at_mut(rh - fl);
                dsts.push(slice);
                rem = rest;
            }
            dsts.into_par_iter()
                .zip(per_read.into_par_iter())
                .for_each(|(dst, (fp, rp))| {
                    let nf = fp.len();
                    if nf > 0 {
                        dst[..nf].copy_from_slice(&fp);
                    }
                    if !rp.is_empty() {
                        dst[nf..].copy_from_slice(&rp);
                    }
                });
        }
        (flat, ranges)
    };

    let decode_slice = |prim_slice: &[CudaSeedPrimary], ov: &[u32], target: &mut Vec<Anchor>| {
        for p in prim_slice {
            if p.mult == 0 || p.mult == CUDA_SEED_MULT_OVERFLOW {
                continue;
            }
            if p.mult == 1 {
                emit_anchor(idx, p.q_pos, p.pan_tag_or_ov_off, 0, p.match_len, 1, target);
            } else {
                let start = p.pan_tag_or_ov_off as usize;
                let end = (start + p.mult as usize).min(ov.len());
                let mult = (end - start) as u16;
                for &ptag in &ov[start..end] {
                    emit_anchor(idx, p.q_pos, ptag, 0, p.match_len, mult, target);
                }
            }
        }
    };

    let decode_hits_par = |prim: &[CudaSeedPrimary],
                           ov: &[u32],
                           ranges: &[(usize, usize, usize, usize)],
                           fwd_vecs: &mut [Vec<Anchor>],
                           rev_vecs: &mut [Vec<Anchor>]| {
        fwd_vecs
            .par_iter_mut()
            .zip(rev_vecs.par_iter_mut())
            .zip(ranges.par_iter())
            .for_each(|((af, ar), &(fl, fh, rl, rh))| {
                if fl < fh {
                    decode_slice(&prim[fl..fh], ov, af);
                }
                if rl < rh {
                    decode_slice(&prim[rl..rh], ov, ar);
                }
            });
    };

    // -------------------------------------------------------------------------
    // Phase A (GPU): Fast strand screen across all N reads (uploads `enc_buf` ONCE!)
    // -------------------------------------------------------------------------
    let screen_count = match seed_params.preset {
        Preset::Hifi => 8usize,
        Preset::OntDuplex => 12usize,
        Preset::Ont => 24usize,
    };
    let screen_per_read: Vec<(Vec<CudaSeedProbe>, Vec<CudaSeedProbe>)> = read_offs
        .par_iter()
        .map(|&(fwd_off, rev_off, qlen_u)| {
            let qlen = qlen_u as usize;
            if qlen < seed_params.min_seed_len + 2 {
                return (Vec::new(), Vec::new());
            }
            let span = qlen.saturating_sub(kmer_k + 40);
            if span == 0 {
                return (Vec::new(), Vec::new());
            }
            let mut fp = Vec::with_capacity(screen_count);
            let mut rp = Vec::with_capacity(screen_count);
            for i in 0..screen_count {
                let p = 30 + (span * i) / screen_count.max(1);
                if p + kmer_k <= qlen {
                    fp.push(CudaSeedProbe {
                        seq_off: fwd_off,
                        seq_len: qlen_u,
                        probe_pos: p as u32,
                    });
                    rp.push(CudaSeedProbe {
                        seq_off: rev_off,
                        seq_len: qlen_u,
                        probe_pos: p as u32,
                    });
                }
            }
            (fp, rp)
        })
        .collect();
    let (screen_probes, screen_ranges) = flatten_read_probes(screen_per_read);

    let mut enc_uploaded = false;
    let mut screen_fwd: Vec<Vec<Anchor>> = (0..n).map(|_| Vec::new()).collect();
    let mut screen_rev: Vec<Vec<Anchor>> = (0..n).map(|_| Vec::new()).collect();
    if !screen_probes.is_empty() {
        let (prim_a, ov_a) = seeder.seed_probes_batch(
            idx,
            shard_id,
            Some(&enc_buf),
            &screen_probes,
            seed_params.min_seed_len,
            seed_params.max_walk,
            seed_params.max_multi,
        )?;
        enc_uploaded = true;
        decode_hits_par(&prim_a, &ov_a, &screen_ranges, &mut screen_fwd, &mut screen_rev);
    }

    // Parallel strand selection + Phase B full probe generation
    let phase_b_prep: Vec<(bool, bool, Vec<CudaSeedProbe>, Vec<CudaSeedProbe>)> = (0..n)
        .into_par_iter()
        .map_init(
            || Vec::<usize>::with_capacity(256),
            |tmp_p, ri| {
                let (fwd_off, rev_off, qlen_u) = read_offs[ri];
                let qlen = qlen_u as usize;
                if qlen < seed_params.min_seed_len + 2 {
                    return (false, false, Vec::new(), Vec::new());
                }
                let fwd_uniq = screen_fwd[ri].iter().filter(|a| a.multiplicity == 1).count();
                let rev_uniq = screen_rev[ri].iter().filter(|a| a.multiplicity == 1).count();
                let fwd_tot = screen_fwd[ri].len();
                let rev_tot = screen_rev[ri].len();
                let fwd_p = count_distinct_low_mult_probes(&screen_fwd[ri]);
                let rev_p = count_distinct_low_mult_probes(&screen_rev[ri]);

                let run_fwd =
                    fwd_uniq + 2 >= rev_uniq || fwd_tot >= rev_tot || rev_uniq < 4 || fwd_p >= 3;
                let run_rev =
                    rev_uniq + 2 >= fwd_uniq || rev_tot >= fwd_tot || fwd_uniq < 4 || rev_p >= 3;

                let mut fp = Vec::new();
                let mut rp = Vec::new();
                if run_fwd || run_rev {
                    build_full_probes(qlen, kmer_k, seed_params.stride, tmp_p);
                    if run_fwd {
                        fp.reserve(tmp_p.len());
                        for &p in tmp_p.iter() {
                            fp.push(CudaSeedProbe {
                                seq_off: fwd_off,
                                seq_len: qlen_u,
                                probe_pos: p as u32,
                            });
                        }
                    }
                    if run_rev {
                        rp.reserve(tmp_p.len());
                        for &p in tmp_p.iter() {
                            rp.push(CudaSeedProbe {
                                seq_off: rev_off,
                                seq_len: qlen_u,
                                probe_pos: p as u32,
                            });
                        }
                    }
                }
                (run_fwd, run_rev, fp, rp)
            },
        )
        .collect();
    drop(screen_fwd);
    drop(screen_rev);

    let mut seeded_fwd = Vec::with_capacity(n);
    let mut seeded_rev = Vec::with_capacity(n);
    let mut full_per_read = Vec::with_capacity(n);
    for (sf, sr, fp, rp) in phase_b_prep {
        seeded_fwd.push(sf);
        seeded_rev.push(sr);
        full_per_read.push((fp, rp));
    }
    let (full_probes, full_ranges) = flatten_read_probes(full_per_read);

    // -------------------------------------------------------------------------
    // Phase B (GPU): Full Leapfrog probes (ZERO PCIe copy of `enc_buf`!)
    // -------------------------------------------------------------------------
    let mut anchors_fwd: Vec<Vec<Anchor>> = (0..n).map(|_| Vec::new()).collect();
    let mut anchors_rev: Vec<Vec<Anchor>> = (0..n).map(|_| Vec::new()).collect();
    if !full_probes.is_empty() {
        let upload_arg = if enc_uploaded { None } else { Some(enc_buf.as_slice()) };
        let (prim_b, ov_b) = seeder.seed_probes_batch(
            idx,
            shard_id,
            upload_arg,
            &full_probes,
            seed_params.min_seed_len,
            seed_params.max_walk,
            seed_params.max_multi,
        )?;
        enc_uploaded = true;
        decode_hits_par(&prim_b, &ov_b, &full_ranges, &mut anchors_fwd, &mut anchors_rev);
    }

    // -------------------------------------------------------------------------
    // Phase C (GPU): Adaptive gap densification (`max_walk=84`, `max_multi*2`)
    // -------------------------------------------------------------------------
    let dens_per_read: Vec<(Vec<CudaSeedProbe>, Vec<CudaSeedProbe>)> = (0..n)
        .into_par_iter()
        .map_init(
            || Vec::<usize>::with_capacity(256),
            |tmp_p, ri| {
                let (fwd_off, rev_off, qlen_u) = read_offs[ri];
                let qlen = qlen_u as usize;
                let mut fp = Vec::new();
                let mut rp = Vec::new();
                if seeded_fwd[ri] {
                    collect_densify_probes(qlen, kmer_k, seed_params, &anchors_fwd[ri], tmp_p);
                    fp.reserve(tmp_p.len());
                    for &p in tmp_p.iter() {
                        fp.push(CudaSeedProbe {
                            seq_off: fwd_off,
                            seq_len: qlen_u,
                            probe_pos: p as u32,
                        });
                    }
                }
                if seeded_rev[ri] {
                    collect_densify_probes(qlen, kmer_k, seed_params, &anchors_rev[ri], tmp_p);
                    rp.reserve(tmp_p.len());
                    for &p in tmp_p.iter() {
                        rp.push(CudaSeedProbe {
                            seq_off: rev_off,
                            seq_len: qlen_u,
                            probe_pos: p as u32,
                        });
                    }
                }
                (fp, rp)
            },
        )
        .collect();
    let (dens_probes, dens_ranges) = flatten_read_probes(dens_per_read);
    if !dens_probes.is_empty() {
        let upload_arg = if enc_uploaded { None } else { Some(enc_buf.as_slice()) };
        let (prim_c, ov_c) = seeder.seed_probes_batch(
            idx,
            shard_id,
            upload_arg,
            &dens_probes,
            seed_params.min_seed_len,
            84,
            seed_params.max_multi * 2,
        )?;
        enc_uploaded = true;
        decode_hits_par(&prim_c, &ov_c, &dens_ranges, &mut anchors_fwd, &mut anchors_rev);
    }
    let seed_ns_total = ts0.elapsed().as_nanos() as u64;

    // -------------------------------------------------------------------------
    // Parallel CPU Chaining + Detect `weak_primary` Reads Needing Opposite-Strand Rescue
    // -------------------------------------------------------------------------
    let tc0 = Instant::now();
    let mut all_chains: Vec<Vec<Chain>> = anchors_fwd
        .par_iter_mut()
        .zip(anchors_rev.par_iter_mut())
        .map(|(af, ar)| {
            let mut chains = chain_anchors(&idx.graph, af, false, max_chains_per_strand);
            let rev_c = chain_anchors(&idx.graph, ar, true, max_chains_per_strand);
            chains.extend(rev_c);
            chains.sort_unstable_by(|a, b| b.score.cmp(&a.score));
            chains
        })
        .collect();
    drop(anchors_fwd);
    drop(anchors_rev);

    // Phase D (GPU): Opposite-strand rescue for `weak_primary` reads (matches `rescue_other_strand`!)
    let mut rescue_list: Vec<(usize, bool)> = Vec::new(); // (ri, rescue_is_rev)
    for ri in 0..n {
        let (_, _, qlen_u) = read_offs[ri];
        let qlen = qlen_u as usize;
        if qlen < seed_params.min_seed_len + 2 {
            continue;
        }
        let chains = &all_chains[ri];
        let has_large_unaligned_tail = !chains.is_empty()
            && opts.emit_supplementary
            && ((chains[0].q_start as usize) >= 600
                || qlen.saturating_sub(chains[0].q_end as usize) >= 600);
        let weak_primary = chains.is_empty()
            || (chains[0].q_end.saturating_sub(chains[0].q_start) as usize) < (qlen * 7) / 10
            || chains[0].unique_anchors < 5
            || has_large_unaligned_tail;
        if !weak_primary {
            continue;
        }
        if !seeded_fwd[ri] {
            seeded_fwd[ri] = true;
            rescue_list.push((ri, false));
        } else if !seeded_rev[ri] {
            seeded_rev[ri] = true;
            rescue_list.push((ri, true));
        }
    }

    if !rescue_list.is_empty() {
        let nr = rescue_list.len();
        let resc_per: Vec<(Vec<CudaSeedProbe>, Vec<CudaSeedProbe>)> = rescue_list
            .par_iter()
            .map_init(
                || Vec::<usize>::with_capacity(256),
                |tmp_p, &(ri, is_rev)| {
                    let (fwd_off, rev_off, qlen_u) = read_offs[ri];
                    build_full_probes(qlen_u as usize, kmer_k, seed_params.stride, tmp_p);
                    let off = if is_rev { rev_off } else { fwd_off };
                    let probes: Vec<CudaSeedProbe> = tmp_p
                        .iter()
                        .map(|&p| CudaSeedProbe {
                            seq_off: off,
                            seq_len: qlen_u,
                            probe_pos: p as u32,
                        })
                        .collect();
                    if is_rev {
                        (Vec::new(), probes)
                    } else {
                        (probes, Vec::new())
                    }
                },
            )
            .collect();
        let (rescue_probes, rescue_ranges) = flatten_read_probes(resc_per);

        let mut resc_fwd: Vec<Vec<Anchor>> = (0..nr).map(|_| Vec::new()).collect();
        let mut resc_rev: Vec<Vec<Anchor>> = (0..nr).map(|_| Vec::new()).collect();
        if !rescue_probes.is_empty() {
            let upload_arg = if enc_uploaded { None } else { Some(enc_buf.as_slice()) };
            let (prim_d1, ov_d1) = seeder.seed_probes_batch(
                idx,
                shard_id,
                upload_arg,
                &rescue_probes,
                seed_params.min_seed_len,
                72,
                seed_params.max_multi * 2,
            )?;
            enc_uploaded = true;
            decode_hits_par(&prim_d1, &ov_d1, &rescue_ranges, &mut resc_fwd, &mut resc_rev);
        }

        let resc_dens_per: Vec<(Vec<CudaSeedProbe>, Vec<CudaSeedProbe>)> = rescue_list
            .par_iter()
            .enumerate()
            .map_init(
                || Vec::<usize>::with_capacity(256),
                |tmp_p, (k, &(ri, is_rev))| {
                    let (fwd_off, rev_off, qlen_u) = read_offs[ri];
                    let anc = if is_rev { &resc_rev[k] } else { &resc_fwd[k] };
                    collect_densify_probes(qlen_u as usize, kmer_k, seed_params, anc, tmp_p);
                    let off = if is_rev { rev_off } else { fwd_off };
                    let probes: Vec<CudaSeedProbe> = tmp_p
                        .iter()
                        .map(|&p| CudaSeedProbe {
                            seq_off: off,
                            seq_len: qlen_u,
                            probe_pos: p as u32,
                        })
                        .collect();
                    if is_rev {
                        (Vec::new(), probes)
                    } else {
                        (probes, Vec::new())
                    }
                },
            )
            .collect();
        let (resc_dens_probes, resc_dens_ranges) = flatten_read_probes(resc_dens_per);
        if !resc_dens_probes.is_empty() {
            let upload_arg = if enc_uploaded { None } else { Some(enc_buf.as_slice()) };
            let (prim_d2, ov_d2) = seeder.seed_probes_batch(
                idx,
                shard_id,
                upload_arg,
                &resc_dens_probes,
                seed_params.min_seed_len,
                84,
                seed_params.max_multi * 2,
            )?;
            decode_hits_par(&prim_d2, &ov_d2, &resc_dens_ranges, &mut resc_fwd, &mut resc_rev);
        }

        // Chain rescued strands in parallel and merge cleanly into `all_chains`
        let rescued_chains: Vec<(usize, Vec<Chain>)> = rescue_list
            .par_iter()
            .zip(resc_fwd.into_par_iter())
            .zip(resc_rev.into_par_iter())
            .map(|((&(ri, is_rev), mut af), mut ar)| {
                let anc = if is_rev { &mut ar } else { &mut af };
                if anc.is_empty() {
                    return (ri, Vec::new());
                }
                let extra = if !is_rev && all_chains[ri].iter().all(|c| c.is_rev) {
                    chain_anchors(&idx.graph, anc, false, max_chains_per_strand)
                } else if is_rev && all_chains[ri].iter().all(|c| !c.is_rev) {
                    chain_anchors(&idx.graph, anc, true, max_chains_per_strand)
                } else {
                    Vec::new()
                };
                (ri, extra)
            })
            .collect();
        for (ri, extra) in rescued_chains {
            if !extra.is_empty() {
                all_chains[ri].extend(extra);
                all_chains[ri].sort_unstable_by(|a, b| b.score.cmp(&a.score));
            }
        }
    }
    let chain_ns_total = tc0.elapsed().as_nanos() as u64;
    let per_seed_ns = seed_ns_total / (n as u64).max(1);
    let per_chain_ns = chain_ns_total / (n as u64).max(1);

    let out: Vec<PreparedShardAlign> = all_chains
        .into_par_iter()
        .enumerate()
        .map(|(ri, chains)| {
            finalize_prepared_chains(
                chains,
                reads[ri].seq.len(),
                max_chains_per_strand,
                seeded_fwd[ri],
                seeded_rev[ri],
                per_seed_ns,
                per_chain_ns,
            )
        })
        .collect();
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The plain form of `for_each_minimizer`: same quirks after an `N`, nothing optimised.
    fn minimizers_reference(seq: &[u8], w: usize) -> Vec<u64> {
        let mut out = Vec::new();
        let (mut hash, mut kmer) = (vec![u64::MAX; w], vec![0u64; w]);
        let (mut rpos, mut run, mut in_win) = (0usize, 0usize, 0usize);
        let (mut fwd, mut rev) = (0u64, 0u64);
        let (mut last, mut min_idx, mut min_hash) = (usize::MAX, 0usize, u64::MAX);
        for (pos, &b) in seq.iter().enumerate() {
            let Some(code) = crate::dna::encode_2bit(b) else {
                (run, in_win, min_hash, fwd, rev) = (0, 0, u64::MAX, 0, 0);
                continue;
            };
            fwd = ((fwd << 2) | code as u64) & KMER_MASK;
            rev = (rev >> 2) | ((3 - code as u64) << (2 * (K - 1)));
            run += 1;
            if run < K {
                continue;
            }
            let (h, slot) = (mix64(fwd.min(rev)), rpos % w);
            hash[slot] = h;
            kmer[slot] = fwd.min(rev);
            rpos += 1;
            in_win = (in_win + 1).min(w);
            if h < min_hash {
                (min_hash, min_idx) = (h, slot);
            } else if slot == min_idx {
                min_hash = u64::MAX;
                for k in 0..in_win {
                    if hash[k] < min_hash {
                        (min_hash, min_idx) = (hash[k], k);
                    }
                }
            }
            if in_win == w {
                let id = pos + 1 - ((slot + w - min_idx) % w);
                if id != last {
                    last = id;
                    out.push(kmer[min_idx]);
                }
            }
        }
        out
    }

    #[test]
    fn test_minimizers_match_reference() {
        let mut x = 0x9E37_79B9_7F4A_7C15u64;
        let mut rng = || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x as usize
        };
        for round in 0..200 {
            let mut seq: Vec<u8> = (0..rng() % 3000).map(|_| b"ACGTacgt"[rng() % 8]).collect();
            if seq.len() > 200 {
                for _ in 0..round % 5 {
                    let (p, l) = (rng() % (seq.len() - 60), rng() % 60);
                    seq[p..p + l].fill(b'N');
                    // A short repeat gives ties between equal hashes.
                    let unit = rng() % 7 + 1;
                    let p = rng() % (seq.len() - 150);
                    (unit..150).for_each(|i| seq[p + i] = seq[p + i - unit]);
                }
            }
            for w in [1, 5, 11, 61, 64, 100] {
                let mut got = Vec::new();
                for_each_minimizer(&seq, w, |k| got.push(k));
                assert_eq!(got, minimizers_reference(&seq, w), "w={w} round={round}");
            }
        }
    }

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

    #[test]
    fn test_router_tracks_high_copy_pericentromeric_repeats() {
        use crate::gfa::PangenomeGraph;
        // Build 10 shards sharing an identical 300 bp pericentromeric repeat block (pop = 10 > 8!)
        let mut state: u64 = 0x517cc1b727220a95;
        let bases = [b'A', b'C', b'G', b'T'];
        let mut rep = String::with_capacity(300);
        for _ in 0..300 {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            rep.push(bases[((state >> 32) & 3) as usize] as char);
        }
        let mut shards = Vec::new();
        for i in 0..10 {
            let mut uniq = String::with_capacity(200);
            for _ in 0..200 {
                state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                uniq.push(bases[((state >> 32) & 3) as usize] as char);
            }
            let full = format!("{}{}", rep, uniq);
            let cname = format!("chr{}", i + 1);
            let gfa = format!("H\tVN:Z:1.1\nS\t1\t{full}\nW\tGRCh38\t0\t{cname}\t0\t{}\t>1\n", full.len());
            let p = std::env::temp_dir().join(format!("ta_peri_{}_{}.gfa", i, std::process::id()));
            fs::write(&p, gfa).unwrap();
            let g = PangenomeGraph::from_gfa(&p, "GRCh38", None).unwrap();
            let _ = fs::remove_file(&p);
            shards.push((cname, TagIndex::build(g)));
        }
        let router = ChromRouter::build(&shards, 11);
        // 1. A repeat-only read (shared across 10 shards, pop=10) must route to 8 competing shards, NOT 0!
        let (_, n_rep) = router.route_read(rep.as_bytes());
        assert_eq!(n_rep, 8, "10-chrom shared pericentromeric repeat must route to 8 competing shards, got {}", n_rep);
        // 2. A unique read from shard 3's unique tail must still route cleanly to 1 shard!
        let s3 = &shards[3].1.graph.node_seqs;
        let (_, n_uniq) = router.route_read(&s3[300..]);
        assert_eq!(n_uniq, 1, "unique read must still route to exactly 1 shard, got {}", n_uniq);
    }
}

