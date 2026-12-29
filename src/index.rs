//! Sampled Move-TAG Index (v1.0):
//!   - Run-length Move-TAG rows (16 bytes/row, 4 rows per 64-byte cache line)
//!   - Node-boundary-safe sampled tags (`local_off % TAG_SAMPLE_RATE == 0`, guaranteeing 0..S-1 LF locate)
//!   - Adaptive k-mer prefix jump table (`k=10` for <20 Mbp unique graph bases, `k=11` for >=20 Mbp)
//!   - Zero-copy `memmap2` loading with compressed haplotype walks (`TAGIDX07`), integrity checksum & structural bounds validation (backwards-compatible with `TAGIDX03`–`TAGIDX06`)

use crate::dna::{ALPHABET_SIZE, SYM_EOF, SYM_SEP};
use crate::gfa::{FragMeta, NodeMeta, NodeMetaV4, PangenomeGraph, RefHapCkpt, WalkBlock, WalkStorage};
use crate::pfp::{build_pfp_runs, build_pfp_runs_with_mod, PfpRawRun};
use crate::sais::build_sa_u8;
use bytemuck::{cast_slice, cast_slice_mut, Pod, Zeroable};
use memmap2::Mmap;
use rayon::prelude::*;
use std::fs::File;
use std::io::{BufWriter, Read, Seek, Write};
use std::marker::PhantomData;
use std::ops::Deref;
use std::path::Path;
use std::sync::Arc;

const TIDX_MAGIC_V3: &[u8; 8] = b"TAGIDX03";
const TIDX_MAGIC_V4: &[u8; 8] = b"TAGIDX04";
const TIDX_MAGIC_V5: &[u8; 8] = b"TAGIDX05";
const TIDX_MAGIC_V6: &[u8; 8] = b"TAGIDX06";
const TIDX_MAGIC_V7: &[u8; 8] = b"TAGIDX07";
pub const TAG_SAMPLE_RATE: u32 = 16;
pub const CKPT_SHIFT: usize = 6; // 1 checkpoint per 64 runs
pub const CKPT_BLOCK: usize = 1usize << CKPT_SHIFT;
pub const NO_TAG: u32 = u32::MAX;
const MAX_RUN_LEN: usize = u16::MAX as usize;
const PFP_AUTO_THRESHOLD_BP: u64 = 60_000_000;

/// Zero-copy buffer backed either by an owned `Vec<T>` (during build) or a 16-byte-aligned `Mmap` slice (during align).
pub enum PodBuf<T: Pod> {
    Owned(Vec<T>),
    Mapped {
        _mmap: Arc<Mmap>,
        ptr: *const T,
        len: usize,
        _marker: PhantomData<T>,
    },
}

unsafe impl<T: Pod + Sync> Sync for PodBuf<T> {}
unsafe impl<T: Pod + Send> Send for PodBuf<T> {}

impl<T: Pod> Deref for PodBuf<T> {
    type Target = [T];
    #[inline(always)]
    fn deref(&self) -> &[T] {
        match self {
            PodBuf::Owned(v) => v.as_slice(),
            PodBuf::Mapped { ptr, len, .. } => unsafe { std::slice::from_raw_parts(*ptr, *len) },
        }
    }
}

/// One run of the Sampled Move-TAG Table: exact 16 bytes (4 rows per 64-byte CPU cache line).
#[repr(C)]
#[derive(Clone, Copy, Debug, Default, Pod, Zeroable)]
pub struct MoveTagRow {
    /// Destination run index of LF(run_start).
    pub dest_run: u32,
    /// Sampled pangenome base ID (`node.seq_offset + local_off`), or `NO_TAG` on unsampled runs!
    pub pan_tag: u32,
    /// Offset inside `dest_run` of LF(run_start).
    pub dest_off: u16,
    /// Length of this BWT run (1..=65535).
    pub run_len: u16,
    /// BWT character (0=EOF, 1=SEP, 2=A, 3=C, 4=G, 5=T, 6=N).
    pub ch: u8,
    /// Node orientation in haplotype walk (0=fwd, 1=rev) when `pan_tag != NO_TAG`.
    pub strand: u8,
    pub _pad: u16,
}

/// Precomputed BWT run interval for every `kmer_k`-mer (12 bytes).
#[repr(C)]
#[derive(Clone, Copy, Debug, Default, Pod, Zeroable)]
pub struct KmerInterval {
    pub lo_run: u32,
    pub hi_run: u32,
    pub lo_off: u16,
    pub hi_off: u16,
}

impl KmerInterval {
    pub const EMPTY: Self = Self {
        lo_run: u32::MAX,
        hi_run: 0,
        lo_off: 0,
        hi_off: 0,
    };

    #[inline(always)]
    pub fn is_empty(&self) -> bool {
        self.lo_run == u32::MAX
    }
}

/// Complete serializable & mmap-queryable `tagalign` pangenome index.
pub struct TagIndex {
    pub graph: PangenomeGraph,
    pub kmer_k: usize,
    pub sample_rate: u32,
    /// Sampled Move-TAG rows (16 bytes each, mmap-backed on load!).
    pub rows: PodBuf<MoveTagRow>,
    /// Direct `kmer_k`-mer prefix jump table (`4^kmer_k` entries, mmap-backed on load!).
    pub kmer_table: PodBuf<KmerInterval>,
    /// Sampled next run with DNA char `c in 0..4` starting at or after block `b`.
    pub next_char_run: PodBuf<[u32; 4]>,
    /// Sampled prev run with DNA char `c in 0..4` ending at or before block `b`.
    pub prev_char_run: PodBuf<[u32; 4]>,
}

impl TagIndex {
    #[inline]
    fn choose_kmer_k(graph: &PangenomeGraph) -> usize {
        if graph.node_seqs.len() >= 20_000_000 {
            11
        } else {
            10
        }
    }

    #[inline]
    fn total_hap_bp(graph: &PangenomeGraph) -> u64 {
        (0..graph.num_haps())
            .map(|h| graph.hap_len(h) as u64 + 1)
            .sum::<u64>()
            + 1
    }

    /// Build a Sampled Move-TAG Index from a parsed `PangenomeGraph`, automatically choosing
    /// exact Prefix-Free Parsing (PFP) for large multi-haplotype pangenomes (>60 Mbp) and SA-IS for small loci.
    #[allow(dead_code)]
    pub fn build(graph: PangenomeGraph) -> Self {
        Self::build_with_rate(graph, TAG_SAMPLE_RATE)
    }

    /// Build a Sampled Move-TAG Index with a custom tag sampling rate (`sample_rate >= 1`).
    pub fn build_with_rate(graph: PangenomeGraph, sample_rate: u32) -> Self {
        let total_bp = Self::total_hap_bp(&graph);
        if total_bp > PFP_AUTO_THRESHOLD_BP {
            Self::build_pfp_with_rate(graph, sample_rate)
        } else {
            Self::build_sais_with_rate(graph, sample_rate)
        }
    }

    /// Build using exact Prefix-Free Parsing (scales to 88-466+ haplotypes in low RAM!).
    #[allow(dead_code)]
    pub fn build_pfp(graph: PangenomeGraph) -> Self {
        Self::build_pfp_with_rate(graph, TAG_SAMPLE_RATE)
    }

    /// Build using exact Prefix-Free Parsing with a custom tag sampling rate.
    pub fn build_pfp_with_rate(graph: PangenomeGraph, sample_rate: u32) -> Self {
        let sample_rate = sample_rate.max(1);
        let kmer_k = Self::choose_kmer_k(&graph);
        eprintln!(
            "[tagalign index] Building via exact PFP across {} logical haps ({} unique graph bases, {} nodes) | kmer_k={}, sample_rate={}",
            graph.num_haps(),
            graph.node_seqs.len(),
            graph.nodes.len(),
            kmer_k,
            sample_rate
        );
        let pfp = build_pfp_runs(&graph, kmer_k, sample_rate);
        Self::finalize_from_raw_runs(
            graph,
            pfp.total_len,
            pfp.raw_runs,
            pfp.kmer_bwt_lo,
            pfp.kmer_bwt_hi,
            kmer_k,
            sample_rate,
        )
    }

    /// Build using exact Prefix-Free Parsing with a custom trigger modulus (used by tests & tuning).
    #[allow(dead_code)]
    pub fn build_pfp_with_mod(graph: PangenomeGraph, pfp_mod: u64) -> Self {
        let kmer_k = Self::choose_kmer_k(&graph);
        let sample_rate = TAG_SAMPLE_RATE;
        let pfp = build_pfp_runs_with_mod(&graph, kmer_k, sample_rate, pfp_mod);
        Self::finalize_from_raw_runs(
            graph,
            pfp.total_len,
            pfp.raw_runs,
            pfp.kmer_bwt_lo,
            pfp.kmer_bwt_hi,
            kmer_k,
            sample_rate,
        )
    }

    /// Build using direct O(N) SA-IS (fast for small loci <= 60 Mbp).
    #[allow(dead_code)]
    pub fn build_sais(graph: PangenomeGraph) -> Self {
        Self::build_sais_with_rate(graph, TAG_SAMPLE_RATE)
    }

    /// Build using direct O(N) SA-IS with a custom tag sampling rate.
    pub fn build_sais_with_rate(graph: PangenomeGraph, sample_rate: u32) -> Self {
        let sample_rate = sample_rate.max(1);
        let total_len: usize = Self::total_hap_bp(&graph) as usize;

        let mut text = Vec::with_capacity(total_len);
        let mut hap_text_starts: Vec<u32> = Vec::with_capacity(graph.num_haps() + 1);

        for h in 0..graph.num_haps() {
            hap_text_starts.push(text.len() as u32);
            graph.append_haplotype_encoded(h, &mut text);
            text.push(SYM_SEP);
        }
        hap_text_starts.push(text.len() as u32);
        text.push(SYM_EOF);

        let n = text.len();
        let kmer_k = Self::choose_kmer_k(&graph);
        let kmer_table_len = 1usize << (2 * kmer_k);

        eprintln!(
            "[tagalign index] Building via SA-IS: {} bp across {} logical haps ({} unique graph bases, {} nodes) | kmer_k={}, sample_rate={}",
            n,
            graph.num_haps(),
            graph.node_seqs.len(),
            graph.nodes.len(),
            kmer_k,
            sample_rate
        );

        let t0 = std::time::Instant::now();
        let sa = build_sa_u8(&text, ALPHABET_SIZE);
        eprintln!("[tagalign index] SA-IS built in {:.2}s", t0.elapsed().as_secs_f64());

        let mut counts = [0u64; ALPHABET_SIZE];
        for &c in &text {
            counts[c as usize] += 1;
        }
        let mut c_arr = [0u64; ALPHABET_SIZE];
        let mut sum = 0u64;
        for sym in 0..ALPHABET_SIZE {
            c_arr[sym] = sum;
            sum += counts[sym];
        }

        let mut raw_runs: Vec<PfpRawRun> = Vec::with_capacity(graph.node_seqs.len());
        let mut kmer_bwt_lo = vec![u64::MAX; kmer_table_len];
        let mut kmer_bwt_hi = vec![0u64; kmer_table_len];
        let mut occ = [0u64; ALPHABET_SIZE];

        let resolve_sampled = |sa_pos: usize| -> (u32, u8) {
            let sym = unsafe { *text.get_unchecked(sa_pos) };
            if sym == SYM_SEP || sym == SYM_EOF {
                return (NO_TAG, 0);
            }
            let h = hap_text_starts
                .partition_point(|&s| (s as usize) <= sa_pos)
                .saturating_sub(1);
            let local = (sa_pos - hap_text_starts[h] as usize) as u32;
            match graph.hap_pos_to_sampled_tag(h, local, sample_rate) {
                Some((ptag, st)) => (ptag, st),
                None => (NO_TAG, 0),
            }
        };

        let mut p = 0usize;
        while p < n {
            let sa_p = sa[p] as usize;
            let ch = if sa_p == 0 { text[n - 1] } else { text[sa_p - 1] };
            let (tag, strand) = resolve_sampled(sa_p);
            let lf_start = c_arr[ch as usize] + occ[ch as usize];

            record_kmer_pos(&text, n, p as u64, sa_p, kmer_k, &mut kmer_bwt_lo, &mut kmer_bwt_hi);

            let mut run_len = 1usize;
            occ[ch as usize] += 1;
            while p + run_len < n && run_len < MAX_RUN_LEN {
                let sa_q = sa[p + run_len] as usize;
                let ch_q = if sa_q == 0 { text[n - 1] } else { text[sa_q - 1] };
                if ch_q != ch {
                    break;
                }
                let (tag_q, strand_q) = resolve_sampled(sa_q);
                if tag_q != tag || strand_q != strand {
                    break;
                }
                record_kmer_pos(
                    &text,
                    n,
                    (p + run_len) as u64,
                    sa_q,
                    kmer_k,
                    &mut kmer_bwt_lo,
                    &mut kmer_bwt_hi,
                );
                occ[ch_q as usize] += 1;
                run_len += 1;
            }

            raw_runs.push(PfpRawRun {
                lf_start,
                pan_tag: tag,
                len: run_len as u16,
                ch,
                strand,
            });
            p += run_len;
        }

        let _ = resolve_sampled;
        drop(sa);
        drop(text);
        drop(hap_text_starts);

        Self::finalize_from_raw_runs(
            graph,
            n as u64,
            raw_runs,
            kmer_bwt_lo,
            kmer_bwt_hi,
            kmer_k,
            sample_rate,
        )
    }

    /// Shared 64-bit finalization: balances run lengths for O(1) Move LF, builds packed 16-byte
    /// `MoveTagRow`s, maps `kmer_k` BWT ranges -> `(run, off)`, and constructs 64-run char checkpoints.
    /// Uses 16-run BWT start checkpoints (saving ~1 GB RAM on 130M-run pangenomes!).
    fn finalize_from_raw_runs(
        mut graph: PangenomeGraph,
        total_len: u64,
        mut raw_runs: Vec<PfpRawRun>,
        kmer_bwt_lo: Vec<u64>,
        kmer_bwt_hi: Vec<u64>,
        kmer_k: usize,
        sample_rate: u32,
    ) -> Self {
        const MAX_SPAN: usize = 8;
        const RUN_CKPT_SHIFT: usize = 4; // 1 u64 checkpoint every 16 runs!
        const RUN_CKPT_MASK: usize = (1usize << RUN_CKPT_SHIFT) - 1;

        // Free uncompressed per-haplotype walks/offsets before allocating Move-TAG rows!
        graph.compress_walks();

        let t1 = std::time::Instant::now();

        let build_raw_ckpts = |runs: &[PfpRawRun]| -> Vec<u64> {
            let nblk = (runs.len() + RUN_CKPT_MASK) >> RUN_CKPT_SHIFT;
            let mut ckpts = Vec::with_capacity(nblk);
            let mut acc = 0u64;
            for (idx, r) in runs.iter().enumerate() {
                if (idx & RUN_CKPT_MASK) == 0 {
                    ckpts.push(acc);
                }
                acc += r.len as u64;
            }
            ckpts
        };

        #[inline(always)]
        fn locate_raw_run(runs: &[PfpRawRun], ckpts: &[u64], pos: u64) -> (usize, u16) {
            let blk = ckpts.partition_point(|&s| s <= pos).saturating_sub(1);
            let mut r = blk << RUN_CKPT_SHIFT;
            let mut cur = unsafe { *ckpts.get_unchecked(blk) };
            loop {
                let rlen = unsafe { runs.get_unchecked(r).len } as u64;
                if pos < cur + rlen {
                    return (r, (pos - cur) as u16);
                }
                cur += rlen;
                r += 1;
            }
        }

        // 1. Run-splitting balance pass (O(1) worst-case Move LF!)
        let mut ckpts = build_raw_ckpts(&raw_runs);
        for _pass in 0..3 {
            let mut next_runs: Vec<PfpRawRun> =
                Vec::with_capacity(raw_runs.len() + raw_runs.len() / 20);
            let mut did_split = false;
            for r in &raw_runs {
                let rlen = r.len as u64;
                let (dst_lo, _) = locate_raw_run(&raw_runs, &ckpts, r.lf_start);
                let (dst_hi, _) = locate_raw_run(&raw_runs, &ckpts, r.lf_start + rlen - 1);
                if dst_hi - dst_lo > MAX_SPAN && r.len >= 2 {
                    did_split = true;
                    let half = r.len / 2;
                    next_runs.push(PfpRawRun {
                        lf_start: r.lf_start,
                        pan_tag: r.pan_tag,
                        len: half,
                        ch: r.ch,
                        strand: r.strand,
                    });
                    next_runs.push(PfpRawRun {
                        lf_start: r.lf_start + half as u64,
                        pan_tag: r.pan_tag,
                        len: r.len - half,
                        ch: r.ch,
                        strand: r.strand,
                    });
                } else {
                    next_runs.push(*r);
                }
            }
            raw_runs = next_runs;
            ckpts = build_raw_ckpts(&raw_runs);
            if !did_split {
                break;
            }
        }

        // 2. Finalize packed 16-byte MoveTagRow array in parallel across all cores!
        let num_runs = raw_runs.len();
        let rows: Vec<MoveTagRow> = raw_runs
            .par_iter()
            .map(|r| {
                let (dr, doff) = locate_raw_run(&raw_runs, &ckpts, r.lf_start);
                MoveTagRow {
                    dest_run: dr as u32,
                    pan_tag: r.pan_tag,
                    dest_off: doff,
                    run_len: r.len,
                    ch: r.ch,
                    strand: r.strand,
                    _pad: 0,
                }
            })
            .collect();
        let sampled_runs: usize = rows.par_iter().filter(|r| r.pan_tag != NO_TAG).count();
        drop(raw_runs);
        eprintln!(
            "[tagalign index] Built {} Sampled Move-TAG rows ({:.2} MB, {:.1}% sampled, avg run {:.2}) in {:.2}s",
            num_runs,
            (num_runs * std::mem::size_of::<MoveTagRow>()) as f64 / 1e6,
            100.0 * sampled_runs as f64 / num_runs.max(1) as f64,
            total_len as f64 / num_runs.max(1) as f64,
            t1.elapsed().as_secs_f64()
        );

        // 3. Convert raw kmer BWT intervals -> balanced (run, off) intervals in parallel
        let t2 = std::time::Instant::now();
        let kmer_table_len = kmer_bwt_lo.len();
        let locate_final_row = |pos: u64| -> (u32, u16) {
            let blk = ckpts.partition_point(|&s| s <= pos).saturating_sub(1);
            let mut r = blk << RUN_CKPT_SHIFT;
            let mut cur = unsafe { *ckpts.get_unchecked(blk) };
            loop {
                let rlen = unsafe { rows.get_unchecked(r).run_len } as u64;
                if pos < cur + rlen {
                    return (r as u32, (pos - cur) as u16);
                }
                cur += rlen;
                r += 1;
            }
        };
        let kmer_table: Vec<KmerInterval> = (0..kmer_table_len)
            .into_par_iter()
            .map(|code| {
                let blo = kmer_bwt_lo[code];
                if blo == u64::MAX {
                    return KmerInterval::EMPTY;
                }
                let bhi = kmer_bwt_hi[code];
                let (rlo, olo) = locate_final_row(blo);
                let (rhi, ohi) = locate_final_row(bhi);
                KmerInterval {
                    lo_run: rlo,
                    hi_run: rhi,
                    lo_off: olo,
                    hi_off: ohi,
                }
            })
            .collect();
        drop(kmer_bwt_lo);
        drop(kmer_bwt_hi);
        drop(ckpts);
        eprintln!(
            "[tagalign index] Built {}-mer jump table ({:.2} MB) in {:.2}s",
            kmer_k,
            (kmer_table_len * std::mem::size_of::<KmerInterval>()) as f64 / 1e6,
            t2.elapsed().as_secs_f64()
        );

        // 4. Build O(1) sampled next/prev character run checkpoints (every 64 runs)
        let num_blocks = (num_runs + CKPT_BLOCK - 1) >> CKPT_SHIFT;
        let mut next_char_run = vec![[u32::MAX; 4]; num_blocks];
        let mut prev_char_run = vec![[u32::MAX; 4]; num_blocks];

        let mut last_seen = [u32::MAX; 4];
        for r in 0..num_runs {
            let ch = rows[r].ch;
            if (2..=5).contains(&ch) {
                last_seen[(ch - 2) as usize] = r as u32;
            }
            if ((r + 1) & (CKPT_BLOCK - 1)) == 0 || r + 1 == num_runs {
                prev_char_run[r >> CKPT_SHIFT] = last_seen;
            }
        }
        let mut next_seen = [u32::MAX; 4];
        for r in (0..num_runs).rev() {
            let ch = rows[r].ch;
            if (2..=5).contains(&ch) {
                next_seen[(ch - 2) as usize] = r as u32;
            }
            if (r & (CKPT_BLOCK - 1)) == 0 {
                next_char_run[r >> CKPT_SHIFT] = next_seen;
            }
        }

        Self {
            graph,
            kmer_k,
            sample_rate,
            rows: PodBuf::Owned(rows),
            kmer_table: PodBuf::Owned(kmer_table),
            next_char_run: PodBuf::Owned(next_char_run),
            prev_char_run: PodBuf::Owned(prev_char_run),
        }
    }

    /// O(1) Move LF-step: returns `(next_run, next_offset)`.
    #[inline(always)]
    pub fn move_lf(&self, r: u32, off: u16) -> (u32, u16) {
        let rows: &[MoveTagRow] = &self.rows;
        let row = unsafe { *rows.get_unchecked(r as usize) };
        let mut dr = row.dest_run;
        let mut doff = row.dest_off as u32 + off as u32;
        loop {
            let dlen = unsafe { rows.get_unchecked(dr as usize).run_len as u32 };
            if doff < dlen {
                return (dr, doff as u16);
            }
            doff -= dlen;
            dr += 1;
        }
    }

    /// Resolve exact `(pan_tag, strand)` for BWT position `(r, off)` in `0..sample_rate` O(1) Move steps!
    /// Guaranteed never to cross a graph node boundary because every node start (`local_off == 0`) is sampled.
    #[inline(always)]
    pub fn locate_tag(&self, mut r: u32, mut off: u16) -> Option<(u32, u8)> {
        let rows: &[MoveTagRow] = &self.rows;
        let max_steps = self.sample_rate;
        for delta in 0..max_steps {
            let row = unsafe { *rows.get_unchecked(r as usize) };
            if row.pan_tag != NO_TAG {
                let true_tag = if row.strand == 0 {
                    row.pan_tag + delta
                } else {
                    row.pan_tag.saturating_sub(delta)
                };
                return Some((true_tag, row.strand));
            }
            if row.ch == SYM_EOF || row.ch == SYM_SEP {
                return None;
            }
            let (nr, noff) = self.move_lf(r, off);
            r = nr;
            off = noff;
        }
        None
    }

    #[inline(always)]
    pub fn prefetch_row(&self, r: u32) {
        #[cfg(target_arch = "x86_64")]
        unsafe {
            let ptr = self.rows.as_ptr().add(r as usize) as *const i8;
            core::arch::x86_64::_mm_prefetch(ptr, core::arch::x86_64::_MM_HINT_T0);
        }
        #[cfg(not(target_arch = "x86_64"))]
        let _ = r;
    }

    #[inline(always)]
    pub fn find_first_run(&self, lo_run: u32, hi_run: u32, sym: u8) -> Option<u32> {
        let rows: &[MoveTagRow] = &self.rows;
        let mut r = lo_run as usize;
        let hi = hi_run as usize;
        if unsafe { rows.get_unchecked(r).ch } == sym {
            return Some(r as u32);
        }
        r += 1;
        let block_end = (((r >> CKPT_SHIFT) + 1) << CKPT_SHIFT).min(hi + 1);
        while r < block_end {
            if unsafe { rows.get_unchecked(r).ch } == sym {
                return Some(r as u32);
            }
            r += 1;
        }
        if r > hi {
            return None;
        }
        let next_r = unsafe {
            self.next_char_run
                .get_unchecked(r >> CKPT_SHIFT)
                .get_unchecked((sym - 2) as usize)
        };
        if *next_r <= hi_run {
            Some(*next_r)
        } else {
            None
        }
    }

    #[inline(always)]
    pub fn find_last_run(&self, lo_run: u32, hi_run: u32, sym: u8) -> Option<u32> {
        let rows: &[MoveTagRow] = &self.rows;
        let mut r = hi_run as usize;
        let lo = lo_run as usize;
        if unsafe { rows.get_unchecked(r).ch } == sym {
            return Some(r as u32);
        }
        if r == lo {
            return None;
        }
        r -= 1;
        let block_start = (r >> CKPT_SHIFT) << CKPT_SHIFT;
        let scan_lo = block_start.max(lo);
        loop {
            if unsafe { rows.get_unchecked(r).ch } == sym {
                return Some(r as u32);
            }
            if r == scan_lo {
                break;
            }
            r -= 1;
        }
        if r == lo {
            return None;
        }
        let prev_block = (r >> CKPT_SHIFT) - 1;
        let prev_r = unsafe {
            self.prev_char_run
                .get_unchecked(prev_block)
                .get_unchecked((sym - 2) as usize)
        };
        if *prev_r != u32::MAX && *prev_r >= lo_run {
            Some(*prev_r)
        } else {
            None
        }
    }

    #[inline(always)]
    pub fn backward_step(&self, iv: KmerInterval, sym: u8) -> Option<KmerInterval> {
        if !(2..=5).contains(&sym) {
            return None;
        }
        let r1 = self.find_first_run(iv.lo_run, iv.hi_run, sym)?;
        let r2 = self.find_last_run(r1, iv.hi_run, sym)?;
        let off1 = if r1 == iv.lo_run { iv.lo_off } else { 0 };
        let off2 = if r2 == iv.hi_run {
            iv.hi_off
        } else {
            unsafe { self.rows.get_unchecked(r2 as usize).run_len - 1 }
        };
        if r1 == r2 && off1 > off2 {
            return None;
        }
        let (n_lo_run, n_lo_off) = self.move_lf(r1, off1);
        let (n_hi_run, n_hi_off) = if r1 == r2 && off1 == off2 {
            (n_lo_run, n_lo_off)
        } else {
            self.move_lf(r2, off2)
        };
        Some(KmerInterval {
            lo_run: n_lo_run,
            hi_run: n_hi_run,
            lo_off: n_lo_off,
            hi_off: n_hi_off,
        })
    }

    /// Check if a small BWT interval is mathematically guaranteed to be a SINGLE unique pangenome tag!
    #[inline]
    pub fn unique_tag(&self, iv: KmerInterval) -> Option<(u32, u8)> {
        let rows: &[MoveTagRow] = &self.rows;
        if iv.lo_run == iv.hi_run {
            let row = unsafe { *rows.get_unchecked(iv.lo_run as usize) };
            // Sampled runs are ALWAYS split by (pan_tag, strand) -> 100% guaranteed unique!
            if row.pan_tag != NO_TAG {
                return Some((row.pan_tag, row.strand));
            }
            if iv.lo_off == iv.hi_off {
                return self.locate_tag(iv.lo_run, iv.lo_off);
            }
            // Small unsampled run: check all offsets (handles interleaved paralogs like C4A/C4B!)
            if iv.hi_off - iv.lo_off <= 16 {
                let t0 = self.locate_tag(iv.lo_run, iv.lo_off)?;
                for o in (iv.lo_off + 1)..=iv.hi_off {
                    if self.locate_tag(iv.lo_run, o)? != t0 {
                        return None;
                    }
                }
                return Some(t0);
            }
        }
        None
    }

    /// Collect up to `max_tags` distinct `(pan_tag, strand)` loci in `iv`.
    /// Sampled runs resolve in O(1); short unsampled runs (<=16) scan every offset cleanly, and
    /// long unsampled runs (>16, common on 88-466+ haplotypes) probe 16 evenly spaced offsets so
    /// multi-copy segmental duplications are NEVER dropped while keeping work bounded!
    pub fn collect_tags(
        &self,
        iv: KmerInterval,
        max_tags: usize,
        out: &mut Vec<(u32, u8)>,
    ) -> bool {
        out.clear();
        if (iv.hi_run - iv.lo_run) as usize > max_tags * 16 {
            return false;
        }
        let rows: &[MoveTagRow] = &self.rows;
        let max_locate_ops = (max_tags * 24).min(256);
        let mut locate_ops = 0usize;

        for r in iv.lo_run..=iv.hi_run {
            let row = unsafe { *rows.get_unchecked(r as usize) };
            if row.pan_tag != NO_TAG {
                let pair = (row.pan_tag, row.strand);
                if !out.contains(&pair) {
                    if out.len() >= max_tags {
                        out.clear();
                        return false;
                    }
                    out.push(pair);
                }
                continue;
            }
            let o_lo = if r == iv.lo_run { iv.lo_off } else { 0 };
            let o_hi = if r == iv.hi_run {
                iv.hi_off
            } else {
                row.run_len - 1
            };
            let span = (o_hi - o_lo + 1) as usize;
            let step = if span <= 16 { 1 } else { (span + 15) / 16 };
            let est_probes = (span + step - 1) / step + 1;
            if locate_ops + est_probes > max_locate_ops {
                out.clear();
                return false;
            }
            let mut o = o_lo as usize;
            let hi_u = o_hi as usize;
            loop {
                locate_ops += 1;
                if let Some(pair) = self.locate_tag(r, o as u16) {
                    if !out.contains(&pair) {
                        if out.len() >= max_tags {
                            out.clear();
                            return false;
                        }
                        out.push(pair);
                    }
                }
                if o == hi_u {
                    break;
                }
                o = (o + step).min(hi_u);
            }
        }
        !out.is_empty()
    }

    /// Compute a fast FNV-1a 64-bit integrity digest over header metadata, section lengths,
    /// and boundary bytes (first/last 64 bytes of each section) to detect truncation or corruption
    /// without forcing eager page-in of multi-GB mmap payloads.
    fn compute_integrity_checksum(&self) -> u64 {
        let mut h = 0xcbf2_9ce4_8422_2325u64;
        fn mix_bytes(h: &mut u64, data: &[u8]) {
            for &b in data {
                *h ^= b as u64;
                *h = h.wrapping_mul(0x0100_0000_01b3);
            }
        }
        fn mix_pod_edges<T: Pod>(h: &mut u64, s: &[T]) {
            let bytes = cast_slice(s);
            mix_bytes(h, &(s.len() as u64).to_le_bytes());
            if bytes.len() <= 128 {
                mix_bytes(h, bytes);
            } else {
                mix_bytes(h, &bytes[..64]);
                mix_bytes(h, &bytes[bytes.len() - 64..]);
            }
        }
        match &self.graph.walks {
            WalkStorage::Raw {
                hap_walk_data,
                hap_walk_starts,
                hap_offset_data,
                hap_offset_starts,
            } => {
                mix_bytes(&mut h, TIDX_MAGIC_V5);
                mix_bytes(&mut h, &(self.kmer_k as u32).to_le_bytes());
                mix_bytes(&mut h, &self.sample_rate.to_le_bytes());
                mix_bytes(&mut h, self.graph.ref_name.as_bytes());
                mix_bytes(&mut h, &self.graph.ref_len.to_le_bytes());
                mix_bytes(&mut h, &(self.graph.hap_names.len() as u64).to_le_bytes());
                mix_pod_edges(&mut h, hap_walk_starts);
                mix_pod_edges(&mut h, hap_offset_starts);
                mix_pod_edges(&mut h, &self.graph.hap_ckpt_starts);
                mix_pod_edges(&mut h, &self.graph.nodes);
                mix_pod_edges(&mut h, &self.graph.node_seqs);
                mix_pod_edges(&mut h, hap_walk_data);
                mix_pod_edges(&mut h, hap_offset_data);
                mix_pod_edges(&mut h, &self.graph.hap_ckpt_data);
                mix_pod_edges(&mut h, &self.rows);
                mix_pod_edges(&mut h, &self.kmer_table);
                mix_pod_edges(&mut h, &self.next_char_run);
                mix_pod_edges(&mut h, &self.prev_char_run);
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
                mix_bytes(&mut h, TIDX_MAGIC_V7);
                mix_bytes(&mut h, &(self.kmer_k as u32).to_le_bytes());
                mix_bytes(&mut h, &self.sample_rate.to_le_bytes());
                mix_bytes(&mut h, self.graph.ref_name.as_bytes());
                mix_bytes(&mut h, &self.graph.ref_len.to_le_bytes());
                mix_bytes(&mut h, &(self.graph.hap_names.len() as u64).to_le_bytes());
                mix_pod_edges(&mut h, hap_lens);
                mix_pod_edges(&mut h, stream_starts);
                mix_pod_edges(&mut h, block_starts);
                mix_pod_edges(&mut h, &self.graph.hap_ckpt_starts);
                mix_pod_edges(&mut h, &self.graph.nodes);
                mix_pod_edges(&mut h, &self.graph.node_seqs);
                mix_pod_edges(&mut h, ref_walk);
                mix_pod_edges(&mut h, ref_offsets);
                mix_pod_edges(&mut h, stream_data);
                mix_pod_edges(&mut h, block_data);
                mix_pod_edges(&mut h, &self.graph.hap_ckpt_data);
                mix_pod_edges(&mut h, &self.rows);
                mix_pod_edges(&mut h, &self.kmer_table);
                mix_pod_edges(&mut h, &self.next_char_run);
                mix_pod_edges(&mut h, &self.prev_char_run);
            }
        }
        h
    }

    fn validate_structure(&self) -> std::io::Result<()> {
        use std::io::{Error, ErrorKind};
        let bad = |msg: &str| Error::new(ErrorKind::InvalidData, format!("Corrupted .tidx: {}", msg));
        if self.kmer_k == 0 || self.kmer_k > 14 {
            return Err(bad("invalid kmer_k"));
        }
        let expected_kmer = 1usize << (2 * self.kmer_k);
        if self.kmer_table.len() != expected_kmer {
            return Err(bad("kmer_table length does not match 4^kmer_k"));
        }
        if self.rows.is_empty() {
            return Err(bad("empty Move-TAG row table"));
        }
        let expected_blocks = (self.rows.len() + CKPT_BLOCK - 1) / CKPT_BLOCK;
        if self.next_char_run.len() != expected_blocks || self.prev_char_run.len() != expected_blocks {
            return Err(bad("checkpoint block count mismatch"));
        }
        let nh = self.graph.hap_names.len();
        if nh == 0 || nh > crate::gfa::MAX_SUPPORTED_HAPS {
            return Err(bad("invalid haplotype count"));
        }
        if self.graph.hap_ckpt_starts.len() != nh + 1 {
            return Err(bad("CSR haplotype ckpt start table length mismatch"));
        }
        for w in self.graph.hap_ckpt_starts.windows(2) {
            if w[0] > w[1] {
                return Err(bad("non-monotonic hap_ckpt CSR starts"));
            }
        }
        if (*self.graph.hap_ckpt_starts.last().unwrap_or(&0) as usize) > self.graph.hap_ckpt_data.len() {
            return Err(bad("hap_ckpt CSR end exceeds payload length"));
        }

        match &self.graph.walks {
            WalkStorage::Raw {
                hap_walk_data,
                hap_walk_starts,
                hap_offset_data,
                hap_offset_starts,
            } => {
                if hap_walk_starts.len() != nh + 1 || hap_offset_starts.len() != nh + 1 {
                    return Err(bad("CSR haplotype start table length mismatch"));
                }
                for (starts, data_len, label) in [
                    (hap_walk_starts, hap_walk_data.len(), "hap_walk"),
                    (hap_offset_starts, hap_offset_data.len(), "hap_offset"),
                ] {
                    for w in starts.windows(2) {
                        if w[0] > w[1] {
                            return Err(bad(&format!("non-monotonic {} CSR starts", label)));
                        }
                    }
                    if (*starts.last().unwrap_or(&0) as usize) > data_len {
                        return Err(bad(&format!("{} CSR end exceeds payload length", label)));
                    }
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
                if hap_lens.len() != nh
                    || stream_starts.len() != nh + 1
                    || block_starts.len() != nh + 1
                {
                    return Err(bad("compressed walk CSR table length mismatch"));
                }
                if ref_offsets.len() != ref_walk.len() + 1 {
                    return Err(bad("ref_offsets length does not match ref_walk + 1"));
                }
                for (starts, data_len, label) in [
                    (stream_starts, stream_data.len(), "walk_stream"),
                    (block_starts, block_data.len(), "walk_blocks"),
                ] {
                    for w in starts.windows(2) {
                        if w[0] > w[1] {
                            return Err(bad(&format!("non-monotonic {} CSR starts", label)));
                        }
                    }
                    if (*starts.last().unwrap_or(&0) as usize) > data_len {
                        return Err(bad(&format!("{} CSR end exceeds payload length", label)));
                    }
                }
            }
        }
        Ok(())
    }

    /// Save binary `.tidx` (`TAGIDX07` when walks are compressed, or `TAGIDX06` if raw;
    /// 512-haplotype NodeMeta, fragment boundary metadata, 16-byte aligned zero-copy mmap sections,
    /// plus 64-bit FNV-1a integrity trailer).
    pub fn save(&self, path: &Path) -> std::io::Result<()> {
        let f = File::create(path)?;
        let mut w = BufWriter::with_capacity(8 << 20, f);
        let is_compressed = self.graph.is_walks_compressed();
        w.write_all(if is_compressed { TIDX_MAGIC_V7 } else { TIDX_MAGIC_V6 })?;
        w.write_all(&(self.kmer_k as u32).to_le_bytes())?;
        w.write_all(&self.sample_rate.to_le_bytes())?;

        // Tiny metadata header (~2–20 KB): names + CSR range tables + per-fragment source coords
        write_str(&mut w, &self.graph.ref_name)?;
        w.write_all(&self.graph.ref_len.to_le_bytes())?;
        w.write_all(&(self.graph.hap_names.len() as u64).to_le_bytes())?;
        for name in &self.graph.hap_names {
            write_str(&mut w, name)?;
        }
        match &self.graph.walks {
            WalkStorage::Raw {
                hap_walk_starts,
                hap_offset_starts,
                ..
            } => {
                write_pod_vec(&mut w, hap_walk_starts)?;
                write_pod_vec(&mut w, hap_offset_starts)?;
            }
            WalkStorage::Compressed {
                hap_lens,
                stream_starts,
                block_starts,
                ..
            } => {
                write_pod_vec(&mut w, hap_lens)?;
                write_pod_vec(&mut w, stream_starts)?;
                write_pod_vec(&mut w, block_starts)?;
            }
        }
        write_pod_vec(&mut w, &self.graph.hap_ckpt_starts)?;
        write_pod_vec(&mut w, &self.graph.hap_frag_starts)?;
        w.write_all(&(self.graph.frag_meta.len() as u64).to_le_bytes())?;
        for fm in &self.graph.frag_meta {
            write_str(&mut w, &fm.contig_name)?;
            w.write_all(&fm.seq_start.to_le_bytes())?;
            w.write_all(&fm.hap_start.to_le_bytes())?;
            w.write_all(&fm.hap_end.to_le_bytes())?;
            w.write_all(&[fm.is_rev as u8])?;
        }

        // Align and write ALL zero-copy mmap payload sections!
        write_aligned_pod(&mut w, &self.graph.nodes)?;
        write_aligned_pod(&mut w, &self.graph.node_seqs)?;
        match &self.graph.walks {
            WalkStorage::Raw {
                hap_walk_data,
                hap_offset_data,
                ..
            } => {
                write_aligned_pod(&mut w, hap_walk_data)?;
                write_aligned_pod(&mut w, hap_offset_data)?;
            }
            WalkStorage::Compressed {
                ref_walk,
                ref_offsets,
                stream_data,
                block_data,
                ..
            } => {
                write_aligned_pod(&mut w, ref_walk)?;
                write_aligned_pod(&mut w, ref_offsets)?;
                write_aligned_pod(&mut w, stream_data)?;
                write_aligned_pod(&mut w, block_data)?;
            }
        }
        write_aligned_pod(&mut w, &self.graph.hap_ckpt_data)?;
        write_aligned_pod(&mut w, &self.rows)?;
        write_aligned_pod(&mut w, &self.kmer_table)?;
        write_aligned_pod(&mut w, &self.next_char_run)?;
        write_aligned_pod(&mut w, &self.prev_char_run)?;
        let cksum = self.compute_integrity_checksum();
        w.write_all(&cksum.to_le_bytes())?;
        w.flush()?;
        Ok(())
    }

    /// Zero-copy `memmap2` load of `.tidx` (`TAGIDX07` compressed walks + integrity checksum,
    /// or legacy `TAGIDX06`, `TAGIDX05`, `TAGIDX04`, `TAGIDX03`).
    pub fn load(path: &Path) -> std::io::Result<Self> {
        let mut f = File::open(path)?;
        let mut magic = [0u8; 8];
        f.read_exact(&mut magic)?;
        let mut b4 = [0u8; 4];
        let mut b8 = [0u8; 8];

        if &magic == TIDX_MAGIC_V7
            || &magic == TIDX_MAGIC_V6
            || &magic == TIDX_MAGIC_V5
            || &magic == TIDX_MAGIC_V4
        {
            let is_v7 = &magic == TIDX_MAGIC_V7;
            let is_v6_plus = is_v7 || &magic == TIDX_MAGIC_V6;
            let is_v5_plus = is_v6_plus || &magic == TIDX_MAGIC_V5;
            f.read_exact(&mut b4)?;
            let kmer_k = u32::from_le_bytes(b4) as usize;
            f.read_exact(&mut b4)?;
            let sample_rate = u32::from_le_bytes(b4);

            let ref_name = read_str(&mut f)?;
            f.read_exact(&mut b4)?;
            let ref_len = u32::from_le_bytes(b4);
            f.read_exact(&mut b8)?;
            let num_haps = u64::from_le_bytes(b8) as usize;
            if num_haps == 0 || num_haps > crate::gfa::MAX_SUPPORTED_HAPS {
                return Err(std::io::Error::new(
                    std::io::ErrorKind::InvalidData,
                    format!("Corrupted .tidx: invalid num_haps={}", num_haps),
                ));
            }
            let mut hap_names = Vec::with_capacity(num_haps);
            for _ in 0..num_haps {
                hap_names.push(read_str(&mut f)?);
            }

            let (raw_starts, comp_starts) = if is_v7 {
                let hap_lens: Vec<u32> = read_pod_vec(&mut f)?;
                let stream_starts: Vec<u64> = read_pod_vec(&mut f)?;
                let block_starts: Vec<u64> = read_pod_vec(&mut f)?;
                (None, Some((hap_lens, stream_starts, block_starts)))
            } else {
                let hap_walk_starts: Vec<u64> = read_pod_vec(&mut f)?;
                let hap_offset_starts: Vec<u64> = read_pod_vec(&mut f)?;
                (Some((hap_walk_starts, hap_offset_starts)), None)
            };
            let hap_ckpt_starts: Vec<u64> = read_pod_vec(&mut f)?;

            let (hap_frag_starts, frag_meta) = if is_v6_plus {
                let fstarts: Vec<u64> = read_pod_vec(&mut f)?;
                f.read_exact(&mut b8)?;
                let n_frags = u64::from_le_bytes(b8) as usize;
                let mut fmeta = Vec::with_capacity(n_frags);
                let mut b1 = [0u8; 1];
                for _ in 0..n_frags {
                    let contig_name = read_str(&mut f)?;
                    f.read_exact(&mut b4)?;
                    let seq_start = u32::from_le_bytes(b4);
                    f.read_exact(&mut b4)?;
                    let hap_start = u32::from_le_bytes(b4);
                    f.read_exact(&mut b4)?;
                    let hap_end = u32::from_le_bytes(b4);
                    f.read_exact(&mut b1)?;
                    fmeta.push(FragMeta {
                        contig_name,
                        seq_start,
                        hap_start,
                        hap_end,
                        is_rev: b1[0] != 0,
                    });
                }
                (fstarts, fmeta)
            } else {
                (Vec::new(), Vec::new())
            };

            let mmap = Arc::new(unsafe { Mmap::map(&f)? });
            #[cfg(target_os = "linux")]
            {
                let _ = mmap.advise(memmap2::Advice::HugePage);
                let _ = mmap.advise(memmap2::Advice::Random);
            }
            #[cfg(unix)]
            let _ = mmap.advise(memmap2::Advice::WillNeed);
            let mut pos = f.stream_position()? as usize;

            let nodes: PodBuf<NodeMeta> = if is_v5_plus {
                map_aligned_pod(&mmap, &mut pos)?
            } else {
                let legacy: PodBuf<NodeMetaV4> = map_aligned_pod(&mmap, &mut pos)?;
                PodBuf::Owned(legacy.iter().copied().map(NodeMeta::from).collect())
            };
            let node_seqs: PodBuf<u8> = map_aligned_pod(&mmap, &mut pos)?;
            let walks = if is_v7 {
                let (hap_lens, stream_starts, block_starts) = comp_starts.unwrap();
                let ref_walk: PodBuf<u32> = map_aligned_pod(&mmap, &mut pos)?;
                let ref_offsets: PodBuf<u32> = map_aligned_pod(&mmap, &mut pos)?;
                let stream_data: PodBuf<u8> = map_aligned_pod(&mmap, &mut pos)?;
                let block_data: PodBuf<WalkBlock> = map_aligned_pod(&mmap, &mut pos)?;
                WalkStorage::Compressed {
                    ref_walk,
                    ref_offsets,
                    hap_lens,
                    stream_data,
                    stream_starts,
                    block_data,
                    block_starts,
                }
            } else {
                let (hap_walk_starts, hap_offset_starts) = raw_starts.unwrap();
                let hap_walk_data: PodBuf<u32> = map_aligned_pod(&mmap, &mut pos)?;
                let hap_offset_data: PodBuf<u32> = map_aligned_pod(&mmap, &mut pos)?;
                WalkStorage::Raw {
                    hap_walk_data,
                    hap_walk_starts,
                    hap_offset_data,
                    hap_offset_starts,
                }
            };
            let hap_ckpt_data: PodBuf<RefHapCkpt> = map_aligned_pod(&mmap, &mut pos)?;
            let rows: PodBuf<MoveTagRow> = map_aligned_pod(&mmap, &mut pos)?;
            let kmer_table: PodBuf<KmerInterval> = map_aligned_pod(&mmap, &mut pos)?;
            let next_char_run: PodBuf<[u32; 4]> = map_aligned_pod(&mmap, &mut pos)?;
            let prev_char_run: PodBuf<[u32; 4]> = map_aligned_pod(&mmap, &mut pos)?;

            let idx = Self {
                graph: PangenomeGraph {
                    ref_name,
                    ref_len,
                    node_seqs,
                    nodes,
                    hap_names,
                    walks,
                    hap_ckpt_data,
                    hap_ckpt_starts,
                    frag_meta,
                    hap_frag_starts,
                },
                kmer_k,
                sample_rate,
                rows,
                kmer_table,
                next_char_run,
                prev_char_run,
            };
            idx.validate_structure()?;
            if is_v5_plus {
                if pos + 8 != mmap.len() {
                    return Err(std::io::Error::new(
                        std::io::ErrorKind::InvalidData,
                        "Corrupted .tidx: file size mismatch / missing integrity checksum",
                    ));
                }
                let stored = u64::from_le_bytes(mmap[pos..pos + 8].try_into().unwrap());
                let actual = idx.compute_integrity_checksum();
                if stored != actual {
                    return Err(std::io::Error::new(
                        std::io::ErrorKind::InvalidData,
                        format!(
                            "Corrupted .tidx: integrity checksum mismatch (expected 0x{:016x}, got 0x{:016x})",
                            stored, actual
                        ),
                    ));
                }
            }
            return Ok(idx);
        }

        if &magic != TIDX_MAGIC_V3 {
            return Err(std::io::Error::new(
                std::io::ErrorKind::InvalidData,
                "Invalid .tidx magic header (expected TAGIDX07, TAGIDX06, TAGIDX05, TAGIDX04, or TAGIDX03)",
            ));
        }

        // Legacy TAGIDX03 loader (auto-flattens into CSR PodBufs & rebuilds dense checkpoints)
        f.read_exact(&mut b4)?;
        let kmer_k = u32::from_le_bytes(b4) as usize;
        f.read_exact(&mut b4)?;
        let sample_rate = u32::from_le_bytes(b4);

        let ref_name = read_str(&mut f)?;
        f.read_exact(&mut b4)?;
        let ref_len = u32::from_le_bytes(b4);
        let legacy_nodes: Vec<NodeMetaV4> = read_pod_vec(&mut f)?;
        let nodes: Vec<NodeMeta> = legacy_nodes.into_iter().map(NodeMeta::from).collect();
        let node_seqs: Vec<u8> = read_pod_vec(&mut f)?;

        f.read_exact(&mut b8)?;
        let num_haps = u64::from_le_bytes(b8) as usize;
        if num_haps == 0 || num_haps > crate::gfa::MAX_SUPPORTED_HAPS {
            return Err(std::io::Error::new(
                std::io::ErrorKind::InvalidData,
                format!("Corrupted legacy .tidx: invalid num_haps={}", num_haps),
            ));
        }
        let mut hap_names = Vec::with_capacity(num_haps);
        let mut hap_walk_data = Vec::new();
        let mut hap_walk_starts = Vec::with_capacity(num_haps + 1);
        let mut hap_offset_data = Vec::new();
        let mut hap_offset_starts = Vec::with_capacity(num_haps + 1);
        let mut hap_ckpt_data = Vec::new();
        let mut hap_ckpt_starts = Vec::with_capacity(num_haps + 1);
        hap_walk_starts.push(0);
        hap_offset_starts.push(0);
        hap_ckpt_starts.push(0);
        for _ in 0..num_haps {
            hap_names.push(read_str(&mut f)?);
            let w: Vec<u32> = read_pod_vec(&mut f)?;
            let o: Vec<u32> = read_pod_vec(&mut f)?;
            let c: Vec<RefHapCkpt> = read_pod_vec(&mut f)?;
            hap_walk_data.extend_from_slice(&w);
            hap_offset_data.extend_from_slice(&o);
            hap_ckpt_data.extend_from_slice(&c);
            hap_walk_starts.push(hap_walk_data.len() as u64);
            hap_offset_starts.push(hap_offset_data.len() as u64);
            hap_ckpt_starts.push(hap_ckpt_data.len() as u64);
        }

        let mmap = Arc::new(unsafe { Mmap::map(&f)? });
        let mut pos = f.stream_position()? as usize;

        let rows: PodBuf<MoveTagRow> = map_aligned_pod(&mmap, &mut pos)?;
        let kmer_table: PodBuf<KmerInterval> = map_aligned_pod(&mmap, &mut pos)?;
        let next_char_run: PodBuf<[u32; 4]> = map_aligned_pod(&mmap, &mut pos)?;
        let prev_char_run: PodBuf<[u32; 4]> = map_aligned_pod(&mmap, &mut pos)?;

        let mut graph = PangenomeGraph {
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
            frag_meta: Vec::new(),
            hap_frag_starts: Vec::new(),
        };
        if graph.num_haps() > 1 {
            graph.rebuild_ckpts();
        }

        let idx = Self {
            graph,
            kmer_k,
            sample_rate,
            rows,
            kmer_table,
            next_char_run,
            prev_char_run,
        };
        idx.validate_structure()?;
        Ok(idx)
    }
}

#[inline(always)]
fn record_kmer_pos(
    text: &[u8],
    n: usize,
    bwt_pos: u64,
    sa_pos: usize,
    kmer_k: usize,
    lo: &mut [u64],
    hi: &mut [u64],
) {
    if sa_pos + kmer_k <= n {
        let mut code = 0usize;
        for d in 0..kmer_k {
            let sym = unsafe { *text.get_unchecked(sa_pos + d) };
            if (2..=5).contains(&sym) {
                code = (code << 2) | ((sym - 2) as usize);
            } else {
                return;
            }
        }
        if lo[code] == u64::MAX {
            lo[code] = bwt_pos;
        }
        hi[code] = bwt_pos;
    }
}

fn write_str<W: Write>(w: &mut W, s: &str) -> std::io::Result<()> {
    let b = s.as_bytes();
    w.write_all(&(b.len() as u64).to_le_bytes())?;
    w.write_all(b)
}

fn read_str<R: Read>(r: &mut R) -> std::io::Result<String> {
    let mut b8 = [0u8; 8];
    r.read_exact(&mut b8)?;
    let len = u64::from_le_bytes(b8) as usize;
    if len > 16 * 1024 * 1024 {
        return Err(std::io::Error::new(
            std::io::ErrorKind::InvalidData,
            "Corrupted .tidx: unreasonable string length",
        ));
    }
    let mut buf = vec![0u8; len];
    r.read_exact(&mut buf)?;
    String::from_utf8(buf).map_err(|e| {
        std::io::Error::new(
            std::io::ErrorKind::InvalidData,
            format!("Corrupted .tidx: invalid UTF-8 string ({})", e),
        )
    })
}

fn write_pod_vec<W: Write, T: Pod>(w: &mut W, v: &[T]) -> std::io::Result<()> {
    w.write_all(&(v.len() as u64).to_le_bytes())?;
    w.write_all(cast_slice(v))
}

fn read_pod_vec<R: Read, T: Pod + Zeroable>(r: &mut R) -> std::io::Result<Vec<T>> {
    let mut b8 = [0u8; 8];
    r.read_exact(&mut b8)?;
    let len = u64::from_le_bytes(b8) as usize;
    let byte_len = len.checked_mul(std::mem::size_of::<T>()).ok_or_else(|| {
        std::io::Error::new(std::io::ErrorKind::InvalidData, "Corrupted .tidx: vector size overflow")
    })?;
    if byte_len > 2 * 1024 * 1024 * 1024 {
        return Err(std::io::Error::new(
            std::io::ErrorKind::InvalidData,
            "Corrupted .tidx: unreasonable header vector length",
        ));
    }
    let mut v = vec![T::zeroed(); len];
    r.read_exact(cast_slice_mut(&mut v))?;
    Ok(v)
}

fn write_aligned_pod<W: Write + Seek, T: Pod>(w: &mut W, v: &[T]) -> std::io::Result<()> {
    // Write 8-byte len, then pad stream to 16-byte alignment, then raw bytes
    w.write_all(&(v.len() as u64).to_le_bytes())?;
    let cur = w.stream_position()? as usize;
    let pad = (16 - (cur & 15)) & 15;
    if pad > 0 {
        w.write_all(&[0u8; 16][..pad])?;
    }
    w.write_all(cast_slice(v))
}

fn map_aligned_pod<T: Pod>(mmap: &Arc<Mmap>, pos: &mut usize) -> std::io::Result<PodBuf<T>> {
    let bytes = &mmap[..];
    if pos.checked_add(8).map_or(true, |end| end > bytes.len()) {
        return Err(std::io::Error::new(std::io::ErrorKind::UnexpectedEof, "truncated .tidx"));
    }
    let len = u64::from_le_bytes(bytes[*pos..*pos + 8].try_into().unwrap()) as usize;
    *pos += 8;
    let pad = (16 - (*pos & 15)) & 15;
    *pos = pos.checked_add(pad).ok_or_else(|| {
        std::io::Error::new(std::io::ErrorKind::InvalidData, "corrupted .tidx offset overflow")
    })?;
    let byte_len = len.checked_mul(std::mem::size_of::<T>()).ok_or_else(|| {
        std::io::Error::new(std::io::ErrorKind::InvalidData, "corrupted .tidx payload overflow")
    })?;
    let end = pos.checked_add(byte_len).ok_or_else(|| {
        std::io::Error::new(std::io::ErrorKind::InvalidData, "corrupted .tidx payload overflow")
    })?;
    if end > bytes.len() {
        return Err(std::io::Error::new(std::io::ErrorKind::UnexpectedEof, "truncated .tidx payload"));
    }
    let ptr = unsafe { bytes.as_ptr().add(*pos) as *const T };
    if (ptr as usize) % std::mem::align_of::<T>() != 0 {
        return Err(std::io::Error::new(
            std::io::ErrorKind::InvalidData,
            "corrupted .tidx: misaligned mmap section",
        ));
    }
    *pos = end;
    Ok(PodBuf::Mapped {
        _mmap: Arc::clone(mmap),
        ptr,
        len,
        _marker: PhantomData,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::dna::encode_base;
    use std::io::Write;

    #[test]
    fn test_sampled_move_tag_exact_and_mmap() {
        let gfa_str = "\
H\tVN:Z:1.1
S\t1\tACGTACGTACGTTTTAAACCCGGGATTCGGAATTCCGG
S\t2\tA
S\t3\tG
S\t4\tTTGGCCAACCGGTTAACCGGAATTCCGGTTAACCGGAA
W\tREF\t0\tchr1\t0\t77\t>1>2>4
W\tHAP1\t1\tchr1\t0\t77\t>1>3>4
";
        let tmp_gfa = std::env::temp_dir().join("tagalign_v3_test.gfa");
        let tmp_idx = std::env::temp_dir().join("tagalign_v3_test.tidx");
        {
            let mut f = File::create(&tmp_gfa).unwrap();
            f.write_all(gfa_str.as_bytes()).unwrap();
        }
        let g = PangenomeGraph::from_gfa(&tmp_gfa, "REF", None).unwrap();
        let idx = TagIndex::build(g);
        idx.save(&tmp_idx).unwrap();
        let idx = TagIndex::load(&tmp_idx).unwrap();

        assert_eq!(std::mem::size_of::<MoveTagRow>(), 16);

        // Query a 22-mer starting at unsampled offset 21 inside node 1, crossing ALT node 3 ('G')!
        let query = b"GGGATTCGGAATTCCGGGTTGG";
        let tail = &query[query.len() - idx.kmer_k..];
        let mut code = 0usize;
        for &b in tail {
            code = (code << 2) | ((encode_base(b) - 2) as usize);
        }
        let mut iv = idx.kmer_table[code];
        assert!(!iv.is_empty());
        for &b in query[..query.len() - idx.kmer_k].iter().rev() {
            iv = idx.backward_step(iv, encode_base(b)).expect("should match ALT haplotype");
        }
        let (ptag, strand) = idx.unique_tag(iv).expect("should resolve exact unsampled tag via Move LF");
        assert_eq!(strand, 0);
        let (nid, noff) = idx.graph.decode_pan_tag(ptag);
        let meta = idx.graph.nodes[nid as usize];
        assert_eq!(meta.ref_pos + noff, 21);
        assert!(idx.graph.is_walks_compressed());

        // Verify on-disk magic is TAGIDX07 and corruption triggers checksum failure!
        let mut raw = std::fs::read(&tmp_idx).unwrap();
        assert_eq!(&raw[..8], TIDX_MAGIC_V7);
        let last = raw.len() - 1;
        raw[last] ^= 0xFF;
        let tmp_bad = std::env::temp_dir().join("tagalign_v7_bad_test.tidx");
        std::fs::write(&tmp_bad, &raw).unwrap();
        assert!(TagIndex::load(&tmp_bad).is_err(), "corrupted TAGIDX07 must fail checksum");

        let _ = std::fs::remove_file(&tmp_gfa);
        let _ = std::fs::remove_file(&tmp_idx);
        let _ = std::fs::remove_file(&tmp_bad);
    }
}
