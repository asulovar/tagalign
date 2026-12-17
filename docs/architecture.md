# TagAlign v1.0 Architecture Specification (Historical)

> **Historical note:** This document records the original v1.0 design. For the current v2.1.2 / v2.2.0-dev architecture (Top-6 exact-key WGS router, `TAGIDX06` fragment-boundary-safe index format, decoy-sink routing, and two-piece affine extension), see [`docs/manuscript.md`](manuscript.md) and [`README.md`](../README.md).

## Overview

`tagalign` is a CPU-first Rust aligner for PacBio HiFi long reads against compressed human pangenomes (HPRC Minigraph–Cactus GFA v1.1). Rather than traversing variation graph edges during seeding and chaining, `tagalign` encodes canonicalized multi-haplotype walks into a zero-copy `mmap`-backed **Sampled Move-TAG** index built via exact Prefix-Free Parsing (PFP).

---

## Core Pipeline Stages

### 1. GFA Parsing & Orientation Canonicalization (`src/gfa.rs`)
- Parses GFA `S`, `P`, and `W` lines, grouping multi-contig assembly walks into logical haplotypes (`sample#hap_idx`).
- Supports up to **512 logical haplotypes** per index via a 512-bit (`[u64; 8]`) per-node membership bitmask (`MAX_SUPPORTED_HAPS = 512`, covering HPRC Release 2's 464 haplotypes); fails cleanly if exceeded.
- **Orientation Canonicalization** (enabled by default; toggleable via `--no-canonicalize`): reverses contigs whose majority of reference steps traverse `GRCh38` in reverse orientation, then reverse-complements non-reference bubble nodes predominantly traversed in reverse. On 88-haplotype HPRC `chr20`, this reduces Move-TAG rows by 45.3% (`103.88M` → `56.82M`) and PFP dictionary size by 38.8% (`331.39` → `202.86 MB`).
- Assigns monotonic topological `ref_pos` coordinates to all nodes and flattens node sequences, metadata, haplotype walks, cumulative offsets, and sparse `ref_pos → hap_pos` checkpoints into compressed-sparse-row (CSR) `PodBuf<T>` arrays.

### 2. Exact Prefix-Free Parsing & Sampled Move-TAG Index (`src/pfp.rs`, `src/sais.rs`, `src/index.rs`)
- Uses exact linear-time SA-IS (`src/sais.rs`) for small loci (`<= 60 Mbp` total haplotype sequence) and exact Prefix-Free Parsing (`src/pfp.rs`, rolling hash `w = 10`, modulus `p = 100`) for chromosome-scale pangenomes.
- Streams run-length BWT intervals directly into 16-byte `#[repr(C)]` `MoveTagRow` entries (4 rows per 64-byte L1 cache line), splitting runs at `MAX_RUN_LEN = 65,535` and at sampled tag changes (`TAG_SAMPLE_RATE = 16`, node-boundary-safe `local_off % 16 == 0`).
- **Acrocentric Poly-`N` Guard (`src/pfp.rs`):** Checks suffix-length equality before full phrase `memcmp` when `u16` LCP saturates at `65,535`, preventing quadratic blowup across multi-megabase acrocentric poly-`N` tracts (`chr13/14/15/21/22`).
- **Direct $k$-mer Prefix Jump Table:** Precomputes exact BWT intervals for all `4^k` DNA $k$-mers (`k = 11` for graphs $\ge 20\text{ Mbp}$, `50.33 MB`; `k = 10` for smaller loci) plus 64-run `next_char_run`/`prev_char_run` checkpoints.
- **Zero-Copy `TAGIDX05` Binary Format:** Aligns all 9 major graph and index arrays to 16-byte boundaries for `memmap2` zero-copy loading, appends a 64-bit FNV-1a structural/boundary integrity trailer, and validates all bounds and section counts on load (with backwards-compatible loading of `TAGIDX04`/`TAGIDX03`).

### 3. Multi-Chromosome WGS Router (`src/wgs.rs`)
- `tagalign build-wgs` scans per-chromosome `.tidx` shards and extracts canonical 19-mer minimizers (`window_w = 61` default) into a flat `mmap`-backed open-addressed `u64` hash table (`TAGRTR01`).
- Each 64-bit slot packs the **exact 38-bit canonical 19-mer** and a **26-bit chromosome presence bitmask** (zero hash-key collisions, up to 26 chromosomes).
- `tagalign align-wgs` votes across a read's minimizers to select the top chromosome shard, disambiguating up to the top 2 candidate chromosomes when secondary votes are competitive or alignment quality is low.

### 4. Leapfrog Strided Seeding & Haplotype-Voting Sparse Chaining (`src/seed.rs`, `src/chain.rs`)
- Probes reads at `stride = 300 bp` (with adaptive gap densification) in **16-way interleaved batches** issuing x86-64 `_mm_prefetch` hints on `kmer_table` and `rows[dest_run]`.
- Chains resolved `(q_pos, pan_tag, ref_pos)` anchors in direct topological coordinates via SV-aware sparse DP (`MAX_LOOKBACK = 64`, `MAX_DIST_Q = 25 kb`, `MAX_DIST_R = 120 kb`, `dd <= 60 kb`).
- Tallies allele-specificity-weighted votes across the 512-bit node haplotype bitmasks to select up to 6 closest indexed haplotypes per chain, with coverage-triggered Top-2 paralog disambiguation.

### 5. Two-Piece Convex Banded Gotoh DP, Giant-SV Split & Exact `GRCh38` Surjection (`src/extend.rs`)
- Reconstructs local haplotype sequence directly from the `mmap`-backed CSR walk and aligns inter-anchor gaps with zero-allocation **two-piece convex banded affine-gap Gotoh DP** (`+2/-8`, $O_1 = 12, E_1 = 4$, $O_2 = 52, E_2 = 2$; toggleable to 1-piece via `--single-piece-gap`) using thread-local `ExtendScratch` buffers and 64-bit XOR exact prefix/suffix peeling (suffix-first for canonical left-alignment).
- Resolves `>2 kb` gaps via single-breakpoint `split_align_giant_sv`, and extends read ends via Z-drop semi-global banded Gotoh DP (`+2/-4/-6/-1`).
- **Exact Linear `GRCh38` Surjection (`surject_to_ref`) + Canonical Polish (`polish_ref_ops`, toggleable via `--no-polish`):** Projects reference segments in $O(1)$, aligns haplotype bubbles (`<= 250 kb`) directly to spanned `GRCh38` intervals, coalesces dirty repeat edit clusters, and left-aligns all `I`/`D` operations across preceding exact matches (`=`).
- Emits standard `GRCh38` `SAM` (one primary alignment per read, flag `4` for unmapped reads, `=/X/I/D/S` CIGAR, `NM:i:`, `ph:Z:`, `hn:i:`) or `PAF`.
