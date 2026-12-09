# `tagalign` — Architecture & Systems Specification (Gate 3)

## 1. Empirical Baseline (Gate 2 Results — Tier 1 MHC LOO)

Dataset: Strict Leave-One-Out Human MHC (`HG002` fully stripped from graph; 6,669 simulated PacBio HiFi reads, 99.94 Mbp total, 15 kb mean length, 0.2% homopolymer-biased error rate, 2 threads).

| Tool | Map Time | Throughput | Per-Core Speed | Peak RAM | Index Size | Acc@50bp | Acc@250bp | Ov50% | MAPQ=60 FP% | Clipped% |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `minimap2` (`-x map-hifi`, GRCh38) | 37.92 s | 2.64 Mbp/s | 1.50 Mbp/cpu-s | 1,120 MB | 10.28 MB | 96.57% | 97.32% | 97.36% | 1.883% | 2.03% |
| `vg giraffe` (`-b hifi`, v1.79.0) | 80.33 s | 1.24 Mbp/s | **0.63 Mbp/cpu-s** | **1,965 MB** | 34.38 MB | **97.35%** | **97.81%** | **97.90%** | **1.434%** | **1.71%** |
| **`tagalign` MVP Target** | **< 4.0 s** | **> 25 Mbp/s** | **> 15 Mbp/cpu-s** | **< 250 MB** | **< 80 MB** | **>= 97.8%** | **>= 98.2%** | **>= 98.3%** | **< 0.6%** | **< 1.4%** |

**Key takeaway from error diagnostics:**
- `vg giraffe` cuts placement errors by ~23% over linear `minimap2` even with 8 haplotypes, proving pangenome value.
- Remaining errors cluster almost entirely in the **HLA-DRB structural-variant hotspot (`chr6:3.97–4.06 Mb`)**, where HG002 carries large non-reference haplotype sequence and `vg giraffe` either over-clips or emits MAPQ=60 on partial/shifted placements.
- `vg giraffe` spends **~12 ms/read** and **1.97 GB RAM** on just 5 Mb due to snarl-tree `.dist` lookups, minimizer explosion, and graph-based DP extension.

---

## 2. Core Algorithmic Breakthroughs

`tagalign` eliminates the variation graph entirely at query time via **four co-designed innovations**:

### 2.1 Fused Move-TAG Index (Zero Graph Traversal, Zero Bitvector Rank)
Given a GFA pangenome with $H$ haplotype walks over graph nodes $V$:
1. **Topological Pangenome Tagging:**
   - Assign every graph node $v \in V$ a canonical topological reference projection:
     `NodeMeta { ref_pos: u32, len: u32, flags: u8 }` (where `ref_pos` is the exact linear reference position for reference nodes, or the nearest flanking reference anchor for non-reference bubble nodes).
   - Concatenate all $H$ haplotype sequences (forward + reverse complement, separated by `$`) into text $T$ of length $N$, and assign each text position $i$ a compact **pangenome tag** `Tag(i) = (node_id, node_offset, strand)` (packed into `u64`).
2. **BWT + Run-Length Fused Move-TAG Table:**
   - Build the suffix array / RLBWT of $T$ (using linear-time SA-IS for MVP/chrom-scale; replaceable by recursive PFP / `grlBWT` for full 466-haplotype WGS).
   - Form runs where **both** the BWT character `BWT[p]` **and** the pangenome tag `Tag[SA[p]]` are constant (splitting any run longer than `u16::MAX` so offsets stay 16-bit).
   - Store a single flat, cache-aligned Move Table `Vec<MoveTagRow>` (**16 bytes/row = 4 rows per 64-byte cache line**):

```rust
#[repr(C, align(16))]
pub struct MoveTagRow {
    pub bwt_start: u64,   // (or delta-encoded / 40-bit packed) start BWT position
    pub dest_run: u32,    // run index of LF(bwt_start) — O(1) LF step!
    pub dest_off: u16,    // offset inside dest_run
    pub run_len: u16,     // length of this run (<= 65535)
    pub ch_flags: u8,     // 2-bit DNA char (A,C,G,T,N,$) + boundary flags
    pub tag_id: u32,      // index into deduplicated Tag table (node_id, offset, strand)
}
```
*(In compact 16-byte layout: `dest_run: u32`, `tag_id: u32`, `dest_off: u16`, `run_len: u16`, `ch: u8`, `pad/flags: u8`, `aux: u16` — BWT interval start is tracked implicitly by `(run_idx, offset_in_run)` during LF traversal!)*

- **Why this beats prior Move / TAG-array designs:**
  - Prior TAG-array papers (2025/2026) perform r-index LF steps (wavelet trees + bitvectors) *plus* two separate bitvector rank queries to retrieve tags.
  - Because `MoveTagRow` fuses LF-mapping and `tag_id` in **one flat 16-byte entry**, every backward step is **1 array lookup** (zero bitvectors, zero rank/select!), and retrieving the distinct pangenome tags of any interval `[lo_run..=hi_run]` is simply scanning a contiguous slice of `tag_id`s!
- **2-bit Packed Haplotype Sequence Store:**
  - Store the unique graph node sequences in a tiny 2-bit packed array (~1.5 MB for MHC, ~1.2 GB for full human HPRC2) + a compact haplotype-walk array so we can fetch any local reference/haplotype window at memory bandwidth speeds (~20 GB/s) for exact extension and DP.

---

### 2.2 Leapfrog Stride Seeding + Batched Software Prefetching (10–30× Fewer Index Lookups)
Standard FM-index / Move mappers step backward through every base of a 15,000 bp read (15,000 dependent random DRAM accesses).

`tagalign` exploits PacBio HiFi's ~99.8% accuracy (mean exact match between errors ≈ 500 bp):
1. **Pass 1 — Coarse Stride Probes:**
   - Place probes every $S = 250$ bp along the read (~60 probes for a 15 kb read).
   - Execute **8–16 probes concurrently in lockstep** using `core::arch::x86_64::_mm_prefetch` to hide DRAM latency (keeping ~12 cache misses in flight simultaneously).
   - At each probe, walk backward through the Move-TAG table until EITHER:
     - The BWT interval collapses to **1 unique `tag_id`** (exact unique pangenome anchor! Typically reached in 20–28 steps), OR
     - Walk length reaches `L_max = 45` (collect up to $K = 8$ distinct tags if low-multiplicity; mark repetitive if $> K$).
   - **Cost:** $60 \times 25 \approx 1{,}500$ LF steps per 15 kb read (10× fewer than per-base scanning) × 10× MLP latency hiding ≈ **~10–25 µs per 15 kb read**!
2. **Pass 2 — Adaptive Gap Densification (Zero Accuracy Compromise):**
   - After initial chaining, any uncovered read gap $> 600$ bp (e.g., around a sequencing error cluster, repeat boundary, or SV breakpoint) automatically triggers dense local probing ($S = 50$ bp, longer walk $L_{\max} = 80$) *only inside that gap*.

---

### 2.3 Direct-Coordinate SV-Aware Chaining
Every anchor returned by the Move-TAG table carries:
- `q_pos`: read coordinate
- `pan_pos`: monotonic topological pangenome coordinate (`ref_pos` + bubble offset)
- `hap_id`: representative haplotype carrying this node/path
- `strand`: `+` or `-`
- `uniqueness`: number of distinct tags in the BWT interval (`1` = unique anchor)

Chaining runs in **pure 1D integer space** (no `.dist` snarl tree!):
1. Group anchors by strand and sort by `(pan_pos, q_pos)`.
2. Run a fast **banded sparse DP chainer** (window $W = 64$ predecessors, affine gap + small SV jump bonus, down-weighting repetitive anchors by $1 / \text{multiplicity}$).
3. Detect **split/SV chains** (non-collinear jumps, large insertions inside non-reference pangenome bubbles, or inversions) so complex MHC/HLA-DRB haplotypes chain cleanly instead of truncating.
4. Keep the **top 2 non-overlapping chains** (best score $S_1$, second-best score $S_2$) for exact MAPQ calibration.

---

### 2.4 Anchor-Bridged Exact Extension + Wavefront (`WFA2` / Banded Myers)
This kills the `ksw2` / graph-`dozeu` bottleneck:
1. **Reconstruct Target Haplotype Window:**
   - Using the winning chain's representative haplotype(s) (or bubble-stitched walk through the shared nodes), materialize the target DNA slice into a thread-local stack/scratch buffer (~16–32 KB, fits entirely in **L1 cache**!).
2. **64-bit Exact Anchor Expansion (Skips ~95–98% of DP):**
   - For every chained anchor, expand left and right using **64-bit word XOR + `trailing_zeros()`** (8–32 bases per CPU cycle!) directly on the L1-resident read and haplotype slices.
   - Merge overlapping expanded blocks. On a 99.8% accurate HiFi read, this immediately resolves ~95–98% of all bases as exact `=` matches!
3. **Micro-Gap Exact Alignment (WFA / Diagonal-Transition DP):**
   - Only the remaining tiny unaligned gaps between exact blocks (typically 1–50 bp around SNVs/homopolymer indels, or occasional larger SV bubbles) are aligned using an exact **Wavefront Alignment (WFA) / bit-parallel banded edit-distance** kernel.
   - Outputs exact CIGAR (`=`, `X`, `I`, `D`) + edit distance + alignment score!
4. **Coordinate Projection & Calibrated MAPQ:**
   - Project the haplotype alignment start/end onto the linear reference path (`ref_start`, `ref_end`) via the precomputed node-to-reference table (with exact handling of non-reference insertions!).
   - Compute calibrated MAPQ from $(S_1 - S_2)$, anchor uniqueness, and alignment identity so ambiguous repetitive mappings never get falsely stamped `MAPQ=60`.

---

## 3. MVP Engineering Plan (Gate 4 Preview)

Clean modular Rust crate under `/home/antigravity/tagalign/src/`:
- `gfa.rs` — Fast zero-copy GFA parser (nodes, walks, reference projection table)
- `sais.rs` / `index.rs` — Suffix array + Fused Move-TAG table construction + binary mmap serialization (`.tidx`)
- `seed.rs` — Leapfrog stride seeder with software-prefetched batched LF-walk + adaptive gap densification
- `chain.rs` — Direct-coordinate SV-aware sparse DP chainer + secondary chain tracking
- `extend.rs` — 64-bit exact anchor expander + Wavefront (WFA) micro-gap aligner + CIGAR builder + MAPQ model
- `main.rs` — CLI (`tagalign index` and `tagalign align` outputting PAF/SAM, multi-threaded via `rayon`)

### Staged Verification Targets
1. **Milestone 4A (Correctness First):** Exact unit tests proving LF-mapping, TAG lookup, and exact/WFA extension match brute-force ground truth 100%.
2. **Milestone 4B (Tier 1 MHC Showdown):** Beat `vg giraffe -b hifi` (0.63 Mbp/cpu-s, 97.35% Acc50, 1.43% MQ60 FP) AND beat linear `minimap2` (1.50 Mbp/cpu-s) on the exact same 6,669 LOO HiFi reads!
3. **Milestone 5 (Speed Tuning):** Profile with CPU timers/perf, optimize cache lines, AVX2/SIMD, and zero-allocation hot loops to push past **25–50+ Mbp/cpu-s**.
4. **Milestone 6 (Tier 2 chr20 — 90 haplotypes + Full WGS):** Scale indexing & alignment to chromosome/genome scale and benchmark against GIAB HG002 v5.0q.
