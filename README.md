# TagAlign

**Graphless Compressed Pangenome Alignment of PacBio HiFi Long Reads at Linear-Reference Speed**

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Language: Rust](https://img.shields.io/badge/Rust-2024%20Edition-orange.svg)](Cargo.toml)

`tagalign` is a CPU-first Rust aligner that eliminates explicit variation-graph traversal during pangenome seeding and chaining. By compressing canonicalized HPRC pangenome haplotypes into a zero-copy `mmap`-backed **Sampled Move-TAG index** built via exact Prefix-Free Parsing (PFP), `tagalign` aligns PacBio HiFi reads against **88 human haplotypes 31–38× faster than `vg giraffe -b hifi`** and **13–16.5× faster than `minimap2 -x map-hifi`** while using **58% less RAM than `vg giraffe`**, loading its index in **0.3 ms**, and ranking **#1 on NIST GIAB `v5.0q` (T2T-Q100) structural variants** and **#1 on GIAB v4.2.1 euchromatic SNPs**.

---

## Key Algorithmic Innovations

1. **HPRC Contig & Node Orientation Canonicalization (`src/gfa.rs`):** Aligns reverse-assembled HPRC contigs and non-reference bubble nodes to the `GRCh38` forward frame prior to indexing, cutting Move-TAG runs by **45%**, PFP dictionary size by **39%**, build peak RAM by **40%**, and disk footprint by **28%** (`94.7 bp/run` mean BWT run length across 88 `chr20` haplotypes).
2. **Exact Prefix-Free Parsing (PFP) with Bulk Emission & Acrocentric Poly-`N` Guard (`src/pfp.rs`):** Streams compressed BWT runs directly into the Move-TAG table with `0 / 3,036` unit diffs and `0 / 6,669` alignment diffs vs exact SA-IS, plus an $O(1)$ guard for multi-megabase acrocentric poly-`N` tracts (`chr13/14/15/21/22`).
3. **16-Byte Cache-Aligned Sampled Move-TAG + Zero-Copy `TAGIDX04`/`TAGIDX05` `mmap` (`src/index.rs`, `src/wgs.rs`):** Fits 4 Move-TAG rows per 64-byte L1 cache line paired with an $11$-mer direct prefix jump table and flattened CSR haplotype walks (`0.3–0.4 ms` index load). Multi-chromosome WGS (`TAGIDX05`) uses a zero-copy collision-free 38-bit canonical 19-mer minimizer router (`TAGRTR01`, 1 `u64`/slot, up to 26 chromosomes).
4. **16-Way Prefetched Leapfrog Seeding & Haplotype-Voting Chaining (`src/seed.rs`, `src/chain.rs`):** Interleaves 16 concurrent Move-TAG probes with `_mm_prefetch`, chains in direct topological coordinates, votes closest indexed haplotypes via `u128` node bitmasks, and performs coverage-triggered Top-2 paralog disambiguation.
5. **Two-Piece Convex Banded Gotoh DP, Giant-SV Split & Exact `GRCh38` Surjection (`src/extend.rs`):** Zero-allocation two-piece convex affine Gotoh (`+2/-8`, $O_1=12, E_1=4$, $O_2=52, E_2=2$), `<15 µs` giant (`>2 kb`) SV split alignment, Z-drop semi-global tails, and exact graph-guided `GRCh38` surjection with canonical repeat left-alignment (`0` base-by-base audit errors across `37,882` reads / `547.8 Mbp`). Emits standard `SAM`/`BAM` with pangenome provenance tags (`ph:Z:` haplotype name, `hn:i:` haplotype edit distance).

---

## Headline Benchmarks (2 CPU Threads, Strict Leave-One-Out)

### Real Clinical-Depth NIST GIAB `HG002` PacBio Sequel II HiFi (`chr20:15M–27M`, `24,637` reads, `349.34 Mbp`, `29.1×`, 88 HPRC haps, 0 `HG002` walks)

| Aligner | Indexed Haps | Wall Time (2t) | Speedup vs Giraffe | Peak RAM | GIAB v4.2.1 Euchrom. SNP F1 | GIAB v4.2.1 All SNP F1 | GIAB v4.2.1 Indel F1 | GIAB `v5.0q` T2T SV F1 (`>=50 bp`) |
| :--- | :---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `vg giraffe -b hifi` (v1.79.0) | 88 | 931.42 s | 1.0× | 2,901 MB | 99.771% | 98.894% | 92.319% | 72.38% *(17 FP)* |
| `minimap2 -x map-hifi` (v2.26) | 1 | 406.56 s | 2.3× | 2,018 MB | 99.837% | **99.150%** | **93.633%** | 78.82% *(6 FP)* |
| **`tagalign` v1.0** | **88** | **24.70 s** *(30.44 s cold)* | **37.7×** *(30.6× cold)* | **1,218 MB** | **99.864%** | 99.120% | 93.232% | **79.21%** *(5 FP)* |

### Controlled Leave-One-Out (MHC & Full `chr20`)

| Benchmark (`~100 Mbp` HiFi, 2t) | Aligner | Wall Time | Peak RAM | Acc@250bp | MAPQ=60 FP% ↓ |
| :--- | :--- | ---: | ---: | ---: | ---: |
| **Tier 1: MHC** (`4.8 Mb`, 8 haps, held-out `HG002`) | `vg giraffe -b hifi` | 80.33 s | 1,965 MB | 97.81% | 1.434% |
| | `minimap2 -x map-hifi` | 37.92 s | 1,120 MB | 97.32% | 1.883% |
| | **`tagalign` v1.0** | **11.39 s** *(7.1×)* | **136 MB** | **99.06%** | **0.519%** |
| **Tier 2: Full `chr20`** (`64.4 Mb`, 88 haps, held-out `HG00438`) | `vg giraffe -b hifi` | 75.31 s | 2,531 MB | **98.39%** | 0.134% |
| | `minimap2 -x map-hifi` | 53.65 s | **1,224 MB** | 98.25% | 0.382% |
| | **`tagalign` v1.0** | **7.16 s** *(10.5×)* | 1,351 MB | 98.31% | **0.110%** |

### Multi-Chromosome Whole-Genome Scaling (`TAGIDX05` on HPRC `chr20 + chr21 + chr22`)

- **Sublinear Haplotype Scaling (HPRC `chr21`, `H = 1 → 90`):** Expanding `68.3×` in raw haplotype sequence (`46.7 Mbp → 3,188.1 Mbp`) grows Move-TAG rows by only **`1.95×`** (`26.53M → 51.64M`) and disk size by **`2.82×`** (`570 MB → 1.60 GB`), while mean BWT run length jumps **`35.1×`** (`1.76 → 61.74 bp/run`).
- **3-Chromosome `TAGIDX05` WGS Validation (`chr20 + chr21 + chr22`, `161.97 Mb` ref, `147.4M` Move-TAG rows, 88–90 haps):**
  - `build-wgs` router (`TAGRTR01`, `134.2 MB`, `3.65M` collision-free canonical 19-mer minimizers): **`4.92 s`** (`543 MB` peak RAM).
  - Zero-copy `mmap` load of all 3 chromosome shards + router: **`1.0 ms`**.
  - Alignment of `9,000` shuffled real GIAB `HG002` HiFi reads (`127.42 Mbp`, 0 `HG002` walks): **`100.00%` (`9,000/9,000`) chromosome routing accuracy**, **`99.944%` (`8,995/9,000`) exact coordinate accuracy (`<=500 bp`)**, **`10.91 s` warm / `16.02 s` cold** on 2 threads (`11.68 Mbp/s` warm, **`1.96×` parallel speedup** over 1t `21.38 s`), **`2.83 GB` peak RSS**.
  - **Projected 30× Human WGS (`90 Gbp`) on 32 vCPUs** (at 85% parallel efficiency): **`9.4 min` warm (`13.9 min` cold)** vs `2.1 hr` (`minimap2`) and `4.8 hr` (`vg giraffe`).

---

## Installation

Requires Rust (`cargo`, 2024 edition / `rustc >= 1.85`):

```bash
git clone <repository-url> tagalign
cd tagalign
cargo test --release
cargo build --release
# Binary is at ./target/release/tagalign
```

---

## Quick Start & CLI Reference

```text
tagalign v1.0.0 — Graphless Compressed Pangenome Aligner

Usage:
  tagalign index     --gfa <in.gfa> --out <out.tidx> [--ref-prefix GRCh38] [--max-haps N] [--pfp|--sais]
  tagalign align     --index <in.tidx> --reads <in.fastq> [-t <threads>] [--stride 300] [--format paf|sam] [--ref-name NAME]
  tagalign upgrade   --in <old.tidx> --out <new_v4.tidx>
  tagalign build-wgs --manifest <chroms.tsv> --out <genome.wgs> [--window 61]
  tagalign align-wgs --wgs <genome.wgs> --reads <in.fastq> [-t <threads>] [--stride 300] [--format paf|sam]
```

### Single-Chromosome Indexing & Alignment
```bash
# 1. Build a zero-copy TAGIDX04 pangenome index directly from an HPRC GFA
./target/release/tagalign index \
  --gfa chr20.gfa \
  --out chr20_h88.tidx \
  --ref-prefix GRCh38 \
  --pfp

# 2. Align PacBio HiFi reads and stream directly into a sorted GRCh38 BAM
./target/release/tagalign align \
  --index chr20_h88.tidx \
  --reads hg002_hifi.fastq \
  --format sam --ref-name chr20 -t 16 \
  | samtools sort -@ 16 -o hg002.chr20.bam -
```

### Multi-Chromosome Whole-Genome (`TAGIDX05`) Indexing & Alignment
```bash
# 1. Prepare a two-column TSV manifest: <chrom_name>\t<path/to/chrom.tidx>
printf "chr20\tchr20.tidx\nchr21\tchr21.tidx\nchr22\tchr22.tidx\n" > chroms.tsv

# 2. Build the zero-copy collision-free 19-mer minimizer router (TAGRTR01 + TAGIDX05)
./target/release/tagalign build-wgs \
  --manifest chroms.tsv \
  --out hprc_wgs.wgs \
  --window 61

# 3. Align mixed whole-genome HiFi reads with automatic Top-2 cross-chromosome paralog disambiguation
./target/release/tagalign align-wgs \
  --wgs hprc_wgs.wgs \
  --reads hg002_wgs_hifi.fastq \
  --format sam -t 32 \
  | samtools sort -@ 32 -o hg002.wgs.bam -
```

### One-Command Full 24-Chromosome 30× Human WGS Cloud Run
On any 32+ vCPU Linux CPU instance (128 GB RAM, 250 GB NVMe, e.g., AWS `c7i.8xlarge` / GCP `c3-standard-44`, **no GPU required**):
```bash
bash scripts/run_full_wgs_cloud.sh /mnt/nvme/tagalign_wgs 32
```

---

## Repository Structure

- `src/` — Pure Rust implementation:
  - `gfa.rs` — HPRC GFA v1.1 parser, contig & bubble orientation canonicalizer, flattened CSR graph
  - `pfp.rs` / `sais.rs` — Exact Prefix-Free Parsing with locus-unique bulk emission & acrocentric poly-`N` guard; SA-IS engine
  - `index.rs` — 16-byte `MoveTagRow`, $k$-mer prefix jump table, zero-copy `TAGIDX04` `mmap` format
  - `wgs.rs` — Multi-chromosome `TAGIDX05` / `TAGRTR01` collision-free minimizer router & cross-chrom disambiguation
  - `seed.rs` / `chain.rs` — 16-way prefetched leapfrog seeding & `u128` haplotype-voting SV-aware sparse chainer
  - `extend.rs` — Zero-alloc 2-piece convex banded Gotoh DP, giant-SV split alignment, exact `GRCh38` surjection & canonical polish
- `bench/` — Reproducible leave-one-out HiFi simulator (`simulate_hifi.py`), alignment evaluator (`eval_alignments.py`), and GIAB v4.2.1 evaluation harness (`eval_giab_chr20.py`)
- `scripts/` — Publication figure generator (`make_figures.py`) and 24-chromosome cloud WGS bootstrap (`run_full_wgs_cloud.sh`)
- `docs/` — Complete manuscript draft (`docs/manuscript.md`), architecture notes (`docs/architecture.md`), and all 5 publication figures (`docs/figures/fig1..5.{png,svg}`)

---

## Reproducing Manuscript Figures

```bash
python3 scripts/make_figures.py
# Regenerates 300-DPI PNG and vector SVG figures in docs/figures/
```

---

## License

MIT License — see [LICENSE](LICENSE).
