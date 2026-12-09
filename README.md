# TagAlign

**Fast, Graphless Pangenome Alignment of PacBio HiFi Reads with a Sampled Move-TAG Index**

[![CI](https://img.shields.io/badge/CI-GitHub%20Actions-blue.svg)](.github/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Language: Rust](https://img.shields.io/badge/Rust-2024%20Edition-orange.svg)](Cargo.toml)

`tagalign` is a CPU-first Rust aligner for **PacBio HiFi (`Q30+`) long reads** against HPRC pangenome variation graphs (GFA v1.1). Building on Move structures (Nishimoto & Tabei; Movi), Prefix-Free Parsing (Boucher et al.), and pangenome tag arrays (Eskandar, Paten & Sirén), `tagalign` fuses each BWT LF-step and sampled pangenome locus tag into a 16-byte cache-aligned row (`TAGIDX05`), eliminating graph traversal during seeding and chaining and emitting standard **`GRCh38` SAM/BAM** output compatible with `samtools`, `bcftools`, `DeepVariant`, and `Sniffles2`.

---

## Highlights & Honest Scope

- **Zero graph traversal during seeding & chaining:** 16-byte `MoveTagRow` (4 rows/cache line), 16-way prefetched leapfrog seeding (x86-64 `_mm_prefetch`; portable fallback on other CPUs), and 512-bit (`[u64; 8]`) haplotype-voting sparse chaining (supporting up to **512 haplotypes** per shard, covering HPRC Release 2's 464 haplotypes).
- **Pre-indexing orientation canonicalization (`--no-canonicalize` to ablate):** Aligns reverse-assembled HPRC contigs and predominantly reversed bubble nodes to the `GRCh38` forward frame, reducing 88-hap `chr20` Move-TAG rows by **45.3%**, disk index size by **28.4%** (`2.69 → 1.93 GB`), and build RAM by **39.6%** (`6.97 → 4.21 GiB`).
- **Two-piece convex banded Gotoh DP & exact `GRCh38` surjection:** Zero-alloc two-piece convex Gotoh (`+2/-8`, $O_1=12, E_1=4$, $O_2=52, E_2=2$; `--single-piece-gap` to ablate), giant-SV split alignment, canonical left-alignment polish (`--no-polish` to ablate), native plain and `.fastq.gz` input, SAM flag `4` emission for unmapped reads, and 64-bit FNV-1a `.tidx` integrity checksum validation.
- **Current scope & limitations:** HiFi-only; emits **one primary alignment per read** (no secondary/supplementary split records yet); no `MD` or read-group (`RG`) tags yet; multi-chromosome routing (`align-wgs`) evaluates up to the top 2 candidate chromosomes; evaluated empirically up to 3 HPRC v1.1 chromosomes (`chr20–22`, `4.88 GB` total index; a full 24-chromosome human index scales linearly to `~93 GB` and has not yet been built or benchmarked end-to-end).

---

## Verified Benchmark Summary (`2` CPU Threads, All Raw Logs in [`benchmarks/`](benchmarks/))

### Real NIST GIAB `HG002` PacBio Sequel II HiFi (`chr20:15M–27M`, `24,637` reads, `349.34 Mbp`, `29.1×` local depth, 88-hap `chr20`)

| Aligner | Haps | End-to-End Time (2t) | Peak RAM | GIAB v4.2.1 SNPs (`15–27M`) TP / FP / FN (F1) | GIAB v4.2.1 Indels (`15–27M`) TP / FP / FN (F1) | GIAB `v5.0q` SVs (`>=50 bp`, default Truvari) |
| :--- | :---: | ---: | ---: | :---: | :---: | :---: |
| `vg giraffe -b hifi` (v1.79.0) | 88 | 931.42 s | 2,901 MB | 14,532 / 62 / 263 (98.89%) | 1,959 / 130 / 196 (92.32%) | 76 TP / 17 FP (72.38%) |
| `minimap2 -x map-hifi` (v2.26) | 1 | 406.56 s | 2,018 MB | 14,749 / 207 / 46 (99.15%) | 2,044 / 167 / 111 (93.63%) | 80 TP / 6 FP (78.82%) |
| **`tagalign` v1.0** | **88** | **30.44 s cold / 24.70 s warm** | **1,218 MB** | 14,701 / 167 / 94 (99.12%) | 2,032 / 172 / 123 (93.23%) | **80 TP / 5 FP (79.21%)** |

### Path-Removed Leave-One-Out (All Tools Writing Full SAM, `2` Threads)

| Benchmark (`~100 Mbp` simulated HiFi) | Aligner | Wall Time | Peak RAM | Acc@250bp | MAPQ=60 Wrong (Rate) ↓ |
| :--- | :--- | ---: | ---: | ---: | ---: |
| **Tier 1: MHC** (`4.8 Mb`, 8 haps, held-out `HG002`) | `vg giraffe -b hifi` | 80.33 s | 1,965 MB | 97.81% | 85 / 5,928 (1.434%) |
| | `minimap2 -x map-hifi` | 37.92 s | 1,120 MB | 97.32% | 124 / 6,587 (1.883%) |
| | **`tagalign` v1.0** | **11.39 s** *(7.1×)* | **136 MB** | **99.06%** | **33 / 6,363 (0.519%)** |
| **Tier 2: Full `chr20`** (`64.4 Mb`, 88 haps, held-out `HG00438`) | `vg giraffe -b hifi` | 75.31 s | 2,531 MB | 98.39% | 8 / 5,994 (0.134%) |
| | `minimap2 -x map-hifi` | 53.65 s | **1,224 MB** | 98.25% | 25 / 6,547 (0.382%) |
| | **`tagalign` v1.0** | **7.16 s** *(10.5×)* | 1,351 MB | 98.31% | **7 / 6,380 (0.110%)** |

### Multi-Chromosome Evaluation (`chr20 + chr21 + chr22`, `161.97 Mb`, 88–90 HPRC v1.1 haps)

- **Sublinear Haplotype Scaling (`chr21`, $H = 1 \rightarrow 90$):** `68.3×` more sequence (`46.7 → 3,188.1 Mbp`) grows Move-TAG rows `1.95×` (`26.53M → 51.64M`) and disk size `2.82×` (`0.57 → 1.60 GB`), while mean row span rises `35.1×` (`1.76 → 61.74 bp/row`).
- **3-Chromosome `align-wgs` (`9,000` real `HG002` reads from `chr20/21/22`):** `4.88 GB` shards + `134.2 MB` router (`build-wgs` in `4.92 s`), **`100.0%` (`9,000/9,000`)** chromosome routing agreement and `99.944%` (`8,995/9,000`) `<=500 bp` coordinate concordance vs `pbmm2`; **`5.96 Mbp/s`** (1t warm), **`7.96 Mbp/s`** (2t cold), and **`11.68 Mbp/s`** (2t warm, `1.96×` 1→2t scaling) at `2.83 GB` peak RSS.

---

## Installation & 10-Second Smoke Test

Requires Rust (`rustc >= 1.85` / 2024 edition) and `gzip` on `PATH` for `.fastq.gz` input:

```bash
git clone <repository-url> tagalign
cd tagalign
cargo test --release      # Runs all 9 unit tests + end-to-end CLI tests on bundled testdata/
cargo build --release     # Binary at ./target/release/tagalign

# Quick end-to-end smoke test & base-by-base SAM audit on bundled testdata/:
./target/release/tagalign index --gfa testdata/mini_pangenome.gfa --out /tmp/mini.tidx --ref-prefix REF
./target/release/tagalign align --index /tmp/mini.tidx --reads testdata/mini_reads.fastq.gz --format sam -t 2 > /tmp/mini.sam
python3 bench/audit_sam.py --sam /tmp/mini.sam --ref testdata/mini_ref.fa
```

---

## Obtaining an HPRC Chromosome GFA & Building an Index

HPRC v1.1 per-chromosome graphs are distributed as `.vg` files and convert directly to GFA with `vg convert -f`:

```bash
# Example: build an 90-haplotype HPRC v1.1 chr21 index
curl -sLO https://s3-us-west-2.amazonaws.com/human-pangenomics/pangenomes/freeze/freeze1/minigraph-cactus/hprc-v1.1-mc-grch38/hprc-v1.1-mc-grch38.chroms/chr21.vg
vg convert -f chr21.vg > chr21.gfa
./target/release/tagalign index --gfa chr21.gfa --out chr21.tidx --ref-prefix GRCh38 --pfp

# Align plain or gzipped HiFi reads to GRCh38 BAM
./target/release/tagalign align \
  --index chr21.tidx --reads hg002_hifi.fastq.gz \
  --format sam --ref-name chr21 -t 16 \
  | samtools sort -@ 16 -o hg002.chr21.bam -
```

---

## CLI Reference

```text
tagalign v1.0.0 — Graphless Compressed Pangenome HiFi Aligner

Usage:
  tagalign index     --gfa <in.gfa> --out <out.tidx> [--ref-prefix GRCh38] [--max-haps N] [--pfp|--sais] [--no-canonicalize]
  tagalign align     --index <in.tidx> --reads <in.fastq[.gz]> [-t <threads>] [--stride 300] [--format paf|sam] [--ref-name NAME] [--single-piece-gap] [--no-polish]
  tagalign upgrade   --in <old.tidx> --out <new_v5.tidx>
  tagalign build-wgs --manifest <chroms.tsv> --out <genome.wgs> [--window 61]
  tagalign align-wgs --wgs <genome.wgs> --reads <in.fastq[.gz]> [-t <threads>] [--stride 300] [--format paf|sam] [--single-piece-gap] [--no-polish]

Options:
  -h, --help         Show this help message and exit
  -V, --version      Show version and exit
```

---

## Reproducing Figures & Benchmarks

All raw benchmark logs and summary JSONs are committed in [`benchmarks/`](benchmarks/):

```bash
# Regenerate all 5 manuscript figures (300-DPI PNG + SVG) directly from benchmarks/
python3 scripts/make_figures.py
```

Driver scripts for each evaluation tier live in [`bench/`](bench/) (`run_bench.py`, `run_tier2_bench.py`, `run_tier3_giab.sh`, `run_tier4_multichr.sh`, `audit_sam.py`), and a 24-chromosome cloud bootstrap script is provided at [`scripts/run_full_wgs_cloud.sh`](scripts/run_full_wgs_cloud.sh) (experimental — not yet executed across all 24 chromosomes).

---

## License

MIT License — see [LICENSE](LICENSE).
