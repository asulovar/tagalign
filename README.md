# TagAlign v2.0.0

**Fast, Graphless Pangenome Alignment of PacBio HiFi & ONT R10.4.1 Long Reads with a Sampled Move-TAG Index**

[![CI](https://img.shields.io/badge/CI-GitHub%20Actions-blue.svg)](.github/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Language: Rust](https://img.shields.io/badge/Rust-2024%20Edition-orange.svg)](Cargo.toml)

`tagalign` is a CPU-first Rust aligner for **PacBio HiFi (`-x hifi`)** and **Oxford Nanopore R10.4.1 (`-x ont`, `-x ont-duplex`)** long reads against unfiltered HPRC pangenome graphs (GFA v1.1). Building on Move structures, Prefix-Free Parsing, and pangenome tag arrays, `tagalign` fuses each BWT LF-step and sampled pangenome locus tag into a 16-byte cache-aligned row (`TAGIDX05`), eliminating graph traversal during seeding and chaining and emitting standard **`GRCh38` SAM/BAM** output compatible with `samtools`, `DeepVariant`, `Sniffles2`, and base-modification callers (`modkit` / `pb-CpG-tools` via `-y`).

---

## Highlights & Honest Current Status (`v2.0.0`)

- **Negative pangenome tax on full 24-chromosome 30× WGS (32 vCPUs, 7.0M `HG002` HiFi reads):**
  - Aligns against **100% unfiltered HPRC v1.1 (88 haplotypes, zero AF-filtering)** in **`56m 51s`** (`15.50 CPU-hrs`, `1h 14m` sorted+indexed BAM, `$2.61` cloud compute) — **`2.26×` faster** (`3.19×` less CPU) than linear `minimap2 v2.31` (`2h 08m 40s`, `49.39 CPU-hrs`) and **`2.37×` faster** (`3.97×` less CPU) than AF-filtered `vg giraffe v1.68.0` (`2h 14m 32s`, `61.55 CPU-hrs`).
- **Low-memory, sublinear pangenome indexing:**
  - Builds all 24 HPRC v1.1 chromosome shards in **`~47 min`** at **`20.0 GiB` peak RAM** (`2.9×–7.5×` lower RAM than `vg`; `vg v1.68` weighted `-W` OOM-killed at `249.8 GiB` on a `251 GiB` VM).
  - Scales sublinearly to **HPRC Release 2 `v2.1` (`464` haplotypes, `5.27×` genomes)**: `chr21` builds in `25m 31s` at `12.8 GiB` peak RAM (`6.0 GB` on disk).
- **Production-ready SAM/BAM features:**
  - 3-stage async I/O pipeline with automatic parallel `bgzip`/`pigz` decompression and `MADV_WILLNEED` zero-copy mmap.
  - Emits standard `GRCh38` primary + **supplementary split-read (`0x800`, mutual `SA:Z:`)** + optional secondary (`--secondary N`) records, `--MD`, `-R @RG`, and **`-y` / `--copy-comment`** SAM v1.6 base-modification pass-through (`MM:Z:`, `ML:B:C,...`).
- **Honest trade-offs in `v2.0.0` (active targets for `v2.1` [`autoresearch/`](autoresearch/program.md)):**
  - **Wins today:** Full-WGS speed (**2.3×–2.4× faster**), CPU cost (**3.2×–4.0× lower**), index build RAM (**20 GiB**), **CMRG dark clinical gene SVs** (**93.05% vs 91.94% F1**, `-42%` FPs vs `minimap2`), and **ONT R10.4.1 SegDups** (`+15.5%` SNP F1 vs `minimap2` on `chr20`).
  - **Open gaps for `v2.1`:** On full 24-chr HiFi, `TagAlign v2.0` trails `minimap2` on `SegDups` precision (`86.0%` vs `98.7%`, driven by missing GRCh38 decoy contigs and cross-chrom paralog MAPQ), `AllTandemRepeats` indels (`97.5%` vs `99.4%`), whole-genome GIAB `v5.0q` SVs (`83.67%` vs `85.33%` raw `Truvari`), and on-disk index size (`87.3 GiB` vs `14.3 GiB` for `vg d9`). See [`docs/FINDINGS_SO_FAR.md`](docs/FINDINGS_SO_FAR.md) for the complete symmetric breakdown.

---

## Full 24-Chromosome 30× `HG002` HiFi WGS Snapshot (32 vCPUs)

| Metric | **`TagAlign v2.0.0`** *(Unfiltered HPRC v1.1)* | **`minimap2 v2.31`** *(Linear GRCh38)* | **`vg giraffe v1.68.0`** *(AF-filtered `d9`)* |
| :--- | :---: | :---: | :---: |
| **Pure Alignment Wall Time** | **`56m 51s`** | `2h 08m 40s` | `2h 14m 32s` |
| **End-to-End Sorted+Indexed BAM** | **`1h 14m 33s`** | `2h 21m 14s` | `2h 24m 48s` |
| **Total CPU Work** | **`15.50 CPU-hrs`** | `49.39 CPU-hrs` | `61.55 CPU-hrs` |
| **Index Peak Build RAM** | **`20.0 GiB`** | `11.7 GiB` | `58.7 GiB` *(250 GiB OOM w/ `-W`)* |
| **Peak Alignment RAM** | `86.7 GiB` | **`27.2 GiB`** | `73.7 GiB` |
| **GIAB v4.2.1 Easy SNP / Indel F1** | `99.980%` / **`99.913%`** | **`99.992%`** / **`99.930%`** | `99.984%` / `99.210%` |
| **GIAB v4.2.1 All SNP / Indel F1** | `99.601%` / **`98.601%`** | **`99.927%`** / **`99.157%`** | `99.777%` / `96.672%` |
| **CMRG Dark-Gene SV F1 (`216` SVs)** | **`93.05%`** (`7` FP) | `91.94%` (`12` FP) | `84.86%` (`35` FP) |
| **WGS GIAB `v5.0q` SV F1 (`28,123` SVs)** | `83.67%` | **`85.33%`** | `76.49%` |

Full empirical ledger (including Experiment 2 ONT/`HG005` generalization, Experiment 3 HPRC R2 464-hap scaling, and symmetric variant complementarity): **[`docs/FINDINGS_SO_FAR.md`](docs/FINDINGS_SO_FAR.md)**.

---

## Installation & Quick Start

Requires Rust (`rustc >= 1.85`, 2024 edition). Optional `bgzip` or `pigz` on `PATH` enables 8-thread parallel `.fastq.gz` decompression.

```bash
git clone https://github.com/asulovar/tagalign.git
cd tagalign
cargo test --release      # Runs all 11 unit + 3 E2E CLI tests (including -y mod pass-through)
cargo build --release     # Binary at ./target/release/tagalign
```

### Aligning Long Reads (HiFi or ONT, with Optional Base Modifications `-y`)

```bash
# Single-chromosome alignment (preserving 5mC/6mA MM/ML tags from samtools fastq -T MM,ML)
./target/release/tagalign align \
  --index chr20.tidx --reads hg002_hifi.fastq.gz \
  -x hifi --format sam --MD -y --ref-name chr20 \
  -R '@RG\tID:hg002\tSM:HG002\tPL:PACBIO' -t 32 \
  | samtools sort -@ 16 -o hg002.chr20.bam -

# Full 24-chromosome WGS alignment
./target/release/tagalign align-wgs \
  --wgs hprc_v1.1_wgs.wgs --reads hg002_hifi_30x.fastq.gz \
  -x hifi --format sam --MD -y \
  -R '@RG\tID:hg002\tSM:HG002\tPL:PACBIO' -t 32 \
  | samtools sort -@ 16 -o hg002.wgs.bam -
```

---

## Autoresearch (`v2.1` Local `$0` Optimization Loop)

A complete, self-contained local optimization harness lives in [`autoresearch/`](autoresearch/):
- [`autoresearch/program.md`](autoresearch/program.md) — protocol, guardrails, and prioritized 6-hypothesis engineering queue (`SegDups` MAPQ, multi-chrom router `pop<=16`, `DUP`/`INV` split-read recovery, tandem-repeat DP/left-alignment, 25th decoy shard).
- [`autoresearch/eval.sh`](autoresearch/eval.sh) & [`autoresearch/score_eval.py`](autoresearch/score_eval.py) — deterministic ~90s `$0` local evaluator (3-chr paralog MAPQ + `chr20:15-27M` stratified small variants & `Truvari` SVs).
- [`autoresearch/results.tsv`](autoresearch/results.tsv) — append-only experiment log starting from the verified `v2.0_baseline`.

```bash
bash autoresearch/eval.sh "exp01_name" "Short hypothesis description"
```

---

## CLI Reference

```text
tagalign v2.0.0 — Graphless Compressed Pangenome Long-Read Aligner (HiFi & ONT)

Usage:
  tagalign index     --gfa <in.gfa> --out <out.tidx> [--ref-prefix GRCh38] [--max-haps N] [--pfp|--sais] [--no-canonicalize]
  tagalign align     --index <in.tidx> --reads <in.fastq[.gz]|-> [-x hifi|ont|ont-duplex] [-t <threads>] [--format sam|paf] [--MD] [-y] [-R <@RG>] [--cigar-m] [--secondary N] [--no-supplementary] [--stride N] [--ref-name NAME]
  tagalign build-wgs --manifest <chroms.tsv> --out <genome.wgs> [--window 61]
  tagalign align-wgs --wgs <genome.wgs> --reads <in.fastq[.gz]|-> [-x hifi|ont|ont-duplex] [-t <threads>] [--format sam|paf] [--MD] [-y] [-R <@RG>] [--cigar-m] [--secondary N] [--no-supplementary] [--stride N]
```

## License

MIT License — see [LICENSE](LICENSE).
