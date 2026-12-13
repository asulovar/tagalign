# TagAlign v2.1.2

**Fast, Graphless Pangenome Alignment of PacBio HiFi & ONT R10.4.1 Long Reads with a Sampled Move-TAG Index**

[![CI](https://img.shields.io/badge/CI-GitHub%20Actions-blue.svg)](.github/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Language: Rust](https://img.shields.io/badge/Rust-2024%20Edition-orange.svg)](Cargo.toml)

`tagalign` is a CPU-first Rust aligner for **PacBio HiFi (`-x hifi`)** and **Oxford Nanopore R10.4.1 (`-x ont`, `-x ont-duplex`)** long reads against unfiltered HPRC pangenome graphs (GFA v1.1). By fusing run-length-compressed BWT LF-steps and sampled pangenome locus tags into 16-byte cache-aligned rows (`TAGIDX05`), `tagalign` eliminates graph traversal during seeding and chaining — demonstrating a **negative pangenome tax** (more than **2× faster** and **3.3×–4.1× lower CPU work** than both linear `minimap2` and graph `vg giraffe` on full 30× human WGS) while emitting standard **`GRCh38` SAM/BAM** output compatible with `samtools`, `DeepVariant`, `Sniffles2`, and base-modification callers (`modkit` / `pb-CpG-tools` via `-y`).

---

## Key Highlights (`v2.1.2`)

- **Negative pangenome tax on full 24-chromosome 30× WGS (32 vCPUs, 7.01M `HG002` HiFi reads):**
  - Aligns against **100% unfiltered HPRC v1.1 (88 haplotypes, zero allele filtering)** + a 25th linear GRCh38 decoy-sink shard (`chrUn_decoys`) in **`1h 02m 41s`** (**`14.99 CPU-hrs`**, `77m 07s` sorted+indexed BAM, `$2.70` compute) — **`2.05×` faster** (`3.29×` less CPU) than linear `minimap2 v2.31` (`2h 08m 40s`, `49.39 CPU-hrs`) and **`2.15×` faster** (`4.11×` less CPU) than AF-filtered `vg giraffe v1.68.0` (`2h 14m 32s`, `61.55 CPU-hrs`).
- **Near-parity indels & #1 on dark clinical gene SVs (stock callers, zero retraining):**
  - **Genome-wide Indel F1 (`chr1–22`):** **`99.015%`** (within **`0.14%`** of `minimap2` `99.157%` and **`+2.34%`** ahead of `vg giraffe` `96.672%`, with **`+21,039`** Indel TPs over `vg` and **`17,847`** `vg` Indel FPs eliminated).
  - **`AllTandemRepeats` Indel F1:** **`99.319%`** (within **`0.09%`** of `minimap2` `99.406%` and **`+4.43%`** ahead of `vg giraffe` `94.886%`).
  - **NIST CMRG v1.00 Dark Clinical Genes (`216` SVs, 273 genes):** **#1 overall at `93.53%` F1** (`97.01%` Prec, `90.28%` Rec, `195 TP / 6 FP`), beating `minimap2` (`91.94%`, `12` FP — `2×` fewer FPs) and `vg giraffe` (`84.86%`, `35` FP — `+8.67%` F1 and `5.8×` fewer FPs).
  - **Whole-Genome NIST GIAB `v5.0q` SVs (`28,123` SVs):** **`83.78%` F1** — **`+7.29%` F1** (`+1,215` TPs, `2.45×` fewer FPs) ahead of `vg giraffe` (`76.49%`).
- **Low-memory, sublinear pangenome indexing:**
  - Builds all 24 unfiltered HPRC v1.1 chromosome shards at **`20.0 GiB` peak RAM** (`2.9×–7.5×` lower than `vg`; official `vg v1.68` weighted `-W` **OOM-killed at `249.8 GiB`** on a `251 GiB` VM; `vg v1.79` unfiltered **segfaulted** at 4m 48s).
  - Scales sublinearly to **HPRC Release 2 `v2.1` (`464` haplotypes, `5.27×` genomes)**: `chr21` builds in `25m 31s` at `12.8 GiB` peak RAM (`6.00 GiB` disk = `3.86×` vs `1.55 GiB` HPRC v1.1).
- **Honest limitations:**
  - On full 24-chr HiFi, `TagAlign v2.1.2` still trails linear `minimap2` on `SegDups` SNP precision (`91.66%` vs `98.59%` F1 — driven by GIABv3 false-duplication masking and stock `DeepVariant` training bias toward `minimap2` BAMs) and on split-read `DUP`/`INV` calling (`0/3` vs `154/83`; `vg giraffe` is `0/0`).

---

## Full 24-Chromosome 30× `HG002` HiFi WGS Scorecard (32 vCPUs)

| Metric | **`TagAlign v2.1.2`** *(Unfiltered HPRC v1.1 + Decoys)* | **`minimap2 v2.31`** *(Linear GIABv3)* | **`vg giraffe v1.68.0`** *(AF-filtered `d9`)* |
| :--- | :---: | :---: | :---: |
| **Pure Alignment Wall Time** | **`1h 02m 41s`** (`2.05×` / `2.15×`) | `2h 08m 40s` | `2h 14m 32s` |
| **End-to-End Sorted+Indexed BAM** | **`77m 07s`** (`1.83×` / `1.88×`) | `141m 14s` | `144m 48s` |
| **Total Compute (`CPU-hours`)** | **`14.99 CPU-hrs`** (`3.29×` / `4.11×`) | `49.39 CPU-hrs` | `61.55 CPU-hrs` |
| **Index Peak Build RAM** | **`20.0 GiB`** | `11.7 GiB` | `58.7 GiB` *(`249.8 GiB` OOM w/ `-W`)* |
| **Peak Alignment RAM** | `85.4 GiB` | **`27.2 GiB`** | `73.7 GiB` |
| **GIAB `Easy` SNP / Indel F1** | `99.980%` / **`99.912%`** | **`99.992%`** / **`99.930%`** | `99.984%` / `99.210%` |
| **GIAB `All` SNP / Indel F1** | `99.653%` / **`99.015%`** | **`99.927%`** / **`99.157%`** | `99.777%` / `96.672%` |
| **GIAB `AllTandemRepeats` SNP / Indel F1** | **`99.472%`** / **`99.319%`** | **`99.851%`** / **`99.406%`** | `99.008%` / `94.886%` |
| **CMRG Dark-Gene SV F1 (`216` SVs)** | **`93.53%`** (`6` FP, highest F1) | `91.94%` (`12` FP) | `84.86%` (`35` FP) |
| **WGS GIAB `v5.0q` SV F1 (`28,123` SVs)** | **`83.78%`** (`1,848` FP) | **`85.33%`** (`1,463` FP) | `76.49%` (`4,523` FP) |

- **Technical White Paper:** [`docs/manuscript.md`](docs/manuscript.md) (with 5 publication figures in [`docs/figures/`](docs/figures/))
- **Full Empirical Ledger & Symmetric Breakdown:** [`docs/FINDINGS_SO_FAR.md`](docs/FINDINGS_SO_FAR.md)

---

## Installation & Quick Start

Requires Rust (`rustc >= 1.85`, 2024 edition). Optional `bgzip` or `pigz` on `PATH` enables 8-thread parallel `.fastq.gz` decompression.

```bash
git clone https://github.com/asulovar/tagalign.git
cd tagalign
cargo test --release      # Runs all 11 unit + 4 E2E CLI tests (including -y mod & decoy sink)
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

# Optional: build a 25th linear GRCh38 decoy-sink shard (excludes chr1-22/X/Y, *_alt, HLA-*)
python3 scripts/build_decoy_shard.py --ref GRCh38.fa --out-gfa chrUn_decoys.gfa
./target/release/tagalign index --gfa chrUn_decoys.gfa --ref-prefix GRCh38 --out chrUn_decoys.tidx

# Full 24-chromosome (+ decoy sink) WGS alignment
./target/release/tagalign align-wgs \
  --wgs hprc_v1.1_wgs_v21.wgs --reads hg002_hifi_30x.fastq.gz \
  -x hifi --format sam --MD -y \
  -R '@RG\tID:hg002\tSM:HG002\tPL:PACBIO' -t 32 \
  | samtools sort -@ 16 -o hg002.wgs.bam -
```

---

## Autoresearch Local Optimization Harness

A self-contained `$0` local evaluation harness lives in [`autoresearch/`](autoresearch/):
- [`autoresearch/program.md`](autoresearch/program.md) — protocol, guardrails, and engineering queue.
- [`autoresearch/eval.sh`](autoresearch/eval.sh) & [`autoresearch/score_eval.py`](autoresearch/score_eval.py) — deterministic ~2.5-min local evaluator (3-chr paralog MAPQ + `chr20:15-27M` stratified small variants & `Truvari` SVs).
- [`autoresearch/results.tsv`](autoresearch/results.tsv) — append-only experiment log across `v2.0 → v2.1.2`.

---

## CLI Reference

```text
tagalign v2.1.2 — Graphless Compressed Pangenome Long-Read Aligner (HiFi & ONT)

Usage:
  tagalign index     --gfa <in.gfa> --out <out.tidx> [--ref-prefix GRCh38] [--max-haps N] [--pfp|--sais] [--no-canonicalize]
  tagalign align     --index <in.tidx> --reads <in.fastq[.gz]|-> [-x hifi|ont|ont-duplex] [-t <threads>] [--format sam|paf] [--MD] [-y] [-R <@RG>] [--cigar-m] [--secondary N] [--no-supplementary] [--stride N] [--ref-name NAME]
  tagalign build-wgs --manifest <chroms.tsv> --out <genome.wgs> [--window 61]
  tagalign align-wgs --wgs <genome.wgs> --reads <in.fastq[.gz]|-> [-x hifi|ont|ont-duplex] [-t <threads>] [--format sam|paf] [--MD] [-y] [-R <@RG>] [--cigar-m] [--secondary N] [--no-supplementary] [--stride N]
```

## License

MIT License — see [LICENSE](LICENSE).
