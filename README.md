# TagAlign

**CPU-first long-read alignment to human pangenomes using a sampled Move-TAG index**

[![CI](https://github.com/asulovar/tagalign/actions/workflows/ci.yml/badge.svg)](https://github.com/asulovar/tagalign/actions/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Language: Rust](https://img.shields.io/badge/Rust-2024%20Edition-orange.svg)](Cargo.toml)

`TagAlign` is a fast, CPU-first long-read pangenome aligner (PacBio HiFi `-x hifi`, Oxford Nanopore `-x ont`, and ONT duplex `-x ont-duplex`) built on a run-length compressed **Move-TAG** index (`.tidx`) over graph-derived haplotype walks. It finds exact-match anchors (seeding) and chains directly along haplotype walks without runtime graph traversal or per-sample graph re-indexing, projecting alignments onto linear `GRCh38` coordinates (`SAM` or `PAF`; pipe to `samtools` for `BAM`).

### Highlights (`v2.2.0-beta`)

- **Near-constant end-to-end per-sample scaling (`1 → 90 → 458` haplotypes, `chr20`, 30× `HG002` HiFi, 32 vCPUs, zero `HG002` leakage):** Aligns directly against all **458 haplotypes** of HPRC Release 2 (`v2.1-eval`) in **`26.3 s`** (only **`1.11×`** slower than 90 haplotypes) — **`33.1×` faster end-to-end per sample** than haplotype-sampled `vg v1.79.0` (`868.9 s`, including `10.1 min` of per-sample k-mer counting, sampling, and re-indexing), **`9.9×` faster** comparing alignment alone (`260.2 s`), **`24.4×` faster** than direct full-graph `vg v1.79.0` (`640.1 s`), and **`8.7×` faster** than `minimap2 v2.31` on identical 1-haplotype `GRCh38` (`21.4 s` vs. `186.0 s`), using **`3.7×–6.6×` less alignment RAM** than `vg v1.79.0` (`8.3` vs. `30.5–54.9 GiB`).
- **3.34× less whole-genome alignment compute & 55%–68% lower cloud cost (`30×` `HG002` HiFi WGS, `7,006,815` reads, `99.43 Gbp`, GCP `n2-highmem-32`, `$2.08/hr`):** `TagAlign v2.2` (90-haplotype HPRC v1.1 pangenome) uses **`15.08` CPU-hours** (`40m 35s` warm-RAM / `57m 53s` cold-disk; `~$1.41–$2.01`/genome) vs. **`50.31` CPU-hours** (`2h 08m 40s`; `~$4.46`/genome) for 1-haplotype linear `minimap2 v2.31`, with **0 s per-sample preparation** (vs. `48.5 min` and `146.1 GiB` RAM before read #1 for `vg v1.79.0`) and **0 defects across 50,499 audited SAM/BAM alignment records** (`audit_sam.py --require-md`).
- **Stronger structural variant calling in complex clinical dark genes (`NIST CMRG v1.00`, 216 SVs):** **`94.51%` F1** (`97.54%` precision, `91.67%` recall; `198 TP`, `5 FP`) vs. **`91.94%` F1** (`94.17%` precision, `89.81%` recall; `194 TP`, `12 FP`) for `minimap2 v2.31` (**`+2.57 pp` F1**, **>2× fewer false positives**, 5 uniquely rescued clinical insertions in `ABR`, `SLC6A3`, `EEF1A2`, and `GTF2IRD2` vs. 1 in `HNF1A`; CMRG deletions 100% tied).
- **Parity on unique & tandem-repeat small variants (`GIAB v4.2.1`, DeepVariant 1.8.0):** Matches `minimap2` on unique SNPs (`99.988%` vs. `99.992%`), unique INDELs (`99.924%` vs. `99.930%`), and all 6 insertion and deletion size bins (`1–5`, `6–15`, `16+ bp`) across unique regions and tandem repeats (`99.340%` vs. `99.406%`).

- **Technical White Paper:** [`docs/manuscript.md`](docs/manuscript.md) and print-ready 17-page PDF [`docs/TagAlign_v2.2.0-beta_WhitePaper.pdf`](docs/TagAlign_v2.2.0-beta_WhitePaper.pdf) (publication figures in [`docs/figures/`](docs/figures/))
- **Single-Source Results Manifest:** [`benchmarks/v2.2.0_results_manifest.json`](benchmarks/v2.2.0_results_manifest.json) (generated directly from raw logs via `python3 scripts/build_v22_manifest.py`)

---

## 1. Haplotype Scaling Sweep (`1 → 90 → 458` Haplotypes, `chr20`, 30× `HG002` HiFi, 32 vCPUs)

| Reference Scope (Identical Inputs) | Aligner & Mode | Offline Build Wall | Repeated Per-Sample Prep | Median Align Wall (s) | **End-to-End Per-Sample (s)** | Peak Align RAM (GiB) |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: |
| **1 hap** (`GRCh38` linear `chr20`) | **`TagAlign v2.2`** | `1.2 min` | **`0 s`** | **`21.4 s`** | **`21.4 s`** | **`1.32`** |
| **1 hap** (`GRCh38` linear `chr20`) | `minimap2 v2.31` | `4.1 s` | `0 s` | `186.0 s` | `186.0 s` | `15.52` |
| **90 haps** (`HPRC v1.1 chr20`) | **`TagAlign v2.2`** | `8.1 min` | **`0 s`** | **`23.7 s`** | **`23.7 s`** | **`2.45`** |
| **90 haps** (`HPRC v1.1 chr20`) | `vg v1.79.0` (sampled) | `9.3 min` | `265.6 s` | `243.8 s` | `509.4 s` | `32.21` |
| **90 haps** (`HPRC v1.1 chr20`) | `vg v1.79.0` (direct) | `5.2 min` | `0 s` | `382.2 s` | `382.2 s` | `42.25` |
| **458 haps** (`HPRC v2.1-eval chr20`) | **`TagAlign v2.2`** | `43.3 min` | **`0 s`** | **`26.3 s`** | **`26.3 s`** | **`8.31`** |
| **458 haps** (`HPRC v2.1-eval chr20`) | `vg v1.79.0` (sampled) | `46.7 min` | `608.7 s` | `260.2 s` | `868.9 s` | `30.54` |
| **458 haps** (`HPRC v2.1-eval chr20`) | `vg v1.79.0` (direct) | `25.6 min` | `0 s` | `640.1 s` | `640.1 s` | `54.89` |

*Medians across 3 warm-cache replicates (`155,600` reads, `2.20 Gbp`, `HG002` excluded from all pangenomes). `vg v1.79.0` per-sample prep sums `KMC v3.2.4` + `vg haplotypes --preset hifi` + `vg autoindex --workflow lr-giraffe`.*

---

## 2. Full 30× `HG002` PacBio HiFi WGS Workflow (`v2.2.0-beta`, 32 vCPUs, GCP `n2-highmem-32`)

| Metric (`7,006,815` reads; `99.43 Gbp`) | `TagAlign v2.2.0-beta` (90-hap HPRC v1.1 + decoys) | `minimap2 v2.31` (1-hap Linear `GRCh38`) |
| :--- | :---: | :---: |
| **One-time offline index build** | `120.7 min` (`7.45 CPU-hr`; `~$4.18` once) | **`0.94 min`** (`11.7 GiB` RAM) |
| **Total aligner compute (CPU-hours)** | **`15.08 h`** (`3.34×` less compute) | `50.31 h` |
| **Aligner wall time (32 vCPUs)** | **`57m 53s`** cold-disk / **`40m 35s`** warm-RAM | `2h 08m 40s` |
| **End-to-end sorted + indexed BAM** | **`70m 09s`** cold-disk / **`51m 08s`** warm-RAM | `2h 21m 14s` |
| **Estimated cloud alignment cost (`$2.08/hr`)** | **`~$2.01`** cold-disk / **`~$1.41`** warm-RAM | `~$4.46` |
| **Peak aligner RAM (RSS)** | `82.69 GiB` (`89 ms` zero-copy `mmap`) | **`27.16 GiB`** |
| **Read accounting (`7,006,815` reads)** | `6,834,448` primary (`97.54%`) + `131,843` decoy + `40,524` unmapped | `6,986,280` primary (`99.71%`) |
| **50,499-read SAM/BAM audit (`--require-md`)** | **`0` defects across all 10 checks** | — |
| **`NIST CMRG v1.00` Dark-Gene SVs (`216` SVs)** | **`94.51%` F1** (`198 TP`, **`5 FP`**, `+2.57 pp`) | `91.94%` F1 (`194 TP`, `12 FP`) |
| **`GIAB v5.0q` WGS SVs (`28,123` `≥50 bp`)** | `83.89%` F1 (`91.43%` Prec / `77.50%` Rec) | **`85.33%` F1** (`93.22%` Prec / `78.68%` Rec) |
| **Autosomal `Easy` SNP / INDEL F1** | `99.988%` / `99.924%` | `99.992%` / `99.930%` |
| **Autosomal `AllTandemRepeats` INDEL F1** | `99.340%` (`−0.066 pp`) | `99.406%` |
| **Autosomal `All` SNP / INDEL F1 (`*`)** | `99.660%` / `99.023%` | **`99.927%` / `99.157%`** |
| **Autosomal `SegDups` SNP P / R / F1** | `87.02%` / `97.04%` / `91.76%` | **`98.57%` / `98.60%` / `98.58%`** |

*Note on `vg giraffe` WGS:* In published benchmarks, Chang et al. (2025, `PMC12633584`) report `vg giraffe` with HPRC Release 2 graphs and a Giraffe-trained DeepVariant model achieves small-variant accuracy slightly above `minimap2` on CHM13. On our full 30× `HG002` WGS reads, `vg v1.79.0` completed per-sample HPRC `v2.1-eval` preparation in `48.5 min` (`146.1 GiB` RAM) before hitting an upstream `Signal 6` crash (`zipcodes don't have chain offsets for roots`) reproduced in both `vg v1.79.0` and `v1.78.0` across three HPRC graphs (see Supplemental Note S3 of the white paper).

---

## Known Limitations & v2.3 / Wave 2 Roadmap

- **Whole-genome alignment RAM (`82.7 GiB` vs. `27.2 GiB` for linear `minimap2`):** Memory-mapping all 25 HPRC v1.1 shards (`85.46 GiB` shards + `2.00 GiB` router) fits on standard cloud high-memory nodes (`n2-highmem-32`); delta/varint compression of haplotype walk tables in `v2.3` targets ~50–55 GiB RAM (`--tag-rate 32` already lowers footprint).
- **Segmental duplication SNP precision:** `96.2%` (`17,559 / 18,258`) of TagAlign v2.2 SNP false positives occur inside GRCh38 segmental duplications (`97.04%` recall vs. `87.02%` precision); `v2.3` targets top-K multi-shard routing and joint cross-shard MAPQ calibration.
- **GIAB v5.0q genome-wide SVs & complex classes:** Trails `minimap2` by `1.44 pp` on `v5.0q` (`83.89%` vs. `85.33%`), with `7 INV` and `42 BND` calls (`0 DUP`); split-read supplementary tuning is slated for `v2.3`.
- **Output formats & `chrM`:** Outputs linear `GRCh38` coordinates (`SAM`/`PAF`) only (no graph `GAF`/`GAM` output). When the optional `chrUn_decoys` decoy shard is enabled, `chrM` reads are absorbed as unmapped (`FLAG 4`).
- **Wave 2 validation:** Full 30× WGS ONT R10.4.1 SUP, frozen-code `HG005` WGS, 1M-read MAPQ calibration simulation, and matched WGS `vg giraffe` variant calling once upstream `vg` resolves its root-snarl crash.

---

## Fresh-Checkout Quick Start & Smoke Test

### Requirements

- **Required to build and test:** Rust toolchain (`rustc >= 1.85`, 2024 edition).
- **Required for the audit smoke test:** Python `3.10+` and a gzip reader (`gzip`/`bgzip`/`pigz` on `PATH`; `bgzip`/`pigz` enables multi-threaded `.fastq.gz` decompression).
- **Optional (for BAM output):** `samtools` (because `tagalign` emits `SAM` or `PAF`, not `BAM` directly).

### Verified Smoke Test (Bundled Miniature Pangenome)

Runs from a fresh checkout in `< 1 s` using the tracked fixtures in [`testdata/`](testdata/):

```sh
cargo test --release --locked
cargo build --release --locked

work=$(mktemp -d)
bin=./target/release/tagalign

"$bin" index --gfa testdata/mini_pangenome.gfa \
  --out "$work/mini.tidx" --ref-prefix REF

"$bin" align --index "$work/mini.tidx" --format sam --MD \
  --reads testdata/mini_reads.fastq.gz -t 2 > "$work/mini.sam"

python3 bench/audit_sam.py --sam "$work/mini.sam" \
  --ref testdata/mini_ref.fa --require-md
rm -rf "$work"
```

---

## Building and Running a Full 24-Chromosome WGS Index

### One-Command HPRC v1.1 Builder (Recommended)

[`scripts/build_hprc_wgs_index.sh`](scripts/build_hprc_wgs_index.sh) downloads all 24 public HPRC v1.1 Minigraph–Cactus `GRCh38` chromosome graphs, builds all binary `.tidx` shards in parallel (plus the optional 25th linear decoy-sink shard when `--ref-fa` is passed), and compiles the unified WGS router:

```sh
bash scripts/build_hprc_wgs_index.sh \
  --out-dir ./hprc_v1.1_tagalign \
  --parallel 4 \
  --ref-fa /path/to/GRCh38.fa
```

*(Disk: `~110 GiB` free; peak RAM: `≤20 GiB` per parallel worker, so `--parallel 4` uses `~60–80 GiB`.)*

### Manual Step-by-Step Build

1. **Obtain per-chromosome HPRC v1.1 GRCh38 GFA files** (`chr1.gfa` … `chr22.gfa`, `chrX.gfa`, `chrY.gfa`, converted from the official HPRC Minigraph–Cactus `.vg` chromosome graphs via `vg convert -f`).
2. **Build each primary shard** (`--pfp` for chromosome-scale graphs; peak RSS `≤20.04 GiB` per shard on `chr1`):
   ```sh
   ./target/release/tagalign index --gfa chr20.gfa --out shards/chr20.tidx \
     --ref-prefix GRCh38 --tag-rate 16 --pfp
   ```
3. **Optional: build the 25th linear `GRCh38` decoy-sink shard** (includes unplaced/random/EBV/`chrM` contigs while excluding `chr1–22,X,Y`, `*_alt`, `*_fix`, and `HLA-*`):
   ```sh
   python3 scripts/build_decoy_shard.py --ref GRCh38.fa --out-gfa shards/chrUn_decoys.gfa
   ./target/release/tagalign index --gfa shards/chrUn_decoys.gfa \
     --ref-prefix GRCh38 --out shards/chrUn_decoys.tidx
   ```
4. **Write a tab-delimited manifest** (`chroms.tsv`, two columns: `<chrom_name>\t<path_to_tidx>` — paths may be relative to the manifest directory) and build the unified router:
   ```sh
   ./target/release/tagalign build-wgs --manifest shards/chroms.tsv \
     --out shards/hprc_v1.1_wgs.wgs --window 61
   ```
   When relocating a WGS index to another machine or directory, keep the `.wgs` manifest, `.wgs.router` file, and all referenced `.tidx` shards together (relative paths in `.wgs` are resolved against the manifest's parent directory).
5. **Align reads and pipe SAM to `samtools` for sorted BAM:**
   ```sh
   ./target/release/tagalign align-wgs \
     --wgs shards/hprc_v1.1_wgs.wgs --reads hg002_hifi_30x.fastq.gz \
     -x hifi --format sam --MD \
     -R '@RG\tID:hg002_hifi\tSM:HG002\tPL:PACBIO' -t 32 \
     | samtools sort -@ 16 -o hg002.wgs.bam -
   samtools index -@ 16 hg002.wgs.bam
   ```

### Output Policy Notes (`SAM` / `PAF`, Decoys, Supplementary & Secondary Records)

- **Output format:** `tagalign` writes standard `SAM` (`--format sam`) or `PAF` (`--format paf`) to stdout. Pipe to `samtools sort` to produce coordinate-sorted `BAM`.
- **Supplementary vs. secondary alignments:** Split-read supplementary alignments (`FLAG 2048`, with reciprocal `SA:Z:` tags) are enabled by default (disable with `--no-supplementary`). Secondary alignments (`FLAG 256`) default to `0` (`--secondary 0`); pass `--secondary N` to emit up to `N` alternative alignments per read.
- **Decoy sink and `chrM`:** `chrUn_decoys` is omitted from `@SQ` headers. Any read whose winning primary alignment lands on `chrUn_decoys` (including `chrM` and unplaced decoys) is emitted as unmapped (`FLAG 4`), so `chrM` is unavailable for primary variant calling when the decoy shard is active.
- **Path provenance tags:** `ph:Z:` records the selected indexed path/fragment and interval, and `hn:i:` records the pre-projection haplotype edit count.
- **Cloud benchmark scripts (`scripts/run_*.sh`):** All cloud scripts disable GCS uploads, VCF/read-slice uploads, and host poweroff by default. Explicit `--gcs-out`, `--include-reads`, and `--poweroff` flags are required to opt in.

---

## CLI Reference

```text
Usage:
  tagalign index     --gfa <in.gfa> --out <out.tidx> [--ref-prefix GRCh38] [--max-haps N] [--tag-rate 16] [--pfp|--sais] [--no-canonicalize]
  tagalign align     --index <in.tidx> --reads <in.fastq[.gz]|-> [-x hifi|ont|ont-duplex] [-t <threads>] [--format sam|paf] [--MD] [-y] [-R <@RG>] [--cigar-m] [--secondary N] [--no-supplementary] [--stride N] [--ref-name NAME]
  tagalign build-wgs --manifest <chroms.tsv> --out <genome.wgs> [--window 61]
  tagalign align-wgs --wgs <genome.wgs> --reads <in.fastq[.gz]|-> [-x hifi|ont|ont-duplex] [-t <threads>] [--format sam|paf] [--MD] [-y] [-R <@RG>] [--cigar-m] [--secondary N] [--no-supplementary] [--stride N]
```

## License

MIT License — see [LICENSE](LICENSE).
