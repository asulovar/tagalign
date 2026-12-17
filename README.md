# TagAlign

**Fast long-read alignment to hundreds of pangenome haplotypes at linear-reference cost**

[![CI](https://github.com/asulovar/tagalign/actions/workflows/ci.yml/badge.svg)](https://github.com/asulovar/tagalign/actions/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Language: Rust](https://img.shields.io/badge/Rust-2024%20Edition-orange.svg)](Cargo.toml)

`TagAlign` is a fast, single-binary Rust long-read pangenome aligner (PacBio HiFi `-x hifi`, Oxford Nanopore `-x ont`, and ONT duplex `-x ont-duplex`) built on a run-length compressed **Move-TAG** index (`.tidx`) over variation-graph haplotype walks. It finds exact-match anchors (seeding) and chains directly in native haplotype-walk coordinates without runtime graph traversal or per-sample graph re-indexing, then projects banded two-piece affine Gotoh alignments onto standard linear `GRCh38` coordinates (`SAM` or `PAF`; pipe to `samtools` for `BAM`).

### Highlights (`v2.2.0-beta`)

- **Near-constant alignment scaling across `1 → 90 → 458` haplotypes (`chr20`, 30× `HG002` PacBio HiFi & ONT R10.4.1 SUP, 32 vCPUs, `HG002` excluded from all panels):** Expanding indexed sequence **`436×`** (`64.4 Mbp → 28.08 Gbp`) raised median alignment time by only **23% on HiFi** (**`21.4 → 23.7 → 26.3 s`**) and **35% on ONT** (**`28.1 → 34.5 → 37.8 s`**) with **`0 s` per-sample preparation**. At 458 haplotypes, `TagAlign` was **`9.9×` faster** than haplotype-sampled `vg Giraffe v1.79.0` and **`24.4×` faster** than direct `vg Giraffe` on HiFi (`8.31` vs. `30.54–54.89 GiB` RAM), and **`7.7×` / `20.0×` faster** on ONT (`5.94` vs. `39.03–64.17 GiB` RAM).
- **Three-way chromosome 20 variant-calling benchmark (`DeepVariant 1.8.0` + `Sniffles2 v2.8.1`, unmodified GRCh38 callers):** Across both 90- and 458-haplotype pangenome panels, `TagAlign` outperformed `vg Giraffe v1.79.0` on **indels** (`98.96–98.98%` vs. `96.58–97.63%` on HiFi; `85.69–85.82%` vs. `82.68–83.70%` on ONT) and **structural variants** (`84.53–84.78%` vs. `75.39–80.66%` on HiFi; `84.52–85.76%` vs. `76.41–81.69%` on ONT). On ONT GRCh38, `TagAlign` achieved the highest SV F1 (`88.09%`, `675/802`) and indel F1 (`86.11%`) of all nine workflows while running `6.0×–8.6×` faster than `minimap2` (`28.1 s` vs. `169.9–242.2 s`). Conversely, `vg Giraffe` achieved substantially higher SNP F1 inside segmental duplications (`98.28–100.00%` HiFi; `94.13–98.89%` ONT vs. `90.86–94.33%` for pangenome `TagAlign`).
- **Whole-genome workflow result (`30×` `HG002` PacBio HiFi WGS, `7,006,815` reads, `99.43 Gbp`, GCP `n2-highmem-32`, 32 vCPUs):** Against a 90-haplotype HPRC v1.1 pangenome, `TagAlign` produced a sorted, indexed BAM in half the time of linear `minimap2 v2.31` (**`70m 09s`** vs. **`141m 14s`**; `57m 53s` vs. `128m 40s` alignment wall; **`15.08`** vs. **`50.31` CPU-hours**; `82.69` vs. `27.16 GiB` peak RSS) with **`0` structural SAM/BAM defects across 50,499 audited records** (`bench/audit_sam.py --require-md`). Outside segmental duplications, DeepVariant SNP and indel F1 differed by `<0.02 pp` (`99.9719%` vs. `99.9773%`; `99.1524%` vs. `99.1678%`). Segmental duplications comprised `3.4%` of benchmark small variants but accounted for `97.4%` of net excess errors. In challenging medically relevant genes (`CMRG v1.00`), `TagAlign` improved SV F1 (**`94.51%`** vs. **`91.94%`**; all 8 discordant truth records were insertions, including `>1 kb` alleles in *SLC6A3*, *EEF1A2*, *ABR*, and *GTF2IRD2*), while genome-wide SV F1 (`GIAB v5.0q`) remained lower (`83.89%` vs. `85.33%`).

- **Technical White Paper:** [`docs/manuscript.md`](docs/manuscript.md) and print-ready PDF [`docs/TagAlign_v2.2.0-beta_WhitePaper.pdf`](docs/TagAlign_v2.2.0-beta_WhitePaper.pdf) (183 mm publication figures in [`docs/figures/`](docs/figures/) and reproducible scripts in [`scripts/journal_figures/`](scripts/journal_figures/))
- **Release History & Engineering Audit:** [`CHANGELOG.md`](CHANGELOG.md)
- **Single-Source Results Manifest:** [`benchmarks/v2.2.0_results_manifest.json`](benchmarks/v2.2.0_results_manifest.json) (generated directly from raw logs via `python3 scripts/build_v22_manifest.py` and programmatically verified during PDF generation)
- **Ready-to-Load IGV Locus Evidence (`chr20:25,544,091`):** [`benchmarks/bubble_locus/snp_evidence/`](benchmarks/bubble_locus/snp_evidence/) (indexed BAMs/VCFs + Figure 5 scripts comparing `TagAlign`, `minimap2`, and `vg Giraffe` across the 8.4 kb insertion and two flanking phased SNPs)

---

## 1. Chromosome 20 Scaling & Three-Way Accuracy (`1 → 90 → 458` Haplotypes, 32 vCPUs)

### 1a. Alignment Timing & Peak Memory (30× `HG002` HiFi and ONT R10.4.1 SUP)

| Workflow | Panel | HiFi Align (s) | ONT Align (s) | HiFi Prep (s) | ONT Prep (s) | HiFi RAM (GiB) | ONT RAM (GiB) |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| **`TagAlign v2.2`** | `1` | **`21.4`** | **`28.1`** | `0.0` | `0.0` | **`1.32`** | **`1.68`** |
| **`TagAlign v2.2`** | `90` | **`23.7`** | **`34.5`** | `0.0` | `0.0` | **`2.45`** | **`2.72`** |
| **`TagAlign v2.2`** | `458` | **`26.3`** | **`37.8`** | `0.0` | `0.0` | **`8.31`** | **`5.94`** |
| `minimap2 v2.31` (`map-hifi` / `lr:hq`) | `1` | `186.0` | `169.9` | `0.0` | `0.0` | `15.52` | `15.56` |
| `minimap2 v2.31` (`map-ont`) | `1` | — | `242.2` | — | `0.0` | — | `15.36` |
| `vg Giraffe v1.79.0` (sampled) | `90` | `243.8` | `282.0` | `265.6` | `122.7` | `32.21` | `36.09` |
| `vg Giraffe v1.79.0` (sampled) | `458` | `260.2` | `289.5` | `608.7` | `250.7` | `30.54` | `39.03` |
| `vg Giraffe v1.79.0` (direct) | `90` | `382.2` | `440.8` | `0.0` | `0.0` | `42.24` | `48.84` |
| `vg Giraffe v1.79.0` (direct) | `458` | `640.1` | `757.1` | `0.0` | `0.0` | `54.89` | `64.17` |

*Medians of three warm-cache runs on GCP `n2-highmem-32`, except ONT Giraffe (one timed pass with BAM output). `minimap2` used `--secondary=no`. Direct Giraffe exited with status 1 on the 1-haplotype GRCh38 GFA. `HG002`, `HG003`, `HG004`, `HG005`, and `NA19240` are programmatically verified absent from both pangenome panels (`holdout_audit.json`).*

### 1b. Three-Way Variant Calling F1 (`DeepVariant 1.8.0` + `Sniffles2 v2.8.1`, `chr20`)

| Workflow | Panel | HiFi Non-SD SNP | HiFi SD SNP | HiFi Indel | HiFi SV | ONT Non-SD SNP | ONT SD SNP | ONT Indel | ONT SV |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `minimap2` (`map-hifi` / `lr:hq`) | `1` | `99.966` | `99.13` | `99.14` | **`86.40`** | `99.948` | `98.29` | `86.06` | `87.68` |
| `minimap2` (`map-ont`) | `1` | — | — | — | — | `99.940` | `98.32` | `86.07` | `87.03` |
| **`TagAlign`** | `1` | `99.959` | `98.59` | **`99.18`** | `84.98` | **`99.948`** | `97.99` | **`86.11`** | **`88.09`** |
| **`TagAlign`** | `90` | `99.922` | `93.62` | `98.96` | `84.78` | `99.873` | `90.86` | `85.82` | `85.76` |
| **`TagAlign`** | `458` | `99.913` | `94.33` | `98.98` | `84.53` | `99.816` | `91.12` | `85.69` | `84.52` |
| `vg Giraffe` (sampled) | `90` | `99.948` | **`100.00`** | `96.58` | `80.66` | `99.896` | `98.47` | `82.68` | `81.69` |
| `vg Giraffe` (sampled) | `458` | `99.952` | `99.41` | `97.16` | `79.86` | `99.905` | **`98.89`** | `83.59` | `81.17` |
| `vg Giraffe` (direct) | `90` | `99.943` | `98.48` | `97.43` | `77.69` | — | — | — | `78.89` |
| `vg Giraffe` (direct) | `458` | `99.908` | `98.28` | `97.63` | `75.39` | `99.792` | `94.13` | `83.70` | `76.41` |

*All values are F1 (%). DeepVariant 1.8.0 (`PACBIO` / `ONT_R104`) vs. GIAB v4.2.1 (`69,823` Non-SD SNPs, `1,510` SD SNPs, `11,256` indels); Sniffles2 v2.8.1 vs. GIAB v5.0q (`802` SVs). DeepVariant was not run on direct ONT Giraffe at 90 haplotypes (`—`).*

---

## 2. Full 30× `HG002` PacBio HiFi WGS Workflow (`v2.2.0-beta`, 32 vCPUs, GCP `n2-highmem-32`)

| Metric (`7,006,815` reads; `99.43 Gbp`) | `TagAlign v2.2.0-beta` (90-hap HPRC v1.1 + decoys) | `minimap2 v2.31` (1-hap Linear `GRCh38`) |
| :--- | :---: | :---: |
| **One-time offline index build** | `120.7 min` (`7.45 CPU-hr`; `≤20.66 GiB`/shard; `≤103.7 GiB` 6-concurrent bound) | **`56.7 s`** (`11.7 GiB` RAM) |
| **Total aligner compute (OS CPU-hours)** | **`15.08 h`** (`70%` fewer CPU-hours) | `50.31 h` |
| **Aligner wall time (32 vCPUs)** | **`57m 53s`** (`2.22×` faster) | `128m 40s` |
| **End-to-end sorted + indexed BAM** | **`70m 09s`** (`2.01×` faster) | `141m 14s` |
| **Peak aligner RAM (RSS) / mapped index** | `82.69 GiB` RSS (`87.46 GiB` mapped; `89 ms` `mmap`) | **`27.16 GiB`** RSS |
| **Read accounting (`flagstat`, `7,006,815` reads)** | `6,834,448` primary (`97.54%`) + `131,843` decoy + `40,524` no-hit; `0` secondary | `6,986,280` primary (`99.71%`); `1,564,772` secondary |
| **50,499-record SAM/BAM format audit (`--require-md`)** | **`0` defects across all 10 checks** | — |
| **`NIST CMRG v1.00` SVs (`216` SVs, Sniffles2)** | **`94.51%` F1** (`198 TP`, **`5 FP`**, GT `91.41%`; exploratory) | `91.94%` F1 (`194 TP`, `12 FP`, GT `92.27%`) |
| **`GIAB v5.0q` WGS SVs (`28,123` `≥50 bp`, Sniffles2)** | `83.89%` F1 (`91.43%` P / `77.50%` R; GT `82.38%`) | **`85.33%` F1** (`93.22%` P / `78.68%` R; GT `83.63%`) |
| **SNPs outside `SegDups` (`3,244,027` truth)** | `99.9719%` (`699` FP / `1,125` FN) | `99.9773%` (`735` FP / `741` FN) |
| **Indels outside `SegDups` (`514,636` truth)** | `99.1524%` (`3,726` FP / `4,973` FN) | `99.1678%` (`3,677` FP / `4,865` FN) |
| **All SNPs / All Indels (`GIAB v4.2.1`)** | `99.6597%` / `99.0228%` | **`99.9272%` / `99.1572%`** |
| **`SegDups` SNPs (`121,100` truth)** | `91.7558%` (`87.02%` P / `97.04%` R; `17,559` FPs) | **`98.5848%`** (`98.71%` P / `98.46%` R; `1,563` FPs) |

*Note on `vg Giraffe` WGS:* On our full 30× `HG002` HiFi WGS reads, `vg v1.79.0` completed per-sample HPRC `v2.1-eval` preparation in `48m 31s` (`146.14 GiB` peak RAM) before aborting with `Signal 6` (`zipcodes don't have chain offsets for roots`) across three locally autoindexed HPRC graphs in both `vg v1.79.0` and `v1.78.0` (Supplementary Note S2).

---

## Known Limitations & Roadmap

- **Segmental-duplication SNP precision (`87.02%` vs. `98.71%` WGS; recurs on `chr20` HiFi and ONT):** Segmental duplications represent `3.4%` of GIAB v4.2.1 small variants yet account for `97.4%` (`18,977 / 19,482`) of net excess WGS errors. On chromosome 20, TagAlign SD SNP FPs rose sharply from GRCh38 alone (`2` HiFi / `31` ONT) to pangenome panels (`109–112` HiFi / `181–194` ONT). Paralog-aware seeding/chaining, recombination-penalty scoring, and genome-wide simulated MAPQ calibration are the top engineering priorities.
- **Uncompressed haplotype walk tables (`82.69 GiB` WGS RSS; `8.10 GiB` `chr20` at 458 haps):** Move-TAG search rows scale sublinearly (`2.06×`), while uncompressed `hap_walks` + `hap_offsets` represent `37.5%` of the 90-hap WGS index (`32.83 GiB`) and `84.2%` of the 458-hap `chr20` index (`6.82 GiB`). Walk compression is planned to enable whole-genome 458-haplotype alignment on standard nodes.
- **Genome-wide SV F1 (`83.89%` vs. `85.33%`) & generalization beyond `HG002`:** While `HG002` is excluded from all pangenome panels, its reads guided parameter tuning. Next milestones: frozen-code evaluation on held-out donors (e.g., `HG005`), whole-genome GRCh38-only `TagAlign` control, and GIAB v5.0q small-variant evaluation.
- **Output formats & `chrM`:** Outputs linear `GRCh38` coordinates (`SAM`/`PAF`) only (no graph `GAF`/`GAM` output). When the optional `chrUn_decoys` decoy shard is enabled, `chrM` reads are absorbed as unmapped (`FLAG 4`).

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

*(Disk: `~110 GiB` free; peak single-shard RAM: `20.66 GiB` on `chr1`; `--parallel 6` upper bound: `≤103.7 GiB`.)*

### Manual Step-by-Step Build

1. **Obtain per-chromosome HPRC v1.1 GRCh38 GFA files** (`chr1.gfa` … `chr22.gfa`, `chrX.gfa`, `chrY.gfa`, converted from the official HPRC Minigraph–Cactus `.vg` chromosome graphs via `vg convert -f`).
2. **Build each primary shard** (`--pfp` for chromosome-scale graphs; peak single-shard RSS `20.66 GiB` on `chr1`):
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
