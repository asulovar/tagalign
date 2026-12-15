# TagAlign

**CPU-first long-read alignment to human pangenomes using a sampled Move-TAG index**

[![CI](https://github.com/asulovar/tagalign/actions/workflows/ci.yml/badge.svg)](https://github.com/asulovar/tagalign/actions/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Language: Rust](https://img.shields.io/badge/Rust-2024%20Edition-orange.svg)](Cargo.toml)

`TagAlign` is a fast, CPU-first long-read aligner (PacBio HiFi `-x hifi`, Oxford Nanopore `-x ont`, and ONT duplex `-x ont-duplex`) built on a compressed, sampled Move-TAG index over graph-derived haplotype walks from a pangenome GFA. It aligns without traversing graph edges during seeding and chaining and projects alignments onto linear reference coordinates (`GRCh38`, emitting `SAM` or `PAF`; pipe to `samtools` to produce `BAM`).

In a single recorded 30× `HG002` PacBio HiFi whole-genome run (`7,006,815` reads, `99.43 Gbp`, 32 vCPUs, `251 GiB` RAM), `TagAlign v2.1.2` against 24 allele-frequency-unfiltered HPRC v1.1 shards plus a 194-contig `GRCh38` decoy shard completed the aligner stage (streaming to `samtools sort`) in **`62.7 min`** (`77.1 min` sorted+indexed BAM; `14.99 CPU-hours`) versus **`128.7 min`** (`141.2 min` sorted+indexed BAM; `49.39 CPU-hours`) for `minimap2 v2.31` against linear `GRCh38`, with variant-calling accuracy close to `minimap2` outside segmental duplications (`99.01%` vs `99.16%` autosomal indel F1; `99.98%` vs `99.99%` easy-region SNP F1; `93.53%` vs `91.94%` NIST CMRG dark-gene SV F1). `TagAlign` used more alignment RAM (`85.4 GiB` vs `27.2 GiB`) and trailed `minimap2` on SNP precision in segmental duplications (`87.99%` precision, `95.65%` recall, `91.66%` F1 vs `98.58%` F1). An overall accuracy improvement over linear alignment from the pangenome is not yet demonstrated genome-wide.

For long-read `vg giraffe`, Chang et al. (2025) report accuracy slightly above `minimap2` using HPRC Release 2 graphs and a Giraffe-trained DeepVariant model; a matched benchmark in that recommended configuration is planned as future work and is not included in the beta table below.

> **Versioning note:** The WGS metrics below are from the immutable archived **`v2.1.2`** cloud snapshot (`commit 1167af2`, [`benchmarks/v2.1.2_results_manifest.json`](benchmarks/v2.1.2_results_manifest.json)). The current branch (`v2.2.0-dev`) fixes four correctness bugs discovered during audit (removing an unverified extension fallback that could emit an all-match CIGAR with `NM:i:0`, adding `TAGIDX06` fragment-boundary isolation, making zero-vote routing manifest-order-invariant, and fixing MAPQ reversal clamping) and is currently being re-benchmarked end to end on rebuilt `TAGIDX06` shards before tagging `v2.2.0-beta`.

---

## Recorded 30× `HG002` HiFi WGS Summary (Single Recorded Run, `v2.1.2`, 32 vCPUs)

| Metric | `TagAlign v2.1.2` (HPRC v1.1 + decoys) | `minimap2 v2.31` (Linear `GRCh38`) |
| :--- | :---: | :---: |
| **Aligner elapsed (streaming to sort)** | **`62.7 min`** (`2.05×` vs mm2) | `128.7 min` |
| **End-to-end sorted + indexed BAM** | **`77.1 min`** (`1.83×` vs mm2) | `141.2 min` |
| **Total aligner CPU time (CPU-hours)** | **`14.99 h`** (`3.29×` less than mm2) | `49.39 h` |
| **Primary mapped reads (`7,006,815` total)** | `98.18%` (`6,879,342` mapped; `127,473` unmapped/decoy) | **`99.71%`** (`6,986,280` mapped) |
| **Peak aligner RSS** | `85.4 GiB` | **`27.2 GiB`** |
| **Peak single-process index-build RSS** | `20.0 GiB` (max shard `chr1`) | **`11.7 GiB`** |
| **Autosomal `Easy` SNP / Indel F1** | `99.98%` / `99.91%` | **`99.99%` / `99.93%`** |
| **Autosomal `All` SNP / Indel F1** | `99.65%` / `99.01%` | **`99.93%` / `99.16%`** |
| **Autosomal `AllTandemRepeats` Indel F1** | `99.32%` (`−0.09 pp`) | **`99.41%`** |
| **Autosomal `SegDups` SNP P / R / F1** | `87.99%` / `95.65%` / `91.66%` | **`98.71%` / `98.46%` / `98.58%`** |
| **`NIST CMRG v1.00` SV F1 (`216` SVs)** | **`93.53%`** (`195 TP`, `6 FP`) | `91.94%` (`194 TP`, `12 FP`) |
| **`GIAB v5.0q` WGS SV F1 (`28,123` `≥50 bp`)** | `83.78%` (`1,848 FP`, `−1.55 pp`) | **`85.33%`** (`1,463 FP`) |

*Table footnotes & abbreviations:* **Sample & data:** `HG002` PacBio HiFi 30× WGS (`7,006,815` reads, `99.43 Gbp`; subsampled from a `pbmm2` BAM with `samtools view -F 2308`). **HPRC v1.1:** Human Pangenome Reference Consortium release 1.1 (`44` diploid assemblies + `GRCh38`/`CHM13` = `90` paths on autosomes/`chrX`, `20` on `chrY`). **CPU-hours:** total user-space CPU time summed across all 32 worker threads. **RSS:** peak resident set size (physical RAM). **GIAB:** Genome in a Bottle (`v4.2.1` small-variant truth + `v3.5` genomic stratifications via stock `DeepVariant 1.8.0` and `hap.py v0.3.12`). **SegDups:** segmental duplications (`≥1 kb`, `≥90%` sequence identity). **P / R / F1:** precision, recall, and harmonic-mean F1 score (`pp` = percentage points). **CMRG:** NIST Challenging Medically Relevant Genes (`216` dark-gene SVs); **GIAB v5.0q:** whole-genome draft SV truth (`28,123` SVs `≥50 bp`); both evaluated with stock `Sniffles2` + `Truvari v5.5.0` (`--pick ac` on `v5.0q`: `TagAlign` `TP-base = 21,750`, `TP-comp = 19,603`; `minimap2` `TP-base = 22,126`, `TP-comp = 20,123`).

- **Technical White Paper:** [`docs/manuscript.md`](docs/manuscript.md) and print-ready PDF [`docs/TagAlign_v2.1.2_Manuscript.pdf`](docs/TagAlign_v2.1.2_Manuscript.pdf) (figures + CSV source tables in [`docs/figures/`](docs/figures/))
- **Single-Source Results Manifest:** [`benchmarks/v2.1.2_results_manifest.json`](benchmarks/v2.1.2_results_manifest.json) (rebuilt directly from tracked raw logs in `benchmarks/wgs_full_extracted/` via `python3 scripts/build_v212_manifest.py`)
- **Review Response & Patch Audit:** [`docs/REVIEW_RESPONSE.md`](docs/REVIEW_RESPONSE.md)

---

## Known Limitations

- **No genome-wide accuracy advantage over linear alignment yet demonstrated:** On `HG002` HiFi WGS, `TagAlign` trails `minimap2` on genome-wide SNPs, indels, and GIAB v5.0q SVs; its primary demonstrated advantage today is alignment wall time and CPU-hours on a compressed multi-haplotype index.
- **Segmental duplication SNP precision:** On full 24-chromosome `HG002` HiFi, `TagAlign v2.1.2` records `87.99%` precision (`95.65%` recall, `91.66%` F1) in `SegDups`, accounting for `14,266` of its `14,285` excess autosomal SNP FPs relative to `minimap2`.
- **Peak alignment RAM:** Memory-mapping all 25 shards (`85.5 GiB` shards + `2.0 GiB` router) requires `~85.4 GiB` resident RAM on a 32-vCPU host (`--tag-rate 32` reduces disk/memory footprint).
- **Complex rearrangement classes:** In `Sniffles2` output, `TagAlign v2.1.2` reports `0 DUP` and `3 INV` calls (vs `154 DUP` and `83 INV` for `minimap2`).
- **Output formats & `chrM`:** Outputs linear `GRCh38` coordinates (`SAM`/`PAF`) only (no graph `GAF`/`GAM` output). When the optional `chrUn_decoys` decoy shard is enabled, `chrM` reads are absorbed as unmapped (`FLAG 4`).
- **Base-modification tag passthrough (`-y`):** `-y` copies `MM`/`ML` auxiliary tags from FASTQ read headers into SAM records, but round-trip compatibility with downstream methylation callers (`modkit`, `pb-CpG-tools`) has not yet been benchmarked end to end.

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

[`scripts/build_hprc_wgs_index.sh`](scripts/build_hprc_wgs_index.sh) downloads all 24 public HPRC v1.1 Minigraph–Cactus `GRCh38` chromosome graphs, builds all `TAGIDX06` shards in parallel (plus the optional 25th linear decoy-sink shard when `--ref-fa` is passed), and compiles the unified `TAGRTR01` WGS router:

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
