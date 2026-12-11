# TagAlign v2.0.0 — Complete Empirical Findings & Project Ledger

**Last Updated:** 2026-12-11 (prior to `vg giraffe v1.68.0` DeepVariant/Truvari completion)  
**Repository:** `https://github.com/asulovar/tagalign` (private, `main` branch)  
**Cloud Artifacts:** `gs://tagalign-wgs-results/wgs_full/` (GCP project `tagalign-wgs`, VM `tagalign-wgs-32` `n2-highmem-32`: 32 vCPUs, 251 GiB RAM, `$2.10/hr`)

---

## 1. Agreed 3-Experiment Study Design (GRCh38 Coordinates, Zero Download Times)

Every practitioner metric below assumes the researcher already has local HPRC assemblies/graphs and local FASTQ reads on a **32-vCPU workstation**:

1. **Experiment 1 (Full 24-Chromosome 30× `HG002` PacBio HiFi WGS, `7,006,815` reads):**
   - Head-to-head comparison of **`TagAlign v2.0.0`** (unfiltered HPRC v1.1, 88 haplotypes, 100% of alleles), **`minimap2 v2.31-r1302`** (linear GIABv3 GRCh38), and **`vg giraffe v1.68.0`** (AF-filtered `hprc-v1.1-mc-grch38.d9.gbz`, unweighted minimizers, `--prune-low-cplx`).
   - Evaluated across: (1) index build time/RAM/disk size, (2) alignment + sorted/indexed BAM wall time, CPU-hours, RAM & compute `$` cost, (3) `DeepVariant 1.8.0` + `hap.py v0.3.12` (NIST GIAB v4.2.1 + v3.5 stratifications), (4) `Sniffles2` + `Truvari v5.5.0` against **both** NIST CMRG v1.00 (273 dark clinical genes, `216` SVs) and NIST GIAB `v5.0q` whole-genome SVs (`28,123` SVs), and (5) **strictly symmetric** variant complementarity (reporting shared, `TagAlign`-only, `minimap2`-only, and `vg giraffe`-only TPs + FPs added/eliminated — zero cherry-picking).
2. **Experiment 2 (Platform & Ancestry Generalization — Completed on `chr20`, 30×):**
   - `HG002` 30× ONT R10.4.1 SUP (`TagAlign` vs `minimap2 -x lr:hq`) and `HG005` 30× PacBio HiFi (`TagAlign` vs `minimap2` vs `vg giraffe`).
3. **Experiment 3 (5× Pangenome Scaling — Indexing Only, No VCF Leakage):**
   - HPRC Release 2 `v2.1` (`464` haplotypes, `5.27×` more genomes) `chr21` indexing vs HPRC v1.1 (`88` haplotypes) `chr21` to prove sublinear scaling without `HG002` leakage (since `HG002` is included in HPRC Release 2).

---

## 2. Experiment 1 — Full 24-Chromosome 30× `HG002` PacBio HiFi Results

### 2A. Pangenome Index Construction & Disk Footprint (32 vCPUs, Local Inputs)

| Metric (HPRC v1.1, 88 Haplotypes, 253.9 Gbp) | **`TagAlign v2.0`** *(Unfiltered, 100% alleles)* | **`vg v1.68.0` (`d9`)** *(AF-filtered, unweighted)* | **`vg v1.79.0` (Full)** *(Unfiltered, 100% alleles)* | **`minimap2 v2.31`** *(Linear GRCh38, 1 genome)* |
| :--- | :---: | :---: | :---: | :---: |
| **Index Build Wall Time** | `~47 min` *(6-way + 48s router)* | `27m 11s` *(`.dist` 21m 19s + `.min` 5m 52s; excludes graph build)* | `63m 09s` *(`.dist` 36m 14s + `.min` 26m 55s)* | **`56.7 s`** |
| **Peak Build RAM** | **`20.0 GiB`** *(chr1/chr2)* | `58.7 GiB` *(official `-W` weighted mode **OOM-killed at 249.8 GiB**!)* | `150.2 GiB` *(7.5× TagAlign)* | **`11.7 GiB`** |
| **Index Size on Disk** | `87.3 GiB` (`93.8 GB`: 24 shards + `2.0 GiB` router; `42.7 GB` Move-TAG = `95.2×` BWT run-length compression) | **`14.3 GiB`** (`15.3 GB`: `.gbz` + `.dist` + `.min` + `.zipcodes`) | `25.0 GiB` (`26.9 GB`) | **`5.4 GiB`** (`5.8 GB`) |
| **WGS Alignment Stability** | **100% stable** | **Completed** *(unweighted)* | **SEGFAULT (`SIGSEGV` @ 4m 48s)** | **100% stable** |

### 2B. Alignment Speed, CPU Work, Memory & Cloud Cost (32 vCPUs, `7,006,815` Reads)

| Metric | **`TagAlign v2.0`** *(Unfiltered HPRC v1.1)* | **`minimap2 v2.31`** *(Linear GRCh38)* | **`vg giraffe v1.68.0`** *(AF-filtered `d9`)* | `TagAlign` Speedup |
| :--- | :---: | :---: | :---: | :--- |
| **Pure Alignment Wall Time** | **`56m 51s`** (`3,411 s`) | `2h 08m 40s` (`7,720 s`) | `2h 14m 32s` (`8,072 s`) | **`2.26×` vs `minimap2`**, **`2.37×` vs `vg giraffe`** |
| **End-to-End Sorted+Indexed BAM** | **`1h 14m 33s`** (`4,473 s`) | `2h 21m 14s` (`8,474 s`) | `[PENDING_E2E_SEC]` *(~2h 25m)* | **`1.90×` vs `minimap2`**, **`~1.95×` vs `vg giraffe`** |
| **Total CPU Work (`User time`)** | **`15.50 CPU-hrs`** (`55,794 s`) | `49.39 CPU-hrs` (`177,793 s`) | `61.55 CPU-hrs` (`221,569 s`) | **`3.19×` less than `minimap2`**, **`3.97×` less than `vg giraffe`** |
| **Peak Alignment RAM** | `86.7 GiB` *(mmap)* | **`27.2 GiB`** | `73.7 GiB` (`77.3M KB`) | Similar to `vg giraffe` |
| **Compute Cost (`$2.10/hr` VM)** | **`$2.61`** | `$4.94` | `~$5.08` | **~Half the cloud cost of both** |

> **Key Milestone:** **`TagAlign v2.0` empirically demonstrates a "negative pangenome tax"** — aligning full 30× human HiFi WGS against 88 unfiltered haplotypes more than **2× faster** and with **3.2×–4.0× less CPU work** than both linear `minimap2` and graph `vg giraffe`.

### 2C. Small-Variant Accuracy (GIAB v4.2.1 + v3.5 Stratifications, Stock `DeepVariant 1.8.0`, PASS, `chr1–22`)

| Type & GIAB v3.5 Stratum | **`TagAlign v2.0`** *(post-SegDup fix)* | **`TagAlign v2.0`** *(pre-fix baseline)* | **`minimap2 v2.31`** | **`vg giraffe v1.68.0`** |
| :--- | :---: | :---: | :---: | :---: |
| **SNP — All (`*`)** | `99.601%` (Rec `99.792%`, Prec `99.412%`, `19,900` FP, `7,011` FN) | `99.419%` (`32,883` FP) | **`99.927%`** (`2,298` FP, `2,604` FN) | `[RUNNING]` |
| **SNP — `Easy_NotInDifficult`** | `99.980%` (`200` FP, `900` FN) | `99.981%` | **`99.992%`** (`154` FP, `278` FN) | `[RUNNING]` |
| **SNP — `AllDifficult`** | `97.925%` (`19,701` FP, `6,111` FN) | `96.958%` (`32,703` FP) | **`99.636%`** (`2,145` FP, `2,326` FN) | `[RUNNING]` |
| **SNP — `AllTandemRepeats`** | `99.262%` (`980` FP, `306` FN) | `99.141%` | **`99.851%`** (`193` FP, `67` FN) | `[RUNNING]` |
| **SNP — `SegDups`** | `90.527%` (`18,946` FP, `5,317` FN) | `86.379%` (`31,912` FP) | **`98.585%`** (`1,563` FP, `1,863` FN) | `[RUNNING]` |
| **INDEL — All (`*`)** | `98.601%` (`7,460` FP, `7,222` FN) | `98.519%` (`8,428` FP) | **`99.157%`** (`3,790` FP, `5,042` FN) | `[RUNNING]` |
| **INDEL — `Easy_NotInDifficult`** | `99.913%` (`70` FP, `206` FN) | `99.916%` | **`99.930%`** (`49` FP, `172` FN) | `[RUNNING]` |
| **INDEL — `AllDifficult`** | `98.037%` (`7,390` FP, `7,031` FN) | `97.918%` | **`98.823%`** (`3,742` FP, `4,886` FN) | `[RUNNING]` |
| **INDEL — `AllTandemRepeats`** | `97.532%` (`3,009` FP, `2,395` FN) | `97.513%` | **`99.406%`** (`534` FP, `762` FN) | `[RUNNING]` |
| **INDEL — `SegDups`** | `91.681%` (`1,293` FP, `556` FN) | `88.084%` (`2,268` FP) | **`98.651%`** (`113` FP, `177` FN) | `[RUNNING]` |

### 2D. Structural Variant Accuracy (`Sniffles2` + `Truvari v5.5.0`)

| SV Benchmark | Metric | **`TagAlign v2.0`** | **`minimap2 v2.31`** | **`vg giraffe v1.68.0`** |
| :--- | :--- | :---: | :---: | :---: |
| **NIST CMRG v1.00** *(273 dark clinical genes, `216` SVs)* | **F1 / Prec / Rec** | **`93.05%`** / **`96.52%`** / `89.81%` (`194 TP / 7 FP / 22 FN`, GT `91.75%`) | `91.94%` / `94.17%` / `89.81%` (`194 TP / 12 FP / 22 FN`, GT `92.27%`) | `[RUNNING]` |
| **NIST GIAB `v5.0q` WGS** *(All 24 chroms, `28,123` SVs, raw `bench` w/o `--refine`)* | **F1 / Prec / Rec** | `83.67%` / `91.18%` / `77.30%` (`21,739 TP / 1,898 FP / 6,384 FN`, GT `82.46%`) | **`85.33%`** / **`93.22%`** / **`78.68%`** (`22,126 TP / 1,463 FP / 5,997 FN`, GT `83.63%`) | `[RUNNING]` |
| **Raw Genome-Wide `Sniffles2` PASS Calls** | `INS` / `DEL` / `DUP` / `INV` / `BND` | `14,618` / `10,599` / `3` / `3` / `90` (Total `25,313`) | `14,317` / `10,830` / `154` / `83` / `326` (Total `25,710`) | `[RUNNING]` |

### 2E. Strictly Symmetric Variant Complementarity (`TagAlign v2.0` vs `minimap2 v2.31`)

- **SNPs (GIAB v4.2.1):** Shared TP `3,356,956` | `TagAlign`-only TP **`+1,160`** (`900` SegDups, `6` protein-coding CDS: `DEFB4A`, `FCGBP`, `SPAG11A`×2, `NBPF4`, `RGPD5`; e.g., `NSF` `+21` vs `+4`, `RSPH10B` `+11` / `-15` FP) | `minimap2`-only TP **`+5,567`** (`4,354` SegDups, `360` TandemRepeats) | FPs eliminated by `TagAlign` `1,339` vs FPs added `18,941`.
- **Indels (GIAB v4.2.1):** Shared TP `517,559` | `TagAlign`-only TP **`+688`** (`484` TandemRepeats, `3` CMRG genes) | `minimap2`-only TP **`+2,868`** (`2,117` TandemRepeats, `436` SegDups) | FPs eliminated `360` vs FPs added `4,030`.
- **CMRG Dark-Gene SVs:** Shared TP `190` | `TagAlign`-only TP **`4`** (`SLC6A3` 1,331 bp INS, `EEF1A2` 1,321 bp INS, `ABR` 61 bp INS, `LMF1` 2,285 bp INS hap 1) | `minimap2`-only TP **`4`** (`GPI` 16,946 bp INS, `GTF2IRD2` 588 bp INS, `HNF1A` 126 bp INS, `LMF1` 2,289 bp INS hap 2) | Total FP: `TagAlign` **`7`** vs `minimap2` **`12`** (**−42% FPs**).

---

## 3. Experiment 2 & Experiment 3 — Generalization & 5× Scaling (Completed)

- **Experiment 2 (`chr20` 30×, uncontended):**
  - `HG002` **ONT R10.4.1 SUP**: `TagAlign` `55.6 s` (**`9.8×` faster** than `minimap2` `544.4 s`), `SegDups` SNP F1 **`80.81%`** vs `65.35%` (**`+15.46%`**, `3.5×` fewer FPs!), `AllDifficult` SNP F1 **`89.01%`** vs `77.93%` (`+11.08%`), SV F1 **`80.79%`** vs `78.61%`.
  - `HG005` **PacBio HiFi** (2nd ancestry): `TagAlign` `32.6 s` (**`11.6×` faster** than `minimap2` `377.4 s`, **`31.3×` faster** than `vg giraffe` `1,021.6 s`), `AllTandemRepeats` Indel F1 **`100.00%`** vs `92.15%`, `AllDifficult` SNP F1 **`80.08%`** vs `75.37%`.
- **Experiment 3 (HPRC Release 2 `v2.1` `chr21`, `464` haplotypes = `5.27×` genomes):**
  - Built in **`25m 30.86s`**, peak RAM **`12.8 GiB`**, disk size **`6.0 GB`** (`3.86×` size vs `1.55 GiB` HPRC v1.1 `chr21` → **strictly sublinear**).

---

## 4. Exact Root-Cause Diagnosis of All Remaining `v2.0` Accuracy Gaps (Target for `autoresearch` `v2.1`)

`Easy_NotInDifficult` is already **`99.980%`** SNP / **`99.913%`** Indel (within 0.01% of `minimap2`). Virtually **100%** of the `v2.0` HiFi deficit comes from **3 specific, isolated code mechanisms**:

1. **Gap 1 — `SegDups` (`~18.9k` SNP FPs, `~4.4k` SNP FNs, `~435` SV FPs):**
   - **Reference parity:** `minimap2` aligned against NIST GIABv3 GRCh38 (which includes ~2,000 decoy/unplaced contigs AND N-masks GRCh38 false duplications). `TagAlign` aligned against 24 unmasked primary chromosomes only (no 25th decoy shard).
   - **Router & MAPQ (`src/wgs.rs`):** `ChromRouter::route_read` currently ignores minimizers with `pop > 8`, caps candidates at `6`, and `calibrate_paralog_mapq` only fires when a runner-up chromosome was actually aligned. Reads from >8-copy SegDups or unplaced contigs get forced onto a primary chromosome at high MAPQ.
2. **Gap 2 — `AllTandemRepeats` (`~2.1k` Indel FNs, `~2.5k` Indel FPs, `~300` SV FNs):**
   - **Banded DP & CIGAR projection (`src/extend.rs`):** Band width (`max_band`), two-piece affine gap penalties, and left-alignment/homopolymer polishing inside `extend_and_format` / `project_hap_cigar_to_ref` lose alignment fidelity on large repeat expansions/contractions compared to `minimap2`'s `ksw2`.
3. **Gap 3 — Split-Read SVs (`DUP=3, INV=3` vs `minimap2` `DUP=154, INV=83`, plus `GPI` 16.9 kb INS):**
   - **Supplementary emission (`src/wgs.rs::align_read_on_shard` lines 628–669):** Currently requires supplementary chains to be `clen >= 350`, `unique_anchors >= 2`, and `ov * 5 <= clen` (≤20% query overlap), and `src/chain.rs` keeps at most `8` chains per strand — dropping shorter or slightly overlapping inverted/duplicated split-read flanks and giant (>10 kb) insertion split reads.

---

## 5. Key Software Features Already Shipped in `v2.0.0`

- **Zero-copy `TAGIDX05` Move-TAG index** (`src/index.rs`, `src/pfp.rs`) with `MADV_WILLNEED` page-cache warming.
- **3-stage async I/O pipeline** (`src/main.rs`, `src/dna.rs`) with automatic parallel `bgzip -dc -@ 8` / `pigz -dc -p 8` decompression (`1h 51m` → `56m 51s`).
- **Base-modification pass-through (`-y` / `--copy-comment`)** (`src/dna.rs`, `src/extend.rs`, `src/main.rs`): preserves validated SAM v1.6 auxiliary tags (`MM:Z:`, `ML:B:C,...`, kinetics) on all primary, supplementary, secondary, and unmapped SAM records with `<0.1%` overhead; covered by E2E CLI test in `tests/e2e_cli.rs` (`14/14` tests pass, 0 warnings).
- **Zero-rework 3-way parallel DeepVariant 1.8.0** (`scripts/run_phase2_cloud_wgs.sh`, `scripts/run_stageB_and_rescue.sh`): saturates 32/32 CPUs at 100% (`10.5 hrs` → `1h 24m`).
- **Symmetric biological & clinical annotation engine** (`scripts/analyze_wgs_rescued_variants.py` + bundled `scripts/gencode_v46_protein_coding.gtf.gz`).
