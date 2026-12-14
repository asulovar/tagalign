# TagAlign v2.1.2 — Reconciled Empirical Findings & Project Ledger

**Last Updated:** 2026-12-14 (Reconciled against canonical single-source manifest [`benchmarks/v2.1.2_results_manifest.json`](../benchmarks/v2.1.2_results_manifest.json) & independent technical review [`docs/REVIEW_RESPONSE.md`](REVIEW_RESPONSE.md))  
**Repository:** `https://github.com/asulovar/tagalign` (`main` branch; recorded WGS snapshot at `v2.1.2` / `commit 1167af2`; correctness patches staged on `v2.2.0-dev`)  
**Archived Raw Results:** `benchmarks/v2.1.2_snapshot/` and `benchmarks/wgs_full_extracted/`

---

## 1. Recorded 3-Experiment Study Design (GRCh38 Coordinates)

All full-WGS benchmarks were run on a **32-vCPU, `251 GiB` RAM host (`n2-highmem-32`, assumed `$2.10/hr` for cost estimates)**:

1. **Experiment 1 (Full 24-Chromosome 30× `HG002` PacBio HiFi WGS, `7,006,815` reads, `99.43 Gbp`):**
   - Recorded comparison of **`TagAlign v2.1.2`** (allele-frequency-unfiltered HPRC v1.1: `88` sample haplotypes + `GRCh38` + `CHM13` = `90` paths on autosomes/`chrX`, `20` on `chrY`, plus a 25th linear `GRCh38` decoy-sink shard `chrUn_decoys`), **`minimap2 v2.31-r1302`** (linear `GIABv3 GRCh38`), and **`vg giraffe v1.68.0`** (AF-filtered `hprc-v1.1-mc-grch38.d9.gbz`, unweighted minimizers, `--prune-low-cplx`).
   - Evaluated across: (1) per-process index build time, RSS, and disk footprint, (2) aligner elapsed time (while streaming to `samtools sort`), end-to-end sorted+indexed BAM time, GNU `time` user CPU-hours, and peak aligner RSS, (3) stock `DeepVariant 1.8.0` (restricted to autosomal confident BED) + `hap.py v0.3.12` against `GIAB HG002 GRCh38 v4.2.1` small-variant VCF/BED annotated with `GIAB v3.5` stratifications, (4) `Sniffles2` + `Truvari v5.5.0` against both `NIST CMRG v1.00` (`216` dark-gene SVs) and `GIAB v5.0q` WGS SVs (`28,123` truth records with `|len(REF) - len(ALT)| >= 50 bp`), and (5) pairwise and 3-way variant discordance.
2. **Experiment 2 (Small-Window Generalization Probes — `chr20` & `MHC/HLA`):**
   - `HG002` `chr20` ONT `R10.4.1 SUP` (2 threads; `minimap2` log includes index build from FASTA), `HG005` `chr20` PacBio HiFi (`n = 23` TR indels), and simulated `MHC/HLA` leave-one-out (`6,669` reads).
3. **Experiment 3 (`chr21` Haplotype Index Scaling):**
   - Archived `chr21` `1 → 90` logical haplotype build series (`benchmarks/tier4_multichr/tier4_summary.json`) plus a two-release observation comparing HPRC v1.1 (`90` paths) vs HPRC Release 2 `v2.1` (`464` paths) without fitting a power-law exponent.

---

## 2. Experiment 1 — Full 24-Chromosome 30× `HG002` PacBio HiFi Results (`v2.1.2`)

### 2A. Per-Process Index Construction & Disk Footprint (Separate from Alignment)

| Metric | `TagAlign v2.1.2` (24 HPRC v1.1 + decoy) | `vg v1.68.0` (`d9` unweighted) | `minimap2 v2.31` (Linear `GRCh38`) |
| :--- | :---: | :---: | :---: |
| **Index Build Wall Time** | `275.6 min` (`4.59 h`) 24-shard sum; `23.89 min` max (`chr2`); `45.9 min` 6-worker ideal lower bound (+ `4.6 s` decoy + `48 s` router) | `27m 11s` (`.dist` `21m 19s` + unweighted `.min` `5m 52s`; excludes graph build) | **`56.7 s`** |
| **Peak Single-Process Build RSS** | `20.04 GiB` (`chr1`, `90` paths) | `58.7 GiB` (`.dist`; weighted `-W` terminated with `SIGKILL` near `249.8 GiB` on this `251 GiB` host — recorded as a build failure) | **`11.7 GiB`** |
| **On-Disk Index Footprint** | `87.5 GiB` (`85.46 GiB` 25 `.tidx` shards + `2.0 GiB` router) | `14.3 GiB` (`.gbz` + `.dist` + `.min` + `.zipcodes`) | **`5.4 GiB`** |
| **Locus-Unique PFP Phrases** | `95.6%–98.5%` autosomes, `97.4%` `chrX`, `88.4%` `chrY` | N/A | N/A |

### 2B. Alignment Speed, CPU Work, Peak RSS & Cost (32 vCPUs, `7,006,815` Reads)

| Metric | `TagAlign v2.1.2` (HPRC + decoys) | `minimap2 v2.31` (Linear `GRCh38`) | `vg giraffe v1.68.0` (`d9` unweighted) | TagAlign vs Comparators |
| :--- | :---: | :---: | :---: | :--- |
| **Aligner Elapsed (streaming to sort)** | **`62.7 min`** (`3,761 s`) | `128.7 min` (`7,720 s`) | `134.5 min` (`8,072 s`) | **`2.05×` vs `minimap2`**, **`2.15×` vs `vg giraffe`** |
| **End-to-End Sorted + Indexed BAM** | **`77.1 min`** (`4,627 s`) | `141.2 min` (`8,474 s`) | `144.8 min` (`8,688 s`) | **`1.83×` vs `minimap2`**, **`1.88×` vs `vg giraffe`** |
| **Total Aligner CPU Time (CPU-hours)** | **`14.99 h`** (`53,964 s`) | `49.39 h` (`177,793 s`) | `61.55 h` (`221,569 s`) | **`3.29×` less than `minimap2`**, **`4.11×` less than `vg giraffe`** |
| **Peak Aligner RSS** | `85.4 GiB` (`mmap`) | **`27.2 GiB`** | `73.7 GiB` | Trade-off: fastest runtime, highest aligner RSS |
| **VM Cost Estimate (`$2.10/hr` × sorted BAM)** | **`$2.70`** | `$4.94` | `$5.07` | Excludes prior index build & OS page-cache warm-up |

Per-read summed wall-clock stage timers (`TagAlign v2.1.2`, distinct from OS user CPU time `14.99 CPU-hours`): `route = 2,340.9 s`, `seed = 3,491.9 s`, `chain = 514.5 s`, `extend = 48,093.4 s` (total `54,440.7 s = 15.12 thread-hours`; `11.7%` route+seed+chain, `88.3%` extend+project). `chrUn_decoys` absorbed `127,473` decoy/unplaced/random/`chrM` reads (`FLAG 4`).

### 2C. Observed Iterative Release Progression (`v2.0-pre → v2.1.2`, Not Isolated Single-Factor Ablations)

| Build | Aligner Elapsed | User CPU (h) | Autosomal SNP F1 | Autosomal Indel F1 | TR Indel F1 | SegDup SNP FPs | CMRG SV F1 (`216`) | `v5.0q` SV F1 (`28k`) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `v2.0-pre` | `111.4 min` | `6.43` | `99.419%` | `98.519%` | `97.513%` | `31,912` | `93.53%` (`6 FP`) | — |
| `v2.0.0` | `56.9 min` | `15.50` | `99.601%` | `98.601%` | `97.532%` | `18,946` | `93.05%` (`7 FP`) | `83.67%` |
| `v2.1.0` | `107.1 min` | `41.69` | `99.661%` | `98.997%` | `99.303%` | `14,922` | `92.02%` (`14 FP`) | `83.03%` |
| `v2.1.1` | `87.5 min` | `28.10` | `99.654%` | `99.018%` | `99.318%` | `15,676` | `89.93%` (`19 FP`) | `83.15%` |
| **`v2.1.2`** | **`62.7 min`** | **`14.99`** | **`99.653%`** | **`99.015%`** | **`99.319%`** | **`15,829`** | **`93.53%` (`6 FP`)** | **`83.78%`** |

### 2D. Small-Variant Accuracy (`GIAB HG002 GRCh38 v4.2.1` + `v3.5` Stratifications, Stock `DeepVariant 1.8.0`, PASS, `chr1–22`)

| Type & GIAB v3.5 Stratum | `TagAlign v2.1.2` | `minimap2 v2.31` | `vg giraffe v1.68.0` | TagAlign vs `mm2` (pp) | TagAlign vs `vg` (pp) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **SNP — All (`*`, `n = 3,365,127`)** | `99.653%` (`16,583` FP) | **`99.927%`** (`2,298` FP) | `99.777%` (`9,489` FP) | `−0.275 pp` | `−0.125 pp` |
| **SNP — `Easy_NotInDifficult` (`n = 2,752,090`)** | `99.980%` (`181` FP) | **`99.992%`** (`154` FP) | `99.984%` (`299` FP) | `−0.012 pp` | `−0.004 pp` |
| **SNP — `AllDifficult` (`n = 613,037`)** | `98.201%` (`16,403` FP) | **`99.636%`** (`2,145` FP) | `98.853%` (`9,191` FP) | `−1.435 pp` | `−0.652 pp` |
| **SNP — `AllTandemRepeats` (`n = 85,846`)** | `99.472%` (`750` FP) | **`99.851%`** (`193` FP) | `99.008%` (`1,478` FP) | `−0.379 pp` | **`+0.464 pp`** |
| **SNP — `LowMapAndSegDups` (`n = 259,259`)** | `95.977%` (`15,898` FP) | **`99.320%`** (`1,635` FP) | `97.717%` (`7,449` FP) | `−3.343 pp` | `−1.740 pp` |
| **SNP — `SegDups` (`n = 121,100`)** | `91.662%` (P `87.99%`, R `95.65%`, `15,829` FP) | **`98.585%`** (`1,563` FP) | `95.221%` (`7,356` FP) | `−6.923 pp` | `−3.559 pp` |
| **INDEL — All (`*`, `n = 525,469`)** | `99.015%` (`4,743` FP) | **`99.157%`** (`3,790` FP) | `96.672%` (`19,446` FP) | `−0.143 pp` | **`+2.342 pp`** |
| **INDEL — `Easy_NotInDifficult` (`n = 157,827`)** | `99.912%` (`63` FP) | **`99.930%`** (`49` FP) | `99.210%` (`1,842` FP) | `−0.018 pp` | **`+0.702 pp`** |
| **INDEL — `AllDifficult` (`n = 367,853`)** | `98.627%` (`4,681` FP) | **`98.823%`** (`3,742` FP) | `95.590%` (`17,623` FP) | `−0.196 pp` | **`+3.037 pp`** |
| **INDEL — `AllTandemRepeats` (`n = 109,630`)** | `99.319%` (`636` FP) | **`99.406%`** (`534` FP) | `94.886%` (`6,722` FP) | `−0.087 pp` | **`+4.433 pp`** |
| **INDEL — `LowMapAndSegDups` (`n = 17,528`)** | `95.544%` (`1,014` FP) | **`99.043%`** (`124` FP) | `96.069%` (`791` FP) | `−3.500 pp` | `−0.525 pp` |
| **INDEL — `SegDups` (`n = 10,833`)** | `93.116%` (`995` FP) | **`98.651%`** (`113` FP) | `94.333%` (`696` FP) | `−5.535 pp` | `−1.217 pp` |

*SNP FP concentration:* Across all autosomal benchmarked regions, `TagAlign` has `16,583 − 2,298 = +14,285` excess SNP FPs relative to `minimap2`; the `SegDups` stratum alone accounts for `15,829 − 1,563 = +14,266` (numerical residual `19`).

### 2E. Structural Variant Accuracy (`Sniffles2` + `Truvari v5.5.0`)

| SV Benchmark | Metric | `TagAlign v2.1.2` | `minimap2 v2.31` | `vg giraffe v1.68.0` |
| :--- | :--- | :---: | :---: | :---: |
| **`NIST CMRG v1.00`** (`216` SVs) | F1 / Prec / Rec | **`93.53%`** / **`97.01%`** / **`90.28%`** (`TP-base = TP-comp = 195`, `FP = 6`, `FN = 21`, GT `91.79%`) | `91.94%` / `94.17%` / `89.81%` (`TP = 194`, `FP = 12`, `FN = 22`, GT `92.27%`) | `84.86%` / `84.09%` / `85.65%` (`TP = 185`, `FP = 35`, `FN = 31`, GT `92.97%`) |
| **`GIAB v5.0q` WGS** (`28,123` `>=50 bp`, `--pick ac`) | F1 / Prec / Rec | `83.78%` / `91.39%` / `77.34%` (`TP-base = 21,750`, `TP-comp = 19,603`, `FP = 1,848`, `FN = 6,373`, GT `82.45%`) | **`85.33%`** / **`93.22%`** / **`78.68%`** (`TP-base = 22,126`, `TP-comp = 20,123`, `FP = 1,463`, `FN = 5,997`, GT `83.63%`) | `76.49%` / `80.30%` / `73.02%` (`TP-base = 20,535`, `TP-comp = 18,435`, `FP = 4,523`, `FN = 7,588`, GT `81.65%`) |
| **Raw `Sniffles2` PASS Calls** | `INS / DEL / DUP / INV / BND` | `14,391 / 10,494 / 0 / 3 / 39` (`24,927`) | `14,317 / 10,830 / 154 / 83 / 326` (`25,710`) | `14,998 / 12,396 / 0 / 0 / 0` (`27,394`) |

### 2F. Pairwise & 3-Way Discordance (with Archived Venn Denominator Audit)

- **vs `minimap2 v2.31`:**
  - **SNPs:** Shared TP `3,357,205` | `TagAlign`-only TP `1,063` | `minimap2`-only TP `5,318` | Both FN `1,582` *(cell sum `3,365,168` vs `hap.py` `TRUTH.TOTAL = 3,365,127`, union surplus `+41` due to split representations)*.
  - **Indels:** Shared TP `519,609` | `TagAlign`-only TP `274` | `minimap2`-only TP `818` | Both FN `4,981` *(cell sum `525,682` vs `hap.py` `TRUTH.TOTAL = 525,469`, union surplus `+213`)*.
  - **CMRG SVs (`216`):** Shared TP `190` | `TagAlign`-only TP `5` (`ABR` ×2, `EEF1A2`, `SLC6A3`, `LMF1` `0|1`) vs `minimap2`-only TP `4` (`LMF1` `1|0`, `HNF1A`, `GTF2IRD2`, `GPI`) — two-sided exact paired sign test `p = 1.0` on recall; `FP`: `6` vs `12`.
- **vs `vg giraffe v1.68.0`:**
  - **SNPs:** All-3 TP `3,354,898` | `TagAlign` TP / `vg` FN `2,725` | `vg` TP / `TagAlign` FN `4,041` | `TagAlign` unique over both: `418` | `vg` SNP FPs absent in `TagAlign`: `5,467`.
  - **Indels:** All-3 TP `498,711` | `TagAlign` TP / `vg` FN `21,039` vs `vg` TP / `TagAlign` FN `10,737` | `TagAlign` unique over both: `141` | `vg` indel FPs absent in `TagAlign`: `17,847`.
  - **CMRG SVs:** `TagAlign` TP / `vg` FN `16` vs `vg` TP / `TagAlign` FN `6` | `TagAlign` unique over both: `3` | `FP`: `6` vs `35`.

---

## 3. Small-Window Probes & `chr21` Haplotype Scaling

- **Simulated `MHC/HLA` Leave-One-Out (`6,669` reads):** Standard (`≥50%` overlap & strand) `99.10%` (`TagAlign`) vs `97.90%` (`vg`) vs `97.36%` (`mm2`); strict (`≥80%` overlap & `≤50 bp` endpoint) `98.46%` vs `97.35%` vs `96.57%`; `MAPQ ≥60` errors `33/6,363` (`0.52%`) vs `85/5,928` (`1.43%`) vs `124/6,587` (`1.88%`).
- **`HG002` ONT `R10.4.1 SUP` (`chr20` window, 2 threads):** All SNPs `96.27%` vs `91.47%` (`n = 2,408`); `SegDups` SNPs `80.81%` vs `65.35%` (`n = 438`: `118 FP / 61 FN` vs `415 FP / 25 FN`, trading recall for precision). Note `minimap2`'s archived wall log includes FASTA index build.
- **`HG005` PacBio HiFi (`chr20` window, HPRC-external donor):** All SNPs `93.80%` vs `91.59%` (`n = 1,439`); All Indels `92.27%` vs `91.36%` (`n = 144`); `AllTandemRepeats` Indels `100.00%` vs `92.15%` (`n = 23`: `0 FP / 0 FN` vs `3 FP / 1 FN`).
- **`chr21` Haplotype Scaling:** Archived `1 → 90` series (`tier4_summary.json`): input bases `68.25×` (`46.71 → 3,188.06 Mbp`), Move rows `1.95×` (`26.53M → 51.64M`), index bytes `2.82×` (`570.1 MB → 1.605 GB` = `1.495 GiB`). Two-release observation (no power-law fit): HPRC v1.1 `chr21` (`90` paths, `51.64M` rows, `1.553 GiB`) vs HPRC R2 `v2.1` `chr21` (`464` paths, `90.01M` rows, `~6.0G`, `12.83 GiB` build RAM, `25.5 min`).

---

## 4. Remaining Limitations & Next Validation Steps

1. **`SegDups` SNP precision (`87.99%` precision, `95.65%` recall, `91.66%` F1 vs `minimap2` `98.58%` F1):** Disentangle router candidate inclusion (Top-1/2/6 vs exhaustive), unmasked `GRCh38` false duplications in HPRC v1.1, and stock `DeepVariant` training bias on independently labeled paralog reads.
2. **Complex rearrangements (`DUP=0, INV=3` raw calls vs `minimap2` `154/83`; `vg giraffe` `0/0`):** Requires dedicated split-read rearrangement chaining and class-specific truth evaluation.
3. **Matched cloud WGS rerun for `v2.2.0-dev`:** Validate the `v2.2.0-dev` correctness fixes (removed unverified fallback, `TAGIDX06` fragment boundaries, order-invariant zero-vote routing, MAPQ reversal fix) under equal-terms multi-trial controls (`-F 2304`, `--secondary=no`, randomized cold/warm cache blocks).
