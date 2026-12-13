# TagAlign v2.1.2 — Complete Empirical Findings & Project Ledger

**Last Updated:** 2026-12-12 (Final 3-way `TagAlign v2.1.2` vs `minimap2 v2.31` vs `vg giraffe v1.68.0` full 24-chr WGS locked in)  
**Repository:** `https://github.com/asulovar/tagalign` (`main` branch, tag `v2.1.2`)  
**Archived Results:** `gs://tagalign-wgs-results/wgs_full/` (`wgs_full_benchmarks.tar.gz`, `wgs_vcfs.tar.gz`, `igv_slices.tar.gz`)

---

## 1. Agreed 3-Experiment Study Design (GRCh38 Coordinates)

All full-WGS benchmarks were run on a **32-vCPU workstation (`n2-highmem-32`, 251 GiB RAM, `$2.10/hr`)**:

1. **Experiment 1 (Full 24-Chromosome 30× `HG002` PacBio HiFi WGS, `7,006,815` reads, `99.43 Gbp`):**
   - Head-to-head comparison of **`TagAlign v2.1.2`** (unfiltered HPRC v1.1, 88 haplotypes, 100% of alleles + 25th linear GRCh38 decoy-sink shard `chrUn_decoys`), **`minimap2 v2.31-r1302`** (linear GIABv3 GRCh38), and **`vg giraffe v1.68.0`** (AF-filtered `hprc-v1.1-mc-grch38.d9.gbz`, unweighted minimizers, `--prune-low-cplx`).
   - Evaluated across: (1) index build time/RAM/disk size, (2) alignment + sorted/indexed BAM wall time, CPU-hours, RAM & compute cost, (3) stock `DeepVariant 1.8.0` + `hap.py v0.3.12` (NIST GIAB v4.2.1 + v3.5 stratifications), (4) `Sniffles2` + `Truvari v5.5.0` against **both** NIST CMRG v1.00 (273 dark clinical genes, `216` SVs) and NIST GIAB `v5.0q` whole-genome SVs (`28,123` SVs), and (5) **strictly symmetric** 3-way variant complementarity (shared, `TagAlign`-only, `minimap2`-only, and `vg giraffe`-only TPs + FPs eliminated/added).
2. **Experiment 2 (Platform & Ancestry Generalization — `chr20`, 30×):**
   - `HG002` 30× ONT R10.4.1 SUP (`TagAlign -x ont` vs `minimap2 -x lr:hq`), `HG005` 30× PacBio HiFi (`TagAlign` vs `minimap2` vs `vg giraffe`), and `MHC/HLA` leave-one-out (`6,669` reads).
3. **Experiment 3 (5× Pangenome Scaling — Indexing Only, No VCF Leakage):**
   - HPRC Release 2 `v2.1` (`464` haplotypes, `5.27×` more genomes) `chr21` indexing vs HPRC v1.1 (`88` haplotypes) `chr21`.

---

## 2. Experiment 1 — Full 24-Chromosome 30× `HG002` PacBio HiFi Results

### 2A. Pangenome Index Construction & Disk Footprint (32 vCPUs)

| Metric (HPRC v1.1, 88 Haplotypes, 253.9 Gbp) | **`TagAlign v2.1.2`** *(Unfiltered + 25th Decoy Sink)* | **`vg v1.68.0` (`d9`)** *(AF-filtered, unweighted)* | **`vg v1.79.0` (Full)** *(Unfiltered, 100% alleles)* | **`minimap2 v2.31`** *(Linear GRCh38, 1 genome)* |
| :--- | :---: | :---: | :---: | :---: |
| **Index Build Wall Time** | `~47 min` *(6-way + 10s decoy + 48s router)* | `27m 11s` *(`.dist` 21m 19s + `.min` 5m 52s; excludes graph build)* | `63m 09s` *(`.dist` 36m 14s + `.min` 26m 55s)* | **`56.7 s`** |
| **Peak Build RAM** | **`20.0 GiB`** *(chr1/chr2)* | `58.7 GiB` *(official `-W` weighted mode **OOM-killed at 249.8 GiB**!)* | `150.2 GiB` *(7.5× TagAlign)* | **`11.7 GiB`** |
| **Index Size on Disk** | `87.4 GiB` (`24` HPRC shards + `112 MiB` `chrUn_decoys` + `2.0 GiB` router; `95.2×` BWT RLE compression) | **`14.3 GiB`** (`15.3 GB`: `.gbz` + `.dist` + `.min` + `.zipcodes`) | `25.0 GiB` (`26.9 GB`) | **`5.4 GiB`** (`5.8 GB`) |
| **WGS Alignment Stability** | **100% stable** | **Completed** *(unweighted)* | **SEGFAULT (`SIGSEGV` @ 4m 48s)** | **100% stable** |

### 2B. Alignment Speed, CPU Work, Memory & Cloud Cost (32 vCPUs, `7,006,815` Reads)

| Metric | **`TagAlign v2.1.2`** *(25-Shard w/ Decoys)* | **`minimap2 v2.31`** *(Linear GIABv3)* | **`vg giraffe v1.68.0`** *(AF-filtered `d9`)* | `TagAlign v2.1.2` Advantage |
| :--- | :---: | :---: | :---: | :--- |
| **Pure Alignment Wall Time** | **`1h 02m 41s`** (`3,761 s`) | `2h 08m 40s` (`7,720 s`) | `2h 14m 32s` (`8,072 s`) | **`2.05×` vs `minimap2`**, **`2.15×` vs `vg giraffe`** |
| **End-to-End Sorted+Indexed BAM** | **`1h 17m 07s`** (`4,627 s`) | `2h 21m 14s` (`8,474 s`) | `2h 24m 48s` (`8,688 s`) | **`1.83×` vs `minimap2`**, **`1.88×` vs `vg giraffe`** |
| **Total CPU Work (`User time`)** | **`14.99 CPU-hrs`** (`53,964 s`) | `49.39 CPU-hrs` (`177,793 s`) | `61.55 CPU-hrs` (`221,569 s`) | **`3.29×` less than `minimap2`**, **`4.11×` less than `vg giraffe`** |
| **Peak Alignment RAM** | `85.4 GiB` *(mmap)* | **`27.2 GiB`** | `73.7 GiB` | Similar to `vg giraffe` |
| **Compute Cost (`$2.10/hr` VM)** | **`$2.70`** | `$4.94` | `$5.07` | **45%–47% lower cloud cost** |

Stage CPU breakdown (`TagAlign v2.1.2`, 32 cores summed): `route = 2,340.9 s`, `seed = 3,491.9 s`, `chain = 514.5 s`, `extend = 48,093.4 s` (even lower than `v2.0.0`'s `49,377.0 s`!). `chrUn_decoys` cleanly absorbed `127,473` decoy/unplaced/random/MT reads (`1.82%` of WGS).

### 2C. Full-WGS Ablation Trajectory (`v2.0.0 → v2.1.2` on Identical 32-vCPU VM)

| Build | Pure Align Wall | CPU-hrs | Genome SNP F1 | Genome Indel F1 | Tandem Repeat Indel F1 | CMRG SV F1 (`216`) | `v5.0q` SV F1 (`28k`) | Key Architectural Change |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| `TagAlign v2.0.0` | `56m 51s` | `15.50` | `99.601%` | `98.601%` | `97.532%` | `93.05%` | `83.67%` | Baseline 24-shard Move-TAG + async I/O |
| `TagAlign v2.1.0` | `1h 47m 08s` | `41.69` | `99.661%` | `98.997%` | `99.303%` | `92.02%` | `83.03%` | +6 kb paralog tails, 8-shard router, `chrUn_decoys`, 64/384 bp polish |
| `TagAlign v2.1.1` | `1h 27m 30s` | `28.10` | `99.654%` | `99.018%` | `99.318%` | `89.93%` | `83.15%` | Reverted 8-shard router & satellite tails; 1024 bp polish cap hurt CMRG SVs |
| **`TagAlign v2.1.2`** | **`1h 02m 41s`** | **`14.99`** | **`99.653%`** | **`99.015%`** | **`99.319%`** | **`93.53%` (#1!)** | **`83.78%`** | **Bounded 2.5 kb tails + 64 bp TR / 2048 bp SV polish + `chrUn_decoys` + SV-safe MAPQ** |

### 2D. Small-Variant Accuracy (GIAB v4.2.1 + v3.5 Stratifications, Stock `DeepVariant 1.8.0`, PASS, `chr1–22`)

| Type & GIAB v3.5 Stratum | **`TagAlign v2.1.2`** *(25-shard w/ decoys)* | **`minimap2 v2.31`** *(Linear GIABv3)* | **`vg giraffe v1.68.0`** *(HPRC v1.1 `d9`)* | `TagAlign v2.1.2` vs `vg giraffe` |
| :--- | :---: | :---: | :---: | :--- |
| **SNP — All (`*`)** | `99.653%` (`16,583` FP) | **`99.927%`** (`2,298` FP) | `99.777%` | `−0.124%` (`−3,317` FP vs `v2.0`) |
| **SNP — `Easy_NotInDifficult`** | `99.980%` (`181` FP) | **`99.992%`** (`154` FP) | `99.984%` | `−0.004%` *(parity)* |
| **SNP — `AllDifficult`** | `98.201%` (`16,403` FP) | **`99.636%`** (`2,145` FP) | `98.853%` | `−0.652%` |
| **SNP — `AllTandemRepeats`** | **`99.472%`** (`750` FP) | **`99.851%`** (`193` FP) | `99.008%` | **`+0.464%` (TagAlign wins!)** |
| **SNP — `LowMapAndSegDups`** | `95.977%` (`15,898` FP) | **`99.320%`** | `97.717%` | `−1.740%` |
| **SNP — `SegDups`** | `91.662%` (`15,829` FP) | **`98.585%`** (`1,563` FP) | `95.221%` | `−3.559%` (`+1.135%` vs `v2.0`) |
| **INDEL — All (`*`)** | **`99.015%`** (`4,743` FP) | **`99.157%`** (`3,790` FP) | `96.672%` | **`+2.343%` (within `0.14%` of `mm2`!)** |
| **INDEL — `Easy_NotInDifficult`** | **`99.912%`** (`63` FP) | **`99.930%`** (`49` FP) | `99.210%` | **`+0.702%` (parity with `mm2`!)** |
| **INDEL — `AllDifficult`** | **`98.627%`** (`4,681` FP) | **`98.823%`** (`3,742` FP) | `95.590%` | **`+3.037%` (TagAlign crushes!)** |
| **INDEL — `AllTandemRepeats`** | **`99.319%`** (`636` FP) | **`99.406%`** (`534` FP) | `94.886%` | **`+4.433%` (within `0.09%` of `mm2`!)** |
| **INDEL — `LowMapAndSegDups`** | `95.544%` (`1,014` FP) | **`99.043%`** | `96.069%` | `−0.525%` (`+0.989%` vs `v2.0`) |
| **INDEL — `SegDups`** | `93.116%` (`995` FP) | **`98.651%`** (`113` FP) | `94.333%` | `−1.217%` (`+1.435%` vs `v2.0`) |

### 2E. Structural Variant Accuracy (`Sniffles2` + `Truvari v5.5.0`)

| SV Benchmark | Metric | **`TagAlign v2.1.2`** | **`minimap2 v2.31`** | **`vg giraffe v1.68.0`** |
| :--- | :--- | :---: | :---: | :---: |
| **NIST CMRG v1.00** *(273 dark clinical genes, `216` SVs)* | **F1 / Prec / Rec** | **`93.53%`** / **`97.01%`** / **`90.28%`** (`195 TP / 6 FP / 21 FN`, GT `91.79%`) | `91.94%` / `94.17%` / `89.81%` (`194 TP / 12 FP / 22 FN`, GT `92.27%`) | `84.86%` / `84.09%` / `85.65%` (`185 TP / 35 FP / 31 FN`, GT `92.97%`) |
| **NIST GIAB `v5.0q` WGS** *(All 24 chroms, `28,123` SVs, raw `bench`)* | **F1 / Prec / Rec** | `83.78%` / `91.39%` / `77.34%` (`21,750 TP / 1,848 FP / 6,373 FN`, GT `82.45%`) | **`85.33%`** / **`93.22%`** / **`78.68%`** (`22,126 TP / 1,463 FP / 5,997 FN`, GT `83.63%`) | `76.49%` / `80.30%` / `73.02%` (`20,535 TP / 4,523 FP / 7,588 FN`, GT `81.65%`) |
| **Raw Genome-Wide `Sniffles2` PASS Calls** | `INS / DEL / DUP / INV / BND` | `14,391 / 10,494 / 0 / 3 / 39` (`24,927`) | `14,317 / 10,830 / 154 / 83 / 326` (`25,710`) | `14,998 / 12,396 / 0 / 0 / 0` (`27,394`) |

### 2F. Strictly Symmetric 3-Way Variant Complementarity (`TagAlign v2.1.2`)

- **vs `minimap2 v2.31`:**
  - **SNPs:** Shared TP `3,357,205` | `TagAlign`-only TP **`1,063`** | `minimap2`-only TP **`5,318`** | Both FN `1,582`.
  - **Indels:** Shared TP `519,609` | `TagAlign`-only TP **`274`** | `minimap2`-only TP **`818`** *(slashed `-71.5%` from `2,868` in `v2.0.0`!)* | Both FN `4,981`.
  - **CMRG Dark-Gene SVs:** Shared TP `190` | **`TagAlign`-only TP `5`** vs `minimap2`-only TP `4` | Total FP: **`TagAlign` `6`** vs `minimap2` `12` (**`2×` fewer FPs**).
- **vs `vg giraffe v1.68.0`:**
  - **SNPs:** All-3 TP `3,354,898` | `TagAlign` TP / `vg` FN **`2,725`** | `vg` TP / `TagAlign` FN `4,041` | `TagAlign` unique over BOTH `mm2` & `vg`: **`418`** | `vg` SNP FPs eliminated: **`5,467`**.
  - **Indels:** All-3 TP `498,711` | **`TagAlign` TP / `vg` FN `21,039`** vs `vg` TP / `TagAlign` FN `10,737` (**net `+10,302` TP indels for `TagAlign`!**) | `TagAlign` unique over BOTH: **`141`** | **`vg` Indel FPs eliminated: `17,847`**.
  - **CMRG Dark-Gene SVs:** **`TagAlign` TP / `vg` FN `16`** vs `vg` TP / `TagAlign` FN `6` (**net `+10` dark-gene SVs!**) | `TagAlign` unique over BOTH: **`3`** | Total FP: **`TagAlign` `6`** vs `vg` `35` (**`5.8×` fewer FPs**).

---

## 3. Experiment 2 & Experiment 3 — Generalization & 5× Scaling

- **MHC/HLA Leave-One-Out (`6,669` reads):** `TagAlign` achieved **`99.10%`** ov50 accuracy and **`0.52%`** `MAPQ 60` mis-mapping rate vs `1.43%` for `vg giraffe` and `1.88%` for `minimap2` (**`3.6×` fewer confident mis-mappings**).
- **ONT R10.4.1 SUP (`HG002` `chr20`, 30×):** `TagAlign -x ont` ran in `55.6 s` (**`9.8×` faster** than `minimap2 -x lr:hq` `544.4 s`), lifting `SegDups` SNP F1 **`80.81%` vs `65.35%` (`+15.46%`)**, `AllDifficult` SNP F1 **`89.01%` vs `77.93%` (`+11.08%`)**, and SV F1 **`80.79%` vs `78.61%`**.
- **Second Ancestry (`HG005` PacBio HiFi `chr20`, 30×):** `TagAlign` ran in `32.6 s` (**`11.6×` faster** than `minimap2` `377.4 s`, **`31.3×` faster** than `vg giraffe` `1,021.6 s`), with `AllTandemRepeats` Indel F1 **`100.00%` vs `92.15%`** and `AllDifficult` SNP F1 **`80.08%` vs `75.37%`**.
- **HPRC Release 2 `v2.1` `chr21` (`464` haplotypes = `5.27×` genomes):** Built in **`25m 31s`**, **`12.8 GiB` peak RAM**, **`6.00 GiB` disk** (`3.86×` vs `1.55 GiB` HPRC v1.1 → **strictly sublinear scaling**).

---

## 4. Honest Remaining Limitations & Future Roadmap (`v3.0`)

1. **`SegDups` SNP precision (`91.66%` vs `minimap2` `98.59%`):** Driven by three structural factors: (a) stock `DeepVariant 1.8.0` was trained strictly on `minimap2` BAMs and ignores TagAlign's `ph:Z:`/`hn:i:` pangenome tags; (b) `minimap2` aligned to GIABv3 `GRCh38` which hard-masks GRCh38 false duplications (`chr21` `CBS`/`U2AF1`/`CRYAA`, etc.) that remain unmasked in HPRC v1.1 `GRCh38` paths; and (c) multi-chromosome SegDup paralogs still account for `~15.8k` FPs.
2. **Split-read `DUP`/`INV` SV calling (`DUP=0, INV=3` vs `minimap2` `154/83`; note `vg giraffe` is `0/0`):** Recovering `DUP`/`INV` calls without inflating centromeric monomer self-loops requires dedicated structural breakpoint chaining in `v3.0`.
3. **TagAlign-native haplotype-aware variant caller:** A purpose-built caller ingesting `ph:Z:` (closest HPRC haplotype) and `hn:i:` (haplotype-space edit distance) directly will unlock pangenome-level `SegDup` accuracy beyond what stock `minimap2`-trained callers can achieve.
