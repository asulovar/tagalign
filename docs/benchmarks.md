# TagAlign v2.2.0-beta benchmarks

[README](../README.md) · [Whole genome](#whole-genome-hifi) · [Chromosome 20](#chromosome-20) · [Results manifest](../benchmarks/v2.2.0_results_manifest.json) · [Methods](manuscript.md)

All runs used HG002 on Google Cloud `n2-highmem-32` instances with 32 vCPUs and 251 GiB of RAM. Both HPRC panels excluded HG002. HG002 reads informed parameter tuning, so the results describe a single donor and are not an independent validation.

## Whole-genome HiFi

We aligned 7,006,815 PacBio HiFi reads (99.43 Gbp, about 30×) drawn from the primary mapped records of a GRCh38 `pbmm2` BAM. TagAlign used HPRC v1.1 with 90 haplotypes plus a decoy index. Minimap2 v2.31 used GRCh38.

| One run per workflow | TagAlign | minimap2 |
| :--- | ---: | ---: |
| One-time index build | 120.7 min | 56.7 s |
| Alignment wall time | 57 min 53 s | 128 min 40 s |
| Time to sorted, indexed BAM | **70 min 09 s** | **141 min 14 s** |
| Aligner CPU-hours | 15.08 | 50.31 |
| Peak aligner RAM | 82.69 GiB | 27.16 GiB |
| Mapped primary records | 6,834,448 | 6,986,280 |
| Secondary records | 0 | 1,564,772 |

The time to BAM excludes the one-time index build and reflects each workflow's output policy. TagAlign emitted 131,843 decoy assignments and 40,524 reads without a hit as unmapped. The [SAM audit](../bench/audit_sam.py) found no format or consistency errors across 50,499 sampled records. That audit does not measure whether a read was placed at the correct locus.

The whole-genome vg Giraffe runs stopped with a graph-distance error after sample preparation (48 min 31 s, 146.14 GiB in v1.79.0). We reproduced the failure with v1.78.0 and v1.79.0 across three locally indexed graphs. The three-way comparison below is limited to chromosome 20.

### Variant calling

We ran DeepVariant 1.8.0 for small variants and Sniffles2 v2.8.1 for structural variants on the linear alignments. All entries are F1 percentages.

| Benchmark | TagAlign | minimap2 |
| :--- | ---: | ---: |
| SNPs outside segmental duplications | 99.9719 | 99.9773 |
| Indels outside segmental duplications | 99.1524 | 99.1678 |
| SNPs in segmental duplications | 91.7558 | 98.5848 |
| All SNPs | 99.6597 | 99.9272 |
| All indels | 99.0228 | 99.1572 |
| Genome-wide SVs (GIAB v5.0q, 28,123 variants) | 83.89 | 85.33 |
| SVs in challenging medically relevant genes (CMRG v1.00, 216 variants) | 94.51 | 91.94 |

**Segmental duplications.** These regions contain 3.4% of small variants in the GIAB v4.2.1 benchmark and account for 18,977 of 19,482 excess errors relative to minimap2. SNP precision was 87.02% for TagAlign and 98.71% for minimap2, with 17,559 and 1,563 false positives, respectively. Outside these regions, SNP and indel F1 differed by less than 0.02 percentage points.

**Structural variants.** In CMRG, TagAlign yielded 198 true positives and 5 false positives, versus 194 and 12 for minimap2. The discordant truth records were insertions, including kilobase-scale alleles in *ABR*, *SLC6A3*, *EEF1A2* and *GTF2IRD2*. Few positions differed, so this comparison is exploratory. Genome-wide, SV F1 was 1.44 percentage points lower with TagAlign.

## Chromosome 20

The 1-, 90- and 458-haplotype references correspond to GRCh38, HPRC v1.1 and HPRC v2.1-eval. The panels contained 64.4 Mbp to 28.08 Gbp of indexed sequence. TagAlign and direct Giraffe reuse a panel across samples. Sampled Giraffe adds per-sample k-mer counting, haplotype selection and index construction.

We used vg Giraffe v1.79.0 and minimap2 v2.31. Each timing table separates sample preparation from alignment. Add these columns for total per-sample wall time before further processing. One-time index builds are excluded. RAM is peak aligner RSS. Timing values are medians of three warm-cache runs except for ONT Giraffe, which used one pass with BAM output. Minimap2 ran with secondary alignments disabled here. Direct Giraffe failed on the single-haplotype GFA.

The accuracy tables show F1 percentages from the same GRCh38 callers across aligners. SD denotes segmental duplications. GIAB v4.2.1 supplied 69,823 SNPs outside SDs, 1,510 SNPs inside SDs and 11,256 indels. GIAB v5.0q supplied 802 SVs. These comparisons do not evaluate a Giraffe-specific DeepVariant model or graph-native genotyping.

### PacBio HiFi

155,600 reads at 30× coverage. Minimap2 used `map-hifi`.

| Workflow | Haplotypes | Prep (s) | Align (s) | RAM (GiB) |
| :--- | ---: | ---: | ---: | ---: |
| TagAlign | 1 | 0.0 | 21.4 | 1.32 |
| TagAlign | 90 | 0.0 | 23.7 | 2.45 |
| TagAlign | 458 | 0.0 | 26.3 | 8.31 |
| minimap2 | 1 | 0.0 | 186.0 | 15.52 |
| vg Giraffe (sampled) | 90 | 265.6 | 243.8 | 32.21 |
| vg Giraffe (sampled) | 458 | 608.7 | 260.2 | 30.54 |
| vg Giraffe (direct) | 90 | 0.0 | 382.2 | 42.24 |
| vg Giraffe (direct) | 458 | 0.0 | 640.1 | 54.89 |

| Workflow | Haplotypes | SNPs outside SDs | SNPs in SDs | Indels | SVs |
| :--- | ---: | ---: | ---: | ---: | ---: |
| TagAlign | 1 | 99.959 | 98.59 | 99.18 | 84.98 |
| TagAlign | 90 | 99.922 | 93.62 | 98.96 | 84.78 |
| TagAlign | 458 | 99.913 | 94.33 | 98.98 | 84.53 |
| minimap2 | 1 | 99.966 | 99.13 | 99.14 | 86.40 |
| vg Giraffe (sampled) | 90 | 99.948 | 100.00 | 96.58 | 80.66 |
| vg Giraffe (sampled) | 458 | 99.952 | 99.41 | 97.16 | 79.86 |
| vg Giraffe (direct) | 90 | 99.943 | 98.48 | 97.43 | 77.69 |
| vg Giraffe (direct) | 458 | 99.908 | 98.28 | 97.63 | 75.39 |

### Oxford Nanopore R10.4.1 SUP

103,712 reads at 30× coverage. The two minimap2 rows use different presets. A dash means DeepVariant was not run for this configuration.

| Workflow | Haplotypes | Prep (s) | Align (s) | RAM (GiB) |
| :--- | ---: | ---: | ---: | ---: |
| TagAlign | 1 | 0.0 | 28.1 | 1.68 |
| TagAlign | 90 | 0.0 | 34.5 | 2.72 |
| TagAlign | 458 | 0.0 | 37.8 | 5.94 |
| minimap2 `lr:hq` | 1 | 0.0 | 169.9 | 15.56 |
| minimap2 `map-ont` | 1 | 0.0 | 242.2 | 15.36 |
| vg Giraffe (sampled) | 90 | 122.7 | 282.0 | 36.09 |
| vg Giraffe (sampled) | 458 | 250.7 | 289.5 | 39.03 |
| vg Giraffe (direct) | 90 | 0.0 | 440.8 | 48.84 |
| vg Giraffe (direct) | 458 | 0.0 | 757.1 | 64.17 |

| Workflow | Haplotypes | SNPs outside SDs | SNPs in SDs | Indels | SVs |
| :--- | ---: | ---: | ---: | ---: | ---: |
| TagAlign | 1 | 99.948 | 97.99 | 86.11 | 88.09 |
| TagAlign | 90 | 99.873 | 90.86 | 85.82 | 85.76 |
| TagAlign | 458 | 99.816 | 91.12 | 85.69 | 84.52 |
| minimap2 `lr:hq` | 1 | 99.948 | 98.29 | 86.06 | 87.68 |
| minimap2 `map-ont` | 1 | 99.940 | 98.32 | 86.07 | 87.03 |
| vg Giraffe (sampled) | 90 | 99.896 | 98.47 | 82.68 | 81.69 |
| vg Giraffe (sampled) | 458 | 99.905 | 98.89 | 83.59 | 81.17 |
| vg Giraffe (direct) | 90 | — | — | — | 78.89 |
| vg Giraffe (direct) | 458 | 99.792 | 94.13 | 83.70 | 76.41 |

TagAlign had higher indel and SV F1 than the tested Giraffe workflows with available results on the 90- and 458-haplotype panels. Giraffe had higher SNP F1 in segmental duplications. For full settings, see [the paper](manuscript.md) ([PDF](TagAlign_v2.2.0-beta_WhitePaper.pdf)) and the [script that assembles the results](../scripts/build_v22_manifest.py).

## Current engineering priorities

Segmental duplications remain the main accuracy challenge. Other priorities include calibrating mapping quality, compressing the 32.83 GiB of whole-genome haplotype walk tables, improving genome-wide SV calling and evaluating frozen parameters on independent donors. The 458-haplotype result applies to chromosome 20. The whole-genome run used 90 haplotypes.

[Release notes](../CHANGELOG.md) · [Publication figures](figures) · [Figure scripts](../scripts/journal_figures) · [Whole-genome instructions](usage.md)
