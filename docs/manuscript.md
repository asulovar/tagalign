# TagAlign: Eliminating the Pangenome Tax in Long-Read Whole-Genome Alignment with a Graphless Sampled Move-TAG Index

**Version:** Technical White Paper (`TagAlign v2.1.2`)  
**Repository:** [https://github.com/asulovar/tagalign](https://github.com/asulovar/tagalign)  
**Date:** December 2026

---

## Abstract

Aligning long sequencing reads against human pangenome graphs reduces reference bias and resolves complex structural variation, yet practical adoption has been constrained by a perceived "pangenome tax"—graph traversal overhead, allele-frequency filtering compromises, and >100 GiB index construction memory requirements. Here we introduce **TagAlign (`v2.1.2`)**, a CPU-first Rust aligner for PacBio HiFi and Oxford Nanopore (ONT) R10.4.1 reads that replaces explicit graph traversal during seeding and chaining with a **16-byte cache-aligned Sampled Move-TAG index (`TAGIDX05`)** built via orientation canonicalization and exact Prefix-Free Parsing (PFP).

Across a full 24-chromosome, 30× `HG002` PacBio HiFi whole-genome benchmark (`7,006,815` reads, `99.43 Gbp`, 32 vCPUs), `TagAlign v2.1.2` aligns against **100% unfiltered HPRC v1.1 (88 haplotypes, zero allele filtering)** plus a 25th linear GRCh38 decoy-sink shard in **`1h 02m 41s`** (**`14.99 CPU-hours`**, **`77m 07s`** end-to-end sorted and indexed BAM, **\$2.70** compute cost)—running **`2.05×` faster** (**`3.29×` less CPU**) than linear `minimap2 v2.31` (`2h 08m 40s`, `49.39 CPU-hours`) and **`2.15×` faster** (**`4.11×` less CPU**) than AF-filtered `vg giraffe v1.68.0` (`2h 14m 32s`, `61.55 CPU-hours`). Index construction peaks at **`20.0 GiB` RAM** (versus `58.7 GiB` unweighted and a `249.8 GiB` out-of-memory kill in weighted `-W` mode for `vg v1.68.0`), and scales sublinearly to **464 haplotypes** in HPRC Release 2 (`chr21`: `12.8 GiB` peak RAM, `6.00 GiB` disk). Using stock, unmodified downstream callers (`DeepVariant 1.8.0` and `Sniffles2`), `TagAlign v2.1.2` achieves **`99.015%` genome-wide Indel F1** (`99.319%` in `AllTandemRepeats`, within `0.09%` of `minimap2` and **`+4.43%` ahead of `vg giraffe`**), ranks **#1 overall on NIST CMRG dark clinical gene structural variants (`93.53%` F1, `6` FPs vs `12` for `minimap2` and `35` for `vg giraffe`)**, and outperforms `vg giraffe` by **`+7.29%` F1** (`2.45×` fewer FPs) across `28,123` whole-genome GIAB `v5.0q` SVs. On `chr20` generalization benchmarks, `TagAlign` maintains `9.8×`–`11.6×` speedups on ONT R10.4.1 (`+15.46%` `SegDups` SNP F1 vs `minimap2`) and an independent ancestry genome (`HG005`). Together, these results demonstrate that the pangenome tax can be **negative**: full-pangenome long-read alignment can be simultaneously faster and cheaper than linear alignment.

---

## 1. Introduction: Challenging the "Pangenome Tax"

The Human Pangenome Reference Consortium (HPRC) has transformed human genomics from a single mosaic reference (`GRCh38`) into haplotype-resolved pangenome graphs spanning dozens to hundreds of diverse assemblies. Yet in routine long-read whole-genome sequencing (WGS) workflows, linear aligners—most notably `minimap2`—remain the default workhorse. Even recent long-read graph aligners such as `vg giraffe` (`v1.68.0`, long-read release) have targeted performance *"comparable in speed to linear mappers"* while requiring allele-frequency filtering (`d9`), substantial index memory, and custom-retrained variant calling models to realize accuracy gains on PacBio HiFi data.

This trade-off rests on an implicit assumption: that indexing and aligning against 88–464 human haplotypes must inherently cost *more* compute than aligning against one linear sequence. **TagAlign** challenges that assumption by observing a fundamental property of long, high-accuracy reads on a human pangenome:

1. **Redundancy collapses under orientation-canonicalized BWT compression:** After orienting reverse-complemented HPRC contigs and bubble nodes into the `GRCh38` frame, >97% of pangenome sequence collapses into long identical BWT runs (`95.2×` run-length compression across 253.9 Gbp of HPRC v1.1 haplotypes).
2. **Graph traversal is unnecessary during seeding and chaining:** By fusing each run-length BWT LF-step with a sampled topological pangenome locus tag (`pan_tag`) in a 16-byte cache-aligned Move-TAG row, backward search jumps directly into topological pangenome coordinates in $O(1)$ cache-line accesses per step—completely bypassing variation-graph pointer chasing.
3. **Closest-haplotype alignment eliminates reference-induced DP work:** Instead of forcing expensive gapped alignment across multi-kilobase insertions or divergent haplotypes against a linear reference, a 512-bit node membership bitmask (`hap_mask`) votes for the closest indexed HPRC haplotype in constant bitwise operations; `TagAlign` then performs fast, nearly ungapped two-piece convex affine DP against that haplotype and deterministically surjects the resulting CIGAR back onto `GRCh38` coordinates.

Because exact seed matching against the sample's true ancestral haplotype eliminates most soft-clipping and gapped dynamic programming work, **a pangenome aligner can actually spend less CPU than a linear aligner**—producing a *negative pangenome tax*.

---

## 2. Algorithmic Architecture

![Figure 1: TagAlign v2.1.2 Architecture and Full-WGS Speed, Compute, and Memory Benchmarks](figures/fig1_wgs_hero.png)

**Figure 1.** **a**, The four-stage graphless alignment architecture of `TagAlign v2.1.2`. **b**, Wall-clock alignment and end-to-end sorted/indexed BAM time on full 24-chromosome 30× `HG002` PacBio HiFi WGS (`7,006,815` reads, 32 vCPUs). **c**, Total compute work (`CPU-hours`) and cloud VM cost (\$2.10/hr). **d**, Peak index construction RAM and stability across HPRC v1.1 (88 haplotypes) and HPRC Release 2 (464 haplotypes), including `vg v1.68.0 -W` OOM termination at `249.8 GiB` and `vg v1.79.0` unfiltered `SIGSEGV`.

### 2.1 Orientation Canonicalization & Exact Prefix-Free Parsing (PFP)
HPRC Minigraph-Cactus GFAs frequently contain assembly contigs and internal bubble segments stored in reverse orientation relative to `GRCh38`. Left raw, identical homologous sequences appear on both strands, nearly doubling BWT runs. `TagAlign` canonicalizes multi-contig `W` walks and bubble nodes to the `GRCh38` strand frame prior to indexing. On HPRC v1.1 `chr20` (88 haplotypes, `5.38 Gbp`), canonicalization alone reduces unique PFP dictionary phrases by `42.1%` (`2.14M → 1.24M`), cuts Move-TAG rows by **`45.3%`** (`103.9M → 56.8M`), shrinks index disk footprint by `28.4%`, and lowers peak build RAM by **`39.6%`** (`6.97 → 4.21 GiB`). Exact PFP with bulk emission and an $O(1)$ poly-`N` guard builds each chromosome shard independently, capping whole-genome peak build RAM at **`20.0 GiB`** (the size of `chr1`/`chr2`) while preserving **100% of HPRC alleles** with zero allele-frequency pruning.

### 2.2 Cache-Aligned 16-Byte Sampled Move-TAG (`TAGIDX05`) & 25-Shard Router
The `TAGIDX05` binary index stores BWT LF-mapping rows alongside sampled topological pangenome tags (`tag_rate = 16`) in packed 16-byte structs (exactly 4 rows per 64-byte CPU cache line), preceded by an 11-mer jump table and backed by zero-copy `mmap` (`0.005 s` load time across 25 shards, `2.67 billion` Move-TAG rows). During seeding, `TagAlign` runs **16-way software-prefetched leapfrog backward search**, hiding DRAM latency across 16 concurrent seed cursors per read.

For whole-genome alignment (`align-wgs`), a compact 19-mer minimizer router (`w = 61`, `2.0 GiB`) with a 26-bit chromosome presence bitmask (`MASK_BITS = 26`) routes ~93.5% of reads directly to a single chromosome shard and disambiguates multi-chromosome segmental duplications across top candidate shards via exact haplotype-space alignment scores (`hap_score`). In `v2.1.2`, slot #25 holds a **linear GRCh38 decoy-sink shard (`chrUn_decoys`, `112 MiB`)** built by [`scripts/build_decoy_shard.py`](../scripts/build_decoy_shard.py) from all 194 non-primary decoy, unplaced, random, mitochondrial, and viral contigs (`chrM`, `chrEBV`, `hs38d1`, `chrUn_*`, `*_random`), strictly excluding `*_alt`, `*_fix`, and `HLA-*` contigs so legitimate alternate-haplotype and MHC reads remain in the HPRC pangenome. Reads aligning best to `chrUn_decoys` are absorbed cleanly as unmapped (`FLAG 4`) rather than being forced onto `chr1–22` segmental duplication paralogs, keeping SAM `@SQ` headers 100% primary-clean (`chr1–22, X, Y`).

### 2.3 Closest-Haplotype Two-Piece Gotoh, Graph-Guided Surjection & TR Polishing
Chained anchors vote across a **512-bit node membership bitmask (`hap_mask`)** (accommodating up to 512 haplotypes, covering HPRC Release 2's 464 haplotypes) to identify the closest indexed haplotype carrying the read's specific alleles. `TagAlign` performs zero-allocation banded **two-piece convex affine-gap Gotoh extension** (`+2/−8`, $O_1=12, E_1=4, O_2=52, E_2=2$ for HiFi; tuned presets for `-x ont` and `-x ont-duplex`) directly against that haplotype sequence, with speed-strict tail bounds (`≤ 512 bp` on zero-unique-anchor satellite chains, `≤ 2,500 bp` on anchored chains) to prevent centromeric DP stalls.

Finally, `TagAlign` deterministically surjects haplotype-space CIGAR operations onto `GRCh38` coordinates, applies an $O(N)$ linear-reference CIGAR polishing pass (`polish_ref_ops`) that coalesces `≥ 2 bp` tandem-repeat indels separated by `< 64 bp` and `≥ 15 bp` SV/bubble clusters separated by `< 96 bp` (up to `2,048 bp` span) followed by canonical left-alignment, and emits standard SAM/BAM records with `MD:Z:`, `SA:Z:` split alignments, `ph:Z:` (closest haplotype path), `hn:i:` (haplotype edit distance), SV-safe calibrated `MAPQ` (ignoring `≥ 30 bp` SV indels in substitution identity), and optional `-y` SAM v1.6 base-modification pass-through (`MM:Z:`, `ML:B:C,...`).

---

## 3. Results

### 3.1 Full 24-Chromosome 30× `HG002` PacBio HiFi WGS Benchmark (32 vCPUs)

All three aligners were evaluated head-to-head on identical hardware (`n2-highmem-32`, 32 vCPUs, 251 GiB RAM, \$2.10/hr) using `7,006,815` PacBio HiFi reads (`99.43 Gbp`) from NIST GIAB `HG002`, followed by identical stock `DeepVariant 1.8.0` (`--model_type=PACBIO`), Illumina `hap.py v0.3.12` (GIAB v4.2.1 + v3.5 stratifications), `Sniffles2`, and `Truvari v5.5.0`.

| Metric | **`TagAlign v2.1.2`** *(Unfiltered HPRC v1.1 + Decoys)* | **`minimap2 v2.31`** *(Linear GIABv3)* | **`vg giraffe v1.68.0`** *(AF-filtered `d9`)* |
| :--- | :---: | :---: | :---: |
| **Pure Alignment Wall Time** | **`1h 02m 41s`** (`3,761 s`) | `2h 08m 40s` (`7,720 s`) | `2h 14m 32s` (`8,072 s`) |
| **End-to-End Sorted+Indexed BAM** | **`77m 07s`** (`4,627 s`) | `141m 14s` (`8,474 s`) | `144m 48s` (`8,688 s`) |
| **Total Compute (`CPU-hours`)** | **`14.99 CPU-hrs`** | `49.39 CPU-hrs` | `61.55 CPU-hrs` |
| **Cloud Compute Cost (\$2.10/hr)** | **\$2.70** | \$4.94 | \$5.07 |
| **Peak Alignment RAM** | `85.4 GiB` *(mmap)* | **`27.2 GiB`** | `73.7 GiB` |
| **Index Build Peak RAM** | **`20.0 GiB`** | `11.7 GiB` | `58.7 GiB` *(unweighted; `-W` OOM @ `249.8 GiB`)* |
| **Index Disk Footprint** | `87.4 GiB` *(25 shards + router)* | **`5.4 GiB`** | `14.3 GiB` |

`TagAlign v2.1.2` completed full 30× WGS alignment **`2.05×` faster** than `minimap2` and **`2.15×` faster** than `vg giraffe`, consuming **`3.29×` less total CPU** than `minimap2` and **`4.11×` less CPU** than `vg giraffe`. Stage CPU profiling confirmed balanced execution (`route = 2,341 s`, `seed = 3,492 s`, `chain = 514 s`, `extend = 48,093 s`), with `chrUn_decoys` cleanly absorbing `127,473` decoy-origin reads (`1.82%` of WGS). Notably, indexing the unfiltered HPRC v1.1 graph with `vg v1.79.0` required `150.2 GiB` RAM and terminated with a segmentation fault (`SIGSEGV`) at 4m 48s during alignment, and `vg v1.68.0 minimizer -W` (weighted minimizers) was OOM-killed (`SIGKILL`) at `249.8 GiB` RAM on the 251 GiB machine; only unweighted `vg v1.68.0` on the AF-filtered `d9` graph completed cleanly.

### 3.2 Stratified Small-Variant Accuracy & Speed–Accuracy Ablation

![Figure 2: Full-WGS Stratified Small-Variant Accuracy and Speed-vs-Accuracy Pareto Frontier](figures/fig2_wgs_smallvar.png)

**Figure 2.** **a, b**, Stock `DeepVariant 1.8.0` SNP (**a**) and Indel (**b**) F1 scores across all six GIAB v3.5 stratification tiers (`chr1–22`, PASS). **c**, Empirical speed-versus-accuracy Pareto trajectory across four full-WGS `TagAlign` builds (`v2.0.0 → v2.1.2`) compared with `minimap2 v2.31` and `vg giraffe v1.68.0`.

| GIAB v3.5 Stratum (PASS, `chr1–22`) | `TagAlign v2.1.2` SNP F1 | `minimap2` SNP F1 | `vg giraffe` SNP F1 | `TagAlign v2.1.2` Indel F1 | `minimap2` Indel F1 | `vg giraffe` Indel F1 |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **All regions (`*`)** | `99.653%` | **`99.927%`** | `99.777%` | **`99.015%`** | **`99.157%`** | `96.672%` |
| **`Easy_NotInDifficult` (84% genome)** | `99.980%` | **`99.992%`** | `99.984%` | **`99.912%`** | **`99.930%`** | `99.210%` |
| **`AllDifficult`** | `98.201%` | **`99.636%`** | `98.853%` | **`98.627%`** | **`98.823%`** | `95.590%` |
| **`AllTandemRepeats`** | **`99.472%`** | **`99.851%`** | `99.008%` | **`99.319%`** | **`99.406%`** | `94.886%` |
| **`LowMapAndSegDups`** | `95.977%` | **`99.320%`** | `97.717%` | `95.544%` | **`99.043%`** | `96.069%` |
| **`SegDups`** | `91.662%` | **`98.585%`** | `95.221%` | `93.116%` | **`98.651%`** | `94.333%` |

Across the 84% non-repetitive genome (`Easy_NotInDifficult`), `TagAlign v2.1.2` achieves virtual parity with `minimap2` (`99.980%` vs `99.992%` SNP; `99.912%` vs `99.930%` Indel). On **Indels**, `TagAlign v2.1.2`'s `64 bp` tandem-repeat polishing lifted `AllTandemRepeats` Indel F1 by `+1.79%` over `v2.0.0` (`97.532% → 99.319%`, slashing TR Indel FPs by `78.9%` from `3,009 → 636`), bringing genome-wide Indel F1 to **`99.015%`**—within **`0.142%`** of `minimap2` (`99.157%`) and **`+2.343%` ahead of `vg giraffe`** (`96.672%`, **`+4.433%`** in tandem repeats). On SNPs, `TagAlign v2.1.2` outperformed `vg giraffe` in `AllTandemRepeats` (`99.472%` vs `99.008%`, `+0.464%`) and reduced total SNP FPs by `3,317` compared to `v2.0.0` (`19,900 → 16,583`), while trailing `minimap2` primarily inside `SegDups` (`91.662%` vs `98.585%`; discussed in Section 4).

Our four-point full-WGS ablation (`v2.0.0 → v2.1.0 → v2.1.1 → v2.1.2`, Figure 2c) isolated the exact speed–accuracy levers: unbounded `6 kb` paralog tail extension and an 8-shard repeat router in `v2.1.0` inflated `extend` CPU `2.90×` (`49.4k → 143.3k CPU-s`, `1h 47m` wall) on centromeric and acrocentric arrays; lowering the polish cap to `1,024 bp` in `v2.1.1` split `1–2 kb` CMRG insertions (`93.05% → 89.93%`); restoring strictly bounded tails (`≤ 512 bp` zero-anchor / `≤ 2,500 bp` anchored) and the `2,048 bp` polish cap alongside `64 bp` TR coalescing and `chrUn_decoys` in **`v2.1.2`** recovered **even lower CPU than `v2.0.0`** (`14.99` vs `15.50 CPU-hrs`) while simultaneously achieving our best Indel (`99.015%`), CMRG SV (`93.53%`), and `v5.0q` SV (`83.78%`) accuracy.

### 3.3 Structural Variants & Strictly Symmetric 3-Way Complementarity

![Figure 3: Structural Variant Benchmarks and Strictly Symmetric 3-Way Complementarity](figures/fig3_wgs_sv_and_symmetry.png)

**Figure 3.** **a**, NIST CMRG v1.00 dark clinical gene SV accuracy (`216` SVs across 273 medically relevant genes). **b**, Whole-genome NIST GIAB `v5.0q` SV accuracy (`28,123` SVs, raw `Truvari v5.5.0 bench`). **c**, Strictly symmetric pairwise discordance showing both `minimap2`- or `vg giraffe`-only TPs (left) and `TagAlign v2.1.2`-only TPs (right) on a log scale.

| SV Benchmark (`Sniffles2` + `Truvari v5.5.0`) | **`TagAlign v2.1.2`** | **`minimap2 v2.31`** | **`vg giraffe v1.68.0`** |
| :--- | :---: | :---: | :---: |
| **NIST CMRG v1.00 (`216` dark-gene SVs)** | **`93.53%` F1** (`97.01%` Prec, `90.28%` Rec, `195 TP / 6 FP / 21 FN`) | `91.94%` F1 (`94.17%` Prec, `89.81%` Rec, `194 TP / 12 FP / 22 FN`) | `84.86%` F1 (`84.09%` Prec, `85.65%` Rec, `185 TP / 35 FP / 31 FN`) |
| **NIST GIAB `v5.0q` WGS (`28,123` SVs)** | **`83.78%` F1** (`91.39%` Prec, `77.34%` Rec, `21,750 TP / 1,848 FP`) | **`85.33%` F1** (`93.22%` Prec, `78.68%` Rec, `22,126 TP / 1,463 FP`) | `76.49%` F1 (`80.30%` Prec, `73.02%` Rec, `20,535 TP / 4,523 FP`) |
| **Raw `Sniffles2` PASS (`INS/DEL/DUP/INV/BND`)** | `14,391 / 10,494 / 0 / 3 / 39` (`24,927`) | `14,317 / 10,830 / 154 / 83 / 326` (`25,710`) | `14,998 / 12,396 / 0 / 0 / 0` (`27,394`) |

On **NIST CMRG v1.00** (273 challenging medically relevant genes), **`TagAlign v2.1.2` ranks #1 across all three metrics**—F1 (**`93.53%`**), precision (**`97.01%`**), and recall (**`90.28%`**)—halving false positives relative to `minimap2` (`6` vs `12`) and achieving `+8.67%` higher F1 with `5.8×` fewer false positives than `vg giraffe` (`6` vs `35`). Across all `28,123` whole-genome GIAB `v5.0q` SVs, `TagAlign v2.1.2` outperformed `vg giraffe` by **`+7.29%` F1** (`+1,215` true positives, `2.45×` fewer false positives) while trailing `minimap2` by `1.55%`.

To avoid asymmetric cherry-picking, Figure 3c reports **strictly symmetric pairwise discordance**:
- **vs `vg giraffe v1.68.0`:** `TagAlign v2.1.2` recovered **`21,039`** true Indels missed by `vg` vs `10,737` recovered by `vg` (net **`+10,302`** Indels) while eliminating **`17,847`** `vg` Indel FPs and **`5,467`** `vg` SNP FPs; on CMRG SVs, `TagAlign` recovered `16` SVs missed by `vg` vs `6` in reverse (net `+10`). On SNPs, `vg` recovered `4,041` SNPs missed by `TagAlign` vs `2,725` in reverse.
- **vs `minimap2 v2.31`:** `TagAlign v2.1.2` won on CMRG SVs (`5` `TagAlign`-only vs `4` `minimap2`-only, `6` vs `12` FPs), while `minimap2` retained more unique small-variant TPs (`5,318` vs `1,063` SNPs; `818` vs `274` Indels, with `minimap2`-only Indel TPs reduced `71.5%` from `2,868` in `v2.0.0`). Across all three aligners, `TagAlign v2.1.2` uniquely discovered `418` SNPs, `141` Indels, and `3` CMRG dark-gene SVs missed by *both* `minimap2` and `vg giraffe`.

### 3.4 Generalization Across Platforms, Ancestries, MHC & 464-Haplotype Scaling

![Figure 4: Cross-Platform ONT R10.4.1, Independent Ancestry HG005, MHC LOO, and HPRC Release 2 Scaling](figures/fig4_generalization_ont_r2.png)

**Figure 4.** **a**, Leave-one-out `MHC/HLA` mapping error rate (`MAPQ 60` mis-mappings across `6,669` reads). **b**, Cross-platform `HG002` ONT R10.4.1 SUP benchmark (`chr20`, 30×). **c**, Independent ancestry `HG005` PacBio HiFi benchmark (`chr20`, 30×). **d**, Sublinear Move-TAG index scaling from HPRC v1.1 (`88` haplotypes) to HPRC Release 2 (`464` haplotypes, `5.27×` genomes) on `chr21`.

- **Hyper-polymorphic `MHC/HLA` Leave-One-Out:** On `6,669` reads simulated from held-out MHC haplotypes, `TagAlign` achieved `99.10%` accuracy and a `0.52%` `MAPQ 60` mis-mapping rate—**`3.6×` fewer confident mis-mappings** than `minimap2` (`1.88%`) and `2.8×` fewer than `vg giraffe` (`1.43%`).
- **Oxford Nanopore R10.4.1 SUP (`HG002` `chr20`, 30×):** `TagAlign -x ont` aligned in `55.6 s` (**`9.8×` faster** than `minimap2 -x lr:hq` at `544.4 s`), lifting `SegDups` SNP F1 by **`+15.46%`** (`80.81%` vs `65.35%`, `3.5×` fewer FPs), `AllDifficult` SNP F1 by **`+11.08%`** (`89.01%` vs `77.93%`), and SV F1 from `78.61% → 80.79%`.
- **Independent Ancestry (`HG005` PacBio HiFi `chr20`, 30×):** `TagAlign` aligned in `32.6 s` (**`11.6×` faster** than `minimap2` `377.4 s`, **`31.3×` faster** than `vg giraffe` `1,021.6 s`), achieving `100.00%` vs `92.15%` `AllTandemRepeats` Indel F1 and `80.08%` vs `75.37%` `AllDifficult` SNP F1.
- **5× Pangenome Scaling (HPRC Release 2 `v2.1`, `464` haplotypes):** Indexing `chr21` across `464` haplotypes (`5.27×` more genomes than HPRC v1.1) required `25m 31s`, **`12.8 GiB` peak RAM**, and **`6.00 GiB` disk** (`3.86×` vs `1.55 GiB` for 88 haplotypes)—confirming strictly sublinear BWT run-length growth.

### 3.5 Mechanistic Single-Locus Structural Bubble Resolution (`chr20:25,544,091`)

![Figure 5: Sequence Tube Map and Real HG002 HiFi Read Pileups at chr20:25,544,091](figures/fig5_bubble_resolution.png)

**Figure 5.** **a**, Sequence Tube Map of the `+8,374 bp` HPRC structural insertion bubble at `chr20:25,544,091` (`49` spanning HPRC haplotypes; `43` GRCh38-backbone vs `6` ALT insertion haplotypes), illustrating a real `HG002` HiFi read (`m64012…/47384`) traversing the ALT ribbon via Move-TAG anchors and surjecting directly to `8373I` with zero soft-clipping. **b–d**, Empirical `HG002` HiFi read pileups across `TagAlign` (**b**), `minimap2` (**c**), and `vg giraffe` (**d**).

At the heterozygous `+8,374 bp` GIAB structural insertion at `chr20:25,544,091` (Figure 5), linear `minimap2` cannot span the unrepresented 8.4 kb insertion cleanly (0 full `≥ 5 kb` spanning reads, `19` breakpoint clips, `4` split reads), yielding an `IMPRECISE +8,553 bp` call ($\sigma_{\text{pos}} = 90.0\text{ bp}$, $\sigma_{\text{len}} = 89.9\text{ bp}$); `vg giraffe` yields 0 spanning reads and misses the variant entirely (false negative). By anchoring directly along the matching ALT haplotype (`HG00741#2`) inside the Move-TAG index and surjecting cleanly onto `GRCh38`, `TagAlign` produces **6 full unclipped spanning reads** and a **`PRECISE +8,373 bp` GIAB true positive** with $\sigma_{\text{pos}} = 0.0\text{ bp}$ and $\sigma_{\text{len}} = 20.9\text{ bp}$.

---

## 4. Honest Limitations & Future Directions

Rigorous benchmarking highlights three concrete boundaries of `TagAlign v2.1.2`:

1. **Segmental duplication SNP precision (`91.66%` vs `minimap2` `98.59%`):** Three structural factors explain the remaining `~15.8k` SegDup SNP FPs: (i) `minimap2` aligned against NIST GIABv3 `GRCh38`, which hard-masks known `GRCh38` false duplications (`chr21` `CBS`/`U2AF1`/`CRYAA`, etc.) that remain unmasked in HPRC v1.1's embedded `GRCh38` paths; (ii) stock `DeepVariant 1.8.0` was trained strictly on linear `minimap2` BAMs and ignores `TagAlign`'s pangenome haplotype tags (`ph:Z:`, `hn:i:`); and (iii) multi-chromosome SegDup paralogs routed across `25` independent chromosome shards still produce residual mis-placements. Notably, even `vg giraffe` drops `-3.36%` in `SegDups` (`98.59% → 95.22%`) without false-duplication masking or a custom-retrained DeepVariant model.
2. **Split-read `DUP` and `INV` SV calling:** Both `TagAlign v2.1.2` (`DUP = 0, INV = 3`) and `vg giraffe v1.68.0` (`DUP = 0, INV = 0, BND = 0`) under-call split-read duplications and inversions relative to `minimap2` (`DUP = 154, INV = 83`) with stock `Sniffles2`. Adding dedicated structural breakpoint chaining without triggering centromeric monomer self-loops is a top priority for `v3.0`.
3. **On-disk index footprint (`87.4 GiB` vs `14.3 GiB` for AF-filtered `vg d9`):** Retaining 100% of unfiltered HPRC alleles with `tag_rate = 16` trades disk space for zero-copy mmap speed (`0.005 s` load) and `20.0 GiB` peak build RAM; users on disk-constrained systems can select `--tag-rate 32` for smaller indexes.

Looking ahead, `TagAlign` provides the speed foundation for a **pangenome-native variant caller** that directly ingests `ph:Z:` (closest haplotype provenance) and `hn:i:` (haplotype-space edit distance) tags alongside linear `GRCh38` coordinates—closing the final `SegDup` gap without sacrificing the `>2×` speed and `3.3×–4.1×` CPU efficiency demonstrated here.

---

## 5. Methods & Reproducibility

- **Software versions:** `TagAlign v2.1.2` (`rustc 1.85+`, 2024 edition, commit `1167af2`), `minimap2 v2.31-r1302`, `vg v1.68.0` ("Rimbocchi"), `samtools v1.21`, `google/deepvariant:1.8.0`, `jmcdani20/hap.py:v0.3.12`, `Sniffles2`, and `Truvari v5.5.0`.
- **Full-WGS compute environment:** GCP `n2-highmem-32` (`32` vCPUs, `251 GiB` RAM, Ubuntu 24.04). All timing measurements report pure alignment wall time (`/usr/bin/time -v`), end-to-end sorted and indexed BAM time, user CPU-hours, and peak RSS on identical input reads (`HG002` 30× PacBio HiFi, `7,006,815` reads).
- **Exact commands & benchmarks:** All scripts (`scripts/build_decoy_shard.py`, `scripts/run_v21_cloud_pass.sh`, `scripts/analyze_wgs_rescued_variants.py`, `scripts/make_v21_publication_figures.py`, `scripts/make_v21_supplementary_figures.py`), compact parsed full-WGS benchmark summaries (`benchmarks/wgs_full_parsed_summary.json`), unit/E2E tests (`cargo test --release`, `15/15` passing), and the local `autoresearch/` optimization harness are open-sourced under the MIT License at [https://github.com/asulovar/tagalign](https://github.com/asulovar/tagalign).

---

## 6. Supplementary Figures

### Supplementary Figure S1: Whole-Genome Indel Size Spectrum & Stratified Precision–Recall Decomposition

![Supplementary Figure S1: Indel Size Spectrum and SNP Precision-Recall Error Decomposition](figures/figS1_error_and_indel_spectrum.png)

**Supplementary Figure S1.** **a**, Whole-genome GIAB v3.5 Indel F1 across six deletion and insertion size classes (`1–5 bp`, `6–15 bp`, `≥16 bp`) for `TagAlign v2.1.2`, `minimap2 v2.31`, and `vg giraffe v1.68.0`. Across every size bin, `TagAlign` tracks `minimap2` within `0.09%–0.29%` (`98.91%–99.44%`), whereas `vg giraffe` drops `-6.43%` on `6–15 bp` deletions (`92.61%`) and `-4.30%` on `≥16 bp` deletions (`95.14%`). **b**, Stratified GIAB v3.5 SNP Precision (filled circles) versus Recall (open diamonds) across six genomic strata (`Easy`, `Homopolymers ≥7 bp`, `Tandem Repeats`, `All Difficult`, `LowMap + SegDups`, `SegDups`), showing that `95.5%` of all `TagAlign` genome-wide SNP false positives (`15,829 / 16,583`) are concentrated in `SegDups` (`P = 88.0%`, `R = 95.6%`) while non-SegDup strata track `minimap2` closely on both axes.

### Supplementary Figure S2: Five-Release Full-WGS Engineering Ablation & Stage-CPU Profiling

![Supplementary Figure S2: Full-WGS Stage-CPU Breakdown and Accuracy Trajectory across 5 TagAlign Releases](figures/figS2_ablation_stage_cpu.png)

**Supplementary Figure S2.** **a**, Exact stage-by-stage CPU time (`Route`, `Seed`, `Chain`, `Extend`) across five consecutive full-WGS `HG002` 30× HiFi runs (`99.43 Gbp`): `v2.0-pre`, `v2.0.0`, `v2.1.0`, `v2.1.1`, and `v2.1.2`. Unbounded `6 kb` paralog tail DP in `v2.1.0` inflated `Extend` CPU `2.9×` (`49.4k s → 143.3k s`); restoring strict tail bounds in `v2.1.2` lowered `Extend` to `48.1k s` (`13.4 CPU-h`, below `v2.0.0`), with `Route + Seed + Chain` accounting for just `11.7%` of total compute. **b**, Paired trajectory of `SegDups` SNP false positives (`31.9k → 15.8k`, `-50.4%`) and `AllTandemRepeats` Indel F1 (`97.51% → 99.32%`, `+1.81%`). **c**, NIST CMRG dark-gene SV F1 across releases, documenting the `v2.1.1` `1 kb` polish-cap dip (`89.93%`, `19` FP) and full recovery to `93.53%` (`6` FP) upon restoring the `2 kb` SV polish cap in `v2.1.2`.

### Supplementary Figure S3: Per-Chromosome 25-Shard Index Footprint, Peak RAM & Move-TAG Compression

![Supplementary Figure S3: Per-Chromosome 25-Shard Disk Footprint, Peak Build RAM, and Move-TAG Compression](figures/figS3_25shard_wgs_scaling.png)

**Supplementary Figure S3.** **a**, Per-shard `.tidx` disk footprint (bars, `85.5 GiB` across 25 shards + `2.0 GiB` WGS router) and peak single-shard indexing RAM (red line, capped at `20.04 GiB` on `chr1`) across all 24 HPRC v1.1 chromosomes plus the 194-contig `chrUn_decoys` sink (`0.11 GiB`, `4.6 s` build). **b**, Linear scaling of compressed `.tidx` index size versus GRCh38 chromosome length across the 22 autosomes (`27.2 MiB/Mbp`, $R^2 = 0.9795$), colored by mean Move-TAG run length (median `95.3 bp/run`), compressing `253.8 Gbp` of total unfiltered HPRC haplotype sequence into `85.4 GiB`.

