# Fast, graphless pangenome alignment of PacBio HiFi reads with a Move-TAG index

**Authors:** [Author List Placeholder]  
**Affiliations:** [Affiliations Placeholder]  
**Correspondence:** [Corresponding Author Placeholder]  
**Code & Reproducibility:** `tagalign` v1.0.0 (MIT License), bundled end-to-end test suite, committed raw benchmark logs and JSON summaries (`benchmarks/`), figure generator (`scripts/make_figures.py`), and 24-chromosome cloud WGS script (`scripts/run_full_wgs_cloud.sh`) at [repository URL placeholder].

---

## Abstract

Pangenome references reduce linear-reference bias in polymorphic and structurally variable genomic regions, yet mapping long reads to multi-haplotype variation graphs remains computationally demanding. Here we present **`tagalign`**, a CPU-first Rust aligner for PacBio HiFi reads that seeds through a zero-copy memory-mapped **Sampled Move-TAG index** built via exact Prefix-Free Parsing (PFP) after orientation canonicalization of pangenome contigs and bubble nodes. By fusing each run-length Burrows–Wheeler Transform (BWT) LF-step and sampled pangenome locus tag into a single 16-byte cache-aligned row, `tagalign` eliminates explicit variation-graph traversal during seeding and chaining, then extends candidate haplotypes with zero-allocation two-piece convex banded Gotoh dynamic programming and surjects alignments directly to standard `GRCh38` SAM/BAM output. Across path-removed leave-one-out benchmarks (`2` CPU threads, all tools writing SAM), `tagalign` aligns HiFi reads **7.1× faster than `vg giraffe -b hifi` (v1.79.0)** and **3.3× faster than `minimap2 -x map-hifi` (v2.26)** in the hyper-polymorphic human MHC (`99.06%` accuracy at 250 bp; `33/6,363` vs `85/5,928` and `124/6,587` `MAPQ=60` errors), and **10.5× faster than `vg giraffe`** and **7.5× faster than `minimap2`** across 88-haplotype HPRC `chr20` (`7/6,380` vs `8/5,994` and `25/6,547` `MAPQ=60` errors). On `24,637` real NIST GIAB `HG002` PacBio Sequel II HiFi reads (`349.34 Mbp`, `29.1×` local depth over `chr20:15M–27M`, aligned against the full 88-haplotype `chr20` index), `tagalign` runs in **`30.4 s` cold (`24.7 s` warm)**—**30.6–37.7× faster than `vg giraffe`** (`931.4 s`) and **13.4–16.5× faster than `minimap2`** (`406.6 s`) with **`1.19 GiB` peak RSS** (`58%` less than `vg giraffe` on this chromosome)—achieving `bcftools` GIAB v4.2.1 SNP/indel accuracy comparable to `minimap2` (`99.12%` vs `99.15%` SNP F1; `93.23%` vs `93.63%` indel F1) and ahead of `vg giraffe` (`98.89%` / `92.32%`), and `Sniffles2` + `Truvari` (default sequence matching) GIAB `v5.0q` SV accuracy matching `minimap2` (`80 TP / 5 FP` vs `80 TP / 6 FP`, `n=117`) while improving over surjected `vg giraffe` BAMs (`76 TP / 17 FP`). Across three HPRC chromosomes (`chr20`, `chr21`, `chr22`; `161.97 Mb`, `4.88 GB` total index), `tagalign` demonstrates sublinear haplotype compression (`2.82×` disk growth for `68.3×` more sequence across `1→90` `chr21` haplotypes) and routes `9,000` mixed real `HG002` HiFi reads with **`100.0%`** chromosome accuracy at `11.68 Mbp/s` warm (`7.96 Mbp/s` cold) on `2` threads. Whole-genome 24-chromosome benchmarking, `DeepVariant` evaluation, and multi-core thread scaling remain important next steps before whole-genome deployment.

---

## Introduction

The Human Pangenome Reference Consortium (HPRC) draft pangenome captures common and rare genetic diversity across 47 diploid human assemblies (94 haplotypes) anchored to `GRCh38` and `CHM13` `[14, 15]`, with the HPRC v1.1 Minigraph–Cactus release comprising 90 haplotypes per chromosome (`GRCh38`, `CHM13`, and 44 diploid samples) `[8, 15]` and HPRC Release 2 expanding to 232 individuals (464 assemblies). Concurrently, PacBio High-Fidelity (HiFi) circular consensus sequencing routinely delivers 15–20 kb reads at >99.9% base accuracy (`Q30+`), enabling accurate diploid small-variant and structural-variant (SV) discovery.

Aligning HiFi reads against multi-haplotype pangenomes involves well-known trade-offs. Linear reference aligners such as `minimap2` (`-x map-hifi`) `[17]` are fast and memory-efficient against a single haploid assembly (`GRCh38`), but suffer reference bias and elevated confident mapping errors in hyper-polymorphic regions such as the Major Histocompatibility Complex (MHC). Pangenome graph aligners such as `vg giraffe` `[10, 16]`, `GraphAligner` `[18]`, and `minigraph` `[19]` incorporate population haplotypes directly, yet explicit graph traversal, GBWT haplotype handling, and graph-to-linear surjection remain substantially slower and more memory-intensive on HiFi reads in our chromosome-scale benchmarks (`1.4–2.3×` slower and `1.4–2.1×` higher peak RAM for `vg giraffe -b hifi` relative to `minimap2` on `chr20`).

Run-length compressed full-text indexes make it practical to index hundreds of similar genomes. The r-index and its descendants store space proportional to the number of BWT runs `[20]`, prefix-free parsing (PFP) builds such indexes for large collections `[1]`, and `ropebwt3` constructs and searches BWTs at the terabase scale `[2]`. The Move structure of Nishimoto and Tabei replaces rank queries with a table lookup and, after run splitting, gives constant-time LF-mapping `[3]`. `Movi` and `Movi 2` showed that this makes pangenome queries fast and cache-efficient in practice `[4, 5]`. `MONI` finds maximal exact matches with an r-index `[6]`, and `Moni-align` uses them as seeds to align short reads to a pangenome and lift the result to a linear reference `[7]`.

A full-text index over haplotypes reports matches as positions in individual haplotypes, not as pangenome loci. Eskandar, Paten, and Sirén addressed this with the **tag array**, which annotates each BWT position with a graph position and compresses well because haplotypes that share a path share a tag `[8]`. They built tag arrays for the HPRC v1.1 and Release 2 graphs on top of an r-index and named integration with read aligners as future work. Olbrich and Ohlebusch independently tagged BWT positions with columns of a multiple sequence alignment, allowing matches to be projected onto a chosen reference `[9]`. In parallel, long-read `vg Giraffe` brought minimizer-based mapping of HiFi and nanopore reads to graphs with hundreds of haplotypes `[10]`, and `minibwa` combines variable-length seeding with prefetching and `minimap2`-style chaining to align short and accurate long reads to a linear reference `[11]`.

**`tagalign`** builds directly on these ideas. It stores a sampled pangenome tag inside each 16-byte row of a Move structure, so that a single cache-local table lookup advances the LF step and yields a pangenome coordinate, and adds contig/node orientation canonicalization prior to indexing, 16-way prefetched leapfrog seeding, haplotype-voting sparse chaining, two-piece convex banded Gotoh extension, and exact surjection to `GRCh38` to form a complete PacBio HiFi aligner. To our knowledge, `tagalign` is the first end-to-end read aligner to seed directly through a Move-structure tag array. Unlike the full-genome r-index tag arrays above `[8]`, `tagalign` indexes a single canonicalized orientation of each haplotype, supports up to 512 haplotypes per shard (covering HPRC Release 2), and is evaluated here at the locus, single-chromosome (`chr20`), and three-chromosome (`chr20–22`) scale on HPRC v1.1 graphs.

---

## Results

### Architecture, orientation canonicalization, and zero-copy chromosome indexing

`tagalign` implements a six-stage graphless pipeline (**Fig. 1a**). Starting from an HPRC Minigraph–Cactus GFA v1.1 graph, `tagalign` normalizes contig and non-reference bubble node orientations to the `GRCh38` forward frame, constructs a **Sampled Move-TAG** table via exact PFP (`src/pfp.rs`) or SA-IS (`src/sais.rs`) `[1, 21]`, and serializes the 16-byte `MoveTagRow` table (four rows per 64-byte CPU cache line), direct $k$-mer prefix jump table, and flattened compressed-sparse-row (CSR) haplotype walks into a 16-byte-aligned binary format (`TAGIDX05`) with a 64-bit FNV-1a integrity trailer (`src/index.rs`). During alignment, reads are probed at stride `300 bp` using 16-way interleaved software prefetching (`_mm_prefetch` on x86-64) to hide DRAM latency (`src/seed.rs`), chained in topological pangenome coordinates with 512-bit haplotype membership voting (`src/chain.rs`), extended against the closest indexed haplotype via zero-allocation two-piece convex banded Gotoh DP (`src/extend.rs`), and surjected onto exact `GRCh38` SAM/BAM coordinates with optional haplotype provenance tags (`ph:Z:` and `hn:i:`).

A notable empirical property of HPRC v1.1 GFA graphs is pervasive reverse-strand contig orientation: on `chr20`, `455` assembly contigs (`51.5%` of all walk steps) traverse `GRCh38` in reverse orientation relative to the reference path. Indexing raw GFA walks splits shared human haplotypes into separate forward and reverse-complement BWT intervals, fragmenting Move-TAG rows. Canonicalizing reverse-oriented contigs and `359,847` predominantly reversed non-reference bubble nodes to the forward `GRCh38` frame prior to PFP yielded large reductions across all indexing metrics on 88-haplotype HPRC `chr20` (`5,379.49 Mbp` total sequence across `1,852,230` nodes; toggleable via `--no-canonicalize`; **Fig. 1b**): unique PFP phrases dropped **42.1%** (`2,144,904` to `1,242,001`), PFP dictionary size dropped **38.8%** (`331.39` to `202.86 MB`, `97.9%` locus-unique phrases), Sampled Move-TAG rows dropped **45.3%** (`103.88M` to `56.82M`, increasing mean row span from `51.79` to **`94.68 bp/row`**), index disk size fell **28.4%** (`2.693` to **`1.927 GB`**), and build peak RSS fell **39.6%** (`6.973` to **`4.214 GiB`**).

Exact equivalence between `tagalign`'s PFP streaming builder and reference SA-IS construction is verified automatically in unit tests (`0 / 3,036` BWT/LF/TAG mismatches on a 4-haplotype ~1 kb synthetic graph). Because `TAGIDX05`/`TAGIDX04` memory-maps all index and graph arrays via `memmap2`, opening the `1.93 GB` `chr20` index takes `<1 ms`, while actual data pages fault in lazily on demand. To compare runtime fairly without conflating `mmap()` startup with eager disk reads, **Fig. 1c** reports full end-to-end wall-clock times on `24,637` real `HG002` `chr20` HiFi reads: `tagalign` finishes in **`30.44 s` cold** (including `~5.7 s` of OS demand-paging from disk) and **`24.70 s` warm** (page-cache resident), compared with **`406.56 s`** for `minimap2` and **`931.42 s`** for `vg giraffe`, with a peak RSS of **`1.19 GiB` (`1,218 MB`) cold / `1.21 GiB` (`1,235 MB`) warm** (**58% lower** than `vg giraffe` at `2.83 GiB` and **40% lower** than `minimap2` at `1.97 GiB` on this chromosome; **Fig. 1d**).

### Path-removed leave-one-out benchmarks in hyper-polymorphic MHC and full `chr20`

To evaluate mapping speed and accuracy against known ground-truth coordinates, we compared `tagalign`, `vg giraffe -b hifi` (v1.79.0) `[10]`, and `minimap2 -x map-hifi` (v2.26-r1175) `[17]` on two path-removed leave-one-out (LOO) HiFi simulations (`2` CPU threads, **all three tools writing full SAM output**; **Fig. 2**, **Table 1**). In both tiers, target-sample walks were removed from the input GFA before indexing, and HiFi reads (`15 kb` mean length, `0.2%` error rate) were simulated from the held-out diploid paths with ground-truth `GRCh38` coordinates derived from the graph's own reference projection (`bench/simulate_hifi.py`):

1. **Tier 1 — Human MHC (`4.8 Mb`, HPRC MHC graph with `HG002` removed, 8 remaining haplotypes, `6,669` reads, `99.94 Mbp`):** `tagalign` completed SAM alignment in **`11.39 s`** (`8.77 Mbp/s`), **`7.1×` faster than `vg giraffe`** (`80.33 s`) and **`3.3×` faster than `minimap2`** (`37.92 s`), using **`136 MB` peak RAM** (`14.5×` less than `vg giraffe` at `1,965 MB` and `8.2×` less than `minimap2` at `1,120 MB`; **Fig. 2a**). `tagalign` achieved **`99.06%`** mapping accuracy within `250 bp` (`99.10%` at `>=50%` reciprocal overlap), vs `97.81%` for `vg giraffe` and `97.32%` for `minimap2` (**Fig. 2b**), while reducing high-confidence `MAPQ=60` false positives to **`33 / 6,363` (`0.519%`)**, compared with `85 / 5,928` (`1.434%`) for `vg giraffe` and `124 / 6,587` (`1.883%`) for `minimap2` (**Fig. 2c**).
2. **Tier 2 — Full `chr20` (`64.44 Mb`, HPRC v1.1 90-haplotype graph with the two `HG00438` haplotypes removed leaving 88 haplotypes, `6,576` reads, `98.50 Mbp`):** `tagalign` completed SAM alignment in **`7.16 s`** (`13.76 Mbp/s` end-to-end wall time; internal stage CPU: `2.72 s` seeding, `0.21 s` chaining, `6.78 s` extension), **`10.5×` faster than `vg giraffe`** (`75.31 s`) and **`7.5×` faster than `minimap2`** (`53.65 s`), with **`1,351 MB` peak RAM** (`47%` less than `vg giraffe` at `2,531 MB`, and slightly above `minimap2` at `1,224 MB`; **Fig. 2a**). Mapping accuracy was comparable across all three aligners (`98.31%` for `tagalign`, `98.39%` for `vg giraffe`, `98.25%` for `minimap2` at `250 bp`; **Fig. 2b**). At `MAPQ=60`, `tagalign` (`7 / 6,380` wrong reads, `0.110%`) and `vg giraffe` (`8 / 5,994`, `0.134%`) were effectively tied (differing by 1 read), and both had `3.1–3.5×` fewer confident errors than `minimap2` (`25 / 6,547`, `0.382%`; **Fig. 2c**).

An independent base-by-base `GRCh38` SAM auditor (`bench/audit_sam.py`) verified **zero** CIGAR length, `=`, `X`, or `NM:i:` errors across all `13,245` Tier 1 and Tier 2 alignments.

| Benchmark (`2` threads, all SAM, path-removed LOO) | Aligner | Indexed Haps | Wall Time | Speedup vs Giraffe | Peak RAM | Acc@250bp | Ov50% | MAPQ=60 Wrong (Rate) |
| :--- | :--- | :---: | ---: | ---: | ---: | ---: | ---: | ---: |
| **Tier 1: MHC** (`4.8 Mb`, `6,669` reads) | `vg giraffe -b hifi` | 8 | 80.33 s | 1.0× | 1,965 MB | 97.81% | 97.90% | 85 / 5,928 (1.434%) |
| | `minimap2 -x map-hifi` | 1 | 37.92 s | 2.1× | 1,120 MB | 97.32% | 97.36% | 124 / 6,587 (1.883%) |
| | **`tagalign` v1.0** | **8** | **11.39 s** | **7.1×** | **136 MB** | **99.06%** | **99.10%** | **33 / 6,363 (0.519%)** |
| **Tier 2: Full `chr20`** (`64.4 Mb`, `6,576` reads) | `vg giraffe -b hifi` | 88 | 75.31 s | 1.0× | 2,531 MB | 98.39% | 99.36% | 8 / 5,994 (0.134%) |
| | `minimap2 -x map-hifi` | 1 | 53.65 s | 1.4× | **1,224 MB** | 98.25% | 99.27% | 25 / 6,547 (0.382%) |
| | **`tagalign` v1.0** | **88** | **7.16 s** | **10.5×** | 1,351 MB | 98.31% | 99.27% | **7 / 6,380 (0.110%)** |

### Real NIST GIAB `HG002` PacBio HiFi small-variant calling on `chr20:15M–27M`

To evaluate performance on real PacBio Sequel II HiFi reads, we extracted **`24,637` reads** (`349.34 Mbp`, `29.1×` local depth) placed by NIST GIAB `pbmm2` within the `12 Mb` window `chr20:15M–27M` and aligned them against the full `64.44 Mb` 88-haplotype HPRC v1.1 `chr20` index (`HG002` is absent from HPRC v1.1 by construction, providing an external sample test; note that reads originating from paralogs on other chromosomes are not present in this single-chromosome benchmark). Diploid small variants were called with an identical `bcftools` v1.19 `[25]` PacBio CCS pipeline and scored against the **NIST GIAB v4.2.1 `GRCh38`** benchmark `[22]` strictly clamped to `[15M, 27M]` (`14,795` SNPs and `2,155` indels; **Fig. 3**, **Table 2**).

`tagalign` mapped `24,637 / 24,637` reads (`0` base-by-base `GRCh38` audit errors, `99.54%` `MAPQ>=20` concordance with `vg giraffe`, and `0.333%` euchromatic clipping vs `0.408%` for `minimap2` and `0.391%` for `vg giraffe`) in **`30.44 s` cold** (`11.49 Mbp/s`, `1,218 MB` peak RSS) and **`24.70 s` warm** (`14.16 Mbp/s`, `1,235 MB` peak RSS)—**`30.6–37.7×` faster than `vg giraffe`** (`931.42 s`, `2,901 MB` RSS) and **`13.4–16.5×` faster than `minimap2`** (`406.56 s`, `2,018 MB` RSS; **Fig. 3a**).

Across the primary full `[15M, 27M]` benchmark window (**Fig. 3b**, **Table 2**):
- **SNPs (`14,795` truth SNPs):** `tagalign` achieved **`99.120%` F1** (`14,701 TP / 167 FP / 94 FN`; `98.88%` precision, `99.37%` recall), comparable to `minimap2` (`99.150%` F1; `14,749 TP / 207 FP / 46 FN`, with `tagalign` producing `40` fewer SNP FPs and `48` more FNs) and exceeding `vg giraffe` (`98.894%` F1; `14,532 TP / 62 FP / 263 FN`). Separating the window into euchromatin (`15.0–25.8 M`, `14,361` truth SNPs) and pericentromeric sequence (`25.8–27.0 M`, `434` truth SNPs) explains the precision/recall trade-off: in `15.0–25.8 M`, `tagalign` (`14,359 TP / 47 FP / 2 FN`, `99.830%` F1) and `minimap2` (`14,359 TP / 45 FP / 2 FN`, `99.837%` F1) differed by only `2` FPs (both ahead of `vg giraffe` at `14,357 TP / 62 FP / 4 FN`, `99.771%` F1), whereas in the pericentromeric `25.8–27.0 M` interval `minimap2` incurred `162` FPs (`44` FNs), `tagalign` incurred `120` FPs (`92` FNs, including `33` FNs in a polymorphic `140 kb` expansion at `25.85–26.01 M` where `vg giraffe` had `194` FNs), and `vg giraffe` incurred `0` FPs (`259` FNs).
- **Indels (`2,155` truth indels):** `tagalign` achieved **`93.232%` F1** (`2,032 TP / 172 FP / 123 FN`), exceeding `vg giraffe` (`92.319%` F1; `1,959 TP / 130 FP / 196 FN`) and within `0.40` percentage points (pp) of `minimap2` (`93.633%` F1; `2,044 TP / 167 FP / 111 FN`). Note that the `~93%` absolute indel F1 reflects `bcftools` rather than the aligners; deep-learning callers such as `DeepVariant` `[26]` achieve substantially higher absolute indel accuracy.

Extension ablation (**Fig. 3c**, reproducible via `--single-piece-gap` and `--no-polish`) demonstrated a **`+16.17 pp`** gain in `bcftools` indel F1 from unit-cost wavefront alignment (`77.06%`) to 1-piece affine Gotoh without polishing (`78.28%`), 1-piece Gotoh + canonical left-alignment (`93.20%`), and two-piece convex Gotoh + SV-aware polishing (`93.23%`), showing that canonical left-alignment across tandem repeats dominates downstream indel accuracy once read placement is accurate.

| Metric (Real GIAB `HG002`, `chr20:15–27M`, `24,637` reads, `2` threads) | `vg giraffe -b hifi` | `minimap2 -x map-hifi` | **`tagalign` v1.0** |
| :--- | ---: | ---: | ---: |
| End-to-end wall time (cold / warm) | 931.42 s | 406.56 s | **30.44 s / 24.70 s** |
| Speedup vs `vg giraffe` / `minimap2` (cold–warm) | 1.0× / 0.44× | 2.3× / 1.0× | **30.6–37.7× / 13.4–16.5×** |
| Peak RSS Memory | 2,901 MB | 2,018 MB | **1,218 MB** *(cold)* / **1,235 MB** *(warm)* |
| **GIAB v4.2.1 SNPs (`15–27M`, `n=14,795`) TP / FP / FN (F1)** | 14,532 / 62 / 263 (98.894%) | 14,749 / 207 / 46 (99.150%) | 14,701 / 167 / 94 (99.120%) |
| *Diagnostic:* SNPs (`15.0–25.8M`, `n=14,361`) TP / FP / FN (F1) | 14,357 / 62 / 4 (99.771%) | 14,359 / 45 / 2 (99.837%) | 14,359 / 47 / 2 (99.830%) |
| **GIAB v4.2.1 Indels (`15–27M`, `n=2,155`) TP / FP / FN (F1)** | 1,959 / 130 / 196 (92.319%) | 2,044 / 167 / 111 (93.633%) | 2,032 / 172 / 123 (93.232%) |
| **GIAB `v5.0q` SVs (`>=50 bp`, `n=117`, default Truvari) TP / FP / FN (F1)** | 76 / 17 / 41 (72.38%) | 80 / 6 / 37 (78.82%) | **80 / 5 / 37 (79.21%)** |

### Structural variant discovery on NIST GIAB `v5.0q` (T2T-HG002 Q100)

We called structural variants (`>=50 bp`) from all three `chr20` BAMs with `Sniffles2` v2.8.1 `[23]` and evaluated calls with `Truvari` v5.5.0 `[24]` at **default sequence matching (`pctseq=0.7`)** against the **NIST GIAB `v5.0q` (T2T-HG002 Q100)** benchmark preprint `[12, 13]` (`117` evaluable SVs in `chr20:15M–27M`; **Fig. 4**, **Table 2**).

`tagalign` achieved **`79.21%` SV F1** (`80 TP / 5 FP / 37 FN`; `94.12%` precision, `68.38%` recall), matching `minimap2` in recall with one fewer false positive (`78.82%` F1; `80 TP / 6 FP / 37 FN`; `93.02%` precision) and substantially outperforming surjected `vg giraffe` BAMs (`72.38%` F1; `76 TP / 17 FP / 41 FN`; `81.72%` precision; **Fig. 4a**). We note a design caveat for `vg giraffe`: its authors recommend calling SVs directly from the graph via `vg call` rather than `Sniffles2` on surjected BAMs, so this comparison evaluates linear-BAM SV caller interoperability rather than `vg`'s native graph-calling pipeline. Stratified by SV length (**Fig. 4b**), `tagalign` recalled `24/31` (`77.4%`) in `50–100 bp` (vs `23/31` for `minimap2` and `19/31` for `vg giraffe`), `39/61` (`63.9%`) in `100–500 bp`, `14/21` (`66.7%`) in `500 bp–2 kb`, and `3/4` (`75.0%`) in `>=2 kb` (vs `4/4` for `minimap2` and `2/4` for `vg giraffe`).

Ablation (**Fig. 4c**) confirmed that upgrading from 1-piece affine Gotoh (`74 TP / 12 FP`, `72.91%` F1) to **two-piece convex affine Gotoh** (`+2/-8`, $O_1=12, E_1=4$, $O_2=52, E_2=2$) with giant `>2 kb` SV split alignment and `<96 bp` SV-cluster polishing improved SV F1 by **`+6.30 pp`** (`79.21%`) and cut SV false positives by **58%** (`12` to `5`) by preventing linear gap penalties from shattering `>=75 bp` deletions inside tandem repeats.

### Sublinear haplotype compression and three-chromosome (`chr20–22`) evaluation

To quantify how Move-TAG indexing scales with haplotype count, we built HPRC v1.1 `chr21` indexes (`46.71 Mb` reference) across $H \in \{1, 8, 22, 44, 90\}$ haplotypes (**Fig. 5a,b**, **Table 3**). Expanding from `1` to `90` haplotypes increased raw 1-byte haplotype sequence **`68.3×`** (`46.71` to `3,188.06 Mbp`; `0.012` to `0.80 GB` at 2 bits/base), whereas PFP dictionary size grew **`2.81×`** (`48.97` to `137.65 MB`), Sampled Move-TAG rows grew **`1.95×`** (`26.53M` to `51.64M`), and total `.tidx` disk size grew **`2.82×`** (`0.57` to `1.60 GB`—half the 1-byte raw text and twice the 2-bit packed text at $H=90$; **Fig. 5a**). Correspondingly, mean Move-TAG row span rose **`35.1×`** from `1.76 bp/row` ($H=1$) to **`61.74 bp/row`** ($H=90$; **Fig. 5b**).

We then built a three-chromosome `TAGIDX05` WGS index combining full HPRC v1.1 `chr20` (`88` haps, `1.93 GB`), `chr21` (`90` haps, `1.60 GB`), and `chr22` (`90` haps, `1.35 GB`; `161.97 Mb` combined reference, `147.38M` Move-TAG rows, `4.88 GB` shards + `134.2 MB` collision-free canonical 19-mer router built in `4.92 s` at `543 MB` peak RSS). On `9,000` shuffled real GIAB `HG002` HiFi reads (`3,000` each drawn from `pbmm2` alignments on `chr20`, `chr21`, and `chr22`; `127.42 Mbp`), `tagalign align-wgs` mapped `9,000 / 9,000` reads with **`100.00%` (`9,000/9,000`)** chromosome routing agreement and **`99.944%` (`8,995/9,000`)** coordinate agreement (`<=500 bp`) against `pbmm2` (note that `pbmm2` itself uses `minimap2` and only reads from these three chromosomes were included, so cross-genome paralog routing across all 24 chromosomes remains to be tested). Measured throughput scaled **`1.96×`** from `1` thread (`21.38 s`, `5.96 Mbp/s`) to `2` threads warm (`10.91 s`, `11.68 Mbp/s`; `16.02 s` / `7.96 Mbp/s` cold) at **`2.83 GB` peak RSS** (**Fig. 5c**, **Supplementary Table 1**).

| HPRC `chr21` Haplotypes ($H$) | Total Hap Sequence | PFP Dict Size | Move-TAG Rows | Mean Row Span | Disk `.tidx` Size | Build Wall Time (1t) | Build Peak RSS |
| :---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 46.71 Mbp | 48.97 MB | 26.53 M | 1.76 bp | 0.57 GB | 77.3 s | 2.21 GB |
| 8 | 292.33 Mbp | 69.95 MB | 29.88 M | 9.78 bp | 0.68 GB | 124.4 s | 2.18 GB |
| 22 | 787.04 Mbp | 87.59 MB | 33.59 M | 23.43 bp | 0.84 GB | 183.8 s | 2.53 GB |
| 44 | 1,561.27 Mbp | 104.94 MB | 39.57 M | 39.46 bp | 1.09 GB | 312.1 s | 2.96 GB |
| **90** | **3,188.06 Mbp** *(68.3×)* | **137.65 MB** *(2.81×)* | **51.64 M** *(1.95×)* | **61.74 bp** *(35.1×)* | **1.60 GB** *(2.82×)* | **538.0 s** | **4.03 GB** |

---

## Discussion

`tagalign` demonstrates that seeding PacBio HiFi reads directly through a Move-structure tag array `[3, 8]` can deliver large chromosome-scale speedups—**7–38× faster than `vg giraffe -b hifi` (v1.79.0)** and **3–16.5× faster than `minimap2` (v2.26)** across our MHC and `chr20` benchmarks—while writing standard `GRCh38` BAMs compatible with `samtools`, `bcftools`, `DeepVariant`, and `Sniffles2`. Two practical engineering lessons stand out from our experiments: (1) normalizing reverse-oriented HPRC contigs and bubble nodes to the linear reference frame prior to indexing cuts Move-TAG rows by `45.3%` and build RAM by `39.6%`, and (2) canonical repeat left-alignment and two-piece convex gap scoring drive `+16.17 pp` in `bcftools` indel F1 and `+6.30 pp` in `Sniffles2` SV F1 once reads are placed accurately.

### Current limitations and whole-genome scaling outlook

Several important limitations define the current scope of `tagalign` v1.0 and motivate immediate follow-up work:

1. **Whole-genome index size and memory footprint:** Our three-chromosome index (`161.97 Mb` across `chr20–22`) occupies `4.88 GB` on disk (`~30 MB/Mb`). Extrapolating linearly to the full `3.1 Gb` human genome yields **`~93 GB`** of per-chromosome `.tidx` shards—substantially larger than `minimap2`'s linear `GRCh38` index and comparable to Eskandar et al.'s full whole-genome HPRC v1.1 tag array (`68.6 GiB` unsampled, `6.9 GiB` sampled, `128 GiB` peak construction RAM) `[8]`. Although zero-copy `mmap` demand-paging keeps chromosome-scale RSS low (`1.19–1.35 GB` on `chr20`, `2.83 GB` across `chr20–22`), full 24-chromosome alignment on a high-core server will require a host with `>=128 GB` RAM (or sequential chromosome-partitioned streaming) and will not match `minimap2`'s minimal genome-wide RAM footprint.
2. **Whole-genome runtime is not yet empirically measured:** No full 24-chromosome index has been built or timed on a 32-vCPU machine. Pure arithmetic extrapolation from our 2-thread 3-chromosome throughput (`11.68 Mbp/s` warm, `7.96 Mbp/s` cold) assuming `85%` parallel efficiency on 32 vCPUs yields `~9–14 min` for `90 Gbp` (30× WGS), compared with `~2.1 hr` for `minimap2` and `~4.8 hr` for `vg giraffe` extrapolated from the `chr20` window—but scaling memory-latency-bound seeding from `2` to `32` threads cannot be assumed without measurement. We provide a ready-to-run 32-vCPU bootstrap script (`scripts/run_full_wgs_cloud.sh`) specifically to perform this measurement.
3. **Single alignment per read and scope limits:** `tagalign` v1.0 currently emits one primary alignment per read (or SAM flag `4` if unmapped) with no secondary or supplementary (`SA:Z:`) split-read records, limiting representation of inversions, translocations, and large duplications; it targets PacBio HiFi (`Q30+`) reads only, routes reads to at most two candidate chromosomes, uses x86-64 software prefetching (falling back cleanly without prefetch on ARM/other CPUs), and does not yet emit `MD` or read-group (`RG`) tags. Although v1.0 widens per-node haplotype voting bitmasks to **512 haplotypes** (`[u64; 8]`, covering HPRC Release 2's 464 haplotypes), indexing has so far been tested up to 90 haplotypes of HPRC v1.1.
4. **Next-stage benchmarks required for whole-genome deployment:** Five experiments will establish whole-genome readiness: (i) building all 24 HPRC v1.1 chromosomes and aligning full 30× `HG002` HiFi WGS on 16–32 threads against current `minimap2` (`v2.28+`) and `vg giraffe` (`v1.79.0` with its documented long-read index workflow), all writing sorted BAM; (ii) whole-genome `DeepVariant` `[26]` + `hap.py` evaluation stratified across GIAB segmental duplications, tandem repeats, and MHC; (iii) a second HPRC-external human sample (e.g., `HG005`); (iv) empirical `1, 2, 4, 8, 16, 32`-thread scaling curves; and (v) indexing a chromosome of the 464-haplotype HPRC Release 2 graph.

---

## Online Methods

### 1. HPRC GFA parsing and orientation canonicalization

`tagalign` (`src/gfa.rs`) parses GFA v1.1 segment (`S`), path (`P`), and walk (`W`) lines, groups multi-contig walks by logical haplotype (`sample#hap_idx`), and identifies the linear reference matching `--ref-prefix` (default `GRCh38`). Up to `512` logical haplotypes (`MAX_SUPPORTED_HAPS = 512`) are supported per index via an 8-word (`[u64; 8]`) per-node membership bitmask; inputs exceeding 512 haplotypes fail with an explicit error unless capped with `--max-haps`. Unless `--no-canonicalize` is passed, non-reference contigs with >50% reverse-oriented reference steps (`455` contigs on `chr20`) are reversed end-to-end with inverted step orientations, and non-reference bubble nodes traversed predominantly in reverse (`359,847` nodes on `chr20`) have their stored sequence reverse-complemented and incident walk orientations flipped. Each node receives a monotonic topological reference coordinate `ref_pos` and is flattened into CSR `PodBuf<T>` arrays.

### 2. Exact Prefix-Free Parsing (PFP) with bulk emission and acrocentric poly-`N` guard

For pangenomes exceeding `60 Mbp` total haplotype length, `tagalign` constructs the exact multi-haplotype BWT and Sampled Move-TAG rows via PFP (`src/pfp.rs`) `[1]` (using exact SA-IS `[21]` in `src/sais.rs` for smaller loci):
1. Concatenated canonicalized haplotypes (over alphabet `{EOF=0, SEP=1, A=2, C=3, G=4, T=5, N=6}`) are parsed using a Karp–Rabin rolling hash (`w = 10`, modulus `p = 100`, base `131`), tracking whether every occurrence of each dictionary phrase originates from a single pangenome locus (`97.9%` of phrases on 88-hap `chr20`).
2. Suffix arrays $SA_P$ (parse) and $SA_D$ (dictionary, with `u16` Kasai LCP array $LCP_D$) are computed via SA-IS.
3. Streaming through $SA_D$, locus-unique phrases with uniform preceding BWT character are emitted in $O(1)$ per phrase as merged runs. When `LCP_D[j] == u16::MAX` (saturated `65,535`), `tagalign` checks `slen_j == slen_0` before comparing suffix bytes, eliminating quadratic $O(L^2)$ comparisons across multi-megabase poly-`N` short arms on acrocentric chromosomes (`chr13/14/15/21/22`).

### 3. Sampled Move-TAG table and `TAGIDX05` / `TAGRTR01` serialization

BWT runs (capped at `65,535` and split wherever the sampled pangenome tag changes, with node-boundary-safe sampling every `TAG_SAMPLE_RATE = 16` bases) are stored as 16-byte `#[repr(C)]` `MoveTagRow` structs (`src/index.rs`): `dest_run: u32`, `pan_tag: u32` (or `NO_TAG = u32::MAX`), `dest_off: u16`, `run_len: u16`, `ch: u8`, `strand: u8`, and `_pad: u16` (four rows per 64-byte cache line). Up to three halving passes (span target `8`) balance destination run lengths before writing; LF-mapping advances to `(dest_run, dest_off + off)` and fast-forwards across destination run boundaries in **constant time in expectation** (typically `<2` rows scanned; note that unlike Nishimoto and Tabei's strictly balanced construction `[3]`, `tagalign` does not enforce a strict worst-case $O(1)$ bound). A direct $k$-mer prefix jump table (`k = 11` for graphs $\ge 20\text{ Mbp}$, `50.33 MB`; `k = 10` otherwise) and 64-run `next_char_run`/`prev_char_run` checkpoints accelerate backward search.

`TAGIDX05` serializes all 9 graph and index arrays at 16-byte alignment for zero-copy `memmap2` loading, appends a 64-bit FNV-1a structural/boundary integrity checksum trailer, and validates all bounds, section lengths, and checksums on `load()` (retaining backwards-compatible loading of `TAGIDX04`/`TAGIDX03`). For multi-chromosome indexing (`src/wgs.rs`), `tagalign build-wgs` packs canonical 19-mer minimizers (`w = 61` default) into a `mmap`-backed open-addressed `u64` hash table (`TAGRTR01`: 38-bit exact canonical 19-mer + 26-bit chromosome mask, zero key collisions, up to 26 chromosomes). `tagalign align-wgs` routes each read to its highest-voting chromosome shard and disambiguates a second chromosome when secondary votes reach $\ge 45\%$ of the top shard or primary `MAPQ < 20`.

### 4. Leapfrog strided seeding, haplotype-voting chaining, and paralog disambiguation

`tagalign` (`src/seed.rs`) probes reads every `stride = 300 bp` (with adaptive gap densification) in 16-way interleaved batches issuing x86-64 `_mm_prefetch` hints on `kmer_table` and `rows[dest_run]`. Each probe jumps via the $k$-mer table and extends backward up to `max_walk = 52 bp` until reaching a unique or low-multiplicity interval (`multiplicity <= 8`, `min_seed_len = 19 bp`), then walks up to `16` LF steps to retrieve exact sampled `(pan_tag, strand)` coordinates. Sparse DP chaining (`src/chain.rs`; `MAX_LOOKBACK = 64`, `MAX_DIST_Q = 25 kb`, `MAX_DIST_R = 120 kb`, `dd <= 60 kb`) tallies allele-specificity-weighted votes over the 512-bit node haplotype bitmasks to rank up to `6` closest indexed haplotypes per chain, with coverage-triggered Top-2 paralog disambiguation.

### 5. Two-piece convex banded Gotoh DP, giant-SV split, and exact `GRCh38` surjection

Inter-anchor gaps (`src/extend.rs`) are aligned against the local haplotype sequence reconstructed from the `mmap`-backed CSR walk using zero-allocation **two-piece convex banded affine-gap Gotoh DP** (`+2/-8`, $O_1 = 12, E_1 = 4$, $O_2 = 52, E_2 = 2$; toggleable to 1-piece `+2/-4/-6/-1` via `--single-piece-gap`) using the exact score-to-penalty identity $S(i, j) = (i + j) - H(i, j)$ ($dH_X = 10$, $dH_{\text{open1}} = 17$, $dH_{\text{ext1}} = 5$, $dH_{\text{open2}} = 55$, $dH_{\text{ext2}} = 3$) and 64-bit XOR suffix-first exact peeling. Gaps exceeding `2,000 bp` or `MAX_DP_CELLS = 1,500,000` invoke single-breakpoint `split_align_giant_sv`; read ends use Z-drop semi-global banded Gotoh DP (`+2/-4/-6/-1`). `surject_to_ref` projects reference segments in $O(1)$ and aligns non-reference bubbles (`<= 250 kb`) against spanned `GRCh38` intervals, followed by `polish_ref_ops` (toggleable via `--no-polish`: coalescing edit clusters within `<24 bp` or `<96 bp` around `>=15 bp` indels up to `2,048 bp` windows, then left-aligning all `I`/`D` ops across preceding `=` matches). Unmapped reads are emitted with SAM flag `4`; both plain and gzip-compressed FASTQ inputs are supported natively (`src/dna.rs`).

### 6. Benchmarking protocols and committed evidence

All local benchmarks ran on a 2-vCPU x86-64 Linux VM (AVX2/BMI2, `7.8 GiB` RAM, Ubuntu 24.04) timed with `/usr/bin/time -v`. Software versions: `tagalign` v1.0.0 (`rustc 1.100.0`, `--release`, LTO=`fat`), `vg giraffe` v1.79.0 (`-b hifi`), `minimap2` v2.26-r1175 (`-ax map-hifi`), `samtools` 1.19.2, `bcftools` 1.19, `Sniffles2` v2.8.1, and `Truvari` v5.5.0. All raw `/usr/bin/time -v` logs, evaluation JSONs, and Truvari summaries are committed in `benchmarks/`, and `scripts/make_figures.py` regenerates Figures 1–5 directly from those files. Driver scripts for each tier reside in `bench/` (`run_bench.py`, `run_tier2_bench.py`, `run_tier3_giab.sh`, `run_tier4_multichr.sh`, `eval_alignments.py`, `eval_giab_chr20.py`, `audit_sam.py`).

---

## Figures & Legends

![Figure 1: TagAlign Architecture, Contig Canonicalization & Cold/Warm Performance](figures/fig1_architecture_canon.png)

**Figure 1 | Architecture, orientation canonicalization, and `chr20` runtime/memory profile of `tagalign` v1.0.**  
**a**, Six-stage graphless alignment pipeline from HPRC GFA orientation canonicalization and exact PFP through 16-byte Sampled Move-TAG indexing (`TAGIDX05`), 16-way prefetched leapfrog seeding, two-piece convex banded Gotoh DP, and exact `GRCh38` surjection.  
**b**, Effect of contig and non-reference bubble orientation canonicalization on 88-haplotype HPRC `chr20` relative to the raw GFA (100%): PFP dictionary (`-38.8%`), Move-TAG rows (`-45.3%`), index disk size (`-28.4%`, `2.693 → 1.927 GB`), and build peak RSS (`-39.6%`, `6.973 → 4.214 GiB`).  
**c**, Honest end-to-end wall-clock time (log scale, `2` threads) on `24,637` real GIAB `HG002` HiFi reads (`chr20:15–27M`) showing both cold `mmap` (`30.4 s`, including `~5.7 s` OS page-in) and warm page-cache (`24.7 s`) runs vs `minimap2` (`406.6 s`) and `vg giraffe` (`931.4 s`).  
**d**, Peak resident memory (`GiB`) on the same real `HG002` `chr20` run (`1.19 GiB` cold / `1.21 GiB` warm vs `1.97 GiB` `minimap2` and `2.83 GiB` `vg giraffe`).

![Figure 2: Tier 1 MHC and Tier 2 Full chr20 Path-Removed Leave-One-Out Benchmarks](figures/fig2_mhc_chr20_loo.png)

**Figure 2 | Path-removed leave-one-out benchmarks in human MHC and full `chr20` (all tools writing SAM).**  
**a**, Wall-clock alignment time (`2` CPU threads, `~100 Mbp` simulated HiFi reads) on Tier 1 MHC (`4.8 Mb`, 8 haps, held-out `HG002`) and Tier 2 full `chr20` (`64.4 Mb`, 88 haps, held-out `HG00438`).  
**b**, Mapping accuracy within `250 bp` of graph-projected `GRCh38` ground truth.  
**c**, High-confidence `MAPQ=60` false-positive rate and exact wrong-read counts (`n=33` vs `85` and `124` in MHC; `n=7` vs `8` and `25` on full `chr20`).

![Figure 3: Real NIST GIAB HG002 chr20:15-27M Small-Variant Calling & Ablation](figures/fig3_giab_smallvar.png)

**Figure 3 | Real NIST GIAB `HG002` PacBio Sequel II HiFi speed, diploid small-variant accuracy, and alignment ablation (`chr20:15M–27M`).**  
**a**, End-to-end wall-clock time (log scale, `2` threads) on `24,637` real `HG002` HiFi reads (`349.34 Mbp`, `29.1×` local depth, 88-hap `chr20`).  
**b**, Primary GIAB v4.2.1 `bcftools` SNP and Indel F1 across the full `15–27 M` window, plus the diagnostic `15.0–25.8 M` euchromatic SNP breakdown.  
**c**, Extension and polishing ablation on real `HG002` HiFi reads, showing the `+16.2` percentage-point (pp) gain in indel F1 from unit-cost WFA (`77.06%`) to two-piece convex Gotoh with canonical left-alignment (`93.23%`).

![Figure 4: Structural Variant Discovery on Real GIAB HG002 HiFi Data (v5.0q Default Truvari)](figures/fig4_giab_sv.png)

**Figure 4 | Structural variant discovery on real NIST GIAB `HG002` HiFi reads against GIAB `v5.0q` (`Sniffles2` + default `Truvari`).**  
**a**, Overall SV precision, recall, and F1 (`>=50 bp`, `n=117` SVs in `chr20:15M–27M`, default `Truvari` `pctseq=0.7`): `tagalign` (`80 TP, 5 FP`, `79.2%` F1) matches `minimap2` (`80 TP, 6 FP`, `78.8%` F1) and improves over surjected `vg giraffe` BAMs (`76 TP, 17 FP`, `72.4%` F1).  
**b**, SV recall stratified by variant length (`50–100 bp`, `100–500 bp`, `500 bp–2 kb`, `>=2 kb`).  
**c**, Ablation of two-piece convex Gotoh + giant-SV split alignment + `<96 bp` SV-cluster polish (`74 TP, 12 FP` → `80 TP, 5 FP`; `-58%` FP, `+6.3 pp` SV F1).

![Figure 5: Sublinear Haplotype Compression and Empirical 3-Chromosome Evaluation](figures/fig5_wgs_scaling.png)

**Figure 5 | Sublinear haplotype compression on HPRC `chr21` and empirical three-chromosome (`chr20–22`) evaluation.**  
**a**, On-disk `.tidx` index size (blue) vs raw 1-byte (dashed grey) and 2-bit packed (dotted grey) haplotype sequence across $H \in \{1, 8, 22, 44, 90\}$ HPRC v1.1 `chr21` haplotypes (`2.82×` disk growth for `68.3×` sequence).  
**b**, Mean Move-TAG row span (`bp / row`) across $H = 1 \rightarrow 90$, climbing `35.1×` (`1.76` to `61.74 bp/row`) as Move-TAG rows grow only `1.95×`.  
**c**, Empirical `tagalign align-wgs` throughput on `9,000` shuffled real `HG002` HiFi reads across `chr20 + chr21 + chr22` (`100.0%` chromosome routing accuracy vs `pbmm2`; `5.96 Mbp/s` on 1 thread, `7.96 Mbp/s` cold and `11.68 Mbp/s` warm on 2 threads, `1.96×` 1→2-thread scaling).

---

## Supplementary Tables

### Supplementary Table 1 | Three-chromosome `TAGIDX05` shard metrics and per-chromosome `HG002` routing concordance

| Chromosome | Ref Length | Indexed Haps | Move-TAG Rows | Mean Row Span | Disk `.tidx` | Real `HG002` Reads | Chromosome Route Acc | Coord Concordance (`<=500 bp` vs `pbmm2`) |
| :--- | ---: | :---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `chr20` | 64.44 Mb | 88 | 56.82 M | 94.68 bp | 1.93 GB | 3,000 | 100.00% (3,000/3,000) | 99.90% (2,997/3,000) |
| `chr21` | 46.71 Mb | 90 | 51.64 M | 61.74 bp | 1.60 GB | 3,000 | 100.00% (3,000/3,000) | 99.97% (2,999/3,000) |
| `chr22` | 50.82 Mb | 90 | 38.93 M | 82.85 bp | 1.35 GB | 3,000 | 100.00% (3,000/3,000) | 99.97% (2,999/3,000) |
| **Total (`TAGIDX05`)** | **161.97 Mb** | **88–90** | **147.38 M** | **80.03 bp** | **4.88 GB** *(+134 MB router)* | **9,000** | **100.00% (9,000/9,000)** | **99.944% (8,995/9,000)** |

---

## References

1. Boucher, C., Gagie, T., Kuhnle, A., Langmead, B., Manzini, G. & Mun, T. Prefix-free parsing for building big BWTs. *Algorithms Mol. Biol.* **14**, 13 (2019).
2. Li, H. BWT construction and search at the terabase scale. *Bioinformatics* **40**, btae717 (2024).
3. Nishimoto, T. & Tabei, Y. Optimal-time queries on BWT-runs compressed indexes. *Proc. 48th ICALP (LIPIcs)* **198**, 101:1–101:15 (2021).
4. Zakeri, M., Brown, N. K., Ahmed, O. Y., Gagie, T. & Langmead, B. Movi: a fast and cache-efficient full-text pangenome index. *iScience* **27**, 111464 (2024).
5. Zakeri, M., Brown, N. K., Gagie, T. & Langmead, B. Movi 2: Fast and space-efficient queries on pangenomes. Preprint at *bioRxiv* https://doi.org/10.1101/2025.10.16.682873 (2025).
6. Rossi, M., Oliva, M., Langmead, B., Gagie, T. & Boucher, C. MONI: A pangenomic index for finding maximal exact matches. *J. Comput. Biol.* **29**, 169–187 (2022).
7. Oliva, M. et al. Accurate short-read alignment through r-index-based pangenome indexing (Moni-align). *Genome Res.* **35**, 1609–1620 (2025).
8. Eskandar, P., Paten, B. & Sirén, J. Lossless pangenome indexing using tag arrays. *Proc. WABI (LIPIcs)* **344**, 8:1–8:20 (2025); extended version at *Research Square* https://doi.org/10.21203/rs.3.rs-8233501/v1 (2026).
9. Olbrich, J. & Ohlebusch, E. The TAG array of a multiple sequence alignment. *Proc. CPM (LIPIcs)* **369**, 29 (2026); arXiv:2511.19068.
10. Chang, X. et al. Rapid, accurate long- and short-read mapping to large pangenome graphs with vg Giraffe. Preprint at *bioRxiv* https://doi.org/10.1101/2025.09.29.678807 (2025).
11. Li, H. & Homer, N. Fast genomic read alignment with minibwa. Preprint at *arXiv* arXiv:2606.15357 (2026).
12. Olson, N. D. et al. The Genome In A Bottle HG002 assembly-based variant benchmark set enables comprehensive benchmarking of small and structural variants (v5.0q). Preprint at *bioRxiv* https://doi.org/10.64898/2026.09.23.752440 (2026).
13. Hansen, N. F. et al. A complete diploid human genome benchmark for personalized genomics (T2T-HG002 Q100). Preprint at *bioRxiv* (2025).
14. Liao, W.-W. et al. A draft human pangenome reference. *Nature* **617**, 312–324 (2023).
15. Hickey, G. et al. Pangenome graph construction from genome alignments with Minigraph-Cactus. *Nat. Biotechnol.* **42**, 663–673 (2024).
16. Sirén, J. et al. Pangenomics enables genotyping of known structural variants in 5,202 diverse genomes. *Science* **374**, abg8871 (2021).
17. Li, H. Minimap2: pairwise alignment for nucleotide sequences. *Bioinformatics* **34**, 3094–3100 (2018).
18. Rautiainen, M. & Marschall, T. GraphAligner: rapid and versatile sequence-to-graph alignment. *Genome Biol.* **21**, 253 (2020).
19. Li, H., Feng, X. & Chu, C. The design and construction of reference pangenome graphs with minigraph. *Genome Biol.* **21**, 265 (2020).
20. Gagie, T., Navarro, G. & Prezza, N. Fully functional suffix trees and optimal text searching in BWT-runs bounded space. *J. ACM* **67**, 2:1–2:54 (2020).
21. Nong, G., Zhang, S. & Chan, W. H. Two efficient algorithms for linear time suffix array construction. *IEEE Trans. Comput.* **60**, 1471–1484 (2011).
22. Wagner, J. et al. Benchmarking challenging small variants with linked and long reads (GIAB v4.2.1). *Cell Genomics* **2**, 100128 (2022).
23. Smolka, M. et al. Detection of mosaic and population-level structural variants with Sniffles2. *Nat. Biotechnol.* **42**, 1571–1580 (2024).
24. English, A. C., Menon, V. K., Gibbs, R. A., Metcalf, G. A. & Sedlazeck, F. J. Truvari: refined structural variant comparison preserves allelic diversity. *Genome Biol.* **23**, 271 (2022).
25. Danecek, P. et al. Twelve years of SAMtools and BCFtools. *GigaScience* **10**, giab008 (2021).
26. Poplin, R. et al. A universal SNP and small-indel variant caller using deep neural networks. *Nat. Biotechnol.* **36**, 983–987 (2018).
