# TagAlign v2.2: Near-Constant-Time Long-Read Pangenome Alignment via Sampled Move-TAG Indexing Improves Structural Variant Resolution in Complex Medically Relevant Genes

Arvis Sulovari  
*TagAlign v2.2.0-beta Technical White Paper · December 2026*  
Source code, scripts, and single-source benchmark manifest: [github.com/asulovar/tagalign](https://github.com/asulovar/tagalign)

---

## Abstract

Long-read sequencing enables discovery of structural variants (SVs) and complex insertions inaccessible to short reads, yet aligning whole human genomes against large pangenome references remains computationally expensive. Linear aligners (`minimap2`) align quickly to a single reference genome (GRCh38) but clip or fragment reads spanning multi-kilobase non-reference insertions, whereas graph-based pangenome aligners (`vg giraffe`) either slow down as haplotype counts grow or require per-sample k-mer counting, subgraph sampling, and re-indexing before mapping can begin. Here we present **TagAlign v2.2.0-beta**, a single-binary Rust long-read pangenome aligner that indexes all reference haplotype walks directly using a run-length compressed Move-TAG structure (`.tidx`), eliminating runtime graph traversal and per-sample graph re-indexing while projecting alignments onto standard linear GRCh38 coordinates.

Across a controlled haplotype-scaling sweep on chromosome 20 (`HG002`, 30× PacBio HiFi, 32 vCPUs, with `HG002` excluded from all pangenomes), TagAlign aligns directly against all 458 haplotypes of the Human Pangenome Reference Consortium (HPRC) Release 2 (`v2.1-eval`) graph in **26.3 s** — rising only **1.11×** from 90 to 458 haplotypes (**1.23×** from 1 to 458 haplotypes). On matched 458-haplotype graphs, TagAlign is **33.1× faster end-to-end per sample** than haplotype-sampled `vg v1.79.0` (**26.3 s** vs. **868.9 s**, including 10.1 min of per-sample preparation), **9.9× faster** comparing read alignment alone (**260.2 s**), **24.4× faster** than direct full-graph `vg v1.79.0` (**640.1 s**), and **8.7× faster** than `minimap2 v2.31` on the identical 1-haplotype GRCh38 reference (**21.4 s** vs. **186.0 s**), while using **3.7×–6.6× less alignment RAM** than `vg v1.79.0` (**8.3 GiB** vs. **30.5–54.9 GiB**). On full 30× whole-genome `HG002` PacBio HiFi sequencing (7,006,815 reads; 99.43 Gbp) on identical Google Cloud `n2-highmem-32` hardware (\$2.08/hr), TagAlign v2.2 (90-haplotype HPRC v1.1 pangenome) reduces total alignment compute by **3.34×** (**15.08** vs. **50.31** CPU-hours) and cuts per-genome cloud alignment cost by **55%–68%** (**~\$1.41** warm-RAM / **~\$2.01** cold-disk vs. **~\$4.46** for 1-haplotype linear `minimap2 v2.31`), while eliminating the **48.5 min** and **146.1 GiB** RAM (**~\$1.68/sample**) required by `vg v1.79.0` for per-sample whole-genome personalization and re-indexing before mapping read #1. On the NIST CMRG v1.00 benchmark of 216 medically relevant dark-gene SVs, TagAlign v2.2 outperforms linear `minimap2 v2.31` by **+2.57 percentage points F1** (**94.51%** vs. **91.94%**), cuts false positives by **more than half** (**5** vs. **12**), and uniquely resolves 5 clinical insertions (61 bp – 2.1 kb) in `ABR`, `SLC6A3`, `EEF1A2`, and `GTF2IRD2` (with CMRG deletions tied), while matching `minimap2` across unique-region SNPs (**99.988%** F1), unique-region INDELs (**99.924%** F1), and tandem-repeat insertions and deletions (**99.340%** F1). Current v2.2 beta trade-offs — an **82.7 GiB** memory-mapped whole-genome index footprint and a bounded SNP precision drop inside cross-chromosome segmental duplications — are explicitly quantified and targeted for v2.3.

---

## 1. Introduction

Accurate long-read sequencing (PacBio HiFi and Oxford Nanopore R10) has transformed human genomics by spanning repetitive regions and multi-kilobase structural variants (SVs) that fragment short-read alignments [7, 8]. Despite these read lengths, most production pipelines still align reads to a single linear reference genome (GRCh38) using `minimap2` [1]. Linear alignment is fast to index, uses modest memory (~27 GiB on whole genomes), and achieves >99.9% accuracy in unique regions of the genome. However, when a sequenced individual carries a multi-kilobase insertion absent from GRCh38, linear aligners lack homologous template sequence across the inserted allele, forcing reads to soft-clip at breakpoints or split into disjoint supplementary fragments — reducing SV recall and elevating false-positive breakpoint calls in medically relevant complex ("dark") genes [7].

Human pangenome references from the Human Pangenome Reference Consortium (HPRC) — spanning 90 phased haplotypes in Release 1 (`v1.1`) [4] and ~458 held-out haplotypes in Release 2 (`v2.1-eval`) [5] — embed common human structural alleles directly in the reference. State-of-the-art graph aligners such as `vg giraffe` [2, 3] capture this diversity but face a structural scaling dilemma: mapping directly against the full 458-haplotype graph slows down and demands heavy memory as haplotypes accumulate, whereas the recommended haplotype-sampling workflow avoids full-graph slowdown only by running **per-sample k-mer counting (`KMC`), personalized diploid subgraph selection (`vg haplotypes`), and long-read index construction (`vg autoindex`)** for every new genome before alignment can begin.

**TagAlign v2.2.0-beta** resolves this trade-off with a different architectural primitive. Rather than traversing variation-graph bubbles at alignment time or rebuilding personalized graphs per sample, TagAlign flattens all pangenome haplotype walks into a single run-length compressed **Move-TAG** index [6] built once offline. Because human haplotypes share >99% sequence identity, the number of run-length intervals ($r$) scales with unique pangenome sequence compressibility rather than linearly with the number of haplotypes ($H$). Reads find exact-match anchors directly on compressed haplotype walks in $O(1)$ time per query base regardless of haplotype count, chain collinearly in native haplotype coordinates across multi-kilobase insertions, extend via banded affine-gap alignment, and project back onto linear GRCh38 coordinates for drop-in compatibility with standard variant callers (`DeepVariant` [9], `Sniffles2` [10]).

To make every benchmark transparent and fair, this white paper explicitly states the **reference scope** of every comparison and organizes findings from **where TagAlign v2.2 is clearly stronger**, to **where it achieves parity**, to **where it currently trails and what v2.3 addresses**.

---

## 2. Algorithm and Architecture

### 2.1 Four-Stage Haplotype-Walk Alignment Pipeline

TagAlign processes each long read through four deterministic stages, summarized alongside plain-English functions, asymptotic complexity, and measured whole-genome CPU shares in **Table 1** and illustrated directly on real `HG002` 30× PacBio HiFi data in **Figure 1**.

**Table 1. TagAlign v2.2 pipeline stages, plain-English function, complexity, and measured whole-genome CPU profile (HG002 30× PacBio HiFi WGS, 7,006,815 reads, 99.43 Gbp, 32 vCPUs).**

| Stage | Technical Name | Plain-English Function | Complexity | Measured WGS CPU Share | Real-Data Evidence (Fig. 1) |
|---|---|---|---|---:|---|
| **Stage 1** | Chromosome Routing & Zero-Copy `mmap` | Uses a whole-genome minimizer table ($w=61$) to route each read to its best-matching chromosome shard (or the decoy shard), avoiding redundant whole-genome scanning | $O(L/w)$ lookup; 89 ms `mmap` load | **4.2%** (`2,338 s` CPU) | 6.834M primary mapped, 455k multi-chr disambiguated, 132k decoy-absorbed, 41k unmapped (Fig. 1A) |
| **Stage 2** | Exact-Match Anchoring (Seeding) | Rapidly finds short exact sequence matches between the read and compressed pangenome haplotype walks using $O(1)$ Move-TAG backward stepping | $O(1)$ per query base; independent of $H$ | **6.4%** (`3,527 s` CPU) | Anchoring CPU rises only 1.28× across a 458× expansion in haplotypes (Fig. 2C) |
| **Stage 3** | Collinear Haplotype-Walk Chaining | Links exact-match anchors that follow the same haplotype walk in order, preferring uninterrupted paths through non-reference insertions | $O(k \log k)$ bounded DP | **0.9%** (`512 s` CPU) | 17/34 HG002 reads chain directly onto alternate walk `HG00741#2` (+8.3 kb) at `chr20:25.54 Mb` (Fig. 1B) |
| **Stage 4** | Banded Base-Level Extension & GRCh38 Projection | Computes base-by-base affine-gap alignment on the winning haplotype walk, translates coordinates and CIGAR/MD strings onto GRCh38, and emits split supplementary records | Banded $O(L \cdot B)$ SIMD extension | **88.4%** (`48,694 s` CPU) | 3× more clean spanning ≥1 kb insertion reads (6 vs. 2) and 0 split fragments vs. 4 in `minimap2` (Fig. 1C) |

*Table 1 Footnote: `mmap` = operating-system memory mapping (zero-copy disk-to-RAM loading without deserialization); $w$ = minimizer window size (61 bp); $L$ = read length; $H$ = number of indexed haplotypes (90 in HPRC v1.1); $B$ = alignment band width; CIGAR/MD = SAM/BAM alignment operation and mismatch strings; CPU share percentages sum to 100% of stage-timed CPU (`55,071 s` across 32 threads; process total `15.08` CPU-hours).*

![Figure 1: Step-by-step TagAlign v2.2 pipeline illustrated with real HG002 30x PacBio HiFi data](figures/fig1_pipeline_real_data.png)

**Figure 1. TagAlign v2.2 maps long reads directly onto compressed pangenome haplotype walks in four measured stages.** All panels show measured outputs on `HG002` (NA24385) 30× PacBio HiFi data without synthetic illustrations. **A,** Stage 1 chromosome routing and decoy filtering across all 7,006,815 whole-genome reads (6,834,448 primary mapped on `chr1–22, X, Y`; 454,652 disambiguated across ≥2 chromosomes; 131,843 absorbed by the GRCh38 decoy shard; 40,524 unmapped with no seed/extension hit), loaded via zero-copy `mmap` in 89 ms with 0 SAM/BAM defects across 50,499 audited reads. **B,** Stages 2–3 exact-match anchoring and walk chaining illustrated on the real 89-haplotype HPRC v1.1 bubble at `chr20:25,544,091` (57 GFA nodes): GRCh38 spans 1.91 kb whereas 11 alternate haplotypes (including `HG00741#2`, 10.29 kb) carry an intact +8.3 kb insertion walk chosen by 17 of 34 matched `HG002` reads. **C,** Stage 4 base-level extension and GRCh38 projection on those 34 matched reads yields 3× more clean spanning ≥1 kb insertion alignments (6 vs. 2), fewer breakpoint-clipped reads (11 vs. 19), and zero split supplementary fragments (0 vs. 4) compared to linear `minimap2 v2.31`. **D,** Whole-genome CPU breakdown (15.08 total CPU-hours; 88.4% in base-level extension and only 11.6% combined in routing, anchoring, and chaining) alongside the 87.46 GiB memory-mapped index layout (85.46 GiB across 25 chromosome/decoy shards plus 2.00 GiB whole-genome router).

### 2.2 Run-Length Move-TAG Index Construction and Mathematical Formulation

Given a per-chromosome variation graph $\mathcal{G}_c = (V_c, E_c, \mathcal{P}_c)$ containing $H_c$ haplotype walks, TagAlign first canonicalizes reverse-oriented assembly contigs onto the forward GRCh38 strand and inserts explicit fragment-boundary sentinels between disjoint assembly contigs (preventing spurious cross-fragment chaining). Using Prefix-Free Parsing (PFP) to avoid constructing an uncompressed suffix array in RAM, TagAlign builds a run-length compressed Burrows–Wheeler Transform (BWT) of all $N_c = \sum_{h=1}^{H_c} |P_h|$ haplotype bases. On HPRC v1.1 `chr1` (90 haplotypes; 20.37 Gbp of total haplotype sequence), PFP compresses the text to 4.37M unique phrases (97.0% locus-unique) and 214.8M Move-TAG rows with an average run length of $\bar{\ell} = 94.85\text{ bp}$ (~95× BWT compression), completing in 36.5 min with 20.66 GiB peak RAM.

At query time, each Move-TAG row $i \in [0, r)$ stores its BWT character, run length $\ell_i$, destination run $d_i$, destination offset $\omega_i$, and a sampled haplotype position tag every $d = 16$ positions. Advancing one base backward in exact-match anchoring (seeding) reduces to a single constant-time array transition:

$$(i', o') = \bigl(d_i,\; \omega_i + o\bigr)$$

followed by a fast-forward adjustment whenever $\omega_i + o \ge \ell_{i'}$. Across all 25 whole-genome HPRC v1.1 shards (`chr1–22, X, Y`, plus `chrUn_decoys`), the entire binary index (`.tidx`) contains **2,671,940,789** Move-TAG rows occupying **85.46 GiB** on disk (plus a **2.00 GiB** minimizer router) and attaches instantaneously via zero-copy `mmap` in **89 ms** (**Table 2**, **Supplemental Note S1**).

**Table 2. Exact memory-mapped whole-genome binary index layout (90-haplotype HPRC v1.1, 25 shards + router).**

| Index Component | Size (GiB) | Share (%) | Purpose During Alignment |
|---|---:|---:|---|
| Move-TAG transition rows (`2.67B` rows) | 39.82 | 45.5% | $O(1)$ per-base exact-match anchoring (seeding) |
| Haplotype walk node IDs (`hap_walks`) | 16.42 | 18.8% | Reconstructing linear sequence along chosen haplotype walks |
| Haplotype cumulative offsets (`hap_offsets`) | 16.42 | 18.8% | Fast coordinate translation along walks (v2.3 compression target) |
| Graph node metadata & sequences (`nodes` + `node_seqs`) | 9.57 | 10.9% | Storing unique variation-graph segment bases & GRCh38 projection coordinates |
| 11-mer jump table & rank checkpoints | 3.24 | 3.7% | Accelerating initial 11-mer anchor lookups & tag recovery |
| Whole-genome chromosome router ($w=61$) | 2.00 | 2.3% | Routing each read to candidate chromosome / decoy shards |
| **Total Memory-Mapped Footprint** | **87.46** | **100.0%** | **Loaded via zero-copy `mmap` in 89 ms; 82.69 GiB peak active RSS** |

*Table 2 Footnote: Measured directly from the TagAlign v2.2 binary index headers (`benchmarks/wgs_v22_beta/benchmarks_wgs_v22/hg002_hifi_tagalign.time.log`). RSS = resident set size (active physical RAM used during alignment).*

### 2.3 Haplotype-Aware Chaining, Banded Extension, and Mapping Quality

Exact-match anchors $a_i = (q_i, r_i, h_i, \text{hp}_i, p_i, \ell_i)$ record read offset $q_i$, GRCh38 projection coordinate $r_i$, haplotype walk identifier $h_i$, native walk offset $\text{hp}_i$, graph topological position $p_i$, and match length $\ell_i$. Collinear chains are scored by dynamic programming:

$$f(i) = \max\!\left\{\, w(a_i),\;\; \max_{j \in \mathcal{N}(i)} \Bigl[\, f(j) + w(a_i) - \min\!\bigl(\text{ov}_{ji},\,\tfrac{1}{2}w(a_i)\bigr) + \gamma_{\text{hap}}(a_j, a_i) - \beta(\delta_{ji}) \,\Bigr] \right\}$$

where the gap distance $\delta_{ji}$ uses exact native haplotype walk offsets whenever consecutive anchors share a haplotype ($h_i = h_j$) — rendering multi-kilobase pangenome insertions **zero-gap collinear chains** — and falls back to linear/topological coordinates across recombination switches:

$$\delta_{ji} = \begin{cases} \bigl\lvert (\text{hp}_i - \text{hp}_j) - (q_i - q_j) \bigr\rvert & \text{if } h_i = h_j \text{ and } 0 < \text{hp}_i - \text{hp}_j \le 120\text{ kb} \\ \min\!\bigl(\lvert (r_i - r_j) - (q_i - q_j) \rvert,\; \lvert \lvert p_i - p_j \rvert - (q_i - q_j) \rvert\bigr) & \text{otherwise} \end{cases}$$

Top chains are extended via SIMD-accelerated banded affine-gap alignment (`edlib` / Myers bit-vector and banded wavefront/DP fallback) directly against the winning haplotype walk, then projected onto linear GRCh38 coordinates with strict coordinate-bounds validation ($0 \le \text{ref\_start} < \text{ref\_end} \le \text{ref\_len}$; reads falling exclusively within non-GRCh38 assembly overhangs are cleanly marked unmapped). Mapping quality ($Q \in [0, 60]$) combines the primary-to-secondary score margin $(S_1 - S_2)/S_1$ (where $S_2 = \max(S_{\text{intra}}, S_{\text{cross-chr}}, S_{\text{decoy}})$), substitution identity $\mu_{\text{id}}(I_{\text{sub}})$, and aligned read fraction $\mu_{\text{clip}}(f_{\text{aln}})$:

$$Q = \operatorname{clamp}_{[0,60]}\!\left(\operatorname{round}\!\left(60 \cdot \frac{\max(0, S_1 - S_2)}{S_1} \cdot \mu_{\text{id}}(I_{\text{sub}}) \cdot \mu_{\text{clip}}(f_{\text{aln}})\right)\right)$$

---

## 3. Results

Following a transparent **Better → Parity → Limitations** capability hierarchy, we report (1) identical-reference haplotype scaling from 1 to 458 haplotypes against both `minimap2 v2.31` and `vg v1.79.0`, (2) whole-genome 30× speed, compute cost, and alignment integrity, (3) clinical dark-gene structural variant accuracy, and (4) genome-wide small-variant parity and mechanistic bubble resolution.

### 3.1 Near-Constant End-to-End Per-Sample Speed (vs. One-Time Build Time) from 1 to 458 Haplotypes

To test how pangenome aligners scale as reference diversity grows nearly 500-fold — with **zero sample leakage** — we benchmarked `TagAlign v2.2`, `vg giraffe v1.79.0` ("Rooter", both direct full-graph and author-recommended haplotype-sampled modes), and `minimap2 v2.31-r1302` on chromosome 20 (`155,600` 30× `HG002` PacBio HiFi reads, `2.20 Gbp`, 32 vCPUs, 3 warm-cache replicates per configuration) across three reference sizes: **1 haplotype** (linear GRCh38), **90 haplotypes** (HPRC v1.1; `HG002` absent), and **458 haplotypes** (HPRC Release 2 `v2.1-eval`; `HG002`, `HG005`, and `NA19240` programmatically verified absent) (**Table 3**, **Figure 2**).

**Table 3. Controlled haplotype-scaling sweep on chromosome 20 (`HG002` 30× PacBio HiFi, 155,600 reads, 32 vCPUs, 3 warm-cache replicates; `HG002` excluded from all pangenomes).**

| Reference Scope (What Is Compared) | Aligner & Mode | One-Time Offline Build Wall | Repeated Per-Sample Prep (Before Read #1) | Median Read Alignment Wall (s) | **End-to-End Per-Sample Wall (s)** | Peak Align RAM (GiB) | Index Size (GiB) |
|---|---|---:|---:|---:|---:|---:|---:|
| **1 hap** (Identical linear GRCh38 `chr20`) | **`TagAlign v2.2`** | 1.2 min | **0 s** | **21.4 s** | **21.4 s** | **1.32** | 0.75 |
| **1 hap** (Identical linear GRCh38 `chr20`) | `minimap2 v2.31` | 4.1 s | 0 s | 186.0 s | 186.0 s | 15.52 | 0.12 |
| **90 haps** (Identical HPRC v1.1 `chr20`) | **`TagAlign v2.2`** | 8.1 min | **0 s** | **23.7 s** | **23.7 s** | **2.45** | 1.90 |
| **90 haps** (Identical HPRC v1.1 `chr20`) | `vg v1.79.0` (sampled) | 9.3 min (`.hapl`) | 265.6 s (4.4 min) | 243.8 s | 509.4 s | 32.21 | 0.35 |
| **90 haps** (Identical HPRC v1.1 `chr20`) | `vg v1.79.0` (direct) | 5.2 min | 0 s | 382.2 s | 382.2 s | 42.25 | 0.42 |
| **458 haps** (Identical HPRC v2.1-eval `chr20`) | **`TagAlign v2.2`** | 43.3 min | **0 s** | **26.3 s** | **26.3 s** | **8.31** | 8.10 |
| **458 haps** (Identical HPRC v2.1-eval `chr20`) | `vg v1.79.0` (sampled) | 46.7 min (`.hapl`) | 608.7 s (10.1 min) | 260.2 s | 868.9 s | 30.54 | 0.55 |
| **458 haps** (Identical HPRC v2.1-eval `chr20`) | `vg v1.79.0` (direct) | 25.6 min | 0 s | 640.1 s | 640.1 s | 54.89 | 1.20 |

*Table 3 Footnote: All timings are medians of 3 warm-cache runs on GCP `n2-highmem-32` (`benchmarks/scaling_sweep_chr20/results_scaling/scaling_sweep_summary.json`). For `vg v1.79.0` (sampled), one-time offline build measures building the `.hapl` haplotype sampling index from GFA/GBZ; repeated per-sample prep sums KMC v3.2.4 k-mer counting (`56.5 s`), `vg haplotypes --preset hifi` subgraph selection (`145.5 s` at 90 haps; `477.4 s` at 458 haps), and `vg autoindex --workflow lr-giraffe` re-indexing (`63.5 s` at 90 haps; `74.8 s` at 458 haps). `vg v1.79.0` (direct) exited with status 1 on the 1-haplotype linear GFA due to `GRCh38#0#chr20#0` walk naming; all 12 pangenome `vg v1.79.0` runs (90 and 458 haps) completed cleanly with exit status 0.*

Four quantitative findings stand out from **Table 3** and **Figure 2**:

1. **TagAlign is uniquely near-constant end-to-end per sample on full pangenomes:** Growing the reference 5.09× from 90 to 458 haplotypes increases TagAlign's total per-sample runtime by only **1.11×** (**23.7 s → 26.3 s**; **1.23×** across the full 458-fold jump from 1 to 458 haplotypes). By contrast, `vg v1.79.0` in direct full-graph mode slows **1.67×** (**382.2 s → 640.1 s**; **54.9 GiB** RAM for `chr20` alone). In haplotype-sampled mode, `vg`'s *post-sampling alignment step alone* stays flat (**243.8 s → 260.2 s**, **1.07×**) only because it first shrinks the 458-haplotype graph down to a personalized diploid graph — and that mandatory per-sample graph-selection step slows **3.28×** (**145.5 s → 477.4 s**), causing `vg`'s **true end-to-end per-sample wall time** to jump **1.71×** (**509.4 s → 868.9 s**).
2. **Large speed and memory wins over `vg v1.79.0` on identical 458-haplotype graphs:** At 458 haplotypes, TagAlign v2.2 is **33.1× faster end-to-end per sample** than haplotype-sampled `vg v1.79.0` (**26.3 s** vs. **868.9 s**), **9.9× faster** comparing read alignment alone (**26.3 s** vs. **260.2 s**), and **24.4× faster** than direct `vg v1.79.0` (**640.1 s**), while consuming **3.7× less peak alignment RAM** than sampled `vg` (**8.31** vs. **30.54 GiB**) and **6.6× less** than direct `vg` (**54.89 GiB**).
3. **8.7× faster core alignment engine than `minimap2 v2.31` on the identical linear reference:** When both aligners receive the exact same 1-haplotype GRCh38 `chr20` reference and reads, TagAlign completes in **21.4 s** (`1.32 GiB` RAM) vs. `minimap2`'s **186.0 s** (`15.52 GiB` RAM).
4. **Why TagAlign stays flat while one-time build time scales offline:** Across the 458-fold haplotype expansion, TagAlign's exact-match anchoring (seeding) CPU rises only **1.28×** (**42.2 s → 50.1 s → 54.1 s**; **Figure 2C**), confirming empirically that Move-TAG query cost tracks run-length compressibility rather than haplotype count. One-time offline reference construction does grow with pangenome size (**1.2 → 8.1 → 43.3 min** on `chr20`, matching `vg`'s **46.7 min** offline `.hapl` build at 458 haplotypes), but TagAlign pays this cost once offline rather than repeating it for every sequenced genome. At whole-genome scale on HPRC `v2.1-eval` (32 threads), `vg v1.79.0`'s mandatory per-sample preparation alone (`KMC` **11m 38s** + `vg haplotypes` **19m 04s** + `vg autoindex` **17m 49s**) requires **48m 31s** and **146.1 GiB** peak RAM (**~\$1.68/sample** at `n2-highmem-32` pricing) before mapping the first read, compared to **0 s** and **\$0** per-sample preparation for TagAlign (**Figure 2B**).

![Figure 2: Near-constant per-sample scaling from 1 to 458 haplotypes](figures/fig2_haplotype_scaling_1_90_458.png)

**Figure 2. TagAlign v2.2 maintains near-constant end-to-end per-sample speed from 1 to 458 haplotypes while eliminating per-sample graph re-indexing.** Measured on `HG002` (NA24385) 30× PacBio HiFi `chr20` (155,600 reads; 32 vCPUs; 3 warm-cache replicates; `HG002` excluded from all pangenomes). **A,** End-to-end per-sample wall time grouped explicitly by reference scope (`1 hap` linear GRCh38, `90 haps` HPRC v1.1, `458 haps` HPRC v2.1-eval), separating `vg v1.79.0` alignment time (solid plum) from repeated per-sample preparation (hatched: KMC + haplotype sampling + re-indexing). TagAlign is 8.7× faster than `minimap2` on 1 hap, 33.1× faster end-to-end than sampled `vg` on 458 haps (9.9× alignment-only), and 24.4× faster than direct `vg`. **B,** One-time offline reference build time (blue) vs. repeated per-sample preparation time (vermilion) on `chr20` (458 haps) and full 30× WGS, illustrating `vg v1.79.0`'s 48.5 min / 146.1 GiB per-sample whole-genome preparation before alignment starts vs. 0 min for TagAlign. **C,** TagAlign stage CPU decomposition across 1, 90, and 458 haplotypes showing exact-match anchoring rises only 1.28× across a 458× expansion in haplotypes, with peak alignment RAM of 8.3 GiB vs. 30.5–54.9 GiB for `vg v1.79.0`.

---

### 3.2 Whole-Genome 30× HG002 HiFi Speed, Cloud Cost, and Alignment Integrity

Next, we evaluated the practical whole-genome workflow question facing production sequencing labs: *what happens to runtime, cloud compute cost, memory, and downstream variant accuracy when switching from the standard 1-haplotype linear workflow (`minimap2 v2.31` on GRCh38) to a 90-haplotype pangenome workflow (`TagAlign v2.2` on HPRC v1.1)?* Both workflows were run on identical GCP `n2-highmem-32` hardware (32 vCPUs, 251 GiB RAM, \$2.08/hr on-demand) using the exact same 7,006,815 `HG002` PacBio HiFi reads (99.43 Gbp) (**Table 4**, **Figure 3A**).

**Table 4. End-to-end 30× HG002 PacBio HiFi whole-genome workflow comparison: 90-haplotype pangenome (`TagAlign v2.2`) vs. standard 1-haplotype linear reference (`minimap2 v2.31`) on identical GCP `n2-highmem-32` hardware (\$2.08/hr).**

| Metric (`HG002` 30× PacBio HiFi WGS; 7,006,815 reads; 99.43 Gbp) | **TagAlign v2.2.0-beta** | `minimap2 v2.31-r1302` | Comparison / Capability Note |
|---|---:|---:|---|
| **Reference Scope** | **90-hap HPRC v1.1** (`chr1–22, X, Y` + decoys; HG002 absent) | **1-hap GRCh38** primary linear assembly | Pangenome workflow vs. standard linear baseline |
| **One-Time Offline Index Build** | 120.7 min (7.45 CPU-hr; ~\$4.18 once; max 20.7 GiB/shard) | 0.94 min (11.7 GiB RAM; ~\$0.03 once) | Paid once offline; reused at \$0 across all future samples |
| **Repeated Per-Sample Prep (Before Read #1)** | **0 s (\$0.00)** | **0 s (\$0.00)** | Contrast: `vg v1.79.0` WGS prep = 48.5 min, 146.1 GiB (~\$1.68/sample) |
| **Total Alignment Compute (CPU-hours)** | **15.08 CPU-hr** (warm: 14.68 CPU-hr) | **50.31 CPU-hr** | **3.34× less alignment compute** |
| **Alignment Wall Time (32 vCPUs)** | **57m 53s** cold-disk / **40m 35s** warm-RAM† | **2h 08m 40s** | **2.22×–3.17× faster wall-clock** |
| **End-to-End Sorted + Indexed BAM Wall Time** | **70m 09s** cold-disk / **51m 08s** warm-RAM† | **2h 21m 14s** | **2.01×–2.76× faster end-to-end** |
| **Estimated Cloud Alignment Cost (GCP `n2-highmem-32`)** | **~\$2.01** cold-disk / **~\$1.41** warm-RAM† | **~\$4.46** | **55%–68% lower per-genome alignment cost** |
| **Peak Alignment RAM (RSS)** | 82.69 GiB (89 ms zero-copy `mmap`) | **27.16 GiB** | Higher RAM reflects 90 indexed haplotypes vs. 1 (v2.3 target) |
| **50,499-Read SAM/BAM Audit (`audit_sam.py --require-md`)** | **0 defects across all 10 checks** | — | Zero coordinate, CIGAR, MD, length, or SA errors |
| **Clinical Dark-Gene SVs (NIST CMRG v1.00, n=216)** | **94.51% F1** (97.54% Prec / 91.67% Rec; 5 FP) | 91.94% F1 (94.17% Prec / 89.81% Rec; 12 FP) | **+2.57 pp F1; >2× fewer false positives** |
| **Genome-Wide SVs (GIAB v5.0q, n=28,123)** | 83.89% F1 (91.43% Prec / 77.50% Rec) | **85.33% F1** (93.22% Prec / 78.68% Rec) | −1.44 pp F1 (v2.3 split-read tuning target) |
| **Easy / Unique SNPs (GIAB v4.2.1 `Easy_NotInDifficult`)** | **99.9881% F1** | **99.9922% F1** | Parity (−0.004 pp) |
| **Easy / Unique INDELs (GIAB v4.2.1 `Easy_NotInDifficult`)** | **99.9239% F1** | **99.9299% F1** | Parity (−0.006 pp) |
| **Tandem-Repeat INDELs (`AllTandemRepeats`)** | **99.3400% F1** | **99.4058% F1** | Near-parity (−0.066 pp) |
| **All-Benchmark SNPs / INDELs (`*`)** | 99.6597% / 99.0228% F1 | **99.9272% / 99.1572% F1** | Bounded to SegDup SNP FPs (96.2% of SNP FPs; Fig. S3) |

*Table 4 Footnote: †Primary single-run timing (57m 53s, 15.08 CPU-hours, 82.69 GiB RSS) comes from the exact patched TagAlign v2.2 run that produced every reported DeepVariant, Sniffles2, and 50,499-read SAM audit metric; post-reboot persistent-disk read throttling (29,107 major page faults, 15.6 active cores) slowed wall time relative to warm-RAM execution of the same build on the same VM (40m 35s align wall, 51m 08s end-to-end, 14.68 CPU-hours, 83.92 GiB RSS, 40.85 Mbp/s). Cloud costs equal alignment wall-hours × \$2.08/hr (GCP `n2-highmem-32` `us-central1` on-demand list rate), excluding downstream DeepVariant/Sniffles2 calling (shared equally across aligners). Acronyms: WGS = whole-genome sequencing; RSS = resident set size; CMRG = Challenging Medically Relevant Genes; GIAB = Genome in a Bottle; F1 = harmonic mean of precision and recall; Prec = precision; Rec = recall; FP = false positives; pp = percentage points.*

**Complete read accounting and alignment verification.** TagAlign v2.2 accounts for 100% of the 7,006,815 input reads: **6,834,448** primary mapped (`97.54%`) across `chr1–22, X, Y` (plus `233,579` supplementary split-read records), **131,843** absorbed by the GRCh38 decoy shard (`1.88%`), and **40,524** unmapped (`0.58%`) due to no surviving seed or extension hit (only `43` reads yielded zero router votes). Auditing 50,499 real whole-genome alignment records (`50,000` reads) with `bench/audit_sam.py --require-md` passed **10 of 10 structural SAM/BAM integrity checks with zero defects** (`bad_ref=0`, `bad_cigar=0`, `bad_bounds=0`, `bad_len=0`, `bad_eq=0`, `bad_x=0`, `bad_nm=0`, `bad_md=0`, `bad_sa=0`, `bad_primary=0`).

**Where cloud cost savings occur.** Cost reductions happen in two concrete places:
- **Compared to linear `minimap2 v2.31` (30× WGS):** Switching to TagAlign v2.2 saves **~\$2.45–\$3.05 per genome** (**55%–68%** lower alignment compute cost: \$1.41–\$2.01 vs. \$4.46) purely from **3.34× fewer alignment CPU-hours**. The one-time offline 25-shard index build (**120.7 min**, ~\$4.18, **Supplemental Figure S1**) amortizes across all subsequent genomes (below \$0.05/genome over a 100-genome cohort).
- **Compared to `vg v1.79.0` (458-hap HPRC Release 2):** Savings accrue **both before alignment starts** (eliminating 48.5 min and 146.1 GiB RAM of per-sample k-mer counting, subgraph sampling, and re-indexing — ~\$1.68/sample at `n2-highmem-32` pricing or ~\$5.05/sample on `n2-highmem-96`) **and during read alignment** (9.9× faster alignment than sampled `vg` and 24.4× faster than direct `vg` on matched 458-haplotype `chr20` graphs).

---

### 3.3 Superior Structural Variant Resolution in Complex Medically Relevant ("Dark") Genes

A primary motivation for pangenome alignment is resolving structural variants inside complex, medically relevant genes where linear references break down. Running `Sniffles2 v2.8.1` and `Truvari v5.5.0` against the **NIST CMRG v1.00** truth set (216 curated clinical dark-gene SVs), **TagAlign v2.2 outperforms `minimap2 v2.31` by +2.57 percentage points F1** (**94.51%** vs. **91.94%**), driven by higher recall (**91.67%** vs. **89.81%**, `198` vs. `194` TP) and **more than 2× fewer false positives** (**5** vs. **12** FP; **97.54%** vs. **94.17%** precision) (**Figure 3B**).

![Figure 3: Full 30x WGS speed & cost vs accuracy and clinical dark-gene SVs](figures/fig3_wgs_speed_cost_sv.png)

**Figure 3. Whole-genome 30× HG002 HiFi alignment with TagAlign v2.2 cuts compute and cloud cost >3× while improving clinical dark-gene SV calling.** **A,** Alignment compute (CPU-hours) and per-genome cloud cost (GCP `n2-highmem-32`, USD 2.08/hr) plotted against variant-calling F1 across five variant classes (`TagAlign v2.2` 90-haplotype pangenome, filled markers, vs. `minimap2 v2.31` 1-haplotype GRCh38, open markers): TagAlign achieves 3.34× lower compute with parity on unique SNPs/INDELs, near-parity on tandem-repeat INDELs, and a +2.57 pp F1 gain on clinical dark-gene SVs. **B,** NIST CMRG v1.00 clinical dark-gene SV accuracy (`n = 216`, `Sniffles2 v2.8.1` + `Truvari v5.5.0`), showing higher F1 (94.51% vs. 91.94%), higher recall (91.67% vs. 89.81%), and >2× fewer false positives (5 vs. 12). **C,** Balanced comparison of all uniquely resolved discordant CMRG SV true positives: TagAlign uniquely rescues 5 insertions (61 bp – 2,104 bp) across four clinical dark genes (`ABR`, `SLC6A3`, `EEF1A2`, `GTF2IRD2`) vs. 1 unique `minimap2` insertion (`HNF1A`, +126 bp), while CMRG deletions are 100% tied on recall.

**Insertions vs. deletions — why the pangenome advantage concentrates in large insertions.** Examining every discordant CMRG SV true positive provides a clean mechanistic answer (**Figure 3C**, **Supplemental Table S2**):
- **CMRG Deletions (100% tied on recall):** TagAlign v2.2 and `minimap2 v2.31` recover the exact same set of true-positive CMRG deletions. Because a deletion represents sequence *absent* from the read relative to GRCh38, a linear aligner still anchors cleanly on both GRCh38 flanks and spans the gap with a deletion CIGAR operation.
- **CMRG Insertions (TagAlign wins 5-to-1 on unique clinical loci):** All discordant true-positive CMRG calls are insertions. TagAlign v2.2 uniquely rescues **5 clinical insertions** absent from linear GRCh38 — **`ABR`** (`chr17:1,035,495`, **+2,104 bp** and `chr17:1,112,985`, **+61 bp**; Rho-GEF regulator linked to neural development and 17p13.3 deletion syndrome), **`SLC6A3`** (`chr5:1,414,399`, **+1,331 bp**; dopamine transporter DAT1 associated with neuropsychiatric phenotypes), **`EEF1A2`** (`chr20:63,492,159`, **+1,321 bp**; epileptic encephalopathy gene), and **`GTF2IRD2`** (`chr7:74,839,100`, **+1,205 bp**; Williams–Beuren syndrome region) — compared to **1 unique `minimap2` rescue** in **`HNF1A`** (`chr12:120,987,987`, **+126 bp**). At a compound-heterozygous insertion locus in **`LMF1`** (`chr16:914,617`, `+2,285 bp` / `+2,289 bp`), each aligner resolved one of the two alleles. Because TagAlign carries alternate haplotype walks containing the 1–2 kb inserted sequences verbatim, reads anchor continuously across the entire insertion without soft-clipping, eliminating 7 spurious breakpoint calls in the process.

Across the broader genome-wide **GIAB v5.0q** SV benchmark (28,123 SVs ≥50 bp), TagAlign v2.2 calls 25,141 PASS SVs (14,481 INS, 10,611 DEL, 7 INV, 42 BND) and achieves **83.89% F1** (**91.43%** precision, **77.50%** recall) vs. `minimap2`'s **85.33% F1** (**93.22%** precision, **78.68%** recall; −1.44 pp).

---

### 3.4 Small-Variant Parity Across Insertion & Deletion Length Bins and Mechanistic Bubble Resolution

Using identical stock **DeepVariant 1.8.0** (`PACBIO` model) and **hap.py v0.3.12** across GIAB v4.2.1 + v3.5 stratifications (**Figure 4A**, **Supplemental Table S1**), TagAlign v2.2 achieves practical parity with linear `minimap2 v2.31` across non-repetitive and repetitive low-complexity regions:
- **Unique non-difficult regions (`Easy_NotInDifficult`):** **99.9881%** vs. **99.9922%** SNP F1 (−0.004 pp) and **99.9239%** vs. **99.9299%** INDEL F1 (−0.006 pp).
- **Tandem repeats & homopolymers:** **99.3400%** vs. **99.4058%** tandem-repeat INDEL F1 (−0.066 pp) and **98.3921%** vs. **98.4657%** homopolymer INDEL F1 (−0.074 pp).

**Fair size-binned comparison of insertions vs. deletions.** To verify that small-variant performance is balanced across both insertions and deletions rather than skewed to a single class, we decomposed DeepVariant INDEL calls across all six GIAB size categories (`1–5 bp`, `6–15 bp`, and `16+ bp` for both `INS` and `DEL`; **Figure 4B**, **Table 5**). In `Easy_NotInDifficult` regions, TagAlign v2.2 ties or slightly edges `minimap2` on **`I6–15`** (**99.901%** vs. **99.894%**, +0.008 pp, +1 TP, 0 extra FP), **`D1–5`** (**99.930%** vs. **99.930%**, −3 FP), and **`D6–15`** (**99.754%** vs. **99.754%**, +3 TP), and remains within −0.061 pp across `I1–5`, `I16+`, and `D16+`. Inside `AllTandemRepeats`, deletions are actually slightly closer to `minimap2` (`−0.034` to `−0.048 pp`, with an exact TP tie on `D16+`) than insertions (`−0.031` to `−0.171 pp`). Across all benchmark regions (`*`, including segmental duplications), `minimap2` leads by a modest `0.08–0.35 pp` across all six bins (**Supplemental Figure S2A**). At the individual-locus level (**Supplemental Figure S2B**), TagAlign v2.2 uniquely rescues **1,215 true SNPs** (including **8 protein-coding CDS SNPs** in `PDPK1`, `SPAG11A`, `FCGBP`, `DEFB4A`, `RGPD5`, `FAM86B1`, and `NBPF4`) and **193 true INDELs** (including **4 in CMRG genes**: `BTRC` [2], `ABR` [1], `DNMT3L` [1]) while eliminating **1,241 `minimap2` SNP FPs** and **250 INDEL FPs**; conversely, `minimap2` uniquely recovers **3,308 true SNPs** and **446 true INDELs**, concentrated inside paralogous segmental duplications.

**Table 5. Balanced insertion vs. deletion accuracy across all six GIAB v4.2.1 length bins (`HG002` 30× PacBio HiFi WGS, DeepVariant 1.8.0).**

| GIAB Stratum | Size Bin (Type & Length) | Truth Count | TagAlign v2.2 F1 (Rec / Prec) | `minimap2 v2.31` F1 (Rec / Prec) | ΔF1 (pp) | ΔTP / ΔFP |
|---|---|---:|---:|---:|---:|---:|
| **Easy (unique)** | INS 1–5 bp (`I1_5`) | 69,994 | 99.943% (99.93 / 99.96) | 99.954% (99.95 / 99.96) | −0.011 | −12 / +4 |
| **Easy (unique)** | INS 6–15 bp (`I6_15`) | 6,602 | **99.901%** (99.85 / 99.95) | 99.894% (99.83 / 99.95) | **+0.008** | **+1 / 0** |
| **Easy (unique)** | INS 16+ bp (`I16_PLUS`) | 2,141 | 99.860% (99.81 / 99.91) | 99.907% (99.91 / 99.91) | −0.047 | −2 / 0 |
| **Easy (unique)** | DEL 1–5 bp (`D1_5`) | 70,736 | **99.930%** (99.88 / 99.98) | **99.930%** (99.88 / 99.98) | **0.000** | −3 / **−3** |
| **Easy (unique)** | DEL 6–15 bp (`D6_15`) | 6,730 | **99.754%** (99.60 / 99.91) | **99.754%** (99.55 / 99.96) | **0.000** | **+3** / +3 |
| **Easy (unique)** | DEL 16+ bp (`D16_PLUS`) | 1,652 | 99.727% (99.52 / 99.94) | 99.788% (99.58 / 100.00) | −0.061 | −1 / +1 |
| **Tandem repeats** | INS 1–5 bp (`I1_5`) | 42,243 | 99.337% (99.23 / 99.45) | 99.427% (99.29 / 99.57) | −0.090 | −25 / +50 |
| **Tandem repeats** | INS 6–15 bp (`I6_15`) | 14,680 | 99.163% (99.02 / 99.31) | 99.193% (99.03 / 99.35) | −0.031 | −2 / +7 |
| **Tandem repeats** | INS 16+ bp (`I16_PLUS`) | 2,910 | 99.175% (99.07 / 99.28) | 99.346% (99.14 / 99.55) | −0.171 | −2 / +8 |
| **Tandem repeats** | DEL 1–5 bp (`D1_5`) | 42,138 | 99.350% (99.20 / 99.50) | 99.398% (99.23 / 99.57) | −0.048 | −13 / +27 |
| **Tandem repeats** | DEL 6–15 bp (`D6_15`) | 16,304 | 99.265% (99.20 / 99.33) | 99.311% (99.23 / 99.39) | −0.046 | −4 / +11 |
| **Tandem repeats** | DEL 16+ bp (`D16_PLUS`) | 4,421 | 99.503% (99.57 / 99.44) | 99.537% (99.57 / 99.50) | −0.034 | **0** / +3 |

*Table 5 Footnote: Parsed from PASS records in `hap.py v0.3.12` extended CSVs (`benchmarks/v2.2.0_results_manifest.json`). INS = insertion; DEL = deletion; ΔF1 = TagAlign v2.2 F1 minus `minimap2 v2.31` F1 (percentage points); ΔTP = difference in true positives; ΔFP = difference in false positives (negative ΔFP favors TagAlign). All-benchmark (`*`) and `AllDifficult` bins are plotted in Supplemental Figure S2A.*

**Real data-driven haplotype-walk bubble walkthrough (`chr20:25,544,091`).** To visualize *directly on real reads* how haplotype-walk alignment improves large insertion resolution, **Figure 4C** displays the exact coverage depth and individual read alignments of 34 matched `HG002` PacBio HiFi molecules across a real +8,375 bp net structural insertion bubble in HPRC v1.1 (`chr20:25,543,911–25,544,091`; GIAB truth: `+1,814 bp INS`, `−134 bp DEL`, `+6,695 bp INS`). Because 11 HPRC haplotypes (including `HG00741#2`, 10.29 kb across 19 non-GRCh38 GFA nodes) encode the full inserted haplotype sequence, TagAlign routes 17 of the 34 `HG002` molecules directly onto `HG00741#2` — producing **6 clean spanning ≥1 kb insertion alignments** (for example, read `m64011_190830_220126/66650256/ccs`: 0 bp left clip, 0 bp right clip, MAPQ 60, single uninterrupted `+8,329 bp` insertion at `25,544,092`), only 11 breakpoint-clipped reads, and **0 split supplementary fragments**. On the exact same 34 reads, linear `minimap2` produces only **2 spanning ≥1 kb insertion reads** (shattering read `m64011_190901_095311/147587259/ccs` into four fragmented insertions of `+1,803`, `+4,390`, `+1,302`, and `+714 bp`), while **19 reads soft-clip ≥1 kb** and **4 shatter into split supplementary alignments**. A controlled same-binary ablation (`TagAlign v2.2` on 1-hap GRCh38 vs. 90-hap HPRC v1.1 on `chr20`, **Supplemental Figure S4B**) confirms that adding the 89 HPRC haplotypes directly increases unclipped spanning ≥5 kb insertion molecules by **+50%** (`4 → 6`) and lowers breakpoint clipping (`13 → 11`).

![Figure 4: Stratified small variants, INS vs DEL bins, and real chr20 bubble read pileup](figures/fig4_small_variants_and_bubble.png)

**Figure 4. TagAlign v2.2 matches linear alignment across unique and tandem-repeat small variants (both insertions and deletions) and directly resolves multi-kilobase pangenome insertion bubbles.** **A,** GIAB v4.2.1 + v3.5 stratified SNP and INDEL F1 (`HG002` 30× PacBio HiFi, DeepVariant 1.8.0), demonstrating parity in unique regions (`Easy_NotInDifficult`) and near-parity in tandem repeats and homopolymers. **B,** Balanced ΔF1 (`TagAlign v2.2` minus `minimap2 v2.31`) across all six GIAB insertion and deletion length bins (`1–5`, `6–15`, `16+ bp`) in unique regions and tandem repeats, confirming equal fidelity on insertions and deletions. **C1–C2,** Real read-coverage depth (top) and IGV-style read pileup (bottom) of the exact same 34 matched `HG002` PacBio HiFi molecules across the +8.3 kb HPRC v1.1 bubble at `chr20:25,544,091` (dashed red line): TagAlign v2.2 (C1) routes 17/34 reads along alternate walk `HG00741#2`, yielding 6 clean spanning ≥1 kb insertions (green triangles) and 0 split fragments, whereas linear `minimap2 v2.31` (C2) yields only 2 spanning insertions, 19 breakpoint-clipped reads (red bars), and 4 split supplementary fragments (brown).

---

## 4. Discussion, Limitations, and Roadmap

### 4.1 Why Compressed Haplotype-Walk Indexing Unlocks Practical Pangenomics

TagAlign v2.2 demonstrates that indexing compressed pangenome haplotype walks directly with a sampled Move-TAG structure eliminates two persistent bottlenecks in pangenome read mapping: (1) runtime graph traversal slowdown as reference haplotype count expands into the hundreds, and (2) the operational complexity and compute cost of rebuilding personalized graphs and minimizer indexes for every new patient sample. By removing per-sample graph preparation (`0 s` vs. `48.5 min` and `146.1 GiB` RAM on full WGS for `vg v1.79.0`) and reducing whole-genome alignment compute by **3.34×** relative to linear `minimap2 v2.31` (**55%–68%** lower cloud alignment cost), TagAlign makes 90- to 458-haplotype pangenome alignment **faster and cheaper per genome than standard linear alignment**, while delivering **+2.57 pp higher F1** and **>2× fewer false positives** on medically relevant dark-gene structural variants.

### 4.2 Fair Context Relative to `vg giraffe`

In the published long-read Giraffe study, Chang et al. (2025) [3] report that `vg giraffe` paired with HPRC Release 2 graphs and a Giraffe-trained DeepVariant model achieves small-variant calling accuracy slightly exceeding linear `minimap2` on CHM13. In our benchmarks on identical 32-vCPU hardware, all 12 `chr20` pangenome runs of `vg v1.79.0` (both direct and haplotype-sampled at 90 and 458 haplotypes) succeeded cleanly and established TagAlign's **9.9×–33.1×** speed and **3.7×–6.6×** RAM advantages on matched graphs. However, when scaling `vg v1.79.0` to full 30× whole-genome `HG002` reads, `vg giraffe` terminated with an upstream `Signal 6` exception (`St13runtime_error: zipcodes don't have chain offsets for roots`) on specific non-chr20 reads — reproduced identically in both `vg v1.79.0` and `vg v1.78.0` across three HPRC graphs (`v2.1-eval` sampled, `v2.1-eval.d46`, and `v1.1` sampled; **Supplemental Note S3**). Rather than comparing against an outdated or misconfigured `vg` build, we report `vg v1.79.0` strictly where it completed cleanly (`chr20` 1–458 haplotype scaling and full-WGS preparation timing), cite Chang et al. (2025) in prose for published variant accuracy, and defer a matched whole-genome `vg giraffe` accuracy comparison to future work once upstream `vg` resolves this crash.

### 4.3 Current v2.2 Beta Limitations and v2.3 / Wave 2 Roadmap

We highlight five explicit, well-bounded areas where `TagAlign v2.2.0-beta` currently trails or requires expanded validation, each with a concrete engineering plan:

1. **Whole-genome memory footprint vs. linear `minimap2` (`82.7 GiB` vs. `27.2 GiB`):** Indexing 90 full human haplotypes requires more RAM than indexing a single linear genome, though `82.7 GiB` fits comfortably inside standard cloud high-memory nodes (`n2-highmem-32`, 251 GiB RAM). Because uncompressed haplotype walk IDs and offsets account for **32.84 GiB (37.5%)** of the index (**Table 2**), delta/varint encoding of walk tables in **v2.3** is projected to cut peak WGS RAM to **~50–55 GiB** (and keep a 458-haplotype WGS index under 200 GiB).
2. **SNP precision inside cross-chromosome segmental duplications (`91.76%` F1 vs. `98.58%` for `minimap2`):** As shown in **Supplemental Figure S3**, **96.2% of all TagAlign v2.2 SNP false positives** (`17,559 / 18,258`) occur inside GRCh38 segmental duplications, while recall remains high (`97.04%` vs. `87.02%` precision). This bounded precision gap arises from single-shard routing across near-identical inter-chromosomal paralogs and unmasked GRCh38 false duplications. In **v2.3**, top-$K$ multi-shard routing for tied router scores paired with joint cross-shard secondary score ($S_2$) MAPQ calibration will directly suppress paralogous mis-placements without sacrificing speed on the 93.5% of reads that route uniquely.
3. **Genome-wide SV F1 on GIAB v5.0q (`83.89%` vs. `85.33%`, −1.44 pp):** While TagAlign wins strongly on curated clinical dark-gene SVs (`+2.57 pp` on CMRG v1.00), tuning split-read supplementary alignment chaining and breakpoint clustering in **v2.3** targets closing the remaining 1.44 pp gap on genome-wide `v5.0q` SVs (particularly inversions and breakends).
4. **One-time offline index construction vs. linear `minimap2` (`120.7 min` vs. `0.94 min`):** Building a 90-haplotype Move-TAG index across 25 shards takes ~2 hours (7.45 CPU-hours, ~\$4.18 once) vs. 1 minute for a single linear FASTA. Distributing prebuilt HPRC v1.1 and Release 2 `.tidx` bundles eliminates build time for end users.
5. **Wave 2 validation beyond `v2.2.0-beta`:** Preliminary regional `chr20` probes on Oxford Nanopore R10.4.1 (`96.27%` vs. `91.54%` SNP F1 across `2,408` truth SNPs), `HG005` HiFi, and held-out MHC haplotypes (**Supplemental Figure S4**) are encouraging, but full whole-genome validation on **30× ONT R10.4.1 SUP**, a frozen-code held-out donor (**`HG005` WGS**), a 1M-read MAPQ calibration simulation, and a matched whole-genome `vg giraffe` accuracy run remain Wave 2 priorities.

---

## 5. Methods

### 5.1 Software Versions and Exact Invocations

All main-text benchmarks used the latest stable releases as of December 2026:
- **TagAlign:** `v2.2.0-beta` (Rust release build, compiled with `cargo build --release`; commit frozen prior to `v2.2.0-beta` tag). Whole-genome alignment: `tagalign align-wgs --wgs hprc_v1.1_wgs_v22.wgs --reads hg002_hifi_30x.fastq.gz -x hifi --format sam --MD -R '@RG\tID:hg002_hifi\tSM:HG002\tPL:PACBIO' -t 32`.
- **minimap2:** `v2.31-r1302`. Whole-genome alignment: `minimap2 -ax map-hifi --MD -Y -R '@RG\tID:hg002_hifi\tSM:HG002\tPL:PACBIO' -t 32 GRCh38.hifi.mmi hg002_hifi_30x.fastq.gz`.
- **vg:** `v1.79.0` ("Rooter", static Linux x86_64 release binary) paired with `KMC v3.2.4` (`kmc -k29 -m128 -okff -t32 -hp -fq`). Haplotype sampling: `vg haplotypes -v 2 -t 32 --preset hifi --set-reference GRCh38`. Long-read index construction: `vg autoindex --workflow lr-giraffe --threads 32`. Alignment: `vg giraffe -b hifi --ref-paths grch38_ref_paths.txt --sample HG002 -o sam -t 32`.
- **Downstream callers & evaluators:** `samtools 1.19.2`, stock `DeepVariant 1.8.0` (`--model_type=PACBIO`, 3-way autosomal partitioning across GIAB v4.2.1 confident BED), `hap.py v0.3.12` (`--pass-only --no-decompose --no-leftshift --engine=vcfeval`), `Sniffles2 v2.8.1`, and `Truvari v5.5.0` (`--passonly` for CMRG v1.00; `--pick ac --passonly --dup-to-ins -r 2000 -C 5000` for GIAB v5.0q).

### 5.2 Datasets, Strict Leakage Verification, and Benchmarking Protocol

- **Reads:** Deterministic 30× subsample (`samtools view -F 2308 -s 42.60`) of NIST GIAB `HG002` (NA24385) Sequel II 15–20 kb PacBio HiFi CCS data yielding **7,006,815 reads (99.43 Gbp)** for WGS and **155,600 reads (2.20 Gbp)** for the `chr20` scaling sweep.
- **Reference graphs & zero-leakage checks:** Linear GRCh38 GIABv3 (`GRCh38_GIABv3_no_alt_analysis_set_maskedGRC_decoys_MAP2K3_KMT2C_KCNJ18.fasta`), HPRC Release 1 `v1.1` (`hprc-v1.1-mc-grch38`, 90 haplotypes; `HG002` absent), and HPRC Release 2 `v2.1-eval` (`hprc-v2.1-mc-grch38-eval`, 458 haplotypes; `HG002`, `HG005`, and `NA19240` held out). Exact sample-field inspection (`p[1] == "HG002"`) verified `contains_HG002: false` on every graph prior to indexing.
- **Measurement & cost protocol:** All benchmarks ran on dedicated Google Cloud `n2-highmem-32` nodes (32 Intel Cascade Lake vCPUs, 251 GiB RAM, `us-central1`, \$2.08/hr on-demand). Wall-clock time, user/system CPU seconds, major page faults, and peak RSS were captured via `/usr/bin/time -v`. Scaling sweep runs pre-warmed indexes into OS RAM page cache and reported medians across 3 consecutive replicates. Every number in this paper is programmatically generated from `benchmarks/v2.2.0_results_manifest.json`.

---

## References

1. Li, H. Minimap2: pairwise alignment for nucleotide sequences. *Bioinformatics* **34**, 3094–3100 (2018); New strategies to improve minimap2 alignment accuracy, *Bioinformatics* **37**, 4572–4574 (2021).
2. Sirén, J. et al. Pangenomics enables genotyping of known structural variants in 5202 diverse genomes. *Science* **374**, abg8871 (2021).
3. Chang, X., Eizenga, J., Novak, A. M., Sirén, J., Paten, B. et al. Rapid, accurate long- and short-read mapping to large pangenome graphs with vg Giraffe. *bioRxiv* 2025.09.29.678807 / PMC12633584 (2025).
4. Liao, W.-W. et al. A draft human pangenome reference. *Nature* **617**, 312–324 (2023).
5. Hickey, G. et al. Pangenome graph construction from genome alignments with Minigraph-Cactus. *Nature Biotechnology* **42**, 663–673 (2024); HPRC Release 2 (`v2.1` evaluation graphs).
6. Nishimoto, T. & Tabei, Y. Optimal-time queries on BWT-runs compressed indexes. *ICALP* (2021); Zakeri, M. et al. Movi: a fast and cache-efficient full-text pangenome index. *iScience* **27**, 111464 (2024).
7. Wagner, J. et al. Curated variation benchmarks for challenging medically relevant autosomal genes. *Nature Biotechnology* **40**, 672–680 (2022).
8. Olson, N. D. et al. PrecisionFDA Truth Challenge V2: calling variants from short and long reads in difficult-to-map regions. *Cell Genomics* **2**, 100129 (2022); Zook, J. M. et al. A robust benchmark for detection of germline large deletions and insertions. *Nature Biotechnology* **38**, 1347–1355 (2020).
9. Poplin, R. et al. A universal SNP and small-indel variant caller using deep neural networks. *Nature Biotechnology* **36**, 983–987 (2018).
10. Smolka, M. et al. Detection of mosaic and population-level structural variants with Sniffles2. *Nature Biotechnology* **42**, 1571–1580 (2024); English, A. C. et al. Truvari: refined structural variant comparison preserves allelic diversity. *Genome Biology* **23**, 271 (2022).

---

## Supplemental Information

### Supplemental Note S1: 25-Shard Whole-Genome Build Profile & Move-TAG Compression

Building the complete 90-haplotype HPRC v1.1 whole-genome binary index across 24 chromosome shards (6 concurrent workers on `n2-highmem-32`), the GRCh38 decoy shard (`5.3 s`, `0.21 GiB` RAM, `0.11 GiB` on disk), and the whole-genome minimizer router (`3m 01s`, `12.18 GiB` peak RAM, `2.00 GiB` on disk) completed in **120.7 min wall time** (**7.45 total CPU-hours**, **~\$4.18** one-time GCP compute cost), peaking at **20.66 GiB** single-shard RAM on `chr1` (**Supplemental Figure S1**). Across all 25 shards, 2.67 billion Move-TAG rows compress ~265 Gbp of multi-haplotype sequence at ~95 bp average run length.

![Supplemental Figure S1: 25-shard WGS index build times, RAM, and binary sizes](figures/figS1_wgs_25shards.png)

**Supplemental Figure S1. All 25 HPRC v1.1 whole-genome shards build in 120.7 min wall time with ≤20.7 GiB peak per-shard RAM.** **A,** Binary `.tidx` shard sizes across `chr1–22`, `chrX`, `chrY`, and `chrUn_decoys` (85.46 GiB total shards + 2.00 GiB router). **B,** Single-shard PFP + Move-TAG build wall time (bars, max 37.7 min on `chr2`) and peak build RAM (orange line, max 20.66 GiB on `chr1`).

### Supplemental Note S2: TagAlign v2.1.2 → v2.2.0-beta Audit & Bug-Fix Delta

Prior to the `v2.2.0-beta` release, two alignment-correctness defects were identified and fixed in Rust (`src/gfa.rs`, `src/extend.rs`, 20/20 unit tests passing): (1) explicit fragment-boundary sentinels separating disjoint assembly contigs during PFP index construction, preventing artificial cross-fragment walk joins; and (2) strict GRCh38 reference coordinate bounds enforcement (`ref_start < ref_end <= ref_len`) so reads landing exclusively inside non-GRCh38 assembly overhangs (e.g., CHM13 acrocentric p-arms beyond GRCh38 contig ends) are marked unmapped instead of emitting zero-reference-bp CIGARs at `POS = ref_len + 1`. Rebuilding all 25 shards with these fixes reduced `audit_sam.py --require-md` errors from 61 boundary defects to **0/50,499** and improved every major WGS accuracy metric relative to `v2.1.2`: CMRG v1.00 SV F1 **93.53% → 94.51%** (+0.98 pp; FP `6 → 5`, TP `195 → 198`), GIAB v5.0q SV F1 **83.78% → 83.89%**, Easy SNP F1 **99.9798% → 99.9881%**, Easy INDEL F1 **99.9122% → 99.9239%**, Tandem-Repeat INDEL F1 **99.3189% → 99.3400%**, and All-Benchmark SNP/INDEL F1 **99.6525% → 99.6597%** / **99.0146% → 99.0228%**.

### Supplemental Note S3: Reproducible Upstream `vg v1.78 / v1.79` Whole-Genome Root-Snarl Crash

On full 30× `HG002` WGS reads (32 threads), `vg v1.79.0` cleanly completed per-sample preparation on HPRC `v2.1-eval` (`KMC` `11m 37.9s` / `119.31 GiB` RSS; `vg haplotypes --preset hifi` `19m 04.4s` / `56.54 GiB` RSS; `vg autoindex --workflow lr-giraffe` `17m 48.9s` / `146.14 GiB` RSS; total **48m 31s** and **146.14 GiB** peak RAM; sampled index footprint **16.41 GiB**). During whole-genome alignment, however, `vg giraffe` terminated with `Signal 6` (`exit 139`, `St13runtime_error: zipcodes don't have chain offsets for roots. Do your zipcode, minimizer, and graph files match?`) at ~29–30 min after also stalling 1,119 s on a single read (`m64015_190920_185703/96405897/ccs`). Isolating crashing read `m64012_190920_173625/6030483/ccs` (alongside `m64012_190921_234837/39453651/ccs` and `m64012_190921_234837/83428804/ccs`) reproduced the identical `Signal 6` crash in both **`vg v1.79.0`** and **`vg v1.78.0`** across three independent HPRC graphs (`hprc-v2.1-mc-grch38-eval` sampled, `hprc-v2.1-mc-grch38-eval.d46`, and `hprc-v1.1-mc-grch38` sampled). Because these reads do not originate from `chr20`, all 12 `chr20` `vg v1.79.0` scaling runs completed cleanly (exit status 0).

### Supplemental Table S1: Complete Stratified GIAB v4.2.1 + v3.5 Small-Variant Benchmarks (`HG002` 30× PacBio HiFi WGS)

| Variant Type | GIAB v3.5 Stratum | Truth Variants | TagAlign v2.2 F1 (Rec / Prec) | TagAlign v2.2 FN / FP | `minimap2 v2.31` F1 (Rec / Prec) | ΔF1 (pp) |
|---|---|---:|---:|---:|---:|---:|
| **SNP** | All benchmark (`*`) | 3,365,127 | 99.6597% (99.8600 / 99.4602) | 4,712 / 18,258 | 99.9272% (99.9234 / 99.9310) | −0.268 |
| **SNP** | `Easy_NotInDifficult` | 2,750,829 | **99.9881%** (99.9811 / 99.9951) | 519 / 135 | 99.9922% (99.9873 / 99.9971) | −0.004 |
| **SNP** | `AllDifficult` | 614,298 | 98.2080% (99.3160 / 97.1244) | 4,193 / 18,124 | 99.6362% (99.6378 / 99.6346) | −1.428 |
| **SNP** | `AllTandemRepeats` | 85,808 | 99.5144% (99.8625 / 99.1687) | 118 / 732 | 99.8507% (99.8520 / 99.8495) | −0.336 |
| **SNP** | `Homopolymers_ge7bp` | 99,865 | 99.5588% (99.6295 / 99.4883) | 370 / 519 | 99.6628% (99.6555 / 99.6701) | −0.104 |
| **SNP** | `LowMapAndSegDups` | 259,255 | 95.9979% (98.5705 / 93.5561) | 3,706 / 17,622 | 99.3196% (99.3277 / 99.3115) | −3.322 |
| **SNP** | `SegDups` | 121,100 | 91.7558% (97.0380 / 87.0189) | 3,587 / 17,559 | 98.5848% (98.6003 / 98.5692) | −6.829 |
| **INDEL** | All benchmark (`*`) | 525,469 | 99.0228% (98.9807 / 99.0648) | 5,356 / 4,890 | 99.1572% (99.0355 / 99.2791) | −0.134 |
| **INDEL** | `Easy_NotInDifficult` | 157,725 | **99.9239%** (99.8821 / 99.9657) | 186 / 54 | 99.9299% (99.8922 / 99.9676) | −0.006 |
| **INDEL** | `AllDifficult` | 367,744 | 98.6336% (98.5905 / 98.6769) | 5,185 / 4,837 | 98.8228% (98.6673 / 98.9788) | −0.189 |
| **INDEL** | `AllTandemRepeats` | 109,628 | **99.3400%** (99.2648 / 99.4153) | 806 / 633 | 99.4058% (99.3022 / 99.5097) | −0.066 |
| **INDEL** | `Homopolymers_ge7bp` | 230,000 | **98.3921%** (98.2389 / 98.5457) | 4,050 / 3,326 | 98.4657% (98.2991 / 98.6329) | −0.074 |
| **INDEL** | `LowMapAndSegDups` | 17,528 | 95.4811% (97.5981 / 93.4540) | 421 / 1,183 | 99.0433% (98.9845 / 99.1021) | −3.562 |
| **INDEL** | `SegDups` | 10,836 | 93.0441% (96.4645 / 89.8580) | 383 / 1,164 | 98.6508% (98.5696 / 98.7322) | −5.607 |

*Supplemental Table S1 Footnote: Stock DeepVariant 1.8.0 (`PACBIO`) evaluated with `hap.py v0.3.12` (`--pass-only --no-decompose --no-leftshift --engine=vcfeval`). `SegDups` accounts for 96.2% (17,559 / 18,258) of all TagAlign v2.2 SNP false positives.*

![Supplemental Figure S2: Genome-wide INDEL size bins and locus-level concordance](figures/figS2_indel_all_bins_and_venn.png)

**Supplemental Figure S2. All-benchmark INDEL length bins and two-sided locus-level concordance on 30× HG002 HiFi WGS.** **A,** All-benchmark (`*`) INDEL F1 across all six insertion and deletion length bins (`I1–5`, `I6–15`, `I16+`, `D1–5`, `D6–15`, `D16+`). **B,** Balanced two-sided count of discordant true positives and eliminated false positives across the 3.36M shared SNPs and 520k shared INDELs: TagAlign v2.2 uniquely rescues 1,215 true SNPs (including 8 protein-coding CDS SNPs in `PDPK1`, `SPAG11A`, `FCGBP`, `DEFB4A`, `RGPD5`, `FAM86B1`, and `NBPF4`) and 193 true INDELs (4 in CMRG genes) and eliminates 1,241 `minimap2` SNP FPs and 250 INDEL FPs, while `minimap2` uniquely recovers 3,308 SNPs and 446 INDELs (mostly inside paralogous segmental duplications).

![Supplemental Figure S3: SegDup SNP error anatomy](figures/figS3_segdup_anatomy.png)

**Supplemental Figure S3. TagAlign v2.2's SNP F1 deficit is isolated to false positives inside segmental duplications.** **A,** Across all GIAB strata, TagAlign v2.2 maintains high recall (97.04% even inside `SegDups`) while precision drops to 87.02% inside cross-chromosome segmental duplications. **B,** 96.2% (17,559 / 18,258) of all TagAlign v2.2 SNP false positives fall inside GRCh38 segmental duplications, compared to just 0.7% (135 calls) across the 2.75M unique `Easy_NotInDifficult` SNPs.

### Supplemental Note S4: Pilot Regional Generalization Probes (`chr20` ONT R10.4.1, `HG005`, MHC LOO, and 1-hap vs. 90-hap Control)

To guide Wave 2 whole-genome validation, **Supplemental Figure S4** summarizes four compact regional probes: (1) an `HG002` Oxford Nanopore R10.4.1 `chr20` window (`2,408` truth SNPs, `319` INDELs), where TagAlign achieved **96.27%** vs. `minimap2` **91.54%** SNP F1 and parity on INDELs (**81.54%** vs. **81.50%**); (2) 6,669 simulated HiFi reads from held-out HPRC MHC haplotypes, where TagAlign outperformed linear `minimap2` in ≤50 bp placement accuracy (**98.46%** vs. **96.57%**) and cut MAPQ 60 mis-mappings 3.6× (**0.52%** vs. **1.88%**); (3) a held-out donor `HG005` `chr20` window; and (4) a controlled same-binary `chr20` ablation (`24,637` reads) showing that adding 89 HPRC haplotypes to GRCh38 increases spanning ≥5 kb insertion molecules at `chr20:25,544,091` by +50% (`4 → 6`), lowers breakpoint clipping (`13 → 11`), and raises `chr20` SV recall (`69.23% → 70.09%`). Because these probes cover single genomic windows rather than full whole genomes, full-WGS ONT R10.4.1 and `HG005` evaluations are reserved for Wave 2.

![Supplemental Figure S4: Pilot chr20 generalization probes and 1-hap vs 90-hap control](figures/figS4_pilot_generalization.png)

**Supplemental Figure S4. Preliminary regional cross-platform probes and same-aligner 1-hap vs. 90-hap ablation.** **A,** Pilot regional `chr20` ONT R10.4.1 (`n = 2,408` SNPs, `319` INDELs) and held-out MHC simulated HiFi (`n = 6,669` reads) accuracy comparing TagAlign (pangenome) against linear `minimap2`. **B,** Same-binary `TagAlign v2.2` ablation on `chr20` (`GRCh38` 1-haplotype only vs. `HPRC v1.1` 90 haplotypes), directly isolating the benefit of pangenome haplotypes on spanning ≥5 kb insertion molecules (`4 → 6`), breakpoint clipping (`13 → 11`), and `chr20` Truvari SV recall (`69.2% → 70.1%`).

### Supplemental Table S2: Top Rescued Clinical Dark Genes & Structural Variants (`TagAlign v2.2` vs. `minimap2 v2.31`)

| Gene Symbol | CMRG Clinical Gene | Locus (GRCh38) | TagAlign-Only Rescued Variants | `minimap2`-Only Variants | `minimap2` FPs Eliminated by TagAlign |
|---|---|---|---|---|---|
| **`ABR`** | Yes | `chr17:1,003,518–1,187,322` | **2 SVs** (+2,104 bp & +61 bp INS) + **1 INDEL** | 0 | 0 |
| **`SLC6A3`** | Yes | `chr5:1,414,398–1,414,399` | **1 SV** (+1,331 bp INS) | 0 | 0 |
| **`EEF1A2`** | Yes | `chr20:63,492,158–63,492,159` | **1 SV** (+1,321 bp INS) | 0 | 0 |
| **`GTF2IRD2`** | Yes | `chr7:74,839,099–74,839,100` | **1 SV** (+1,205 bp INS) | 0 | 0 |
| **`PDPK1`** | Yes | `chr16:2,537,996–2,603,188` | **2 SNPs** (incl. **1 CDS SNP**) | 0 | 0 |
| **`BTRC`** | Yes | `chr10:101,354,032–101,557,321` | **2 INDELs** | 0 | **4 SNPs + 1 INDEL** |
| **`DNMT3L`** | Yes | `chr21:44,246,338–44,262,216` | **1 INDEL** | 0 | 0 |
| **`LMF1`** | Yes | `chr16:914,616–914,617` | 1 SV allele (+2,285 bp INS) | 1 SV allele (+2,289 bp INS) | 0 |
| **`HNF1A`** | Yes | `chr12:120,987,987` | 0 | 1 SV (+126 bp INS) | 0 |
| **`NSF`** | No | `chr17:46,590,668–46,757,679` | **22 SNPs** | 1 SNP | **4 SNPs** |
| **`RSPH10B`** | No | `chr7:5,925,549–5,970,689` | **11 SNPs + 1 INDEL** | 1 SNP | **15 SNPs + 2 INDELs** |
| **`PDE4DIP`** | No | `chr1:148,808,139–149,033,019` | **11 SNPs** | 5 SNPs | **1 SNP** |

*Supplemental Table S2 Footnote: Compiled directly from `benchmarks/wgs_v22_beta/benchmarks_wgs_v22/tagalign_unique_rescued_genes.tsv` and `tagalign_unique_rescued_svs.tsv`. CDS = protein-coding sequence; CMRG = NIST Challenging Medically Relevant Genes benchmark.*
