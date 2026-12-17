<img src="assets/tagalign-banner.svg" alt="TagAlign — a long-read pangenome aligner" width="100%">

# TagAlign: Fast Long-Read Alignment Across Hundreds of Human Haplotypes

**Arvis Sulovari**
*Technical White Paper (Release `v2.2.0-beta`) · December 2026*
*Source code, plotting scripts, changelog, and single-source benchmark manifest: [github.com/asulovar/tagalign](https://github.com/asulovar/tagalign)*

---

## Abstract

**Motivation:** A sequence that constitutes a multi-kilobase insertion relative to a linear reference may be present in its entirety on another human haplotype. Human pangenomes offer an opportunity to exploit this population diversity to improve read alignment and variant discovery, yet efficiently searching hundreds of haplotypes while preserving compatibility with established genomic analysis pipelines remains a computational challenge.

**Methods:** We developed TagAlign, a long-read aligner that indexes human pangenome haplotypes in a shared, run-length compressed Move-TAG index. By combining sampled graph-coordinate retrieval with haplotype-specific chaining, TagAlign selects candidate alignment templates independently for each read, allowing continuous alignment across structural variation in native haplotype coordinates. Base-level alignments are projected onto GRCh38 for downstream analysis with unmodified variant callers, without requiring sample-specific graph construction or indexing.

**Results:** Expanding the reference from one to 458 haplotypes increased indexed sequence 436-fold, yet increased median alignment time by only 23% (21.4 to 26.3 seconds) across 155,600 HG002 PacBio HiFi chromosome 20 reads. At 458 haplotypes, TagAlign was 9.9× faster than haplotype-sampled vg Giraffe and 24.4× faster than direct vg Giraffe, excluding sample preparation, while using 8.3 versus 30.5–54.9 GiB of peak memory. On chromosome 20 with unmodified DeepVariant and Sniffles2 callers across both HiFi and 30× Oxford Nanopore R10.4.1 SUP reads, TagAlign outperformed vg Giraffe on indels and structural variants across both pangenome panels (and achieved the highest overall ONT indel and structural-variant F1 on GRCh38, 86.11% and 88.09%), whereas vg Giraffe maintained higher SNP accuracy inside segmental duplications.

On a 30× HG002 HiFi whole genome, TagAlign against 90 haplotypes produced a sorted, indexed BAM in half the time of minimap2 against GRCh38 (70 versus 141 minutes), with higher peak memory requirements (82.7 versus 27.2 GiB). Outside segmental duplications, DeepVariant SNP and indel F1 scores differed by less than 0.02 percentage points between workflows. Segmental duplications comprised just 3.4% of benchmark small variants but accounted for 97.4% of the net excess small-variant errors. In challenging medically relevant genes, TagAlign improved structural variant detection F1 (94.51% versus 91.94%), with all eight discordant truth records involving insertions, including kilobase-scale alleles in *SLC6A3*, *EEF1A2*, *ABR*, and *GTF2IRD2* detected exclusively with TagAlign. Genome-wide structural variant F1 remained lower (83.89% versus 85.33%).

**Conclusions:** TagAlign demonstrates that substantial increases in human reference diversity can be accommodated at modest incremental alignment cost. Its ability to exploit population haplotypes within existing variant-calling workflows offers a practical route toward pangenome alignment at biobank scale. The contrasting results for structural insertions and segmental duplications highlight a central challenge in pangenome analysis — exploiting sequence diversity between individuals while resolving sequence similarity between genomic copies.

---

## 1. Introduction

For more than two decades, human genomics has relied on a linear reference genome to serve two fundamental purposes. It provides the sequence against which individual sequencing reads are aligned and the coordinate system in which genetic variation is described. While a shared coordinate system is essential for comparing genomes across individuals and populations, the sequence that best represents a particular genomic region can differ substantially between individuals.

Advances in accurate long-read sequencing, particularly PacBio HiFi and Oxford Nanopore R10, have made it possible to span repetitive regions and multi-kilobase structural variants (SVs) within individual sequencing reads [1, 2]. Nevertheless, most long-read analysis pipelines continue to align reads against a single linear reference, typically GRCh38, using computationally efficient aligners such as minimap2 [3, 22]. When an individual carries a large insertion absent from the reference, the aligner lacks a homologous template across the inserted sequence. Consequently, reads that physically span an entire structural allele may be represented as partially aligned sequences, soft-clipped at breakpoints, or fragmented across supplementary alignments. The ability to sequence a structural variant in a single molecule therefore does not guarantee its recovery in a single alignment.

Human pangenomes offer a fundamentally different representation of genetic variation. By integrating hundreds of phased human genome assemblies into variation graphs, the Human Pangenome Reference Consortium (HPRC) has made it possible to represent alternative alleles and their surrounding haplotype contexts within a shared reference structure [4–6]. Consider, for example, a locus on chromosome 20 examined in this study. The sequence between two shared graph anchors spans 1,913 bp on GRCh38 but exceeds 10,000 bp on 11 of the 89 human haplotype walks traversing the region. For an individual carrying the longer allele, approximately 8.4 kb of sequence that would otherwise constitute an insertion relative to GRCh38 becomes available as an alignment template. The inserted sequence itself can now contribute evidence toward the placement and alignment of the read.

The computational challenge is to make this diversity accessible to every sequencing read without incurring a proportional increase in alignment cost.

Recent advances in graph-based alignment have made substantial progress toward this goal. The long-read implementation of vg Giraffe [7, 8] supports alignment directly against population-scale variation graphs, while haplotype sampling [9] reduces the search space by constructing a personalized subgraph from sequence evidence obtained from each sample. These approaches introduce different computational trade-offs as reference diversity increases. Direct alignment must accommodate increasingly complex graph structures, whereas personalization requires additional sample-specific computation, including $k$-mer counting, haplotype selection, and index construction. Furthermore, projecting graph alignments onto linear reference coordinates can introduce representation artifacts that complicate downstream variant discovery, even when reads have been correctly placed within the graph [8].

### 1.1 Exploiting sequence redundancy across human genomes

Despite extensive structural and nucleotide variation, human genomes share most of their sequence. This redundancy creates an opportunity to substantially expand the diversity of a reference without proportionally expanding the computational effort required to search it.

Run-length compressed Burrows–Wheeler Transforms (BWTs) and the $r$-index [10] exploit this property by representing repetitive sequence collections in terms of the number of runs in their transformed sequence. Prefix-Free Parsing (PFP) [11] enables efficient construction of these indexes at pangenome scale, while constant-time move structures [12] and their implementation in Movi and Movi 2 [13, 14] enable efficient full-text search across compressed sequence collections. Complementary advances in graph-coordinate tag arrays [15], large-scale haplotype indexing with ropebwt3 [16], and pangenome chaining with Minichain [17] provide additional foundations for translating compressed sequence matches into genomic alignments.

Together, these developments motivate a practical question. Can hundreds of human haplotypes be indexed once, searched efficiently for each individual read, and used to generate conventional reference-based alignments at a computational cost comparable to linear alignment?

### 1.2 TagAlign

Here, we introduce TagAlign, a long-read pangenome aligner that combines run-length compressed full-text indexing, sampled graph-coordinate retrieval, and haplotype-aware alignment within a single Rust executable.

TagAlign builds a shared Move-TAG index across the haplotype walks of a variation graph and identifies candidate alignment templates independently for each read. A central feature of its design is the use of native haplotype coordinates during anchor chaining. When two sequence anchors flank a large insertion, their separation along a haplotype carrying the insertion can closely match their separation on the sequencing read, even when their corresponding GRCh38 coordinates differ by several thousand bases from the expected spacing. This allows structural alleles represented in the pangenome to be traversed as continuous, collinear sequences during alignment.

Following base-level alignment against the selected haplotype, TagAlign projects the resulting alignment onto GRCh38, preserving compatibility with established variant-calling workflows, including DeepVariant [18] and Sniffles2 [19]. The same precomputed pangenome index can be reused across individuals without sample-specific graph reconstruction or indexing.

### 1.3 Development and scope of this study

TagAlign originated from an interest in the mathematical properties of compressed pangenome indexes and the extent to which sequence redundancy across human genomes could be exploited for practical long-read alignment. The implementation evolved from an exploratory prototype into a standalone Rust aligner through iterative development with AI coding agents, guided by empirical genomic benchmarks.

In this study, we evaluate TagAlign `v2.2.0-beta` across reference panels ranging from a single linear genome to 458 human haplotypes. We characterize computational scaling, memory requirements, alignment behavior, and variant-calling accuracy using PacBio HiFi and Oxford Nanopore R10.4.1 reads, alongside whole-genome benchmarking at 30× HiFi coverage. We further investigate how the representation of population variation influences downstream SNP, indel, and structural variant discovery, with particular attention to challenging medically relevant genes and segmental duplications.

These analyses address two complementary problems in human genome alignment. At structurally polymorphic loci, an aligner must recognize substantially different sequences as alternative alleles of the same genomic locus. Within segmental duplications, it must distinguish highly similar sequences originating from different genomic loci. The ability to accommodate the former while resolving the latter is central to realizing the biological potential of pangenome alignment.

---

## 2. Algorithm and Architecture

### 2.1 A shared index and a template for each read

At a heterozygous insertion, the distance between the same two flanking sequences can differ by several kilobases between homologs. TagAlign can align reads from each homolog to a different haplotype path through a shared graph and report both alignments in GRCh38 coordinates.

TagAlign builds one binary index (`.tidx`) per chromosome, a separate decoy index and a genome-wide routing table. Each sample reuses these structures without additional graph construction. In the 90-haplotype whole-genome benchmark, establishing the memory mappings for all 25 indexes and the router took 89 ms. The operating system loads individual pages into memory as they are accessed.

The router uses canonical 19-mer minimizers selected from windows of 61 consecutive 19-mers. In the whole-genome benchmark, 93.5% of reads were routed to a single index. Ambiguous reads could be routed to as many as six. Within each candidate index, exact sequence matches anchor the read to the graph. TagAlign chains anchors that agree in order and spacing, ranks the haplotype paths supported by each chain, and extends selected candidates at base resolution (Figure 1a,b).

**Table 1. Where TagAlign spends time during whole-genome alignment.** The 30× HG002 HiFi benchmark comprised 7,006,815 reads (99.43 Gbp) aligned to the 90-haplotype HPRC v1.1 panel on 32 vCPUs.

| Stage | Operation | What determines the work | Worker time (s) | Share |
| :--- | :--- | :--- | ---: | ---: |
| Routing | Select candidate chromosome or decoy indexes | Read length and number of minimizers queried | 2,338.2 | 4.2% |
| Anchoring | Locate exact matches and recover graph coordinates | Number of probes, search steps and coordinates retrieved | 3,527.3 | 6.4% |
| Chaining and voting | Link compatible anchors and rank haplotype paths | Anchor count, up to 64 predecessors per anchor, and path membership of matched nodes | 511.6 | 0.9% |
| Extension and projection | Align candidate sequences, compare placements and project onto GRCh38 | Number of candidate alignments, gap lengths and alignment band widths | 48,694.3 | 88.4% |
| **Total** | | | **55,071.5** | **100%** |

*Worker time sums elapsed time across all instrumented worker threads. The operating system recorded 54,284.6 CPU-seconds (15.08 CPU-hours) for the aligner process. Values are rounded independently.*

Base-level extension and projection accounted for 88.4% of measured worker time in this run (Table 1). TagAlign searches the full haplotype panel during anchoring, but only selected candidates undergo base-level alignment. Adding a haplotype to the index therefore does not require an additional alignment for every read. [Section 3.1 (Alignment time increased modestly as the chromosome 20 panel grew)](#31-alignment-time-increased-modestly-as-the-chromosome-20-panel-grew) measures how runtime changes as the panel grows.

![Figure 1. Read alignment, index reuse, chromosome 20 index composition and haplotype path lengths.](figures/fig1_method_schematic_and_scaling.png)

**Figure 1. Alignment in haplotype coordinates and projection onto GRCh38.** **a**, Minimizer votes assign a read to candidate chromosomes. Exact matches anchor the read to graph positions, and the order and spacing of the anchors support a candidate haplotype for base-level alignment. **b**, Index construction and sample preparation by workflow. Only the haplotype-sampled Giraffe workflow requires constructing a sample-specific graph [7–9]. **c**, Chromosome 20 index size on GRCh38 and the 90- and 458-haplotype panels. **d**, Physical path lengths between two shared graph flanking nodes at `GRCh38 chr20:25,544,091` across 89 HPRC v1.1 haplotypes. Seventy-eight haplotypes including GRCh38 span 1,913–1,914 bp, whereas 11 donor haplotypes (for example `HG00741#2`) span 10,287–10,288 bp, supplying an additional 8.37 kb alignment template absent from GRCh38 so insertion-bearing reads chain across the locus with zero gap penalty.

### 2.2 Sequence compression and haplotype coordinates

A sequence shared by many haplotypes may lie at a different distance from the start of each chromosome. TagAlign stores the information needed to find that sequence separately from the information needed to reconstruct each path through it.

**Index construction.** A haplotype walk specifies the order and orientation of the graph nodes traversed by an assembled haplotype. TagAlign orients contigs consistently with GRCh38 and separates disconnected fragments with special symbols that prevent exact matches across assembly breaks. Prefix-Free Parsing [11] allows TagAlign to construct a run-length encoded Burrows–Wheeler transform (BWT) without storing a suffix array for the entire collection.

**Recovering graph coordinates.** The Move-TAG table combines backward navigation through the BWT [12–14] with sampled graph coordinates [15]. Each 16-byte row stores a symbol, a length, a destination row and offset for the last-to-first (LF) mapping, and an optional coordinate tag. For a position at offset *o* in row *i*, TagAlign initializes the destination row *j* and offset *u* as follows.

$$
(j,u)=(d_i,\ \omega_i+o).
\tag{1}
$$

Here *dᵢ* and *ωᵢ* specify the destination of the first position in row *i*. If *u* falls beyond row *j*, TagAlign subtracts the row length and advances to the next row until the offset is valid. To shorten this scan, index construction splits rows that span many destination rows. A single BWT run can therefore occupy several Move-TAG rows.

Each graph node carries a sample at its first base and every 16 bases thereafter in traversal order. A search can thus reach a sampled coordinate in at most 15 LF steps without crossing a node boundary. The tag resolves to a graph position and orientation. A bit mask identifies the haplotypes traversing that node. On chromosome 20, an 11-mer lookup initializes each search. TagAlign processes up to 16 probes in parallel and limits coordinate retrieval in repetitive sequence ([Section 5.1, Implementation and parameter settings](#51-implementation-and-parameter-settings)).

**Index size.** On chromosome 20, increasing the panel from one to 458 haplotypes expanded the indexed sequence 436-fold, from 64.4 Mbp to 28.08 Gbp. The search table grew only 2.06-fold, from 41.65 million to 85.80 million rows. The full index grew from 0.75 to 8.10 GiB. At 458 haplotypes, the search table occupied 1.28 GiB, leaving 6.82 GiB for the haplotype walks and other supporting structures (Figure 1c).

In the separate 90-haplotype whole-genome build, 2.67 billion Move-TAG rows represented 253.87 Gbp of sequence, averaging 95.01 indexed bases per row (Supplementary Note S1). The uncompressed node identifiers and cumulative offsets for individual walks accounted for 32.83 GiB, or 37.5% of the mapped footprint (Table 2). These two arrays are the largest targets for further compression outside the search table.

**Table 2. Memory-mapped index for the 90-haplotype HPRC v1.1 panel.** Sizes include 24 chromosome indexes, one decoy index and the routing table.

| Component | Size (GiB) | Share | Function |
| :--- | ---: | ---: | :--- |
| Move-TAG rows | 39.815 | 45.5% | Navigate the BWT and recover sampled coordinates |
| Haplotype node identifiers | 16.417 | 18.8% | Reconstruct the sequence of each walk |
| Cumulative haplotype offsets | 16.417 | 18.8% | Locate nodes along a walk |
| Graph nodes and sequence | 9.569 | 10.9% | Store sequence, haplotype membership and reference coordinates |
| Lookup tables and checkpoints | 3.239 | 3.7% | Initialize search and accelerate BWT and haplotype coordinate lookups |
| Genome-wide routing table | 2.000 | 2.3% | Associate minimizers with chromosome and decoy indexes |
| **Total** | **87.457** | **100%** | |

*The mapped footprint includes all index sections. Peak resident set size for the alignment process was 82.69 GiB.*

### 2.3 Chaining anchors in haplotype coordinates

The distance between two anchors depends on the haplotype that connects them. At `GRCh38 chr20:25,544,091`, the same two flanking nodes delimit 1,913 bp on GRCh38 and 10,287 bp on haplotype `HG00741#2` (Figure 1d). Consider a read that matches the longer path exactly. Measured on GRCh38, the spacing discrepancy is 8,374 bp. Measured on the matching haplotype, it is zero.

**Measuring anchor spacing.** Each anchor records a read position, a provisional GRCh38 coordinate, a graph position and an offset on a representative haplotype walk through the matched node. The representative walk supplies a coordinate for chaining. Evidence from the full chain determines which walks are considered for extension.

For anchors *j* and *i*, let Δ*q*, Δ*r* and Δ*t* denote differences in read, reference and shared walk coordinates, respectively. Let Δ*p* denote the difference in offsets within the concatenated graph node sequences. In base pairs, the corresponding spacing discrepancies are

$$
D_h=|\Delta t-\Delta q|,\qquad D_r=|\Delta r-\Delta q|,\qquad D_p=\bigl||\Delta p|-\Delta q\bigr|.
$$

If the anchors share a representative walk and advance along it by at most 120 kb, TagAlign uses the native walk distance. Let *hᵢ* denote the representative walk of anchor *i*. The discrepancy used for chaining is

$$
\delta_{ji}=
\begin{cases}
D_h & h_i=h_j,\quad 0<\Delta t\le 120{,}000,\\
D_r & h_i=h_j,\quad \Delta t=0\ \text{or}\ \Delta t>120{,}000,\\
\min(D_r,D_p) & \text{otherwise}.
\end{cases}
\tag{2}
$$

The last case covers changes of walk and backward steps on the same walk. Here the graph offset is a heuristic that depends on the storage order of the nodes.

**Scoring a chain.** On each strand, TagAlign sorts anchors by reference coordinate, graph position and read position. It examines the preceding 64 entries for each anchor. Eligible predecessors advance by 1 to 25,000 bp on the read, span at most 120 kb on the reference and have a spacing discrepancy of at most 60 kb. For this set of predecessors *Nᵢ*, the best score *Fᵢ* of a chain ending at anchor *i* is

$$
F_i=w_i+\max\!\left\{0,\ \max_{j\in N_i}
\bigl[F_j-c_{ji}+4\,\mathbf{1}_{h_i=h_j}-\beta_i(\delta_{ji})\bigr]\right\}.
\tag{3}
$$

The weight *wᵢ* favors longer matches with fewer candidate graph positions. The overlap discount *cⱼᵢ* is the number of overlapping read bases, capped at half the current weight rounded down. A shared walk earns four points. The penalty *βᵢ* increases with spacing discrepancy up to a cap of three times the anchor weight ([Section 5.1, Implementation and parameter settings](#51-implementation-and-parameter-settings)). In the chromosome 20 example, the entire 8,374 bp difference contributes no gap penalty when the two anchors have the matching walk coordinates.

**Selecting haplotype walks.** A node shared by every haplotype can help locate a read while offering little evidence for choosing among haplotypes. After traceback, each anchor votes for the walks that traverse its node. Nodes carried by fewer haplotypes generally receive greater weight. TagAlign retains up to six ranked walks per chain and includes GRCh38 as a fallback.

### 2.4 Base-level alignment, GRCh38 projection and mapping quality

**Extension.** Each candidate walk provides a linear sequence for alignment. TagAlign first extends exact matches, then uses banded Gotoh alignment [23] to resolve the remaining sequence. For read tails, it uses an affine gap cost and Z-drop termination. Between anchors, it uses a two-piece affine gap cost to accommodate both short indels and longer structural differences. Each dynamic programming matrix is limited to 1.5 million cells. For large length discrepancies, TagAlign can extend inward from both flanks. Separate chains covering distinct read segments can yield supplementary alignments.

**Projection.** In the chromosome 20 example, the same sequence that supplies anchors on the longer haplotype can appear as an insertion when the alignment is projected onto GRCh38. If the flanks map to adjacent reference positions, a single CIGAR `I` operation can represent the intervening read sequence. More complex alleles may require local realignment.

TagAlign computes the CIGAR string and optional `MD:Z` field against GRCh38. A valid projection must span at least one reference base and lie within chromosome bounds. Reads with no valid reference placement are reported as unmapped. Downstream tools sort and index the alignments as BAM for use with DeepVariant [18] and Sniffles2 [19].

**Mapping quality.** A read from a duplicated region may align closely to several genomic copies. TagAlign evaluates competing chains that cover overlapping portions of the read and can revise their ranking using base-level alignment scores on the candidate haplotypes.

For a positive leading chain score *S₁* and competing score *S₂*, the default scoring rule combines the relative score margin with modifiers for haplotype alignment identity *I* and the fraction *f* of the read aligned. [Section 5.1 (Implementation and parameter settings)](#51-implementation-and-parameter-settings) describes the cases that bypass this rule.

$$
Q_0=\operatorname{round}\!\left(
60\,\frac{\max(0,S_1-S_2)}{S_1}
\,\mu_{\mathrm{id}}(I)\,\mu_{\mathrm{clip}}(f)
\right).
\tag{4}
$$

The identity modifier uses matches, mismatches and indels shorter than 30 bp on the candidate haplotype. The clipping modifier depends on the aligned fraction *f* of the read. Additional rules account for unique anchors, clipping and the number and scores of competing placements within and across chromosomes. The final MAPQ ranges from 0 to 60 ([Section 5.1, Implementation and parameter settings](#51-implementation-and-parameter-settings)).

A read can match a haplotype almost perfectly and still leave its locus of origin uncertain. [Section 3 (Results)](#3-results) examines how variant calling differs inside and outside segmental duplications, where closely related copies can compete for the same read. Testing whether MAPQ predicts the probability of an incorrect placement requires independent evidence of read origin.

---

## 3. Results

### 3.1 Alignment time increased modestly as the chromosome 20 panel grew

Expanding the chromosome 20 reference from GRCh38 alone to 458 haplotypes increased the amount of indexed sequence 436-fold, from 64.4 Mbp to 28.08 Gbp. Aligning the same HG002 reads with TagAlign took an additional 4.9 s for PacBio HiFi and 9.7 s for ONT. Median alignment time rose from 21.4 to 26.3 s for HiFi and from 28.1 to 37.8 s for ONT (Table 3, Figure 2a,b).

We compared TagAlign `v2.2.0-beta`, minimap2 v2.31 and vg Giraffe v1.79.0 on 32 vCPUs using 30× HG002 data from each platform. The chromosome 20 datasets comprised 155,600 HiFi reads (2.20 Gbp) and 103,712 ONT R10.4.1 SUP reads (1.93 Gbp). Neither the 90-haplotype HPRC v1.1 panel nor the 458-haplotype HPRC v2.1-eval panel included HG002. The two panels differ in graph construction as well as haplotype count. The HiFi dataset comprised reads with a prior primary alignment to GRCh38 chromosome 20. This design holds the input molecules fixed across workflows and excludes reads previously assigned to another chromosome or left unmapped.

Memory use grew faster than alignment time. From 90 to 458 haplotypes, TagAlign took 11% longer on HiFi and 10% longer on ONT, while peak resident memory rose 3.4-fold and 2.2-fold, respectively. Over the same interval, the index grew from 1.90 to 8.10 GiB. At 458 haplotypes, the Move-TAG search table occupied 1.28 GiB and the remaining structures occupied 6.82 GiB (Figure 1c).

**Table 3. Alignment time and peak resident memory on chromosome 20.** Panel size refers to the number of haplotypes in the source reference.

| Workflow | Panel | HiFi time (s) | ONT time (s) | HiFi RAM (GiB) | ONT RAM (GiB) |
| :--- | ---: | ---: | ---: | ---: | ---: |
| TagAlign | 1 | 21.4 | 28.1 | 1.32 | 1.68 |
| TagAlign | 90 | 23.7 | 34.5 | 2.45 | 2.72 |
| TagAlign | 458 | 26.3 | 37.8 | 8.31 | 5.94 |
| minimap2 | 1 | 186.0 | 169.9 | 15.52 | 15.56 |
| minimap2, `map-ont` | 1 | — | 242.2 | — | 15.36 |
| Giraffe, sampled | 90 | 243.8 | 282.0 | 32.21 | 36.09 |
| Giraffe, sampled | 458 | 260.2 | 289.5 | 30.54 | 39.03 |
| Giraffe, direct | 90 | 382.2 | 440.8 | 42.24 | 48.84 |
| Giraffe, direct | 458 | 640.1 | 757.1 | 54.89 | 64.17 |

*Times are medians of three warm-cache runs on an `n2-highmem-32` instance, except for ONT Giraffe runs, which had one timed pass per configuration with BAM output. The first minimap2 row uses `map-hifi` for HiFi and `lr:hq` for ONT. Secondary alignments were disabled for minimap2. Ratios use unrounded times. Times exclude index construction and sample preparation (Supplementary Table S3).*

On GRCh38 alone, TagAlign aligned the HiFi reads in 21.4 s and minimap2 in 186.0 s. At 458 haplotypes, TagAlign took 26.3 s, compared with 260.2 s for haplotype-sampled Giraffe and 640.1 s for direct Giraffe. Giraffe therefore took 9.9 and 24.4 times as long, respectively. Sampling reduced alignment time but required 608.7 s to count $k$-mers, select haplotypes and index the sampled graph. Adding this preparation step brought the estimated time per sample to 868.9 s, longer than direct alignment to the full graph.

On ONT, TagAlign took 37.8 s at 458 haplotypes (5.94 GiB RAM). Sampled Giraffe took 289.5 s (39.03 GiB) after 250.7 s of preparation, and direct Giraffe took 757.1 s (64.17 GiB). On GRCh38, minimap2 took 169.9 s with `lr:hq` and 242.2 s with `map-ont`. The ONT Giraffe runs included BAM output, limiting direct comparison of alignment times.

The fraction of HiFi reads that TagAlign mapped was lowest on the intermediate panel. TagAlign left 2,630 reads unmapped on the 90-haplotype panel, compared with two on GRCh38 and 53 on the 458-haplotype panel. Of those 2,630 reads, 2,604 (99.0%) aligned to the 25–32.5 Mb centromeric interval in the GRCh38 run (2,594 within 26–29 Mb).

### 3.2 Panel size, sequencing platform and variant class shaped downstream accuracy

We evaluated all eight chromosome 20 HiFi workflows and all nine chromosome 20 ONT R10.4.1 SUP workflows with unmodified GRCh38-based callers: DeepVariant 1.8.0 (`PACBIO` for HiFi; `ONT_R104` for ONT) and Sniffles2 v2.8.1 (Tables 4a–b, Figure 2c,d). This comparison measures how the projected alignments perform with standard callers. Giraffe-specific model training and graph-native SV genotyping [8] were outside its scope.

**Table 4a. Variant detection on chromosome 20 with 30× HG002 HiFi reads.** All values are F1 scores (%).

| Workflow | Panel | SNPs outside SDs | SNPs in SDs | Indels | SVs |
| :--- | ---: | ---: | ---: | ---: | ---: |
| minimap2 | 1 | 99.966 | 99.13 | 99.14 | 86.40 |
| TagAlign | 1 | 99.959 | 98.59 | 99.18 | 84.98 |
| TagAlign | 90 | 99.922 | 93.62 | 98.96 | 84.78 |
| TagAlign | 458 | 99.913 | 94.33 | 98.98 | 84.53 |
| Giraffe, sampled | 90 | 99.948 | 100.00 | 96.58 | 80.66 |
| Giraffe, sampled | 458 | 99.952 | 99.41 | 97.16 | 79.86 |
| Giraffe, direct | 90 | 99.943 | 98.48 | 97.43 | 77.69 |
| Giraffe, direct | 458 | 99.908 | 98.28 | 97.63 | 75.39 |

*DeepVariant 1.8.0 (`PACBIO`) against GIAB v4.2.1 [24] (69,823 SNPs outside segmental duplications, 1,510 SNPs inside SDs and 11,256 indels) and Sniffles2 v2.8.1 against GIAB v5.0q [25] (802 SVs). Supplementary Table S4a gives the error counts.*

**PacBio HiFi.** We first compared the three reference panels with the TagAlign binary, reads and callers held fixed. Moving from GRCh38 to 90 haplotypes increased the number of benchmark SVs detected by Sniffles2 from 624 to 639 of 802. False positives rose from 38 to 59, and SV F1 fell from 84.98% to 84.78%. At 458 haplotypes, Sniffles2 detected 630 benchmark SVs with 52 false positives (F1 84.53%). Among the three TagAlign runs, GRCh38 alone yielded the highest F1 in all four comparisons (Table 4a).

The 90-haplotype TagAlign workflow detected the most benchmark SVs of all eight HiFi workflows, three more than minimap2. With 31 false positives, minimap2 achieved the highest SV F1 (86.40%). On the two pangenome panels, indel and SV F1 were higher with TagAlign (98.96–98.98% and 84.53–84.78%, respectively) than with the four Giraffe configurations (96.58–97.63% and 75.39–80.66%).

For SNPs in segmental duplications, both Giraffe workflows achieved higher F1 than TagAlign on the same panels. With the 90-haplotype panel, sampled Giraffe recovered all 1,510 benchmark SNPs in these regions without a false positive. On the same panel, DeepVariant missed 83 SNPs and produced 112 false positives with TagAlign. Outside segmental duplications, SNP F1 ranged from 99.908% to 99.966% across all eight workflows. Within TagAlign, false-positive SNPs in segmental duplications rose from two on GRCh38 to 112 on the 90-haplotype panel and 109 on the 458-haplotype panel, even when all candidate placements were confined to chromosome 20.

**Table 4b. Variant detection on chromosome 20 with 30× HG002 ONT R10.4.1 SUP reads.** All values are F1 scores (%).

| Workflow | Panel | SNPs outside SDs | SNPs in SDs | Indels | SVs |
| :--- | ---: | ---: | ---: | ---: | ---: |
| minimap2, `lr:hq` | 1 | 99.948 | 98.29 | 86.06 | 87.68 |
| minimap2, `map-ont` | 1 | 99.940 | 98.32 | 86.07 | 87.03 |
| TagAlign | 1 | 99.948 | 97.99 | 86.11 | 88.09 |
| TagAlign | 90 | 99.873 | 90.86 | 85.82 | 85.76 |
| TagAlign | 458 | 99.816 | 91.12 | 85.69 | 84.52 |
| Giraffe, sampled | 90 | 99.896 | 98.47 | 82.68 | 81.69 |
| Giraffe, sampled | 458 | 99.905 | 98.89 | 83.59 | 81.17 |
| Giraffe, direct | 90 | — | — | — | 78.89 |
| Giraffe, direct | 458 | 99.792 | 94.13 | 83.70 | 76.41 |

*DeepVariant 1.8.0 (`ONT_R104`) and Sniffles2 v2.8.1 evaluated on the same GIAB v4.2.1 and v5.0q chromosome 20 benchmarks as Table 4a (103,712 reads, N50 29.3 kb, `--secondary=no` for minimap2). DeepVariant was not run on direct Giraffe at 90 haplotypes (`—`). Supplementary Table S4b gives full error counts and Truvari query totals.*

**Oxford Nanopore R10.4.1 SUP.** On GRCh38 alone, TagAlign matched `minimap2 lr:hq` on non-SD SNPs (99.948%), achieved the highest indel F1 across all workflows (86.11% versus 86.06–86.07% for minimap2) and achieved the highest SV F1 of all nine workflows (88.09%, recovering 675 of 802 benchmark SVs with 49 false positives, versus 87.68% and 663 matches for `lr:hq` and 87.03% and 656 matches for `map-ont`; Table 4b, Figure 2d). Across the two pangenome panels, TagAlign again outperformed Giraffe on indels (85.69–85.82% versus 82.68–83.70%) and SVs (84.52–85.76% versus 76.41–81.69%, with 69–71 versus 113–195 false positives).

Within TagAlign, the SV recall direction differed from HiFi whereas the segmental-duplication pattern recurred. With longer ONT reads (N50 29.3 kb), GRCh38 TagAlign already recovered 675 benchmark SVs; moving to 90 and 458 haplotypes lowered SV recall to 661 and 646 while increasing false positives from 49 to 69 and 71. As on HiFi, TagAlign SNP F1 in segmental duplications dropped sharply from 97.99% on GRCh38 (30 FN / 31 FP) to 90.86% on 90 haplotypes (103 FN / 181 FP) and 91.12% on 458 haplotypes (85 FN / 194 FP). Sampled Giraffe maintained 98.47–98.89% SNP F1 in segmental duplications on ONT, whereas direct Giraffe at 458 haplotypes declined to 94.13% in segmental duplications and 99.792% outside them.

![Figure 2. Chromosome 20 timing and HiFi/ONT variant accuracy.](figures/fig2_haplotype_scaling_1_90_458.png)

**Figure 2. Alignment and variant calling on chromosome 20.** **a,b**, Wall time for PacBio HiFi (**a**) and ONT R10.4.1 SUP (**b**) on a logarithmic scale. The three reference panels are shown as categories. Open triangles include per-sample graph preparation for haplotype-sampled Giraffe. Each ONT Giraffe configuration was timed once with BAM output. Other alignment times are medians of three runs. **c,d**, Variant detection F1 with standard DeepVariant and Sniffles2 settings for PacBio HiFi (**c**, eight workflows) and ONT R10.4.1 SUP (**d**, nine workflows; DeepVariant was not run on direct Giraffe at 90 haplotypes, shown as `—`). Each column has its own scale. SDs, segmental duplications.

### 3.3 TagAlign halved the time to a sorted, indexed whole-genome BAM

We next aligned 7,006,815 HG002 HiFi reads (99.43 Gbp) to the 90-haplotype HPRC v1.1 panel with TagAlign and to GRCh38 with minimap2. Starting from prebuilt indexes, the two workflows produced sorted, indexed BAMs in 70 min 09 s and 141 min 14 s, respectively (Table 5, Figure 3a). Nearly all of the 71 min difference arose during alignment. Sorting and indexing took just over 12 min in each workflow.

TagAlign used 70% fewer CPU-hours for alignment and approximately three times as much peak memory. Building the whole-genome index took 120.7 min for TagAlign and 56.7 s for minimap2. We built the TagAlign index with six concurrent workers (Supplementary Note S1). Both indexes could be reused across samples without further preparation.

**Table 5. Whole-genome HiFi alignment and read accounting on 32 vCPUs.**

| Measure | TagAlign, 90 haplotypes | minimap2, GRCh38 |
| :--- | ---: | ---: |
| Alignment wall time | 57 min 53 s | 128 min 40 s |
| Time through sorted, indexed BAM | 70 min 09 s | 141 min 14 s |
| Alignment CPU-hours | 15.08 | 50.31 |
| Peak alignment RSS (GiB) | 82.69 | 27.16 |
| Reads with a mapped primary alignment | 6,834,448 (97.54%) | 6,986,280 (99.71%) |
| Reads reported as unmapped | 172,367 | 20,535 |
| Supplementary records | 233,579 | 286,547 |
| Secondary records | 0 | 1,564,772 |

*Each column reports one run on the same machine type. We drew the reads from primary alignments in a GRCh38 `pbmm2` BAM, excluding previously unmapped reads. The whole-genome minimap2 run retained secondary alignments. TagAlign emitted none. Wall times therefore reflect the output settings of each workflow.*

Of the 172,367 reads that TagAlign reported as unmapped, 131,843 had their best alignment to a decoy sequence. TagAlign restricts its whole-genome output to chromosomes 1–22, X and Y. The remaining 40,524 reads (0.58% of the input) had no surviving placement.

In a separate whole-genome run on HPRC v2.1-eval, haplotype-sampled Giraffe required 48 min 31 s and 146.1 GiB of peak memory for sample preparation. Alignment terminated with an exception involving graph distance offsets that we reproduced with two `vg` versions across three graph configurations (Supplementary Note S2). We therefore restricted the three-way accuracy comparison to chromosome 20.

### 3.4 Segmental duplications accounted for 97.4% of the excess small-variant errors

Across the GIAB v4.2.1 benchmark, the sum of false positives and false negatives was 33,216 with TagAlign and 13,734 with minimap2. Segmental duplications contained 3.4% of the benchmark variants, yet accounted for 18,977 of the 19,482 additional errors with TagAlign (Table 6, Figure 3b).

Most of this difference came from false-positive SNPs. Within segmental duplications, DeepVariant reported 17,559 false-positive SNPs with TagAlign and 1,563 with minimap2 (Figure 3c). SNP precision was 87.02% and 98.71%, respectively. Recall differed less, at 97.04% and 98.46%. The excess of 15,996 false-positive SNPs in these regions alone accounted for 82.1% of the net increase in small-variant errors.

**Table 6. Whole-genome small-variant accuracy by overlap with segmental duplications.** Error counts are given as false positives followed by false negatives.

| Variant and region | Truth records | TagAlign F1 (%) | minimap2 F1 (%) | TagAlign FP / FN | minimap2 FP / FN |
| :--- | ---: | ---: | ---: | ---: | ---: |
| SNPs outside SDs | 3,244,027 | 99.9719 | 99.9773 | 699 / 1,125 | 735 / 741 |
| SNPs in SDs | 121,100 | 91.7558 | 98.5848 | 17,559 / 3,587 | 1,563 / 1,863 |
| All SNPs | 3,365,127 | 99.6597 | 99.9272 | 18,258 / 4,712 | 2,298 / 2,604 |
| Indels outside SDs | 514,636 | 99.1524 | 99.1678 | 3,726 / 4,973 | 3,677 / 4,865 |
| Indels in SDs | 10,833 | 93.0441 | 98.6508 | 1,164 / 383 | 113 / 177 |
| All indels | 525,469 | 99.0228 | 99.1572 | 4,890 / 5,356 | 3,790 / 5,042 |

*For each variant class, we subtracted the `hap.py` `SegDups` counts from the corresponding benchmark totals before calculating precision, recall and F1 outside SDs. Net excess errors are the difference in FP + FN between workflows. Further stratifications appear in Supplementary Table S1.*

Outside segmental duplications, the two workflows differed by 0.005 percentage points in SNP F1 and 0.015 points in indel F1. DeepVariant produced 36 fewer false-positive SNPs with TagAlign but missed 384 more benchmark SNPs. In tandem repeats, minimap2 had higher indel F1 in all six insertion and deletion size classes. The largest difference was 0.17 percentage points for insertions of at least 16 bp (Supplementary Table S5 and Supplementary Figure S2a).

### 3.5 Sniffles2 recovered more insertions in challenging medically relevant genes with TagAlign

Across 28,123 GIAB v5.0q structural variants, Sniffles2 recovered 21,796 benchmark records with TagAlign and 22,126 with minimap2. TagAlign yielded 378 more false-positive calls (1,841 versus 1,463). Recall was 77.50% versus 78.68% and precision was 91.43% versus 93.22%, yielding F1 scores of 83.89% and 85.33%, respectively (Figure 3d). Genotype concordance was 82.38% and 83.63%.

In the NIST benchmark for challenging medically relevant genes (CMRG v1.00) [20], SV F1 was higher with TagAlign (94.51%) than with minimap2 (91.94%). Of the 216 benchmark records, 192 were detected by both workflows and 16 by neither. The eight remaining records were all insertions. Sniffles2 detected six only with TagAlign and two only with minimap2 (Figure 3e, Supplementary Table S2).

At a compound-heterozygous site in *LMF1*, the TagAlign workflow recovered the 2,285 bp insertion and the minimap2 workflow recovered the 2,289 bp insertion. Of the six remaining positions, five favored TagAlign and one favored minimap2 (two-sided exact sign test, *P* = 0.22). Four of the five insertions detected only with TagAlign at these positions exceeded 1 kb, in *ABR*, *SLC6A3*, *EEF1A2* and *GTF2IRD2*. The fifth was a 61 bp insertion in *ABR*. Only the minimap2 workflow detected a 126 bp insertion in *HNF1A*.

Across CMRG, Sniffles2 recovered four more benchmark records with TagAlign (198 versus 194) and produced seven fewer false positives (5 versus 12). Of the matched calls, 181 of 198 (91.41%) had the correct genotype with TagAlign and 179 of 194 (92.27%) with minimap2 (Supplementary Table S6).

![Figure 3. Whole-genome runtime and accuracy by benchmark.](figures/fig3_wgs_throughput_sv_segdup.png)

**Figure 3. Whole-genome alignment and variant calling in HG002.** **a**, Time from reads to a sorted, indexed BAM, with sorting and indexing shown in grey. **b**, Proportion of benchmark small variants and of net excess errors within segmental duplications (orange). **c**, False-positive SNP counts by overlap with segmental duplications (SDs). **d**, Sniffles2 detection F1 for GIAB and CMRG, each evaluated with its own matching criteria. **e**, Lengths of the eight discordant CMRG insertions. Each symbol identifies the workflow that detected the corresponding benchmark record. The two *LMF1* alleles share a position.

### 3.6 Spanning an 8.4 kb allele did not resolve its genotype

At the chromosome 20 locus introduced in [Section 2.3 (Chaining anchors in haplotype coordinates)](#23-chaining-anchors-in-haplotype-coordinates), the GIAB benchmark places three variants on the same HG002 haplotype within 180 bp of one another (`GRCh38 chr20:25,543,911–25,544,091`). An insertion of 1,814 bp, a deletion of 134 bp and a second insertion of 6,695 bp together add 8,375 bp relative to GRCh38 (Figure 4a).

**One molecule, three alignments.** In an earlier local experiment (TagAlign v1.0.0, minimap2 v2.26, and vg Giraffe v1.79.0), we matched 34 HiFi molecules by read name across TagAlign, minimap2 and Giraffe (Figure 4b). TagAlign selected the long `HG00741#2` path for 17 of the 34 molecules, including the first read shown. The read aligned end to end with MAPQ 60, yielding a single 8,329 bp insertion after projection onto GRCh38. Both minimap2 and Giraffe clipped 9,200 bp from the right end of the primary alignment. The minimap2 workflow also placed a supplementary alignment on the opposite flank.

Six of the 34 molecules had an unclipped TagAlign alignment containing an insertion of at least 5 kb. Of those six molecules, five aligned to `HG00741#2` and one to `HG01109#1`. For these same reads, minimap2 produced four split alignments and two alignments that fragmented the event into smaller insertions (largest 4,390 and 4,416 bp). Giraffe clipped all six at the breakpoint. Across the 34 molecules, 11 had at least 1 kb of breakpoint clipping with TagAlign, 15 with minimap2 and 17 with Giraffe.

**Contribution of the reference panel.** To isolate the effect of changing the reference within TagAlign, we aligned 24,637 local reads with the same binary against GRCh38 and the 90-haplotype panel. Among the 30 molecules examined at this locus in that experiment, the number with an unclipped insertion of at least 5 kb increased from four to six. The number with breakpoint clipping decreased from 13 to 11 (Figure 4c). Across the 117 benchmark SVs in the surrounding interval, the larger panel added one true positive and one false positive. Detection F1 rose from 80.20% to 80.39%, while genotype concordance fell from 79.01% to 76.83%.

**From read alignment to a variant call.** In the full chromosome 20 HiFi comparison, Sniffles2 reported the same 8,371 bp insertion with all three TagAlign panels, including GRCh38 alone (Figure 4d). With minimap2, it reported an 8,511 bp insertion. None of the four Giraffe configurations yielded a corresponding Sniffles2 call.

With TagAlign, the reported length was within 4 bp of the net change on the HG002 haplotype. Yet Sniffles2 reported a single homozygous insertion with both TagAlign and minimap2. In the archived local runs, Truvari matched each workflow's call to the 6,695 bp insertion alone. On the longer chromosome 20 ONT reads (N50 29.3 kb), all nine workflows produced a Sniffles2 call: GRCh38 TagAlign (`+8,377 bp`, nine supporting reads) and both minimap2 presets (`+8,343` to `+8,354 bp`, five supporting reads) recovered the heterozygous `0/1` genotype, whereas both TagAlign (`+8,366` to `+8,368 bp`) and Giraffe (`+8,236 bp`) on the 90- and 458-haplotype panels again reported a homozygous `1/1` insertion (Supplementary Table S4b). At this locus, spanning the allele and estimating its length proved easier than resolving its three phased heterozygous components.

![Figure 4. 34 matched molecules at the 8.4 kb chromosome 20 allele.](figures/fig4_errors_control_and_pileup.png)

**Figure 4. Read alignments and variant representation at `GRCh38 chr20:25,544,091`.** **a**, Three phased GIAB records on one HG002 haplotype (`GRCh38 chr20:25,543,911–25,544,091`). The dashed orange segment marks the deletion. **b**, Archived alignments (TagAlign v1.0.0, minimap2 v2.26, and vg Giraffe v1.79.0) of the same 34 HiFi molecules across three workflows. Each row represents one molecule. The vertical guides mark the two benchmark insertion sites. Gold highlights `m64011_190830_220126/66650256/ccs`. Symbols mark the largest insertion of at least 1 kb per alignment. The first six molecules have insertions of at least 5 kb with TagAlign. Four split minimap2 molecules also count as clipped. **c**, A separate comparison of 30 molecules aligned with the same TagAlign binary on two panels. **d**, Sniffles2 calls from the full chromosome 20 HiFi runs (`TagAlign v2.2.0-beta`, `minimap2 v2.31`, and `vg Giraffe v1.79.0`). The dashed line marks the net gain of 8,375 bp on one homolog. All three TagAlign panels yielded the same insertion length. Both the TagAlign and minimap2 workflows called a homozygous insertion.

**Base-level projection of two phased SNPs.** Inspecting the nucleotides underlying Figure 4b revealed a subtler consequence of linear projection. Within the 401-bp interval spanning the locus (`GRCh38 chr20:25,543,800–25,544,200`), the phased GIAB v5.0q HG002 truth assembly carries two heterozygous SNPs flanking the 1,814 bp insertion site: `GRCh38 chr20:25,543,861` (G on H1, A on H2) and `GRCh38 chr20:25,543,935` (T on H1, G on H2; both outside the GIAB v4.2.1 and v5.0q small-variant benchmark intervals). Among the 34 Figure 4b molecules, 15 spanned both unique 20-bp flanks cleanly (six H1 and nine H2, assigned independently with both SNPs masked; Supplementary Figure S4). On all nine H2 molecules, TagAlign, minimap2 and Giraffe placed both original bases accurately at their GRCh38 coordinates (Figure 5). On the six insertion-bearing H1 molecules, both TagAlign and Giraffe aligned both phased SNPs correctly in native pangenome coordinates before projection (`6/6`), yet neither preserved both bases at their GRCh38 coordinates after projection — and the two aligners failed in complementary ways. Giraffe soft-clipped the second SNP in all six GRCh38 alignments (`0/6`), whereas TagAlign kept the alignments unbroken and displayed `G–T` in all six reads, but shifted the true phased SNP `T` into the single projected insertion after `GRCh38 chr20:25,544,091` while placing an unrelated `T` from base 26 of the upstream 1,814 bp insertion onto `GRCh38 chr20:25,543,935` (flanked by local mismatches; Figure 5). On Read 1, the displayed `T` (read position 9,636) and the true phased SNP `T` (position 11,440, base 1,648 of the 8,329 bp insertion) are separated by 1,804 bp within the same molecule. Minimap2 placed both original H1 bases at their GRCh38 coordinates on two of six reads and soft-clipped four.

![Figure 5. Base-level projection of two phased SNPs across TagAlign, minimap2 and vg Giraffe.](figures/fig5_snp_projection_comparison.png)

**Figure 5. Projection onto a linear reference can obscure haplotype information preserved during pangenome alignment.** Base-level alignments of 15 matched HG002 PacBio HiFi molecules spanning two phased SNPs (`GRCh38 chr20:25,543,861` and `GRCh38 chr20:25,543,935`) flanking the 1,814 bp insertion within the complex 8.4 kb structural allele on chromosome 20 (same local experiment as Figure 4b: TagAlign v1.0.0, minimap2 v2.26 and vg Giraffe v1.79.0). Molecules were independently assigned to haplotypes H1 (G–T) and H2 (A–G) with both SNPs masked (full 401-bp phased alignment in Supplementary Figure S4). All three aligners correctly positioned both SNPs on all nine H2 molecules. On the insertion-bearing haplotype (H1), TagAlign and vg Giraffe preserved both SNPs in their native pangenome alignments across all six molecules. Following projection onto GRCh38, Giraffe soft-clipped the second SNP (`0/6`), whereas TagAlign displaced it into the larger projected insertion while placing an unrelated T from base 26 of the upstream 1,814 bp insertion at `GRCh38 chr20:25,543,935` (purple boxes). Minimap2 correctly positioned both SNPs on two of six H1 molecules (four soft-clipped). Read 1 illustrates how two identical T nucleotides separated by 1,804 bp within the same molecule can produce an apparently correct G–T pileup despite incorrect positional correspondence. Gray indicates reference matches, colored letters indicate nucleotide identity, dashes indicate absent alignment coverage, and dashed outlines indicate supplementary alignments. Both phased SNPs are taken from the phased GIAB v5.0q HG002 truth assembly and lie outside the GIAB v4.2.1 and v5.0q small-variant benchmark intervals.

---

## 4. Discussion

Human genomes share an extraordinary amount of sequence. This redundancy creates an opportunity for developing efficient pangenome alignment algorithms, yet the very same property presents a fundamental challenge in determining where a sequencing read originated. Sequence similarity across individuals makes a large population reference highly compressible and fast to search; sequence similarity across duplicated loci within an individual makes accurate read placement difficult. TagAlign illustrates both consequences of sequence similarity.

By exploiting shared sequence across individuals, TagAlign expanded its search space from a single human reference to 458 haplotypes with only modest increases in alignment time. The biological consequences of this expansion were more nuanced. At structurally polymorphic loci, alternative haplotypes supplied continuous alignment templates across kilobases of sequence absent from GRCh38. Within segmental duplications, access to additional, closely related templates coincided with a marked rise in false-positive variant calls.

Together, these findings raise a central question for pangenome alignment: as increasingly diverse collections of human genomes become computationally accessible, how can an aligner distinguish the sequence diversity that clarifies a read's true haplotype from the sequence similarity that obscures its genomic locus?

### 4.1 Why alignment time increases so little with reference diversity

One of the most striking findings of this study was how little additional computation was required to search hundreds of human haplotypes. On chromosome 20, expanding the reference from one to 458 haplotypes increased median alignment time by just 23% for HiFi and 35% for ONT reads, despite a 436-fold increase in indexed sequence (Figure 2a,b).

Two features of TagAlign's architecture explain this behavior. First, extensive sequence sharing among human haplotypes allows the run-length compressed search index to grow far more slowly than the underlying sequence collection: across the chromosome 20 panels, the number of Move-TAG rows increased only 2.06-fold. Second, TagAlign confines computationally expensive base-level alignment to a small, bounded set of candidate haplotype walks. In the 90-haplotype whole-genome run, banded extension and coordinate projection accounted for 88.4% of total worker time (Table 1). Once search is compressed and candidate selection is bounded, the computational cost of long-read pangenome alignment scales primarily with the volume of sequencing reads rather than the size of the reference panel.

Importantly, TagAlign was already faster than minimap2 when both aligned reads against GRCh38 alone. The main contribution of compressed pangenome indexing is therefore its ability to preserve that speed advantage as reference diversity grows, while reusing a single prebuilt index across every sample without per-sample graph construction. Starting from prebuilt indexes, the 90-haplotype whole-genome workflow reached a sorted, indexed HiFi BAM in half the wall time of minimap2 (70 versus 141 min) with 70% fewer alignment CPU-hours (Table 5), offsetting the additional ~120 min one-time index build within two sequentially processed genomes.

Two engineering bottlenecks define the next stage of scaling. First, memory consumption remains the primary cost of reference expansion: whole-genome alignment required 82.69 GiB of peak resident memory versus 27.16 GiB for minimap2, with explicit node identifiers and cumulative walk offsets accounting for 32.83 GiB (37.5% of the mapped index; Table 2). Compressing these walk arrays while preserving rapid random access is the clearest path to accommodating larger panels — such as whole-genome 458-haplotype graphs, whose full-genome memory footprint remains unmeasured — within standard workstation or accelerator memory. Second, because 88.4% of worker time resides in regular banded extension and projection rather than graph traversal, offloading candidate extension to GPUs offers a direct route to further order-of-magnitude acceleration.

### 4.2 When does a better alignment template improve variant discovery?

Decoupling the alignment template from the reporting coordinate system is only useful if improved read alignments translate into better variant calls. With unmodified GRCh38-based callers (DeepVariant and Sniffles2), TagAlign achieved higher indel and structural variant F1 than either vg Giraffe mode across both chromosome 20 pangenome panels and both sequencing platforms (Figure 2c,d). In challenging medically relevant genes across the whole genome, TagAlign improved SV F1 from 91.94% to 94.51% (198 versus 194 of 216 truth records, with 5 versus 12 false positives), and all eight discordant truth records were insertions — including kilobase-scale alleles in *ABR*, *SLC6A3*, *EEF1A2* and *GTF2IRD2* missed by the minimap2 workflow (Figure 3e; five positions favored TagAlign, one favored minimap2, and *LMF1* tied; two-sided exact sign test, *P* = 0.22).

Yet genome-wide SV F1 remained lower than minimap2's (83.89% versus 85.33%), and our panel comparisons within TagAlign reveal an important distinction between the aligner's core algorithm and the contribution of population haplotypes. On chromosome 20 HiFi reads, expanding TagAlign from GRCh38 to 90 haplotypes recovered 15 additional truth SVs at the cost of 21 extra false positives, while on longer ONT reads (N50 29.3 kb), GRCh38 TagAlign already achieved the highest SV F1 of any workflow (88.09%; Table 4b). Even at the 8.4 kb chromosome 20 bubble — where the 90-haplotype panel increased unclipped spanning alignments ≥5 kb from four to six of 30 molecules in the local control (Figure 4c) — Sniffles2 called virtually the same 8,371 bp insertion across all three TagAlign panels, including GRCh38 alone (within 4 bp of the 8,375 bp net haplotype gain; Figure 4d). Recovering an insertion with a pangenome aligner therefore does not by itself prove that a donor haplotype was required; leave-one-allele-out ablations that remove donor walks carrying a specific variant are needed to separate haplotype rescue from algorithmic extension.

More fundamentally, our base-level audit of that same locus exposes a structural limitation of projecting pangenome alignments onto a linear reference — a hazard also noted by Chang et al. [8], who paired Giraffe with a graph-trained DeepVariant model and graph-native `vg call` SV genotyping. Even though Sniffles2 accurately estimated the net insertion length, it collapsed three phased heterozygous records (two insertions and a deletion on H1) into a single homozygous `1/1` call. Inspecting the underlying bases revealed a deeper failure invisible from the SV call alone: accurate haplotype selection and continuous alignment across structural variants do not guarantee accurate representation of sequence variation in linear reference coordinates. Both TagAlign and vg Giraffe correctly aligned the two flanking phased SNPs across all six H1 molecules in native pangenome coordinates, yet both lost positional fidelity after projection onto GRCh38 — and failed in opposite ways (Figure 5). Giraffe soft-clipped the downstream SNP in every read, whereas TagAlign collapsed the compound bubble into a single 8,329 bp insertion, displacing the true phased `T` into the insertion while aligning an unrelated `T` from 1,804 bp upstream onto the expected SNP coordinate. Linear projection is therefore a pragmatic bridge for immediate compatibility with existing variant callers, and local realignment across compound graph bubbles can sharpen GRCh38 BAMs in the near term; over the longer term, however, eliminating projection loss motivates variant callers that operate directly on native haplotype-coordinate alignments.

### 4.3 When more reference diversity introduces ambiguity

If structurally polymorphic insertions highlight the reward of adding human diversity, segmental duplications expose its sharpest failure mode. Across the whole genome, segmental duplications contained just 3.4% of GIAB v4.2.1 small variants yet accounted for 97.4% of TagAlign's net excess small-variant errors, driving SNP precision down from 98.71% with minimap2 to 87.02% while SNP and indel F1 outside segmental duplications stayed within 0.005 and 0.015 percentage points, respectively (Figure 3b,c). When reads from highly similar paralogs collapse onto one copy, paralogous sequence variants (PSVs) that distinguish one copy of a recently duplicated gene from another masquerade as heterozygous SNPs.

Crucially, the chromosome 20 scaling sweep shows that this ambiguity is not simply a linear consequence of indexing more haplotypes. On chromosome 20 HiFi reads, DeepVariant reported 2 false-positive SNPs in segmental duplications on GRCh38 alone, 112 on the 90-haplotype panel, and 109 on the 458-haplotype panel; ONT reads showed the same pattern, jumping from 31 false positives on GRCh38 (97.99% F1) to 181 on 90 haplotypes (90.86%) and 194 on 458 haplotypes (91.12%; Table 4b). Introducing alternative population haplotypes triggered a step-change in paralog errors, whereas a subsequent fivefold expansion of the panel produced virtually no additional degradation. This saturation suggests that the presence of particular competing paralogous templates — and how the aligner scores competing chains and calibrates mapping quality when they appear — matters far more than the absolute number of indexed haplotypes.

The vg Giraffe results confirm that this accuracy penalty is not an unavoidable cost of pangenome alignment. On chromosome 20 HiFi reads, direct Giraffe maintained 98.28–98.48% SNP F1 in segmental duplications, close to sampled Giraffe's 99.41–100.00% (Table 4a); on higher-error ONT reads at 458 haplotypes, direct Giraffe fell to 94.13% while sampled Giraffe held at 98.89% (Table 4b), indicating that read noise amplifies paralog competition when all paths remain active. Both haplotype sampling [9] and recombination-aware penalties against switching between haplotypes [21] are concrete mechanisms worth dissecting. Extending our earlier leave-one-out MHC simulation (Supplementary Note S3) to simulated reads drawn from known segmental-duplication paralogs will let us pinpoint whether TagAlign loses the true copy during seeding, chaining, extension or projection, and compare observed versus expected error rates across MAPQ bins to guide paralog-aware competing-chain scoring and MAPQ calibration.

### 4.4 Implications for population-scale genomics and limitations

If the computational scaling demonstrated here generalizes across independent genomes, sharing one prebuilt pangenome index across an entire cohort changes the economics of large-scale long-read reanalysis. Because reads are aligned in native haplotype coordinates without per-sample graph construction, existing biobank and clinical long-read datasets can be realigned cleanly as population references expand — revisiting archival FASTQ files whenever new assemblies add previously unrepresented structural alleles. Over time, the real biological test of pangenome alignment will not be a single benchmark genome, but calling variants across large, ancestrally diverse long-read cohorts to identify polymorphic structural variants, tandem repeats and complex indels missed or fragmented by linear pipelines. An aligner does not discover a medicine on its own, yet genetically validated biology begins with seeing variation that was previously invisible; closing those blind spots across clinical cohorts is one way sharper genomic instruments can help surface the targets behind future therapies.

Several limitations bound what can be concluded from this beta release. First, all accuracy benchmarks come from a single donor of Ashkenazi Jewish ancestry (`HG002` / `NA24385`, the son of the NIST GIAB Ashkenazi Jewish trio). Although HG002 was excluded from both pangenome panels, its reads informed parameter tuning; rigorous generalization requires freezing the software and evaluating held-out, ancestrally diverse donors with greater divergence from GRCh38 — such as African-ancestry (`NA19240`) and East Asian (`HG005`) benchmarks — alongside repeating small-variant evaluation on GIAB v5.0q [25] beyond v4.2.1 intervals. Second, the whole-genome comparison used a single HiFi run per workflow on reads previously mapped to GRCh38, with minimap2 retaining secondary alignments while TagAlign emitted none, and a reproducible graph-distance exception prevented a completed whole-genome Giraffe run (Supplementary Note S2). Future whole-genome evaluations should run matched replicates on unfiltered HiFi and ONT reads with harmonized output settings and full Giraffe comparisons. Finally, whole-genome memory scaling at 458 haplotypes remains to be measured directly after walk-array compression.

As human pangenomes expand to encompass thousands of individuals, the central algorithmic challenge may increasingly shift from how efficiently we can search human genetic diversity to how effectively we can determine which parts of that diversity are informative for aligning an individual read.

---

## 5. Methods and Reproducibility

### 5.1 Implementation and parameter settings

We built TagAlign `v2.2.0-beta` in Rust with `cargo build --release` for the chromosome 20 scaling and whole-genome comparisons. Figures 4b, 5 and Supplementary Figures S3 and S4 draw on earlier experiments. The local panel control in Figure 4c used the same executable for both references.

**Chromosome routing and timing.** Each window of 61 consecutive 19-mers spans 79 uninterrupted bases. A canonical minimizer found in one shard contributes four votes to that shard. A minimizer shared by two shards contributes two votes to each, and one shared by three to eight shards contributes one vote to each. Of 7,006,815 whole-genome reads, 6,552,120 routed to one shard, 454,652 to multiple shards (up to six) and 43 received no votes. Setting up the memory mappings for the router and 25 shards took 89 ms. Subsequent access could incur page faults. We observed 29,107 major faults after reboot.

We summed elapsed time across 32 worker threads to obtain the stage profile in Table 1. This total (55,071.5 worker-seconds) differs from process CPU time (54,284.6 s). Across the one-, 90- and 458-haplotype chromosome 20 HiFi runs, median worker time increased from 9.5 to 11.1 to 15.7 s for chaining and from 581.6 to 632.8 to 707.8 s for extension and projection.

**Index construction and seeding.** On chromosome 1, prefix-free parsing of 20,374.85 Mbp from 90 haplotypes produced 4,365,127 distinct phrases, 97.0% unique to a locus. TagAlign split 212,769,487 initial BWT runs into 214,814,319 Move-TAG rows (94.85 indexed bases per row). Up to three splitting passes target a span of eight destination rows. Individual rows may exceed this target. Coordinate tags occur at offsets 0, 16, 32 and so on in each node. The lookup table uses 11-mers when stored node sequence totals at least 20 Mbp and 10-mers otherwise.

TagAlign screens both strands and processes up to 16 probes in parallel. For HiFi and ONT simplex, respectively, full seeding uses strides of 300 and 80 bp, minimum exact matches of 19 and 15 bp, nominal walk limits of 52 and 36 bases, and tag limits of 16 and 12 per probe. A single unsampled row can require up to 15 additional steps. The initial search rejects intervals whose last and first run indices differ by more than 256 for HiFi or 192 for ONT. A separate limit of 256 applies to tag lookup attempts per probe. Gaps longer than 1,200 bp for HiFi or 350 bp for ONT can trigger denser probing at 180 or 50 bp intervals, respectively.

**Chaining and haplotype voting.** At seeding, the first supporting haplotype supplies the representative walk coordinate for Equation (2). The graph offset $\Delta p$ uses concatenated node-storage order. TagAlign sorts anchors on each strand by reference, graph and read coordinate. It considers up to 64 predecessors with $1 \le \Delta q \le 25{,}000$, $-500 \le \Delta r \le 120{,}000$, and $\delta_{ji} \le 60{,}000\text{ bp}$. In Equation (3), let $L = \min(\ell_i, 64)$. Graph multiplicities `1`, `2`, `3–4`, and `≥5` receive weights $2L$, $\lfloor 3L/2 \rfloor$, $L$, and $\max(\lfloor L/2 \rfloor, 8)$. The overlap discount is $\min(\max(0, \ell_j - \Delta q),\; \lfloor w_i/2 \rfloor)$. The shared-walk bonus is four. The gap penalty is $\min(\lfloor 0.008\,\delta \rfloor + 4\lceil \log_2(\delta + 1) \rceil,\; 3w_i)$ for $\delta > 0$ and `0` at $\delta = 0$. For $H \le 512$ haplotypes, voting scans $\lceil H/64 \rceil$ bitmask words per node. Universal nodes contribute `1` vote per walk, whereas nodes on $m < H$ haplotypes contribute $\max(\lfloor \text{scale}/m \rfloor, 8)$ with `scale = 128` for $H \le 128$ and `512` otherwise. TagAlign retains up to six ranked walks plus a GRCh38 fallback.

**Extension and projection.** TagAlign uses banded affine-gap alignment with Z-drop for read tails (match +2, mismatch −4, gap opening 6, extension 1). Between anchors it uses two affine gap costs, taking the lower cost for a given gap length. HiFi uses match and mismatch scores of +2 and −8 with gap opening and extension penalties of (12, 4) and (52, 2). ONT simplex uses +2 and −4 with penalties of (4, 2) and (24, 1). Each matrix is limited to 1.5 million cells. For large discrepancies, TagAlign can extend inward from both flanks. A projected alignment must consume at least one GRCh38 base and remain within chromosome bounds.

**Mapping quality.** Let the relative margin be the positive part of the difference between the leading and competing scores divided by the leading score. Identity is the fraction of matches among matches, mismatches and bases in indels shorter than 30 bp. A nonpositive leading score gives MAPQ 0, as does a chain without unique anchors when the runner-up exceeds 90% of its score. A margin of at least 0.85 and at least four unique anchors yield an initial MAPQ of 60 if identity reaches 0.96 for HiFi or 0.88 for ONT simplex. Other reads follow Equation (4). Additional caps account for clipping, unique-anchor support and competing alignments. The implementation is in [`src/extend.rs`](https://github.com/asulovar/tagalign/blob/v2.2.0-beta/src/extend.rs#L2161-L2206), [`src/wgs.rs`](https://github.com/asulovar/tagalign/blob/v2.2.0-beta/src/wgs.rs#L351-L360) and [`src/main.rs`](https://github.com/asulovar/tagalign/blob/v2.2.0-beta/src/main.rs#L1482-L1488).

### 5.2 Read selection and reference panels

We selected 30× HG002 (`NA24385`, Ashkenazi Jewish ancestry; son of the NIST GIAB Ashkenazi Jewish trio) HiFi reads from the NIST GIAB Sequel II 15–20 kb CCS dataset using `samtools view -F 2308 -s 42.60` on a GRCh38 `pbmm2` BAM. The filter excludes unmapped, secondary and supplementary records. The whole-genome dataset comprised 7,006,815 reads (99.43 Gbp). Restricting the same selection to primary alignments on chromosome 20 yielded 155,600 reads (2.20 Gbp). The chromosome 20 experiment therefore measures realignment of previously placed reads and cannot assess genome-wide chromosome assignment.

We used a 30× chromosome 20 subsample of HG002 ONT R10.4.1 SUP reads from EPI2ME GIAB 2025.01 (PAW70337, 5 kHz, SUP model v5.0.0). Sampling with seed 42 and a minimum length of 200 bp yielded 103,712 reads (1.933 Gbp, N50 29,343 bp, maximum 542,235 bp).

References comprised GRCh38 GIABv3, HPRC v1.1 and HPRC v2.1-eval [4–6]. The HPRC panels contain 88 haplotypes from 44 diploid donors and 456 haplotypes from 228 donors, respectively. The addition of GRCh38 and CHM13 brings the totals to 90 and 458. Graph audits found no walks from HG002, HG003, HG004, HG005 or NA19240 in either panel. HG002 reads informed parameter tuning.

### 5.3 Alignment and timing

We ran the chromosome 20 scaling and whole-genome benchmarks on Google Cloud `n2-highmem-32` instances in `us-central1` with 32 Intel Cascade Lake vCPUs and 251 GiB RAM. We measured elapsed time, CPU time and peak resident memory with `/usr/bin/time -v`. Table 3 gives chromosome 20 medians from three warm-cache runs except for ONT Giraffe, which used one timed pass per configuration with BAM output. The chromosome 20 HiFi timing runs wrote SAM to `/dev/null`. For whole-genome alignment, we timed each workflow once and report alignment separately from the time through sorting and indexing with samtools 1.19.2.

**TagAlign and minimap2.** We used `tagalign align` with `-x hifi` or `-x ont` on chromosome 20 and `tagalign align-wgs -x hifi --format sam --MD -t 32` for the whole genome. For minimap2 v2.31-r1302, we used `-ax map-hifi --MD -Y -t 32` on HiFi reads and tested `lr:hq` and `map-ont` on ONT reads. We disabled secondary alignments with `--secondary=no` on chromosome 20 and retained the minimap2 default for the whole genome.

**Giraffe.** We tested vg v1.79.0 with direct and haplotype-sampled graphs. The sampled workflow used KMC v3.2.4 with 29-mers and 32 threads, followed by `vg haplotypes` with GRCh38 as reference and `vg autoindex --workflow lr-giraffe`. KMC used `-m64` for the chromosome 20 HiFi and ONT runs and `-m128` for the whole-genome run. We used `vg giraffe -b hifi` for HiFi reads and `-b r10` for ONT, emitting GRCh38-projected SAM directly via `-o sam --ref-paths` (using Giraffe's built-in linear projection rather than a separate `vg surject` pass), normalizing the `GRCh38#0#chr20` contig prefix to `chr20`, and sorting and indexing with samtools 1.19.2. We report per-sample preparation separately from alignment and one-time index construction (Supplementary Table S3).

### 5.4 Variant calling and evaluation

**Small variants.** We applied DeepVariant 1.8.0 with `--model_type=PACBIO` to the GRCh38 HiFi alignments (whole genome and all eight chromosome 20 workflows) and `--model_type=ONT_R104` to eight of the nine chromosome 20 ONT workflows (omitting direct Giraffe at 90 haplotypes to stay within our cloud compute budget after completing both sampled panels and direct Giraffe at 458 haplotypes). We evaluated PASS calls against GIAB v4.2.1 [24] with `hap.py` v0.3.12 [26] using `--pass-only --no-decompose --no-leftshift --engine=vcfeval`. For each class we subtracted the `SegDups` counts from the benchmark totals (`TRUTH.TP` for recall and `QUERY.TP` for precision) before calculating recall, precision and F1 outside segmental duplications. Net excess errors equal the difference in false positives plus false negatives between workflows.

**Structural variants.** We used Sniffles2 v2.8.1 across all whole-genome, chromosome 20 HiFi (eight workflows) and chromosome 20 ONT (nine workflows) alignments and evaluated PASS calls with Truvari v5.5.0 [27]. We used `--passonly` for CMRG v1.00 [20] and `--pick ac --passonly --dup-to-ins -r 2000 -C 5000` for GIAB v5.0q [25]. Recall uses matched benchmark records and precision uses matched query calls. The counts can differ, so we report detection F1 separately from genotype concordance. We compared the workflows within each benchmark because the matching criteria differ.

**Discordant CMRG calls.** We grouped benchmark records by position and counted which workflow recovered more records at each discordant position. The two alleles at *LMF1* contributed one detection per workflow, making that position a tie. We applied a two-sided exact sign test to the six remaining positions. The analysis is exploratory. Two of the positions lie in *ABR*.

### 5.5 Structural checks and data availability

We audited 50,499 SAM records from 50,000 whole-genome reads with [`bench/audit_sam.py`](https://github.com/asulovar/tagalign/blob/main/bench/audit_sam.py) (`--require-md`). Of these, 49,973 records were mapped and 526 were unmapped. The audit found no violations of the ten structural checks on CIGAR strings, coordinates and alignment tags. These checks assess record consistency. They cannot establish that a read was placed at the correct locus.

The single-source benchmark manifest ([`benchmarks/v2.2.0_results_manifest.json`](https://github.com/asulovar/tagalign/blob/main/benchmarks/v2.2.0_results_manifest.json)) consolidates the whole-genome results, the chromosome 20 HiFi and ONT scaling sweeps, the chromosome 20 three-way variant benchmarks, the pangenome holdout audit and the earlier locus analyses, and is verified programmatically during PDF generation ([`scripts/build_manuscript_pdf.py`](https://github.com/asulovar/tagalign/blob/main/scripts/build_manuscript_pdf.py)). Reproducible figure generators, vector sources and ready-to-load IGV BAM slices for the `GRCh38 chr20:25,544,091` locus are archived in [`scripts/journal_figures/`](https://github.com/asulovar/tagalign/tree/main/scripts/journal_figures), [`docs/figures/`](https://github.com/asulovar/tagalign/tree/main/docs/figures) and [`benchmarks/bubble_locus/snp_evidence/`](https://github.com/asulovar/tagalign/tree/main/benchmarks/bubble_locus/snp_evidence).

---

## References

1. Wenger, A. M. et al. Accurate circular consensus long-read sequencing improves variant detection and assembly of a human genome. *Nature Biotechnology* **37**, 1155–1162 (2019). [doi:10.1038/s41587-019-0217-9](https://doi.org/10.1038/s41587-019-0217-9).
2. Logsdon, G. A., Vollger, M. R. & Eichler, E. E. Long-read human genome sequencing and its applications. *Nature Reviews Genetics* **21**, 597–614 (2020). [doi:10.1038/s41576-020-0236-x](https://doi.org/10.1038/s41576-020-0236-x).
3. Li, H. Minimap2: pairwise alignment for nucleotide sequences. *Bioinformatics* **34**, 3094–3100 (2018). [doi:10.1093/bioinformatics/bty191](https://doi.org/10.1093/bioinformatics/bty191).
4. Liao, W.-W. et al. A draft human pangenome reference. *Nature* **617**, 312–324 (2023). [doi:10.1038/s41586-023-05896-x](https://doi.org/10.1038/s41586-023-05896-x).
5. Hickey, G. et al. Pangenome graph construction from genome alignments with Minigraph-Cactus. *Nature Biotechnology* **42**, 663–673 (2024). [doi:10.1038/s41587-023-01793-w](https://doi.org/10.1038/s41587-023-01793-w).
6. Human Pangenome Reference Consortium. Minigraph-Cactus pangenome graphs and evaluation panels. [Release 1](https://github.com/human-pangenomics/hpp_pangenome_resources/blob/main/README-v1.md) and [Release 2](https://github.com/human-pangenomics/hpp_pangenome_resources/blob/main/README.md), including `hprc-v2.1-mc-grch38-eval`.
7. Sirén, J. et al. Pangenomics enables genotyping of known structural variants in 5202 diverse genomes. *Science* **374**, abg8871 (2021). [doi:10.1126/science.abg8871](https://doi.org/10.1126/science.abg8871).
8. Chang, X. et al. Rapid, accurate long- and short-read mapping to large pangenome graphs with vg Giraffe. *bioRxiv* (2025). [doi:10.1101/2025.09.29.678807](https://doi.org/10.1101/2025.09.29.678807).
9. Sirén, J. et al. Personalized pangenome references. *Nature Methods* **21**, 2017–2023 (2024). [doi:10.1038/s41592-024-02407-2](https://doi.org/10.1038/s41592-024-02407-2).
10. Gagie, T., Navarro, G. & Prezza, N. Fully functional suffix trees and optimal text searching in BWT-runs bounded space. *Journal of the ACM* **67**, 1–54 (2020). [doi:10.1145/3375890](https://doi.org/10.1145/3375890).
11. Boucher, C. et al. Prefix-free parsing for building big BWTs. *Algorithms for Molecular Biology* **14**, 13 (2019). [doi:10.1186/s13015-019-0148-5](https://doi.org/10.1186/s13015-019-0148-5).
12. Nishimoto, T. & Tabei, Y. Optimal-time queries on BWT-runs compressed indexes. *ICALP*, LIPIcs **198**, 101:1–101:15 (2021). [doi:10.4230/LIPIcs.ICALP.2021.101](https://doi.org/10.4230/LIPIcs.ICALP.2021.101).
13. Zakeri, M., Brown, N. K., Ahmed, O. Y., Gagie, T. & Langmead, B. Movi: a fast and cache-efficient full-text pangenome index. *iScience* **27**, 111464 (2024). [doi:10.1016/j.isci.2024.111464](https://doi.org/10.1016/j.isci.2024.111464).
14. Zakeri, M., Brown, N. K., Gagie, T. & Langmead, B. Movi 2: fast and space-efficient queries on pangenomes. *Bioinformatics* **42**, btag362 (2026). [doi:10.1093/bioinformatics/btag362](https://doi.org/10.1093/bioinformatics/btag362).
15. Eskandar, P., Paten, B. & Sirén, J. Lossless pangenome indexing using tag arrays. *Algorithms for Molecular Biology* **21**, 12 (2026). [doi:10.1186/s13015-026-00301-4](https://doi.org/10.1186/s13015-026-00301-4).
16. Li, H. BWT construction and search at the terabase scale (`ropebwt3`). *Bioinformatics* **40**, btae717 (2024). [doi:10.1093/bioinformatics/btae717](https://doi.org/10.1093/bioinformatics/btae717).
17. Chandra, G., Gibney, D. & Jain, C. Haplotype-aware sequence alignment to pangenome graphs. *Genome Research* **34**, 1265–1275 (2024). [doi:10.1101/gr.279143.124](https://doi.org/10.1101/gr.279143.124).
18. Poplin, R. et al. A universal SNP and small-indel variant caller using deep neural networks. *Nature Biotechnology* **36**, 983–987 (2018). [doi:10.1038/nbt.4235](https://doi.org/10.1038/nbt.4235).
19. Smolka, M. et al. Detection of mosaic and population-level structural variants with Sniffles2. *Nature Biotechnology* **42**, 1571–1580 (2024). [doi:10.1038/s41587-023-02024-y](https://doi.org/10.1038/s41587-023-02024-y).
20. Wagner, J. et al. Curated variation benchmarks for challenging medically relevant autosomal genes. *Nature Biotechnology* **40**, 672–680 (2022). [doi:10.1038/s41587-021-01158-1](https://doi.org/10.1038/s41587-021-01158-1).
21. The vg team. Release notes for [vg v1.75.0](https://github.com/vgteam/vg/releases/tag/v1.75.0) and [vg v1.79.0](https://github.com/vgteam/vg/releases/tag/v1.79.0).
22. Li, H. New strategies to improve minimap2 alignment accuracy. *Bioinformatics* **37**, 4572–4574 (2021). [doi:10.1093/bioinformatics/btab705](https://doi.org/10.1093/bioinformatics/btab705).
23. Gotoh, O. An improved algorithm for matching biological sequences. *Journal of Molecular Biology* **162**, 705–708 (1982). [doi:10.1016/0022-2836(82)90398-9](https://doi.org/10.1016/0022-2836%2882%2990398-9).
24. Wagner, J. et al. Benchmarking challenging small variants with linked and long reads. *Cell Genomics* **2**, 100128 (2022). [doi:10.1016/j.xgen.2022.100128](https://doi.org/10.1016/j.xgen.2022.100128).
25. NIST Genome in a Bottle Consortium. [HG002 GRCh38 benchmark resources](https://www.nist.gov/programs-projects/genome-bottle), v4.2.1 and v5.0q.
26. Krusche, P. et al. Best practices for benchmarking germline small-variant calls in human genomes. *Nature Biotechnology* **37**, 555–560 (2019). [doi:10.1038/s41587-019-0054-x](https://doi.org/10.1038/s41587-019-0054-x).
27. English, A. C. et al. Truvari: refined structural variant comparison preserves allelic diversity. *Genome Biology* **23**, 271 (2022). [doi:10.1186/s13059-022-02840-6](https://doi.org/10.1186/s13059-022-02840-6).

---

## Supplementary Information

### Supplementary Note S1. Building the whole-genome index

We built the 90-haplotype HPRC v1.1 index on an `n2-highmem-32` instance using six concurrent workers for the 24 chromosome shards. The GRCh38 decoy shard took 5.3 s to build and occupied 0.11 GiB on disk, with a peak resident size of 0.21 GiB during construction. Building the 2.00 GiB minimizer router took 3 min 01 s and 12.18 GiB peak resident memory. The full build took 120.7 min (7,241.1 s) and 7.45 CPU-hours.

Chromosome 1 had the highest single-shard peak memory use (20.66 GiB). The sum of the six largest individual peaks was 103.71 GiB, an upper bound on the combined resident memory of six shard builders. Across all 25 shards, 2,671,940,789 Move-TAG rows represent 253.87 Gbp of haplotype sequence, or 95.01 bases per final row. Row splitting makes this quantity distinct from mean BWT run length.

![Supplementary Figure S1: 25-shard WGS build sizes, times, and RAM](figures/figS1_wgs_25shards.png)

**Supplementary Figure S1. Index size and construction cost by chromosome.** **a**, The 25 shards occupy 85.46 GiB in total, excluding the 2.00 GiB router. **b**, Elapsed build time for each shard. Chromosome 2 took the longest (37.7 min). The decoy shard took 5.3 s. **c**, Peak resident memory per shard. The six-worker bound in Note S1 is calculated from the individual peaks.

### Supplementary Note S2. Whole-genome Giraffe preparation and alignment

Haplotype sampling for the 30× HG002 HiFi genome used vg v1.79.0 on HPRC v2.1-eval with 32 threads. KMC took 11 min 37.9 s (119.31 GiB peak RSS), `vg haplotypes --preset hifi` took 19 min 04.4 s (56.54 GiB) and `vg autoindex --workflow lr-giraffe` took 17 min 48.9 s (146.14 GiB). Preparation took 48 min 31 s in total and produced a 16.41 GiB sampled index.

After approximately 30 min, `vg giraffe` aborted with `zipcodes don't have chain offsets for roots. Do your zipcode, minimizer, and graph files match?` (signal 6, exit status 139); a watchdog also logged a 1,119 s stall on `m64015_190920_185703/96405897/ccs`. In each run, `.gbz`, `.dist`, `.min`, and `.zipcodes` files were generated together by `vg autoindex` and passed a 1,000-read smoke test before WGS alignment. We reproduced the exception on individual reads (`m64012_190920_173625/6030483/ccs`, `m64012_190921_234837/39453651/ccs`, `m64012_190921_234837/83428804/ccs`) in vg v1.79.0 and v1.78.0 across sampled `hprc-v2.1-mc-grch38-eval`, `hprc-v2.1-mc-grch38-eval.d46`, and sampled `hprc-v1.1-mc-grch38`. All four chr20 Giraffe runs completed, whereas WGS Giraffe did not; we cannot rule out an upstream bug or configuration edge case and report only completed WGS preparation.

### Supplementary Note S3. Read placement in a simulated MHC holdout experiment

In an [earlier experiment](https://github.com/asulovar/tagalign/blob/v2.2.0-beta/benchmarks/v2.2.0_results_manifest.json), we removed both HG002 paths from a 4.8 Mb HPRC MHC graph, leaving eight haplotypes. We simulated 6,669 HiFi reads (99.94 Mbp, mean length 15 kb, nominal error rate 0.2%) from the two held-out paths. We knew the source intervals on those paths and estimated their GRCh38 endpoints by interpolating between shared graph nodes. We ran TagAlign v1.0.0, vg Giraffe v1.79.0 and minimap2 v2.26-r1175 with two threads each.

The [placement evaluator](https://github.com/asulovar/tagalign/blob/v2.2.0-beta/bench/eval_alignments.py#L130-L186) divides the intersection of the aligned and expected GRCh38 intervals by the length of the longer interval. Strict placement required the correct strand, at least 80% overlap and at least one corresponding endpoint within 50 bp. The relaxed criterion required the correct strand, at least 50% overlap and at least one corresponding endpoint within 250 bp. Both criteria counted unmapped reads as failures. In the order above, 103, 177 and 229 reads failed the strict criterion and 63, 146 and 179 failed the relaxed criterion.

We separately examined reads assigned MAPQ ≥60. Within this subset, we counted the wrong strand or overlap below 50% as an error, with no endpoint requirement. Error rates were 0.52% for TagAlign, 1.43% for Giraffe and 1.88% for minimap2. The aligners assigned different sets of reads to this subset. The experiment concerns one locus and an earlier TagAlign version, so genome-wide MAPQ calibration in `v2.2.0-beta` remains untested.

![Supplementary Figure S3: Held-out MHC simulated read placement and MAPQ 60 errors](figures/figS3_mhc_loo_simulation.png)

**Supplementary Figure S3. Simulated read placement in the MHC.** **a**, Fractions of all 6,669 reads that failed the strict and relaxed placement criteria in Note S3. Filled symbols denote strict criteria and open symbols denote relaxed criteria. **b**, Wrong-strand or low-overlap alignments among reads assigned MAPQ ≥60. The denominators are specific to each aligner. The two panels use different definitions of error.

### Supplementary Table S1. Whole-genome small-variant accuracy by GIAB v4.2.1 stratum

DeepVariant 1.8.0 with the `PACBIO` model, 30× HG002 HiFi. Percentages are F1 followed by recall and precision in parentheses. Counts are false negatives and false positives. Strata can overlap.

| Type | GIAB stratum | Truth | TagAlign F1 (R / P) | FN / FP | minimap2 F1 (R / P) | FN / FP |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: |
| SNP | All | 3,365,127 | 99.6597 (99.8600 / 99.4602) | 4,712 / 18,258 | 99.9272 (99.9226 / 99.9318) | 2,604 / 2,298 |
| SNP | `Easy_NotInDifficult` | 2,752,090 | 99.9881 (99.9811 / 99.9951) | 519 / 135 | 99.9922 (99.9899 / 99.9944) | 278 / 154 |
| SNP | `AllDifficult` | 613,037 | 98.2080 (99.3160 / 97.1244) | 4,193 / 18,124 | 99.6362 (99.6206 / 99.6519) | 2,326 / 2,145 |
| SNP | `AllTandemRepeats` | 85,846 | 99.5144 (99.8625 / 99.1687) | 118 / 732 | 99.8507 (99.9220 / 99.7795) | 67 / 193 |
| SNP | `Homopolymers_ge7bp` | 99,852 | 99.5588 (99.6295 / 99.4883) | 370 / 519 | 99.6628 (99.6485 / 99.6771) | 351 / 327 |
| SNP | `LowMapAndSegDups` | 259,259 | 95.9979 (98.5705 / 93.5561) | 3,706 / 17,622 | 99.3196 (99.2698 / 99.3695) | 1,893 / 1,635 |
| SNP | `SegDups` | 121,100 | 91.7558 (97.0380 / 87.0189) | 3,587 / 17,559 | 98.5848 (98.4616 / 98.7082) | 1,863 / 1,563 |
| INDEL | All | 525,469 | 99.0228 (98.9807 / 99.0648) | 5,356 / 4,890 | 99.1572 (99.0405 / 99.2742) | 5,042 / 3,790 |
| INDEL | `Easy_NotInDifficult` | 157,827 | 99.9239 (99.8821 / 99.9657) | 186 / 54 | 99.9299 (99.8910 / 99.9689) | 172 / 49 |
| INDEL | `AllDifficult` | 367,853 | 98.6336 (98.5905 / 98.6769) | 5,185 / 4,837 | 98.8228 (98.6718 / 98.9744) | 4,886 / 3,742 |
| INDEL | `AllTandemRepeats` | 109,630 | 99.3400 (99.2648 / 99.4153) | 806 / 633 | 99.4058 (99.3049 / 99.5068) | 762 / 534 |
| INDEL | `Homopolymers_ge7bp` | 229,970 | 98.3921 (98.2389 / 98.5457) | 4,050 / 3,326 | 98.4657 (98.2933 / 98.6388) | 3,925 / 3,112 |
| INDEL | `LowMapAndSegDups` | 17,528 | 95.4811 (97.5981 / 93.4540) | 421 / 1,183 | 99.0433 (98.8076 / 99.2800) | 209 / 124 |
| INDEL | `SegDups` | 10,833 | 93.0441 (96.4645 / 89.8580) | 383 / 1,164 | 98.6508 (98.3661 / 98.9371) | 177 / 113 |

### Supplementary Table S2. Discordant structural variant detections in CMRG v1.00

Each row is a benchmark insertion detected by Sniffles2 using only the indicated workflow. Genotype refers to the phased benchmark allele. These are comparisons of detection, independent of genotype agreement.

| Gene | GRCh38 position | Length (bp) | Truth genotype | Detected only with |
| :--- | :--- | ---: | :---: | :--- |
| *SLC6A3* | `chr5:1,414,399` | 1,331 | 1\|0 | TagAlign |
| *GTF2IRD2* | `chr7:74,839,100` | 1,205 | 1\|1 | TagAlign |
| *HNF1A* | `chr12:120,987,987` | 126 | 0\|1 | minimap2 |
| *LMF1* | `chr16:914,617` | 2,285 | 0\|1 | TagAlign |
| *LMF1* | `chr16:914,617` | 2,289 | 1\|0 | minimap2 |
| *ABR* | `chr17:1,035,495` | 2,104 | 1\|0 | TagAlign |
| *ABR* | `chr17:1,112,985` | 61 | 0\|1 | TagAlign |
| *EEF1A2* | `chr20:63,492,159` | 1,321 | 0\|1 | TagAlign |

*Of 216 truth records, 192 were detected by both workflows and 16 by neither. Each workflow recovered one allele at the shared LMF1 position. Excluding this tie left six discordant positions, five favoring TagAlign and one favoring minimap2 (two-sided exact sign test, P = 0.21875). The comparison is exploratory and includes two positions in ABR.*

### Supplementary Table S3. Chromosome 20 timing, memory and index construction

#### S3a. Per-sample measurements

Wall times are in seconds. Estimated total time adds a single measurement of sample preparation to the alignment wall time. CPU time and peak RSS apply to alignment alone. Values exclude the one-time build.

| Reads | Workflow | Panel | Prep (s) | Align (s) | Total (s) | CPU (s) | RSS (GiB) |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| HiFi | TagAlign | 1 | 0.0 | 21.4 | 21.4 | 644.9 | 1.32 |
| HiFi | minimap2 | 1 | 0.0 | 186.0 | 186.0 | 5,618.0 | 15.52 |
| HiFi | TagAlign | 90 | 0.0 | 23.7 | 23.7 | 708.4 | 2.45 |
| HiFi | Giraffe, sampled | 90 | 265.6 | 243.8 | 509.4 | 7,604.2 | 32.21 |
| HiFi | Giraffe, direct | 90 | 0.0 | 382.2 | 382.2 | 11,917.1 | 42.24 |
| HiFi | TagAlign | 458 | 0.0 | 26.3 | 26.3 | 792.5 | 8.31 |
| HiFi | Giraffe, sampled | 458 | 608.7 | 260.2 | 868.9 | 8,079.3 | 30.54 |
| HiFi | Giraffe, direct | 458 | 0.0 | 640.1 | 640.1 | 19,454.3 | 54.89 |
| ONT | TagAlign | 1 | 0.0 | 28.1 | 28.1 | 667.5 | 1.68 |
| ONT | minimap2, `lr:hq` | 1 | 0.0 | 169.9 | 169.9 | 5,111.7 | 15.56 |
| ONT | minimap2, `map-ont` | 1 | 0.0 | 242.2 | 242.2 | 7,387.0 | 15.36 |
| ONT | TagAlign | 90 | 0.0 | 34.5 | 34.5 | 942.8 | 2.72 |
| ONT | Giraffe, sampled | 90 | 122.7 | 282.0 | 404.7 | 8,813.8 | 36.09 |
| ONT | Giraffe, direct | 90 | 0.0 | 440.8 | 440.8 | 13,556.2 | 48.84 |
| ONT | TagAlign | 458 | 0.0 | 37.8 | 37.8 | 1,053.6 | 5.94 |
| ONT | Giraffe, sampled | 458 | 250.7 | 289.5 | 540.2 | 9,025.8 | 39.03 |
| ONT | Giraffe, direct | 458 | 0.0 | 757.1 | 757.1 | 21,988.9 | 64.17 |

*HiFi and ONT refer to 155,600 PacBio HiFi reads and 103,712 ONT R10.4.1 SUP reads (N50 29.3 kb, max 542.2 kb). Graph audits confirmed absence of HG002, HG003, HG004, HG005 and NA19240 in both pangenome panels. Timings are medians of three warm-cache runs except ONT Giraffe runs, which had one timed pass with BAM output per configuration. At 458 haplotypes, HiFi sampled Giraffe preparation comprised KMC (56.55 s), haplotype sampling (477.36 s), and autoindex (74.80 s). Alignment-only and preparation-inclusive ratios versus TagAlign were 9.9× and 33.1× on HiFi and 7.7× and 14.3× on ONT (20.0× versus direct ONT Giraffe; ONT ratios compare single-pass BAM-writing Giraffe against median SAM-to-`/dev/null` TagAlign).*

#### S3b. Once per source panel

| Workflow | Panel | Build time | Index size (GiB) |
| :--- | ---: | ---: | ---: |
| TagAlign | 1 | 1.2 min | 0.75 |
| minimap2 | 1 | 4.1 s | 0.12 |
| TagAlign | 90 | 8.1 min | 1.90 |
| Giraffe, sampled | 90 | 9.3 min | — |
| Giraffe, direct | 90 | 5.2 min | 0.42 |
| TagAlign | 458 | 43.3 min | 8.10 |
| Giraffe, sampled | 458 | 46.7 min | — |
| Giraffe, direct | 458 | 25.6 min | 1.20 |

*TagAlign and Giraffe reused their base indexes across chemistries. The sampled Giraffe times cover construction of the sampling index. We omit its storage footprint because the recorded file set includes per-sample files and omits the source GBZ. The minimap2 entry describes its HiFi index. ONT required preset-specific minimap2 indexes (each built in under 5 s). Direct Giraffe exited with status 1 on the single-haplotype GRCh38 GFA.*

### Supplementary Table S4. Chromosome 20 HiFi and ONT error counts and Sniffles2 insertion lengths

Counts refer to 1,510 segmental-duplication SNPs, 11,256 indels and 802 SVs. SNP and indel columns give false negatives followed by false positives. For SVs evaluated with Truvari (`--pick ac`), recall uses matched truth records (`TP / FN`, summing to 802) and precision uses matched query calls (`TP / total`, with false-positive calls `FP = total - TP` in parentheses). The final column gives the Sniffles2 insertion length (and genotype for ONT) at `GRCh38 chr20:25,544,091` in the full chromosome run.

#### S4a. PacBio HiFi (30×, DeepVariant 1.8.0 `PACBIO` and Sniffles2 v2.8.1)

| Workflow | Panel | SD SNP FN / FP | Indel FN / FP | SV truth TP / FN | SV query TP / total (FP) | Insertion (bp) |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| minimap2 | 1 | 26 / 0 | 96 / 97 | 636 / 166 | 576 / 607 (31) | +8,511 (1/1) |
| TagAlign | 1 | 40 / 2 | 95 / 89 | 624 / 178 | 557 / 595 (38) | +8,371 (1/1) |
| TagAlign | 90 | 83 / 112 | 125 / 108 | 639 / 163 | 567 / 626 (59) | +8,371 (1/1) |
| TagAlign | 458 | 65 / 109 | 125 / 105 | 630 / 172 | 559 / 611 (52) | +8,371 (1/1) |
| Giraffe, sampled | 90 | 0 / 0 | 348 / 434 | 630 / 172 | 552 / 666 (114) | No call |
| Giraffe, sampled | 458 | 2 / 16 | 277 / 369 | 619 / 183 | 541 / 654 (113) | No call |
| Giraffe, direct | 90 | 26 / 20 | 268 / 314 | 616 / 186 | 536 / 682 (146) | No call |
| Giraffe, direct | 458 | 30 / 22 | 236 / 299 | 609 / 193 | 533 / 712 (179) | No call |

*Of the ten chromosome 20 CMRG benchmark SVs on HiFi, TagAlign recovered eight with GRCh38 and eight with 90 haplotypes (both 0 FP, F1 88.89%), and seven with 458 haplotypes (0 FP, F1 82.35%). The minimap2 workflow recovered seven with two false positives (F1 73.68%). Giraffe F1 ranged from 66.67% to 90.00% across its four configurations.*

#### S4b. Oxford Nanopore R10.4.1 SUP (30×, DeepVariant 1.8.0 `ONT_R104` and Sniffles2 v2.8.1)

| Workflow | Panel | SD SNP FN / FP | Indel FN / FP | SV truth TP / FN | SV query TP / total (FP) | Insertion (bp) |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| minimap2, `lr:hq` | 1 | 22 / 30 | 1,953 / 1,060 | 663 / 139 | 588 / 630 (42) | +8,354 (0/1) |
| minimap2, `map-ont` | 1 | 20 / 31 | 1,949 / 1,062 | 656 / 146 | 583 / 627 (44) | +8,343 (0/1) |
| TagAlign | 1 | 30 / 31 | 1,955 / 1,043 | 675 / 127 | 595 / 644 (49) | +8,377 (0/1) |
| TagAlign | 90 | 103 / 181 | 1,996 / 1,062 | 661 / 141 | 581 / 650 (69) | +8,366 (1/1) |
| TagAlign | 458 | 85 / 194 | 2,029 / 1,050 | 646 / 156 | 569 / 640 (71) | +8,368 (1/1) |
| Giraffe, sampled | 90 | 8 / 39 | 2,293 / 1,477 | 644 / 158 | 557 / 670 (113) | +8,236 (1/1) |
| Giraffe, sampled | 458 | 2 / 32 | 2,209 / 1,352 | 648 / 154 | 557 / 683 (126) | +8,236 (1/1) |
| Giraffe, direct | 90 | — | — | 636 / 166 | 547 / 697 (150) | +8,236 (1/1) |
| Giraffe, direct | 458 | 70 / 110 | 2,213 / 1,310 | 636 / 166 | 547 / 742 (195) | +8,236 (1/1) |

*DeepVariant was not run on direct Giraffe at 90 haplotypes (`—`). Of the ten chromosome 20 CMRG benchmark SVs on ONT, TagAlign recovered eight with GRCh38 and eight with 90 haplotypes (both 0 FP, F1 88.89%) and seven with 458 haplotypes (0 FP, F1 82.35%). The minimap2 workflows recovered seven (`lr:hq`, 1 FP, F1 77.78%; `map-ont`, 0 FP, F1 82.35%). Giraffe F1 ranged from 77.78% (7/10, 1 FP) to 90.00% (9/10, 1 FP on sampled 458 haplotypes).*

### Supplementary Table S5. Whole-genome insertion and deletion accuracy by length

The two F1 columns show percentages with recall and precision in parentheses. Differences are TagAlign minus minimap2. F1 differences are in percentage points and use values before rounding.

| GIAB stratum | Type and length | Truth | TagAlign F1 (R / P) | minimap2 F1 (R / P) | ΔF1 | ΔTP / ΔFP |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: |
| `Easy_NotInDifficult` | INS 1–5 bp | 69,994 | 99.943% (99.93 / 99.96) | 99.954% (99.95 / 99.96) | −0.011 | −12 / +4 |
| `Easy_NotInDifficult` | INS 6–15 bp | 6,602 | 99.901% (99.85 / 99.95) | 99.894% (99.83 / 99.95) | +0.008 | +1 / 0 |
| `Easy_NotInDifficult` | INS 16+ bp | 2,141 | 99.860% (99.81 / 99.91) | 99.907% (99.91 / 99.91) | −0.047 | −2 / 0 |
| `Easy_NotInDifficult` | DEL 1–5 bp | 70,736 | 99.930% (99.88 / 99.98) | 99.930% (99.88 / 99.98) | 0.000 | −3 / −3 |
| `Easy_NotInDifficult` | DEL 6–15 bp | 6,730 | 99.754% (99.60 / 99.91) | 99.754% (99.55 / 99.96) | 0.000 | +3 / +3 |
| `Easy_NotInDifficult` | DEL 16+ bp | 1,652 | 99.727% (99.52 / 99.94) | 99.788% (99.58 / 100.00) | −0.061 | −1 / +1 |
| Tandem repeats | INS 1–5 bp | 42,243 | 99.337% (99.23 / 99.45) | 99.427% (99.29 / 99.57) | −0.090 | −25 / +50 |
| Tandem repeats | INS 6–15 bp | 14,680 | 99.163% (99.02 / 99.31) | 99.193% (99.03 / 99.35) | −0.031 | −2 / +7 |
| Tandem repeats | INS 16+ bp | 2,910 | 99.175% (99.07 / 99.28) | 99.346% (99.14 / 99.55) | −0.171 | −2 / +8 |
| Tandem repeats | DEL 1–5 bp | 42,138 | 99.350% (99.20 / 99.50) | 99.398% (99.23 / 99.57) | −0.048 | −13 / +27 |
| Tandem repeats | DEL 6–15 bp | 16,304 | 99.265% (99.20 / 99.33) | 99.311% (99.23 / 99.39) | −0.046 | −4 / +11 |
| Tandem repeats | DEL 16+ bp | 4,421 | 99.503% (99.57 / 99.44) | 99.537% (99.57 / 99.50) | −0.034 | 0 / +3 |

*PASS calls were evaluated with `hap.py` v0.3.12. A multiallelic record can contribute to several length bins but is counted once in the aggregate stratum; tandem-repeat bins therefore sum to 122,696 compared with 109,630 in the aggregate. `Easy_NotInDifficult` and the complement of `SegDups` are distinct strata (see also Supplementary Figure S2).*

![Supplementary Figure S2: 6-bin INDEL ΔF1 and symmetric two-sided SNP/INDEL discordance](figures/figS2_indel_bins_and_symmetric_discordance.png)

**Supplementary Figure S2. Indel accuracy by length and discordant small-variant calls.** **a**, F1 with TagAlign minus F1 with minimap2, in percentage points, for six insertion and deletion size classes in easy regions (`Easy_NotInDifficult`), tandem repeats and the full GIAB benchmark. **b,c**, SNPs (**b**) and indels (**c**) detected by only one workflow and false positives unique to each workflow. Paired truth comparisons exclude 48 SNPs and 202 indels that were unassessed or represented differently, leaving 3,365,079 SNPs and 525,267 indels. The 17,201 TagAlign-only and 1,241 minimap2-only false-positive SNPs yield a net difference of 15,960 across all regions. The 15,996 additional false positives in segmental duplications were partly offset by 36 fewer elsewhere.

### Supplementary Table S6. Whole-genome SV detection and genotype concordance

Sniffles2 v2.8.1 and Truvari v5.5.0. Precision and recall use query and truth matches, respectively. Genotype concordance (GT) is conditional on matched calls. The GIAB v5.0q and CMRG v1.00 benchmarks use distinct matching settings.

| Benchmark | Workflow | Truth TP / total | Query TP / total | FP | Recall (%) | Precision (%) | F1 (%) | GT (%) |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| CMRG v1.00 | TagAlign | 198 / 216 | 198 / 203 | 5 | 91.67 | 97.54 | 94.51 | 91.41 |
| CMRG v1.00 | minimap2 | 194 / 216 | 194 / 206 | 12 | 89.81 | 94.17 | 91.94 | 92.27 |
| GIAB v5.0q | TagAlign | 21,796 / 28,123 | 19,641 / 21,482 | 1,841 | 77.50 | 91.43 | 83.89 | 82.38 |
| GIAB v5.0q | minimap2 | 22,126 / 28,123 | 20,123 / 21,586 | 1,463 | 78.68 | 93.22 | 85.33 | 83.63 |

![Supplementary Figure S4. Base-level sequence context of the 8.4 kb chromosome 20 structural allele and 15 flank-spanning HiFi molecules.](figures/figS4_locus_401bp_alignment.png)

**Supplementary Figure S4. Base-level haplotype sequence across `GRCh38 chr20:25,543,800–25,544,200`.** Full 401-bp sequence view comparing GRCh38, the reconstructed phased GIAB v5.0q HG002 haplotypes (H1 and H2) and the 15 flank-spanning HiFi molecules from Figure 5 (rows numbered as in Figure 4b; gold highlights Read 1, `m64011_190830_220126/66650256/ccs`). Reads are realigned directly to the phased GIAB truth haplotypes between the two unique 20-bp flanks (`GRCh38 chr20:25,543,820–25,543,839` and `25,544,161–25,544,180`) with both SNPs masked to establish ground-truth haplotype identity and base coordinates prior to GRCh38 projection. The H1 haplotype carries the `+1,814 bp` insertion at `GRCh38 chr20:25,543,911`, the `G>T` SNP at `25,543,935`, the `−134 bp` deletion (`25,543,956–25,544,089`) and the `+6,695 bp` insertion at `25,544,091`; H2 carries the `G>A` SNP at `25,543,861` and matches GRCh38 across the structural interval. Purple `I` symbols mark the two large insertions and horizontal black bars mark deletions. Allele sequence ends show 15 bp at each boundary.
