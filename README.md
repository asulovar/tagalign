<img src="docs/assets/tagalign-banner.svg" alt="TagAlign — a long-read pangenome aligner" width="100%">

**Align long reads to a pangenome. Keep GRCh38 coordinates.**

Build a pangenome index once and reuse it across samples. TagAlign uses CPUs to align PacBio HiFi and Oxford Nanopore reads to individual haplotype paths. It writes SAM or PAF. Pipe SAM to `samtools` for a sorted BAM.

[Try the example](#try-the-example) · [Run a whole genome](docs/usage.md) · [Compare aligners](docs/benchmarks.md) · [Read the paper](docs/TagAlign_v2.2.0-beta_WhitePaper.pdf)

> **v2.2.0-beta** · On 30× HG002 HiFi reads, TagAlign produced a sorted, indexed BAM in **70 minutes** with 90 haplotypes. Minimap2 took **141 minutes** on GRCh38. TagAlign used about three times the peak RAM and had lower SNP precision in segmental duplications. [Compare the runs](docs/benchmarks.md#whole-genome-hifi).

## Try the example

The repository includes a [miniature pangenome and 13 reads](testdata). You need Rust 1.85 or newer to build, and Python 3.10 or newer for the optional audit step.

```bash
git clone https://github.com/asulovar/tagalign.git
cd tagalign
cargo build --release --locked
./target/release/tagalign selftest
```

`selftest` indexes a built-in miniature pangenome, aligns 13 reads and prints `PASS`. It needs no input files.

To put `tagalign` on your `PATH`, run `cargo install --path . --locked`. Each command documents its own options, for example `tagalign align --help`.

Reads can be FASTQ, FASTA or BAM, gzipped or not, from a file or standard input. `align` accepts a single-chromosome `.tidx` index or a whole-genome `.wgs` index, and uses every available core unless you pass `-t`.

Build the four-haplotype index, align the reads and check the SAM records against the miniature reference.

```bash
bin=./target/release/tagalign
work=$(mktemp -d)

"$bin" index --gfa testdata/mini_pangenome.gfa \
  --ref-prefix REF --out "$work/mini.tidx"

"$bin" align --index "$work/mini.tidx" --reads testdata/mini_reads.fastq.gz \
  -x hifi -t 2 --format sam --MD > "$work/mini.sam"

python3 bench/audit_sam.py --sam "$work/mini.sam" \
  --ref testdata/mini_ref.fa --require-md
```

**Expect 12 mapped reads, one unmapped random control and zero errors across all ten checks.**

**Find the insertion.** In the example below, the orange path carries 120 extra bases between positions 11,221 and 11,222 of the miniature reference. Look for `120I` in the CIGAR string.

```bash
grep '^read_09_hap2_fwd' "$work/mini.sam" | cut -f1,3,4,6
```

<img src="docs/assets/mini-bubble.svg" alt="The 120 bp insertion in read_09_hap2_fwd lies between chrMini positions 11,221 and 11,222. Only the two ends of the inserted sequence are shown." width="100%">

[Build an HPRC index and write a sorted BAM →](docs/usage.md)

## What happens as the panel grows?

On chromosome 20, expanding the reference from **1 to 458 haplotypes** added **4.9 seconds** for HiFi reads and **9.7 seconds** for ONT reads. No sample-specific indexing was required.

<img src="docs/assets/chr20-scaling.svg" alt="Median TagAlign alignment times for 1, 90 and 458 haplotypes. HiFi took 21.4, 23.7 and 26.3 seconds. ONT took 28.1, 34.5 and 37.8 seconds." width="100%">

*30× HG002 chromosome 20, 32 vCPUs. Each point is the median of three warm-cache runs. HG002 was absent from both HPRC panels.*

TagAlign finds exact matches in a compressed Move-TAG index, chains them along candidate haplotypes and aligns each read to a selected path. Only then does it project the alignment onto GRCh38.

## Where accuracy changes

With the same unmodified GRCh38 callers (DeepVariant 1.8.0 and Sniffles2 v2.8.1), performance across **TagAlign**, **minimap2** and **vg Giraffe** depends on region and variant class.

### Three-way comparison on 30× chromosome 20 (458 haplotypes vs. GRCh38)

| Chr20 30× benchmark (32 vCPUs) | TagAlign (458 haps) | minimap2 (GRCh38) | vg Giraffe sampled (458 haps) | vg Giraffe direct (458 haps) |
| :--- | ---: | ---: | ---: | ---: |
| **HiFi** · Align time (+ prep) | **26.3 s** (0 s) | 186.0 s (0 s) | 260.2 s (+608.7 s) | 640.1 s (0 s) |
| **HiFi** · Peak RAM | **8.3 GiB** | 15.5 GiB | 30.5 GiB | 54.9 GiB |
| **HiFi** · SNPs outside SDs (F1) | 99.913% | **99.966%** | 99.952% | 99.908% |
| **HiFi** · SNPs inside SDs (F1) | 94.33% | 99.13% | **99.41%** | 98.28% |
| **HiFi** · Indels (F1) | 98.98% | **99.14%** | 97.16% | 97.63% |
| **HiFi** · Structural variants (F1) | 84.53% | **86.40%** | 79.86% | 75.39% |
| **ONT R10.4.1** · Align time (+ prep) | **37.8 s** (0 s) | 169.9 s (0 s) | 289.5 s (+250.7 s) | 757.1 s (0 s) |
| **ONT R10.4.1** · Peak RAM | **5.9 GiB** | 15.6 GiB | 39.0 GiB | 64.2 GiB |
| **ONT R10.4.1** · SNPs outside SDs (F1) | 99.816% | **99.948%** | 99.905% | 99.792% |
| **ONT R10.4.1** · SNPs inside SDs (F1) | 91.12% | 98.29% | **98.89%** | 94.13% |
| **ONT R10.4.1** · Indels (F1) | 85.69% | **86.06%** | 83.59% | 83.70% |
| **ONT R10.4.1** · Structural variants (F1) | 84.52% | **87.68%** | 81.17% | 76.41% |

*All pangenome runs used HPRC v2.1-eval (458 haplotypes, HG002 excluded); minimap2 ONT row shows `lr:hq`. Giraffe was evaluated with unmodified GRCh38 callers rather than a Giraffe-specific DeepVariant model or `vg call`. See [all 1-, 90- and 458-haplotype rows](docs/benchmarks.md#chromosome-20).*

### Whole-genome 30× HG002 HiFi (90 haplotypes vs. GRCh38)

| Whole-genome benchmark · F1 | TagAlign (90 haps) | minimap2 (GRCh38) | vg Giraffe\* |
| :--- | ---: | ---: | ---: |
| Time to sorted, indexed BAM | **70 min 09 s** | 141 min 14 s | —\* |
| SNPs outside segmental duplications | 99.972% | **99.977%** | —\* |
| SNPs inside segmental duplications | 91.76% | **98.58%** | —\* |
| Structural variants in CMRG | **94.51%** | 91.94% | —\* |
| Structural variants genome-wide | 83.89% | **85.33%** | —\* |

*\*Whole-genome vg Giraffe v1.79.0 completed 48.5 min of sample preparation (146.1 GiB peak RAM) but aborted during alignment on a graph-distance error across three locally indexed graphs; full three-way accuracy comparisons are reported on chromosome 20 above. The challenging medically relevant genes (CMRG) benchmark contains 216 structural variants and is exploratory. HG002 reads informed parameter tuning. Whole-genome minimap2 retained secondary alignments, while TagAlign emitted none.*

[Full 3-way tables (1, 90 and 458 haplotypes)](docs/benchmarks.md#chromosome-20) · [Check the underlying results](benchmarks/v2.2.0_results_manifest.json)

## Inspect one locus in IGV

At an 8.4 kb insertion on chromosome 20 (`GRCh38 chr20:25,544,091`), an earlier version of TagAlign (v1.0.0) displayed the expected T at a phased SNP. That T came from a different position **1,804 bases away on the same read**. [Trace the two bases across TagAlign, minimap2 and vg Giraffe](benchmarks/bubble_locus/snp_evidence).

[Methods](docs/manuscript.md) · [Changes](CHANGELOG.md) · [CI](.github/workflows/ci.yml) · [MIT license](LICENSE)
