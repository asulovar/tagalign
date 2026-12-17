<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/assets/tagalign-banner-dark.svg">
  <img src="docs/assets/tagalign-banner-light.svg" alt="TagAlign — a long-read pangenome aligner" width="100%">
</picture>

**Align long reads to a pangenome. Keep GRCh38 coordinates.**

Build a pangenome index once and reuse it across samples. TagAlign uses CPUs to align PacBio HiFi and Oxford Nanopore reads to individual haplotype paths. It writes SAM or PAF. Pipe SAM to `samtools` for a sorted BAM.

[Try the example](#try-the-example) · [Run a whole genome](docs/usage.md) · [Compare aligners](docs/benchmarks.md) · [Read the paper](docs/TagAlign_v2.2.0-beta_WhitePaper.pdf)

> **v2.2.0-beta** · On 30× HG002 HiFi reads, TagAlign produced a sorted, indexed BAM in **70 minutes** with 90 haplotypes. Minimap2 took **141 minutes** on GRCh38. TagAlign used about three times the peak RAM and had lower SNP precision in segmental duplications. [Compare the runs](docs/benchmarks.md#whole-genome-hifi).

## Try the example

The repository includes a [miniature pangenome and 13 reads](testdata). You need Rust 1.85 or newer, Python 3.10 or newer, and gzip, bgzip or pigz.

```bash
git clone https://github.com/asulovar/tagalign.git
cd tagalign
cargo build --release --locked
```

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

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/assets/mini-bubble-dark.svg">
  <img src="docs/assets/mini-bubble-light.svg" alt="The 120 bp insertion in read_09_hap2_fwd lies between chrMini positions 11,221 and 11,222. Only the two ends of the inserted sequence are shown." width="100%">
</picture>

[Build an HPRC index and write a sorted BAM →](docs/usage.md)

## What happens as the panel grows?

On chromosome 20, expanding the reference from **1 to 458 haplotypes** added **4.9 seconds** for HiFi reads and **9.7 seconds** for ONT reads. No sample-specific indexing was required.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/assets/chr20-scaling-dark.svg">
  <img src="docs/assets/chr20-scaling-light.svg" alt="Median TagAlign alignment times for 1, 90 and 458 haplotypes. HiFi took 21.4, 23.7 and 26.3 seconds. ONT took 28.1, 34.5 and 37.8 seconds." width="100%">
</picture>

*30× HG002 chromosome 20, 32 vCPUs. Each point is the median of three warm-cache runs. HG002 was absent from both HPRC panels.*

TagAlign finds exact matches in a compressed Move-TAG index, chains them along candidate haplotypes and aligns each read to a selected path. Only then does it project the alignment onto GRCh38.

## Where accuracy changes

In the whole-genome HiFi run, TagAlign used 90 HPRC haplotypes and minimap2 used GRCh38. With the same DeepVariant and Sniffles2 callers, the differences depended on the region and variant type.

| Whole-genome benchmark · F1 | TagAlign | minimap2 |
| :--- | ---: | ---: |
| SNPs outside segmental duplications | 99.972% | 99.977% |
| SNPs inside segmental duplications | 91.76% | 98.58% |
| Structural variants in CMRG | 94.51% | 91.94% |
| Structural variants genome-wide | 83.89% | 85.33% |

The challenging medically relevant genes (CMRG) benchmark contains 216 structural variants. Treat that comparison as exploratory. HG002 reads informed parameter tuning. The whole-genome minimap2 run retained secondary alignments, while TagAlign emitted none.

[Compare TagAlign, minimap2 and vg Giraffe on chromosome 20](docs/benchmarks.md#chromosome-20) · [Check the underlying results](benchmarks/v2.2.0_results_manifest.json)

## Inspect one locus in IGV

At an 8.4 kb insertion on chromosome 20 (`GRCh38 chr20:25,544,091`), an earlier version of TagAlign (v1.0.0) displayed the expected T at a phased SNP. That T came from a different position **1,804 bases away on the same read**. [Trace the two bases across TagAlign, minimap2 and vg Giraffe](benchmarks/bubble_locus/snp_evidence).

[Methods](docs/manuscript.md) · [Changes](CHANGELOG.md) · [CI](.github/workflows/ci.yml) · [MIT license](LICENSE)
