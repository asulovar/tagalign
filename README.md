<img src="docs/assets/tagalign-banner.svg" alt="TagAlign, a long-read pangenome aligner and variant caller" width="100%">

**Long reads in, multi-class variants out, in a single command.**

TagAlign aligns PacBio HiFi and Oxford Nanopore reads directly to 458 human haplotypes and calls SNPs, indels, tandem repeats and structural variants from that single alignment. A companion command, `tagalign phase`, phases all variant classes together using long-read physical linkage, parental genotypes or both. Output uses GRCh38 coordinates (a T2T-CHM13 index is coming soon). Everything ships as one self-contained binary with no Python dependency for alignment or calling; a few examples below use `samtools` and `bcftools` to inspect the output.

<p align="center">
<img src="docs/assets/F13A1-repeat.png" alt="Lengths of a 37 bp tandem repeat in F13A1: one copy in chimpanzee, gorilla and orangutan, 19 in GRCh38, and 17 to 168 in seven people" width="720">
</p>

<sub>**A 37 bp tandem repeat in *F13A1*, resolved on both haplotypes across seven individuals.** Chimpanzee, gorilla and orangutan carry a single copy and GRCh38 carries 19; from HiFi reads, TagAlign called 17 to 168 copies across these seven individuals, with the longest allele spanning 6.2 kb. Check marks indicate exact agreement in allele length with independent diploid assemblies on all six haplotypes of HG002, HG005 and NA19240, as well as exact length concordance between HG002/HG005 and their separately called parents (blue, paternal; orange, maternal). NA19240 was excluded from both training and the pangenome index; her 168-copy allele is supported by 6 of 21 reads (`GQ` 8) and agrees within 6 bp with her Nanopore call. Numbers show copy counts, and color tracks 12-mer abundance across the repeat so pale bands mark divergent units. GRCh38, CHM13 and the great ape tracks come from assemblies. This locus is one of 1,584 in Dataset S9 of Sulovari et al., *PNAS* 2019.</sub>

<a id="what-you-get"></a>

## What TagAlign gives you

| | |
|---|---|
| **All major variant classes in one run** | SNPs, indels, tandem repeats, duplications, inversions and other structural variants in a single VCF ([vignette 2](#2-snps-indels-repeats-and-structural-variants-from-one-hifi-alignment)) |
| **458 human haplotypes in one index** | Pre-built for GRCh38 (T2T-CHM13 coming soon), or build a custom index from your own GFA pangenome ([7](#7-t2t-chm13-coordinates-index-coming-soon), [8](#8-an-index-from-your-own-pangenome)) |
| **Built-in neural models** | Pre-trained SNP and indel networks for HiFi and Nanopore ship inside the binary, alongside checkpoints for fine-tuning ([details](#built-in-neural-networks)) |
| **Custom model fine-tuning** | Adapt the networks to your own chemistry or basecaller with one script, then pass `--models` ([9](#9-networks-trained-on-your-own-chemistry)) |
| **Catalog-free repeat genotyping** | Reports allele size, repeat motif and haplotype for each repeat allele without needing a repeat catalog ([4](#4-two-alleles-of-a-tandem-repeat-that-differ-by-one-unit)) |
| **Per-read haplotype provenance** | Records the closest-matching panel haplotype and edit distance on every alignment ([5](#5-differences-from-the-reference-and-differences-from-the-closest-panel-haplotype)) |
| **Joint phasing across variant classes** | Phase SNPs, indels and structural variants together using parents, reads or both ([11](#11-parent-of-origin-from-parents-local-phase-from-reads)) |
| **Direct streaming from URLs and cloud storage** | Align directly from HTTP, S3, GCS or run accessions without staging reads locally ([10](#10-public-reads-aligned-from-their-address)) |
| **Two-minute laptop test** | Verify the build on bundled miniature test data with zero downloads ([1](#1-one-read-carries-a-120-bp-insertion)) |

[Quick start](#quick-start) · [License](#license) · [Install](#install) · [Two-minute example](#1-one-read-carries-a-120-bp-insertion) · [Vignettes](#vignettes) · [Accuracy](#accuracy) · [Neural networks](#built-in-neural-networks) · [Commands](#commands)

<a id="start-here"></a>

## Quick start

Four commands take you from a fresh shell to a multi-class VCF on real human reads. All you need is a laptop with 8 GB of RAM and no manual reference setup: the command below streams a public 39x PacBio HiFi chr20 dataset for HG002 straight from Google Cloud Storage.

```bash
# Linux; on Apple silicon Macs, replace tagalign-linux-x86_64 with tagalign-macos-arm64 in both lines
curl -L https://github.com/asulovar/tagalign/releases/latest/download/tagalign-linux-x86_64.tar.gz | tar -xz
export PATH=$PWD/tagalign-linux-x86_64:$PATH

tagalign download grch38-chr20                # chromosome 20 of the 458-haplotype index, plus its reference
tagalign run --index grch38-chr20 -x hifi --sample HG002 --out HG002_chr20 \
    --reads https://storage.googleapis.com/deepvariant/pacbio-case-study-testdata/HG002.GRCh38.chr20.bam
```

The run takes about 2 hours on 2 CPU cores.

When it finishes, `HG002_chr20/HG002.vcf.gz` contains the SNPs, indels, tandem repeats and structural variants for chromosome 20, and `HG002_chr20/HG002.bam` holds the sorted alignments. For a whole genome, swap `grch38-chr20` for `grch38` and pass your own reads ([Reads to variants](#reads-to-variants)).

Pre-built indexes are hosted on Hugging Face ([RVC/tagalign-data](https://huggingface.co/datasets/RVC/tagalign-data)). Single-chromosome targets (`grch38-chr1` through `grch38-chrY`) are lightweight manifests pointing to the corresponding chromosome shards of the full index.

**Note on single-chromosome indexes:** A single-chromosome index contains only that chromosome, so reads from elsewhere in the genome with sequence homology will map onto it. Pass reads restricted to that chromosome (as above), or treat calls inside segmental duplications with caution.

<a id="what-each-job-needs"></a>

### Resource requirements

| Workload | Memory | Disk | Hardware | Wall time | Basis |
|---|---:|---:|---|---|---|
| Self-test and [vignette 1](#1-one-read-carries-a-120-bp-insertion) | 0.04 GiB | none | any | <1 s | measured |
| Single chromosome alignment (chr20, 39x HiFi, 198,162 reads) | 3.6 GiB + chr index (2.1 GB for chr20) | 2.1 GB index, 2 GB BAM | 4 CPU cores | 3 min | measured (1-haplotype index) |
| Single chromosome calling (chr20) | 3.6 GiB | <1 GB | 4 CPU cores | 44 min (112,602 records; 34 min in read-level network) | measured on shared host (upper bound) |
| Quick-start region on Apple silicon (downloaded `grch38-chr20`; 48,123 HiFi reads, chr20:30-45 Mb) | 4.9 GB | 2.1 GB index, 3.1 GB reference | 14-core, 48 GB laptop | 10 s align, 64 s call | measured |
| Whole genome on CPU | ~150 GiB (153 GiB measured in GPU run below) | 98 GB index + ~2× BAM size | ≥32 CPU cores | 80–100 core-hours calling (alignment not timed on CPU) | estimate |
| Whole genome on 1× NVIDIA H100 (HG005, 28x HiFi, 4,866,903 reads) | 153 GiB RAM, up to 67 GiB GPU | 98 GB index + ~2× BAM size | 26 CPU cores + H100 GPU | 40.6 min total (28.7 min align, 11.9 min call) | measured |
| Free Google Colab (2 cores, 12.7 GB RAM, T4 GPU) | sufficient for one chromosome | 5 GB | | | untested |

<a id="who-may-use-it"></a>

## License

TagAlign and its trained network weights are free for noncommercial use under the [PolyForm Noncommercial License 1.0.0](LICENSE). That covers universities, educational institutions, public research institutes, nonprofits, public health and government agencies, and individual personal research or study. Commercial use by for-profit companies is not covered by this license. The pangenome indexes are derived from Human Pangenome Reference Consortium data and carry no extra restrictions from us. Earlier releases up through `v2.2.0-beta` remain under the MIT License.

## Install

Every installation path produces the same standalone `tagalign` binary, with no external dependencies required for alignment or calling.

| Method | Command | Supported platforms |
|---|---|---|
| Pre-built binary | `curl -L https://github.com/asulovar/tagalign/releases/latest/download/NAME.tar.gz \| tar -xz` (set `NAME` to `tagalign-linux-x86_64`, `tagalign-linux-aarch64`, `tagalign-macos-arm64` or `tagalign-macos-x86_64`) | Statically linked for any Linux distro; macOS |
| Docker | `git clone https://github.com/asulovar/tagalign.git && docker build -t tagalign tagalign`, then `docker run --rm -v $PWD:/data tagalign run …` | Any Docker host |
| Build from source | `git clone https://github.com/asulovar/tagalign.git && cd tagalign && cargo install --path . --locked` | Rust 1.91+ and a C compiler |

A conda package is in progress.

Verify your installation with `tagalign selftest`, which should print `PASS` in under a second.

**NVIDIA GPU acceleration:** Alignment and neural calling use the GPU independently and are enabled separately.
- **Neural calling (`--device gpu`):** Requires a source build plus ONNX Runtime with CUDA (the pre-built static Linux binary runs on any distribution by keeping inference on CPU). Install `pip install 'onnxruntime-gpu[cuda,cudnn]'`, point `ORT_DYLIB_PATH` to its `onnxruntime/capi` directory, and pass `--device gpu` ([usage guide](docs/usage.md)).
- **Alignment (`--gpu`):** Requires building from source with the CUDA toolkit (`cargo install --path . --locked --features cuda`) and passing `--gpu`.

We have tested the static Linux x86-64 binary (on CentOS 7, Ubuntu 20.04 and Debian 12), the macOS arm64 binary, the Docker image and source builds on Linux. Linux arm64 and macOS x86-64 tarballs are built and self-tested by CI whenever runners are available; if a tarball is absent from a release, build from source.

## Reads to variants

```bash
tagalign download grch38                      # one-time download: 458-haplotype index + reference (101 GB)
tagalign run --reads sample.fastq.gz -x hifi --index grch38 --sample NA12345 --out sample
```

Whole-genome runs hold the full index in RAM: a 28x HiFi genome peaked at 153 GiB, so plan on a machine with at least 192 GB of memory. On smaller machines, process one chromosome at a time ([Quick start](#quick-start)).

| Output file | Contents |
|---|---|
| `sample/NA12345.bam` | Coordinate-sorted, indexed alignments in GRCh38 coordinates |
| `sample/NA12345.vcf.gz` | Indexed VCF with SNPs, indels, tandem repeats and structural variants |
| `sample/NA12345.summary.json` | Alignment statistics, variant counts per class and per-step wall times |

Inputs can be FASTQ, FASTA or BAM, either local or streamed from a [URL or cloud bucket](#10-public-reads-aligned-from-their-address). Pass `-x ont` for Oxford Nanopore R10.4.1 reads. If a run is interrupted during variant calling, re-running the exact same command reuses the finished BAM. Keep roughly an extra BAM's worth of free disk space available during coordinate sorting.

<a id="the-trained-networks-ship-with-the-program"></a>

## Built-in neural networks

TagAlign genotypes SNPs and indels with a two-stage neural pipeline. All four sets of trained weights (two for HiFi, two for Oxford Nanopore) are bundled directly inside the binary under the same [noncommercial license](#license). Noncommercial users do not need to register or request weights separately, and can [fine-tune the checkpoints on their own data](#9-networks-trained-on-your-own-chemistry).

<img src="docs/assets/two-networks.png" alt="The two neural networks, from the counts and the reads at one heterozygous deletion to ten genotype scores" width="100%">

<sub>**Two-stage genotyping at a heterozygous deletion.** TagPolisher1D scores base and gap pileup counts across a 65 bp window at every candidate site. Ambiguous sites are routed to TagReadSetNet, which inspects individual aligned reads directly (29 Nanopore reads shown here). Both networks score the same ten diploid genotype classes, and their log-probabilities are combined for the final call. Combining a fast pileup network with a read-level network follows Clair3 (Zheng et al., *Nature Computational Science* 2022).</sub>

Both networks were trained on HG002 (Genome in a Bottle) chromosomes 1 to 19, 21 and 22; see [Accuracy](#accuracy) for performance on held-out individuals. Training scripts live in [`scripts/`](https://github.com/asulovar/tagalign/tree/main/scripts).

## Vignettes

Each walkthrough below illustrates a specific workflow, the exact commands to run, and the results we observed.

1. [One read carries a 120 bp insertion](#1-one-read-carries-a-120-bp-insertion): two-minute laptop run, no downloads
2. [SNPs, indels, repeats and structural variants from one HiFi alignment](#2-snps-indels-repeats-and-structural-variants-from-one-hifi-alignment)
3. [The same genome from Nanopore reads](#3-the-same-genome-from-nanopore-reads)
4. [Two alleles of a tandem repeat that differ by one unit](#4-two-alleles-of-a-tandem-repeat-that-differ-by-one-unit) at *CACNA1C*
5. [Differences from the reference and differences from the closest panel haplotype](#5-differences-from-the-reference-and-differences-from-the-closest-panel-haplotype)
6. [Genotypes of a child that its parents cannot explain](#6-genotypes-of-a-child-that-its-parents-cannot-explain)
7. [T2T-CHM13 coordinates (index coming soon)](#7-t2t-chm13-coordinates-index-coming-soon)
8. [An index from your own pangenome](#8-an-index-from-your-own-pangenome)
9. [Networks trained on your own chemistry](#9-networks-trained-on-your-own-chemistry)
10. [Public reads aligned from their address](#10-public-reads-aligned-from-their-address)
11. [Parent of origin from parents, local phase from reads](#11-parent-of-origin-from-parents-local-phase-from-reads)

### 1. One read carries a 120 bp insertion

The repository ships with a miniature four-haplotype pangenome and 13 reads, where one haplotype carries a 120 bp insertion absent from the reference path. Run these commands from the repository root to verify that reads from that haplotype report the insertion at the right reference coordinate:

```bash
tagalign index --gfa testdata/mini_pangenome.gfa --ref-prefix REF --out mini.tidx
tagalign align --index mini.tidx --reads testdata/mini_reads.fastq.gz -x hifi -o mini.bam
tagalign call  --bam mini.bam --ref testdata/mini_ref.fa -x hifi --only sv -o mini.vcf
grep -v '^##' mini.vcf | cut -f1,2,7,8
```

Twelve of the 13 reads map and the thirteenth (a random control sequence) stays unmapped. The resulting VCF contains a single insertion at position 11,221 with `SVLEN=120`, supported by two reads (`HAP_SUPPORT=0,2`).

### 2. SNPs, indels, repeats and structural variants from one HiFi alignment

Conventional long-read pipelines align reads once and then run separate callers for small variants, structural variants and repeats. TagAlign calls all of them from the same alignment into a single VCF, keeping one shared set of reads behind every call. [`tagalign run`](#reads-to-variants) executes alignment and calling together; to run them separately (for instance, to re-call an existing BAM):

```bash
tagalign align --index grch38 --reads hifi.fastq.gz -x hifi --sample NA12345 -o NA12345.bam
tagalign call  --bam NA12345.bam --ref grch38 -x hifi -o NA12345.vcf.gz
```

<img src="docs/assets/read-support-by-class.png" alt="HiFi reads of PAN027 on the paternal and maternal haplotypes at nine loci: SNV and indel, STR, VNTR, Alu, L1, SVA, two deletions and an inversion" width="100%">

<sub>**Read support at nine loci in one VCF.** PAN027, 42.6x HiFi. Up to nine reads are shown per haplotype, with supporting read counts in brackets. Parental origin comes from flanking parental SNPs rather than allele order in `GT`. `NOVEL_INS` marks insertions that are not copies of immediate flanking sequence (here an Alu, an L1 and two SVA alleles) and does not imply the allele is previously unreported. Previously described loci: *TP53BP1*, *SUPT3H*, *DENND2B* and *RHOH* (gnomAD v4.1), *OR51A4*–*OR51A2* (Korbel et al., *Science* 2007; Hasin et al., *PLoS Genetics* 2008) and *SIGLEC14*–*SIGLEC5* (Yamanaka et al., *Glycobiology* 2009).</sub>

Pass `--region chr20:25000000-26000000` to restrict calling to a target window.

On 27.7x HiFi reads for HG005, `tagalign call` emitted 4,971,350 records. With an NVIDIA GPU, add `--gpu` to `align` and `--device gpu` to `call` (or both to `run`); `--device gpu` requires [ONNX Runtime with CUDA](docs/usage.md), otherwise neural inference falls back to CPU. On HG005 chr20, CPU and GPU inference gave identical GIAB v4.2.1 scores (SNP F1 99.913%, indel F1 98.831%), and on a single NVIDIA H100 the neural models genotyped the full genome in 9.4 minutes.

For male samples, non-pseudoautosomal regions of X and Y are called haploid. Sex is inferred automatically from chrX SNP heterozygosity, or can be set explicitly with `--sex male` or `--sex female`.

In a full end-to-end run on 28x HiFi reads of HG005 (4,866,903 reads), `tagalign run` went from FASTQ to a sorted BAM and a 4,970,660-record VCF in 40.6 minutes on one H100 GPU with 26 CPU cores (28.7 min alignment, 11.9 min calling). Every read appears once in the BAM, with 97.8% aligned.

### 3. The same genome from Nanopore reads

Switching to `-x ont` adjusts alignment scoring, candidate nomination thresholds and the neural models together for Oxford Nanopore R10.4.1 simplex reads:

```bash
tagalign run --reads ont.bam -x ont --index grch38 --sample NA12345 --out ont_sample
```

On HG005, Nanopore reads (28.6x) reached 99.810% SNP F1 and 94.546% indel F1, compared with 99.865% and 98.739% on 27.7x HiFi. Nanopore indel errors concentrate in homopolymers of 7 bp or longer, so indels in those tracts merit read-level inspection ([Accuracy](#accuracy)).

*Validation note:* `tagalign run -x ont` has been tested on 2.5 Mb regions of HG005; the whole-genome Nanopore numbers above were measured from whole genomes aligned and called in separate steps.

### 4. Two alleles of a tandem repeat that differ by one unit

A generic SV caller can tell you a tandem repeat is expanded, but when both haplotypes carry expansions of different lengths, only per-haplotype calling separates them. An intron of *CACNA1C* harbors a 30 bp repeat that is several kilobases longer in most people than in GRCh38. TagAlign reports the length, repeat motif and local phase of each allele without a repeat catalog. In HG002 (32.3x HiFi):

```bash
bcftools query -r chr12:2255000-2257000 -i 'INFO/SVCLASS~"VNTR"' \
  -f '%CHROM:%POS\t%INFO/SVCLASS\t%INFO/SVLEN\t%INFO/MOTIF\t[%GT]\n' HG002.vcf.gz
```

```text
chr12:2256047   VNTR_EXP   5370   TTTACAATCACACGACCCTGACCTGACTAG   1|0
chr12:2256047   VNTR_EXP   5400   TTTACAATCACACGACCCTGACCTGACTAG   0|1
```

Both alleles are expanded (+5,370 bp and +5,400 bp) and differ by exactly one 30 bp unit. Replacing `VNTR` with `STR` queries short tandem repeats, and [additional `SVCLASS` values](docs/usage.md) cover tandem duplications, inversions and non-repeat insertions and deletions.

### 5. Differences from the reference and differences from the closest panel haplotype

When a read shows many edits against GRCh38, it is either mismapped or genuinely derived from a divergent human haplotype. TagAlign's BAM tags distinguish the two: standard `NM` counts edits against GRCh38, `hn` counts edits against the closest indexed haplotype, and `ph` records that panel haplotype and matched interval.

```bash
samtools view NA12345.bam chr6:32500000-32600000 \
  | awk '{nm=hn=ph="."; for(i=12;i<=NF;i++){if($i~/^NM:/)nm=$i; if($i~/^hn:/)hn=$i; if($i~/^ph:/)ph=$i}; print $1,nm,hn,ph}' OFS='\t'
```

A read with high `NM` and low `hn` closely matches a known haplotype in the pangenome and differs from the reference where that haplotype does. Note that `ph` names a haplotype in the reference panel, not your sample's maternal or paternal chromosome. When multiple panel haplotypes tie equally well, TagAlign reports the first in index order (on HG002 chr20, 64% of HiFi reads carried the GRCh38 path tag, consistent with such ties).

### 6. Genotypes of a child that its parents cannot explain

A Mendelian violation in a trio can be a true *de novo* mutation, a false negative in a parent, or a false positive in the child. Call each individual separately, merge the trio, and count discordant sites:

```bash
bcftools merge -0 -m none child.vcf.gz father.vcf.gz mother.vcf.gz -Oz -o trio.vcf.gz
bcftools index -t trio.vcf.gz
bcftools +mendelian2 trio.vcf.gz -p 1X:CHILD,FATHER,MOTHER -m c
```

Use `2X:` for a female child and substitute your actual sample names for `CHILD,FATHER,MOTHER`. Because `-0` treats missing entries as homozygous reference, a variant missed in either parent will look *de novo* in the child. Before calling a site truly *de novo*, require `GQ >= 20` across all three members and check the raw parental reads directly.

### 7. T2T-CHM13 coordinates (index coming soon)

GRCh38 omits sequence resolved in T2T-CHM13, including centromeres, acrocentric short arms and many segmental duplications, leaving variants in those regions without GRCh38 coordinates. The same 458 haplotypes can be projected onto T2T-CHM13v2.0 so that BAMs and VCFs report CHM13 coordinates directly. This release ships with the GRCh38 index; the T2T-CHM13 index will follow in an upcoming update, so all commands here currently use `grch38`.

### 8. An index from your own pangenome

The pre-built indexes use HPRC haplotypes. If you work on a population poorly represented in HPRC or on a non-human species, you can index any GFA containing up to 512 haplotypes. For a single chromosome:

```bash
tagalign index --gfa chr20.gfa --ref-prefix GRCh38 --out chr20.tidx
tagalign align --index chr20.tidx --ref-name chr20 --reads reads.fastq.gz -x hifi -o chr20.bam
```

`--ref-prefix` specifies the coordinate path used for output alignments. See the [usage guide](docs/usage.md) for combining chromosome shards into a whole-genome index.

### 9. Networks trained on your own chemistry

The bundled networks reflect PacBio HiFi and Nanopore R10.4.1 error profiles. To adapt them to a newer basecaller or chemistry, fine-tune from the released checkpoints using any sample with a truth VCF and confident-region BED (such as a GIAB benchmark sample) aligned with TagAlign.

Calling needs no Python, while training requires PyTorch and ONNX:

```bash
pip install torch onnx
python3 scripts/train_models.py --bam HG002.bam --ref GRCh38.fa -x ont \
    --truth-vcf HG002_benchmark.vcf.gz --truth-bed HG002_benchmark.bed \
    --train chr1 chr2 chr3 --val chr20 \
    --start checkpoints --out my_models
```

Here `checkpoints` points to the released `.pt` weights (omit `--start` to train from scratch). The script extracts candidate sites, trains both networks, tunes their fusion weight and retains a fine-tuned model only if it beats the starting checkpoint on `--val`. Call variants with the new weights via `--models`:

```bash
tagalign call --bam sample.bam --ref GRCh38.fa -x ont --models my_models -o sample.vcf.gz
```

Because `--val` selects the best checkpoint, evaluate final accuracy on chromosomes excluded from both `--train` and `--val`, ideally in a held-out individual. Full training requires an NVIDIA GPU; reduce `--batch-size` if you hit GPU memory limits.

*Validation note:* We have verified this training pipeline end to end on a 250 kb region of HG002 HiFi on CPU to confirm that training completes and `--models` loads cleanly, but have not yet benchmarked the accuracy of a fine-tuned model.

### 10. Public reads aligned from their address

Most public sequencing files are read only once by the aligner, so downloading them first wastes disk space and an extra I/O pass. Anywhere TagAlign accepts `--reads`, it can stream straight from a URL, cloud bucket or SRA/ENA accession without saving a local copy. For example, aligning a 3.6 GB public HG002 HiFi file directly from S3:

```bash
tagalign align --index grch38 -x hifi --sample HG002 -o HG002.bam \
    --reads s3://human-pangenomics/working/HPRC_PLUS/HG002/raw_data/PacBio_HiFi/15kb/m54238_180901_011437.Q20.fastq
```

| `--reads` format | Source |
|---|---|
| `https://…` | Any HTTP/HTTPS server (use a signed URL for private buckets) |
| `s3://bucket/name`, `gs://bucket/name` | Public Amazon S3 and Google Cloud Storage objects |
| `SRR…`, `ERR…`, `DRR…` | Public sequencing run accessions (SRA/ENA/DDBJ) |

Streaming a public 1.8 GB chr20 BAM from `gs://` produced the same alignments as a local copy, and dropped connections resume automatically from the last byte. Double-check archive metadata before streaming PacBio runs: older accessions store subreads rather than HiFi reads and do not match `-x hifi`.

*Validation note:* Streaming alignment has been tested against single-chromosome indexes; accession resolution has been verified against archive APIs, though full alignment directly from a run accession has not yet been run end to end.

### 11. Parent of origin from parents, local phase from reads

Parental genotypes and long reads phase complementary subsets of variants. Trio genotypes assign parent of origin across whole chromosomes, except at triply heterozygous sites and *de novo* mutations; long reads link neighboring heterozygous variants regardless of parental genotypes, but only across overlapping read spans. `tagalign phase` combines either or both across SNPs, indels and structural variants:

```bash
tagalign phase --vcf child.vcf.gz --father father.vcf.gz --mother mother.vcf.gz \
    --bam child.bam --ref grch38 -x hifi -o child.phased.vcf.gz
```

In `0|1`, the first allele is paternal. `PM=FAMILY` flags genotypes assigned by parental inheritance, while `PM=READS` flags variants phased locally by read linkage without parental evidence. Omitting the parental VCFs runs pure read-based phasing from `--bam` and `--ref`.

<img src="docs/assets/crossovers-in-single-reads.png" alt="HiFi reads across three crossovers: reads of the parents stay on one haplotype, reads of the child switch from one to the other" width="100%">

<sub>**Three meiotic crossovers resolved inside single reads.** Reads are colored by their matching parental haplotype: parental reads stay on one homolog throughout, whereas every spanning read of the haplotype the child inherited switches from one parental homolog to the other within 222, 216 and 56 bp (**a** to **c**). These crossovers were previously mapped in [Cechova et al., *bioRxiv* 2025](https://doi.org/10.64898/2025.12.14.693655) and [Dong et al., *Cell* 2026](https://doi.org/10.1016/j.cell.2026.11.010). The figure visualizes aligned reads directly rather than `tagalign phase` output.</sub>

Evaluated against T2T-Q100 v1.1 assembly phasing in HG002, parental calls from HG003 and HG004 alone phased 79.3% of heterozygous HiFi calls genome-wide (0.22% assigned to the wrong parent). Adding chr20 HiFi reads lifted phasing completeness to 97.8% (0.39% parent-assignment error), while chr20 HiFi reads alone phased 97.9% of calls across 356 blocks (N50 436 kb). In a second pedigree, parent of origin was assigned accurately for 33 of 33 *de novo* SNVs and 6 of 6 *de novo* indels.

*Validation note:* Trio-only phasing was benchmarked genome-wide; read-backed and joint phasing were benchmarked on chr20 and targeted test regions.

## Accuracy

Held-out autosomal small-variant scores for HG005 (absent from training and the pangenome index), evaluated against GIAB v4.2.1 with `hap.py`:

| HG005 | Depth | SNP F1 | Indel F1 |
|---|---:|---:|---:|
| PacBio HiFi | 27.7x | 99.865% | 98.739% |
| Oxford Nanopore R10.4.1 | 28.6x | 99.810% | 94.546% |

Held-out structural-variant scores for NA19240 (also excluded from training and the index), evaluated against HGSVC3 with Truvari:

| NA19240 | Depth | SV F1 | After `truvari refine` (`poa`) |
|---|---:|---:|---:|
| PacBio HiFi | 30.7x | 80.00% | 85.71% |
| Oxford Nanopore R10.4.1 | 23.7x | 75.73% | 81.96% |

<p align="center">
<img src="docs/assets/snp-f1.png" alt="SNP F1 of HG002 to HG007 from HiFi and Nanopore reads" width="400">
<img src="docs/assets/indel-f1.png" alt="Indel F1 of HG002 to HG007 from HiFi and Nanopore reads" width="400">
<img src="docs/assets/sv-f1.png" alt="Structural variant F1 of TagAlign and of public pbsv and Sniffles2 calls in HG005" width="300">
</p>

<sub>**Accuracy across GIAB donors and public baselines.** **a**, **b**, Autosomal SNP and indel F1. Horizontal lines mark means across the five held-out donors (HG003 to HG007): 99.88% and 98.79% on HiFi, and 99.80% and 90.94% on Nanopore (HG003 and HG004 are the parents of training genome HG002). **e**, Size-concordant F1 for ≥50 bp alleles in HG005 against his HPRC assembly (a different truth set and matching rule from the tables above). Archived pbsv 2.3.0 calls come from separate ~47x HiFi reads (versus 27.7x for TagAlign), while Sniffles2 2.0.7 calls come from the exact same Nanopore flowcell. Against public Clair3 1.0.8 calls on the same five Nanopore flowcells, TagAlign's indel F1 was higher in three donors (+0.34 to +0.74 points) and lower in two (−0.53 and −1.49 points, both subsampled down to 30x for TagAlign).</sub>

<p align="center">
<img src="docs/assets/benchmarks-snps-indels.png" alt="False positives, false negatives and F1 for SNPs and indels: all TagAlign calls, calls at genotype quality 20 or higher, and published tools" width="640">
</p>

<sub>**Small-variant error rates and F1 with and without a `GQ >= 20` filter.** Autosomal HiFi means ± s.d. across five held-out donors (HG003 to HG007, 27.7x to 30x) against GIAB v4.2.1. Filtering to `GQ >= 20` cuts false positives per 1,000 calls from 1.1 to 0.15 (SNPs) and 11.3 to 0.38 (indels), while raising missed variants per 1,000 from 1.4 to 8.8 (SNPs) and 13.0 to 104 (indels). Gray markers show published scores from other tools on separate reads.</sub>

<p align="center">
<img src="docs/assets/benchmarks-svs-repeats.png" alt="False positives, false negatives and F1 for structural variants, and allele-length agreement for repeats: all TagAlign calls, calls at genotype quality 20 or higher, and published tools" width="640">
</p>

<sub>**Structural-variant and tandem-repeat comparison in HG002.** HG002 is the small-variant training genome and is shown here because published SV and repeat comparators report on it. Error bars show 95% CIs from 2,000 resamples of 10 Mb blocks. SVs are scored against the draft Q100 truth set using Sawfish's permissive overlap settings, so the 98.40% F1 is not directly comparable to the NA19240 table above. Filtering to `GQ >= 20` cuts false SV calls from 17.7 to 12.6 per 1,000 while raising missed SVs from 14.4 to 250; for repeats, discordant alleles drop from 12.5 to 4.4 per 1,000 while unreported alleles rise from 0 to 54. Gray markers show published scores on separate reads.</sub>

Genotyping accuracy on chromosomes X and Y is lower than on the autosomes, and calls in repetitive regions of Y are flagged `UnreliableY`. `tagalign call` phases repeats and SVs locally within windows, whereas [`tagalign phase`](#11-parent-of-origin-from-parents-local-phase-from-reads) phases all variant classes together.

<a id="the-paper"></a>

## Paper

**TagAlign: unified multi-class variant calling from one pangenome alignment** ([PDF, 148 pages, 30 MB](https://asulovar.github.io/tagalign/paper/TagAlign_paper.pdf)) details the alignment and calling algorithms, benchmarks against published tools, and analyses of the St. Louis and CEPH 1463 pedigrees.

[`paper/`](paper/README.md) holds the files behind it: every table and site list as [one Excel workbook](paper/tables/TagAlign_manuscript_tables.xlsx) and as tab-delimited text, the evaluation rules, the scoring scripts, and a [list of the public input files](paper/data_manifest.tsv) with addresses and checksums.

## Commands

| Command | Purpose |
|---|---|
| `tagalign run` | End-to-end alignment and variant calling (reads to BAM and VCF) |
| `tagalign download` | Download and verify a pre-built index and reference (supports resume) |
| `tagalign align` | Align reads to a coordinate-sorted, indexed BAM |
| `tagalign call` | Call SNPs, indels, tandem repeats and SVs from a BAM |
| `tagalign phase` | Phase a VCF using parental VCFs, read alignments or both |
| `tagalign index`, `tagalign build-wgs` | Build single-chromosome or whole-genome indexes from custom GFAs |
| `tagalign selftest` | Run the built-in self-test |

Run `tagalign <command> --help` for full options on any subcommand.

## Acknowledgements

TagAlign builds directly on open community datasets. The pangenome indexes come from Human Pangenome Reference Consortium graphs (BioProject PRJNA730823, funded by NHGRI). The neural networks were trained on HG002 reads and benchmark variants from the Genome in a Bottle Consortium (NIST) and on HG002 Nanopore reads from Oxford Nanopore Open Data (release `giab_2023.05`, CC BY-NC 4.0). Benchmarks use GIAB v4.2.1 (HG005) and HGSVC phase 3 calls (NA19240), and T2T support uses the Telomere-to-Telomere Consortium's T2T-CHM13v2.0 assembly. We are grateful to the donors who consented to open release of their genomes and to the labs that generated and assembled these resources.

[Changes](CHANGELOG.md) · [Report a problem](https://github.com/asulovar/tagalign/issues) · [Contributing](CONTRIBUTING.md) · [License](LICENSE)
