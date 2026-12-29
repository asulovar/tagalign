<img src="docs/assets/tagalign-banner.svg" alt="TagAlign, a long-read pangenome aligner and variant caller" width="100%">

**Long reads in, variants out, with one command.**

TagAlign aligns PacBio HiFi and Oxford Nanopore reads to 458 human haplotypes and calls SNPs, indels, tandem repeats and structural variants. A second command, `tagalign phase`, phases them using the physical phasing information of the long reads. Results are in GRCh38 coordinates; a T2T-CHM13 index is coming soon. It is a single program: no Python, and nothing else to install for alignment and calling. Some vignettes use `samtools` and `bcftools` to look at the results.

<p align="center">
<img src="docs/assets/F13A1-repeat.png" alt="Lengths of a 37 bp tandem repeat in F13A1: one copy in chimpanzee, gorilla and orangutan, 19 in GRCh38, and 17 to 168 in seven people" width="720">
</p>

<sub>**A 37 bp tandem repeat in *F13A1*, resolved on both haplotypes of seven people.** Chimpanzee, gorilla and orangutan carry one copy and GRCh38 carries 19. TagAlign called 17 to 168 copies in the seven people (HiFi), so the longest allele spans 6.2 kb. Check marks: at all six haplotypes of the three people with their own assembly (HG002, HG005, NA19240), the called length equals the assembled length to the base, and the four alleles that HG002 and HG005 inherited (blue, from the father; orange, from the mother) have the same length in the parent, called separately. NA19240 contributed neither to training nor to the index; the 168-copy allele rests on 6 of her 21 reads at the site (`GQ` 8), and her Nanopore call agrees within 6 bp. Numbers are copies; colour shows how often each 12-mer occurs in the repeat, so pale stripes mark units that differ. GRCh38, CHM13 and the apes are assemblies. The locus is one of 1,584 in Dataset S9 of Sulovari et al., PNAS 2019.</sub>

## What you get

| | |
|---|---|
| **Every kind of variant from one command** | SNPs, indels, tandem repeats, duplications, inversions and other structural variants in one VCF ([vignette 2](#2-snps-indels-repeats-and-structural-variants-from-one-hifi-alignment)) |
| **458 human haplotypes in one index** | Ready-made for GRCh38 (T2T-CHM13 coming soon), or build one from your own pangenome ([7](#7-t2t-chm13-coordinates-index-coming-soon), [8](#8-an-index-from-your-own-pangenome)) |
| **The trained networks, included** | The SNP and indel networks for HiFi and Nanopore ship with the program, with the checkpoints to fine-tune them ([more](#the-trained-networks-ship-with-the-program)) |
| **Your own models** | Fine-tune ours on your data with one script, then call with `--models` ([9](#9-networks-trained-on-your-own-chemistry)) |
| **Repeat alleles measured, not just flagged** | The size, repeat unit and haplotype of each allele, with no repeat catalog ([4](#4-two-alleles-of-a-tandem-repeat-that-differ-by-one-unit)) |
| **The best-matching human haplotype of every read** | Written on each alignment ([5](#5-differences-from-the-reference-and-differences-from-the-closest-panel-haplotype)) |
| **Phased variants** | All variant classes phased together, from parents, reads, or both ([11](#11-parent-of-origin-from-parents-local-phase-from-reads)) |
| **Public data without a download step** | Align straight from a web or cloud address, or from a run accession ([10](#10-public-reads-aligned-from-their-address)) |
| **A two-minute example** | Runs on a laptop with nothing to download ([1](#1-one-read-carries-a-120-bp-insertion)) |

[Start here](#start-here) · [Who may use it](#who-may-use-it) · [Install](#install) · [Two-minute example](#1-one-read-carries-a-120-bp-insertion) · [Vignettes](#vignettes) · [Accuracy](#accuracy) · [Trained networks](#the-trained-networks-ship-with-the-program) · [All commands](#commands)

## Start here

Four lines take a new user from nothing to a VCF of real human reads. They need a laptop with 8 GB of memory and no reference download of your own: the reads are a public 39x PacBio HiFi set for chromosome 20 of HG002, read from its address.

```bash
# Linux; on a Mac with Apple silicon write tagalign-macos-arm64 in both lines
curl -L https://github.com/asulovar/tagalign/releases/latest/download/tagalign-linux-x86_64.tar.gz | tar -xz
export PATH=$PWD/tagalign-linux-x86_64:$PATH

tagalign download grch38-chr20                # chromosome 20 of the 458-haplotype index, with its reference
tagalign run --index grch38-chr20 -x hifi --sample HG002 --out HG002_chr20 \
    --reads https://storage.googleapis.com/deepvariant/pacbio-case-study-testdata/HG002.GRCh38.chr20.bam
```

`HG002_chr20/HG002.vcf.gz` then holds the SNPs, indels, tandem repeat alleles and structural variants of chromosome 20, and `HG002_chr20/HG002.bam` the sorted alignments. For a whole genome, replace `grch38-chr20` by `grch38` and give your own reads ([Reads to variants](#reads-to-variants)).

The indexes are stored on Hugging Face ([RVC/tagalign-data](https://huggingface.co/datasets/RVC/tagalign-data)). The one-chromosome sets, `grch38-chr1` to `grch38-chrY`, are lists that point at the chromosome files of the whole index.

A one-chromosome index holds only that chromosome. Reads from elsewhere in the genome that resemble it are placed on it, so give it reads of that chromosome, as here, or treat calls in segmental duplications with reserve.

### What each job needs

| Job | Memory | Disk | Processor | Time | Status |
|---|---:|---:|---|---|---|
| Self-test and [vignette 1](#1-one-read-carries-a-120-bp-insertion) | 0.04 GiB | none | any | under 1 s | measured |
| One chromosome, alignment (chr20, 39x HiFi, 198,162 reads) | 3.6 GiB plus the index of the chromosome, 2.1 GB for chr20 | 2.1 GB index, 2 GB BAM | 4 cores | 3 min | measured with a one-haplotype index |
| One chromosome, variant calling (chr20) | 3.6 GiB | under 1 GB | 4 cores | 44 min for 112,602 records, of which 34 min in the read-level network | measured on a shared machine, so the time is an upper bound |
| Start-section commands on a 14-core, 48 GB Apple laptop (chr20 index from `tagalign download grch38-chr20`; 48,123 HiFi reads of chr20:30-45 Mb) | 4.9 GB | 2.1 GB index, 3.1 GB reference | 14 cores | 10 s alignment, 64 s calling | measured |
| Whole genome on a CPU | about 150 GiB (153 GiB measured in the GPU run below) | 98 GB index, and twice the size of the BAM | 32 cores or more | 80 to 100 core-hours for calling; alignment not timed on a CPU | estimate |
| Whole genome with one NVIDIA H100 (HG005, 28x HiFi, 4,866,903 reads) | 153 GiB, and up to 67 GiB on the GPU | same | 26 cores and the GPU | 40.6 min from reads to VCF: 28.7 min alignment, 11.9 min calling | measured |
| Free Google Colab (2 cores, 12.7 GB, T4 GPU) | fits one chromosome by the numbers above | 5 GB | | | not tested |

## Who may use it

TagAlign and its trained networks are free for noncommercial use under the [PolyForm Noncommercial License 1.0.0](LICENSE): universities and other educational institutions, public research organizations, charities, public health and government institutions, and anyone for personal study or research. Use by a for-profit company is not covered by this licence. The pangenome indexes are built from Human Pangenome Reference Consortium data and carry no restriction from us. Versions up to 2.2.0-beta remain under the MIT License.

## Install

Every route gives the same single program, `tagalign`. It needs nothing else to align and call.

| Route | Command | Runs on |
|---|---|---|
| Ready-made program | `curl -L https://github.com/asulovar/tagalign/releases/latest/download/NAME.tar.gz \| tar -xz`, with NAME one of `tagalign-linux-x86_64`, `tagalign-linux-aarch64`, `tagalign-macos-arm64`, `tagalign-macos-x86_64` | Linux of any age (statically linked), macOS |
| Docker | `git clone https://github.com/asulovar/tagalign.git && docker build -t tagalign tagalign`, then `docker run --rm -v $PWD:/data tagalign run …` | anywhere Docker runs |
| From source | `git clone https://github.com/asulovar/tagalign.git && cd tagalign && cargo install --path . --locked` | Rust 1.91 or newer and a C compiler |

A conda package is in preparation.

Check the installation with `tagalign selftest`, which prints `PASS` in under a second.

**With an NVIDIA GPU.** Two steps use it, and they are set up apart. The SNP and indel networks run on the GPU in a build from source once ONNX Runtime is on the machine (the ready-made Linux program is statically linked, runs on any distribution, and keeps the networks on the CPU): `pip install 'onnxruntime-gpu[cuda,cudnn]'`, set `ORT_DYLIB_PATH` to its `onnxruntime/capi` folder, and add `--device gpu` ([usage guide](docs/usage.md)). Alignment on the GPU needs a build from source with the CUDA toolkit, `cargo install --path . --locked --features cuda`, and `--gpu`.

Tested on clean systems: the static Linux x86-64 program (CentOS 7, Ubuntu 20.04, Debian 12), the macOS arm64 program, the Docker image, and a build from source on Linux. The Linux arm64 and macOS x86-64 programs are built and self-tested by the release workflow when it can; if one is missing from a release, build from source.

## Reads to variants

```bash
tagalign download grch38                      # once: the 458-haplotype index and its reference (101 GB)
tagalign run --reads sample.fastq.gz -x hifi --index grch38 --sample NA12345 --out sample
```

A whole genome keeps the full index in memory: our run of a 28x HiFi genome peaked at 153 GiB, so use a machine with 192 GB or more. With less memory, run one chromosome at a time ([Start here](#start-here)).

| You get | Contents |
|---|---|
| `sample/NA12345.bam` | Sorted, indexed alignments in GRCh38 coordinates |
| `sample/NA12345.vcf.gz` | SNPs, indels, repeats and structural variants in one file, indexed |
| `sample/NA12345.summary.json` | Reads aligned, variants per class and time per step |

Reads can be FASTQ, FASTA or BAM, on disk or at a [web address](#10-public-reads-aligned-from-their-address). Use `-x ont` for Oxford Nanopore R10.4.1 reads. If the run stops during calling, run the same command again: the finished alignment is kept. While it sorts the alignments, TagAlign needs free disk space of about the size of the BAM file again.

## The trained networks ship with the program

TagAlign genotypes SNPs and indels with two neural networks. We release all four sets of trained weights, two for HiFi and two for Oxford Nanopore, under the same [noncommercial licence](#who-may-use-it) as the program. They are built into the program, so a noncommercial user has nothing to request or sign up for, and can [fine-tune them on other data](#9-networks-trained-on-your-own-chemistry).

<img src="docs/assets/two-networks.png" alt="The two neural networks, from the counts and the reads at one heterozygous deletion to ten genotype scores" width="100%">

<sub>**The two networks at one heterozygous deletion.** The first, TagPolisher1D, reads base and gap counts in a 65 bp window at every candidate site. The second, TagReadSetNet, reads the individual reads at ambiguous sites, here 29 Nanopore reads. Each scores the same ten diploid genotypes, and the two sets of scores are combined. Pairing a pileup network with a read-level network follows Clair3 (Zheng et al., Nature Computational Science 2022).</sub>

The networks were trained on HG002, a Genome in a Bottle sample, on chromosomes 1 to 19, 21 and 22. Judge their accuracy on [held-out samples](#accuracy). The training scripts are in [`scripts/`](scripts).

## Vignettes

Each vignette starts from a distinction that the result lets you draw, gives the command, and states what we measured with it.

1. [One read carries a 120 bp insertion](#1-one-read-carries-a-120-bp-insertion): two minutes on a laptop, no download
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

The repository holds a pangenome of four haplotypes and 13 reads. One haplotype carries 120 bases that the reference path lacks, and the question is whether the reads from that haplotype report them at the right reference position. Run this from the repository folder.

```bash
tagalign index --gfa testdata/mini_pangenome.gfa --ref-prefix REF --out mini.tidx
tagalign align --index mini.tidx --reads testdata/mini_reads.fastq.gz -x hifi -o mini.bam
tagalign call  --bam mini.bam --ref testdata/mini_ref.fa -x hifi --only sv -o mini.vcf
grep -v '^##' mini.vcf | cut -f1,2,7,8
```

Twelve of the 13 reads align. The thirteenth is a random sequence and stays unmapped. The VCF holds one record, an insertion at position 11,221 with `SVLEN=120`, supported by two reads (`HAP_SUPPORT=0,2`).

### 2. SNPs, indels, repeats and structural variants from one HiFi alignment

A long-read genome is usually aligned once and then called several times, by one tool per class of variant. TagAlign calls SNPs, indels, tandem repeat alleles and structural variants from the same alignment and writes them to one VCF, with one set of reads behind every genotype. [`tagalign run`](#reads-to-variants) does both steps. The two steps apart, for example to call an existing alignment again:

```bash
tagalign align --index grch38 --reads hifi.fastq.gz -x hifi --sample NA12345 -o NA12345.bam
tagalign call  --bam NA12345.bam --ref grch38 -x hifi -o NA12345.vcf.gz
```

<img src="docs/assets/read-support-by-class.png" alt="HiFi reads of PAN027 on the paternal and maternal haplotypes at nine loci: SNV and indel, STR, VNTR, Alu, L1, SVA, two deletions and an inversion" width="100%">

<sub>**Reads behind nine sets of calls in one VCF.** PAN027, HiFi, 42.6x. Up to nine reads are drawn per haplotype, with the number of supporting reads in brackets. Parental origin comes from flanking SNPs of both parents; the order of alleles in `GT` does not encode it. `NOVEL_INS` labels an insertion that is not a copy of the flanking reference, here an Alu, an L1 and two SVA alleles; it does not mean unreported. Described before: *TP53BP1*, *SUPT3H*, *DENND2B* and *RHOH* (gnomAD v4.1), *OR51A4*–*OR51A2* (Korbel et al., Science 2007; Hasin et al., PLoS Genetics 2008) and *SIGLEC14*–*SIGLEC5* (Yamanaka et al., Glycobiology 2009).</sub>

`--region chr20:25000000-26000000` restricts the calls to one region.

For HG005 at 27.7x HiFi, `tagalign call` wrote 4,971,350 records. With an NVIDIA GPU, add `--gpu` to `align` and `--device gpu` to `call`, or both to `run`. `--device gpu` needs [ONNX Runtime with CUDA](docs/usage.md); without it the networks run on the CPU. On chr20 of HG005 the two routes scored the same against GIAB v4.2.1 (SNP F1 99.913%, indel F1 98.831%). On one NVIDIA H100, the SNP and indel networks genotyped that genome in 9.4 minutes.

In a man, X and Y outside the pseudoautosomal regions are called as one copy. TagAlign infers the sex from the heterozygosity of SNPs on X; `--sex male` or `--sex female` sets it.

We ran this command on a whole genome: 4,866,903 HiFi reads of HG005 (28x) went from FASTQ to a sorted BAM and a VCF of 4,970,660 records in 40.6 minutes on one H100 with 26 cores, 28.7 minutes for alignment and 11.9 for calling. Every read is in the BAM once, and 97.8% aligned.

### 3. The same genome from Nanopore reads

The read type changes three things at once: the alignment scores, the error thresholds for candidate sites, and the pair of networks that genotype them. `-x ont` selects all three for Oxford Nanopore R10.4.1 simplex reads.

```bash
tagalign run --reads ont.bam -x ont --index grch38 --sample NA12345 --out ont_sample
```

For HG005, SNP F1 was 99.810% from Nanopore reads at 28.6x and 99.865% from HiFi reads at 27.7x. Indel F1 was 94.546% and 98.739%. The Nanopore indel errors concentrate in homopolymers, so an indel in a homopolymer of 7 bp or more deserves a look at the reads ([Accuracy](#accuracy)).

Tested scope: `tagalign run -x ont` has run on 2.5 Mb test regions of HG005. The Nanopore scores above come from whole genomes aligned and called in separate steps.

### 4. Two alleles of a tandem repeat that differ by one unit

A structural variant caller reports that a tandem repeat is expanded. Two alleles of the same repeat can both be expanded and still differ in length, which only a call per haplotype shows. An intron of *CACNA1C* holds a 30 bp repeat that is several kilobases longer in most people than in GRCh38. TagAlign writes the length, the repeat unit and the haplotype of each allele without a repeat catalog. In HG002 (HiFi, 32.3x):

```bash
bcftools query -r chr12:2255000-2257000 -i 'INFO/SVCLASS~"VNTR"' \
  -f '%CHROM:%POS\t%INFO/SVCLASS\t%INFO/SVLEN\t%INFO/MOTIF\t[%GT]\n' HG002.vcf.gz
```

```text
chr12:2256047   VNTR_EXP   5370   TTTACAATCACACGACCCTGACCTGACTAG   1|0
chr12:2256047   VNTR_EXP   5400   TTTACAATCACACGACCCTGACCTGACTAG   0|1
```

Both alleles are expansions, of 5,370 and 5,400 bp. They differ by 30 bp, one repeat unit. The same query with `SVCLASS~"STR"` lists short tandem repeats, and [the other classes](docs/usage.md) cover duplications, inversions, and insertions and deletions outside repeats.

### 5. Differences from the reference and differences from the closest panel haplotype

A read with many mismatches to GRCh38 is either poorly placed or correctly placed on a haplotype that differs from GRCh38. The alignment record separates the two. `NM` counts the differences between the read and the reference. `hn` counts its differences from the panel haplotype it matched best, and `ph` names that haplotype and the interval matched.

```bash
samtools view NA12345.bam chr6:32500000-32600000 \
  | awk '{nm=hn=ph="."; for(i=12;i<=NF;i++){if($i~/^NM:/)nm=$i; if($i~/^hn:/)hn=$i; if($i~/^ph:/)ph=$i}; print $1,nm,hn,ph}' OFS='\t'
```

A read with a high `NM` and a low `hn` matches a person in the panel closely and differs from the reference where that person does. `ph` identifies a haplotype of the panel, not the maternal or paternal haplotype of your sample. When several panel haplotypes match a read equally well, the first in the index is named: on chr20 of HG002, 64% of HiFi reads carried the GRCh38 path, which is consistent with such ties.

### 6. Genotypes of a child that its parents cannot explain

A genotype that fits neither parent is a de novo mutation, a missed call in a parent, or an error in the child. Counting such genotypes across a trio measures the sum of the three. Call each person separately, then merge:

```bash
bcftools merge -0 -m none child.vcf.gz father.vcf.gz mother.vcf.gz -Oz -o trio.vcf.gz
bcftools index -t trio.vcf.gz
bcftools +mendelian2 trio.vcf.gz -p 1X:CHILD,FATHER,MOTHER -m c
```

Use `2X:` for a daughter, and the sample names of your files for `CHILD,FATHER,MOTHER`. `-0` reads a missing call as homozygous reference, so a variant missed in a parent appears as new in the child. Before treating a genotype as de novo, require genotype quality 20 or higher in all three people and inspect the reads of both parents.

### 7. T2T-CHM13 coordinates (index coming soon)

GRCh38 lacks sequence that T2T-CHM13 holds, in centromeres, acrocentric short arms and segmental duplications. A variant in that sequence has no GRCh38 coordinate. The same 458 haplotypes can be projected onto T2T-CHM13v2.0, so that the BAM and the VCF carry CHM13 coordinates. This release ships the GRCh38 index. The T2T-CHM13 index follows in a later update, and until then every command here uses `grch38`.

### 8. An index from your own pangenome

The released indexes hold HPRC haplotypes. A population that the panel samples thinly, or another species, needs its own graph. Any GFA with haplotype paths works, up to 512 haplotypes. For one chromosome:

```bash
tagalign index --gfa chr20.gfa --ref-prefix GRCh38 --out chr20.tidx
tagalign align --index chr20.tidx --ref-name chr20 --reads reads.fastq.gz -x hifi -o chr20.bam
```

`--ref-prefix` identifies the path whose coordinates the alignments are written in. [The usage guide](docs/usage.md) joins chromosomes into a whole-genome index.

### 9. Networks trained on your own chemistry

The released networks learned the error profile of PacBio HiFi and of Nanopore R10.4.1 reads. A new chemistry or basecaller has a different profile, and the networks can be fine-tuned to it. This needs a sample whose variants are known: its reads aligned with TagAlign, a VCF of the known variants, and a BED of the regions where that VCF is complete. Genome in a Bottle publishes both files for its samples.

Calling never needs Python. Training does:

```bash
pip install torch onnx
python3 scripts/train_models.py --bam HG002.bam --ref GRCh38.fa -x ont \
    --truth-vcf HG002_benchmark.vcf.gz --truth-bed HG002_benchmark.bed \
    --train chr1 chr2 chr3 --val chr20 \
    --start checkpoints --out my_models
```

`checkpoints` is the folder with the released `.pt` files; without `--start`, training begins from random weights. The script extracts the candidate sites, trains both networks, sets the weight of each in the final genotype, and keeps a fine-tuned network only if it scores higher than the starting one on the `--val` chromosome. Then:

```bash
tagalign call --bam sample.bam --ref GRCh38.fa -x ont --models my_models -o sample.vcf.gz
```

The `--val` chromosome chooses the best epoch, so it cannot also measure accuracy. Score the result on chromosomes used for neither `--train` nor `--val`, in another person where one is available. Training beyond a small test needs an NVIDIA GPU; lower `--batch-size` if memory runs out.

Tested scope: we ran this script end to end on a 250 kb region of HG002 HiFi on a CPU. That run shows that the script completes and that `--models` loads its output. We have not measured the accuracy of a fine-tuned network.

### 10. Public reads aligned from their address

Most public long-read data are read once, by the aligner. Downloading them first costs their size in disk space and a second pass over the file. Wherever TagAlign takes reads, it also takes an address or a run accession, reads the file as it arrives and keeps no copy. This is a public HiFi run of HG002 (3.6 GB):

```bash
tagalign align --index grch38 -x hifi --sample HG002 -o HG002.bam \
    --reads s3://human-pangenomics/working/HPRC_PLUS/HG002/raw_data/PacBio_HiFi/15kb/m54238_180901_011437.Q20.fastq
```

| `--reads` | Reads from |
|---|---|
| `https://…` | Any web server. For a private file, give a signed address |
| `s3://bucket/name`, `gs://bucket/name` | Public files on Amazon and Google Cloud |
| `SRR…`, `ERR…`, `DRR…` | A sequencing run in the public archives |

A public 1.8 GB BAM of chr20 gave the same alignments from its `gs://` address as from a local copy. If the connection drops, TagAlign continues from the same byte. Confirm in the archive that a PacBio run holds HiFi reads; older runs hold subreads, which `-x hifi` does not fit.

Tested scope: streamed reads were aligned to a one-chromosome index. We checked the lookup of run accessions against the archive but have not aligned a run by accession.

### 11. Parent of origin from parents, local phase from reads

Parents and reads phase different variants. The genotypes of the parents assign an allele to the father or the mother along a whole chromosome, but not where all three people are heterozygous and not at a de novo mutation. Reads link neighbouring heterozygous sites whatever the parents carry, but only as far as reads overlap. `tagalign phase` uses either source or both, for SNPs, indels and structural variants together:

```bash
tagalign phase --vcf child.vcf.gz --father father.vcf.gz --mother mother.vcf.gz \
    --bam child.bam --ref grch38 -x hifi -o child.phased.vcf.gz
```

In `0|1`, the first allele came from the father. `PM=FAMILY` marks a genotype whose parent of origin is known, and `PM=READS` one that reads link to its neighbours without a parent. Without parents, `--bam` and `--ref` alone phase the calls in blocks that reads connect.

<img src="docs/assets/crossovers-in-single-reads.png" alt="HiFi reads across three crossovers: reads of the parents stay on one haplotype, reads of the child switch from one to the other" width="100%">

<sub>**Three crossovers seen within single reads.** Each read is coloured by the parental haplotype it matches. Every read of the parent stays on one haplotype. Every read of the haplotype the child received switches from one to the other, within 222, 216 and 56 bp (**a** to **c**). The crossovers were mapped before by [Cechova et al., bioRxiv 2025](https://doi.org/10.64898/2025.12.14.693655) and [Dong et al., Cell 2026](https://doi.org/10.1016/j.cell.2026.11.010). These pictures show the reads and were not made with `tagalign phase`.</sub>

We compared the phase of HG002 with the T2T-Q100 v1.1 assembly-based phasing. With the calls of HG003 and HG004 alone, 79.3% of heterozygous HiFi calls genome-wide were phased, and 0.22% of those were assigned to the wrong parent. Adding the reads on chr20 raised the phased share to 97.8%, with 0.39% assigned to the wrong parent. With the HiFi reads alone on chr20, 97.9% were phased in 356 blocks with an N50 of 436 kb. In a second family, at 39 de novo mutations found earlier, the parent of origin was correct for 33 of 33 SNVs and 6 of 6 indels.

Tested scope: phasing with reads was measured on chr20 and on test regions. Phasing with parents alone was measured genome-wide.

## Accuracy

HG005 did not contribute to training or to the index. Scores are for the autosomes against GIAB v4.2.1, with `hap.py`.

| HG005 | Depth | SNP F1 | Indel F1 |
|---|---:|---:|---:|
| PacBio HiFi | 27.7x | 99.865% | 98.739% |
| Oxford Nanopore R10.4.1 | 28.6x | 99.810% | 94.546% |

Structural variants were scored on NA19240, who also did not contribute, against HGSVC3 with Truvari.

| NA19240 | Depth | SV F1 | After aligning alleles with `truvari refine` (poa) |
|---|---:|---:|---:|
| PacBio HiFi | 30.7x | 80.00% | 85.71% |
| Oxford Nanopore R10.4.1 | 23.7x | 75.73% | 81.96% |

<p align="center">
<img src="docs/assets/snp-f1.png" alt="SNP F1 of HG002 to HG007 from HiFi and Nanopore reads" width="400">
<img src="docs/assets/indel-f1.png" alt="Indel F1 of HG002 to HG007 from HiFi and Nanopore reads" width="400">
<img src="docs/assets/sv-f1.png" alt="Structural variant F1 of TagAlign and of public pbsv and Sniffles2 calls in HG005" width="300">
</p>

<sub>**Accuracy across individuals, and beside public call sets.** **a**, **b**, SNP and indel F1 on the autosomes. Lines are means of the five individuals held out from training: 99.88% and 98.79% from HiFi, 99.80% and 90.94% from Nanopore. HG003 and HG004 are the parents of HG002, the training genome. **e**, F1 for alleles of 50 bp or more in HG005, where a match must have the right length, against his HPRC assembly. This truth set and rule differ from those of the tables above. The public pbsv calls come from other HiFi reads (about 47x, against 27.7x for TagAlign) and an older version, 2.3.0; the Sniffles2 2.0.7 calls come from the same Nanopore flow cell. Against public Clair3 1.0.8 calls from the same flow cells, Nanopore indel F1 was higher in three of the five individuals (by 0.34 to 0.74 points) and lower in two (by 0.53 and 1.49), both of which we had sampled down to 30x.</sub>

<p align="center">
<img src="docs/assets/benchmarks-snps-indels.png" alt="False positives, false negatives and F1 for SNPs and indels: all TagAlign calls, calls at genotype quality 20 or higher, and published tools" width="640">
</p>

<sub>**Errors and F1 for SNPs and indels, with and without a genotype-quality filter.** HiFi, autosomes, mean ± s.d. of the five individuals held out from training, HG003 to HG007, at 27.7x to 30x against GIAB v4.2.1. Keeping calls at `GQ` 20 or higher lowers false positives per 1,000 calls from 1.1 to 0.15 for SNPs and from 11.3 to 0.38 for indels. It raises missed variants per 1,000 from 1.4 to 8.8 and from 13.0 to 104. Gray marks are published scores of other tools on other reads.</sub>

<p align="center">
<img src="docs/assets/benchmarks-svs-repeats.png" alt="False positives, false negatives and F1 for structural variants, and allele-length agreement for repeats: all TagAlign calls, calls at genotype quality 20 or higher, and published tools" width="640">
</p>

<sub>**The same comparison for structural variants and repeats, in HG002.** HG002 trained the SNP and indel networks; we show this genome because the published structural variant and repeat callers were scored on it. Error bars are 95% confidence intervals from 2,000 resamples of 10 Mb blocks. Structural variants are matched to the draft Q100 set with the permissive overlap settings of Sawfish, so the F1 of 98.40% is not comparable with the NA19240 table above, which uses another truth set and other matching settings. At `GQ` 20 or higher, false calls per 1,000 fall from 17.7 to 12.6 and missed variants rise from 14.4 to 250. Among repeats, discordant alleles fall from 12.5 to 4.4 per 1,000 and unreported alleles rise from 0 to 54. Gray marks are published scores on other reads.</sub>

Genotypes on X and Y are less accurate than on the autosomes, and calls in the repeated parts of Y are marked `UnreliableY`. `tagalign call` phases repeats and structural variants within a window; [`tagalign phase`](#11-parent-of-origin-from-parents-local-phase-from-reads) phases all variants together.

## The paper

**TagAlign: unified multi-class variant calling from one pangenome alignment** ([PDF, 148 pages, 30 MB](https://github.com/asulovar/tagalign/raw/main/paper/TagAlign_paper.pdf)) describes the method, its accuracy beside published tools, and its application to the St. Louis and CEPH 1463 families.

## Commands

| Command | What it does |
|---|---|
| `tagalign run` | Reads to BAM and VCF |
| `tagalign download` | Fetches a ready-made index and its reference, checks them, and resumes if interrupted |
| `tagalign align` | Reads to a sorted, indexed BAM |
| `tagalign call` | BAM to VCF, all variant classes |
| `tagalign phase` | Phases a VCF with parents, reads, or both |
| `tagalign index`, `tagalign build-wgs` | Build an index from your own pangenome |
| `tagalign selftest` | Checks the installation |

`tagalign <command> --help` lists every option.

## Acknowledgements

TagAlign rests on data that other groups produced and released. The indexes are built from the pangenome graphs of the Human Pangenome Reference Consortium (BioProject PRJNA730823), funded by the National Human Genome Research Institute. The networks were trained on reads and benchmark variants of HG002 from the Genome in a Bottle Consortium, hosted by NIST, and on HG002 Nanopore reads from the Oxford Nanopore Open Data project (release `giab_2023.05`, CC BY-NC 4.0). Accuracy was measured against Genome in a Bottle v4.2.1 for HG005 and against the Human Genome Structural Variation Consortium phase 3 calls for NA19240. The second reference is the T2T-CHM13v2.0 assembly of the Telomere-to-Telomere Consortium. We thank the participants who consented to open release of their genomes, and the laboratories whose sequencing and assembly made these resources.


[Changes](CHANGELOG.md) · [Report a problem](https://github.com/asulovar/tagalign/issues) · [Contributing](CONTRIBUTING.md) · [License](LICENSE)
