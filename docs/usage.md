# Usage guide

[TagAlign](../README.md) · [Changes](../CHANGELOG.md)

Every command prints its options with `--help`. This page covers three subjects the README points to: the GPU for variant calling, the classes of structural variant in the VCF file, and a whole-genome index built from your own graphs.

## Run the SNP and indel networks on an NVIDIA GPU

`tagalign call` and `tagalign run` take `--device gpu`, `--device cpu` or `--device auto` (the default). With `auto`, TagAlign uses an NVIDIA GPU when it finds one together with ONNX Runtime, and the CPU otherwise. On HG005 chr20 the GPU and the CPU gave the same genotype at every record (112,917 HiFi, 109,341 ONT); QUAL differed by 0.1 at about ten records per run.

The GPU route needs ONNX Runtime 1.17 or newer with CUDA on the machine. TagAlign loads it when it starts and does not ship it.

```bash
pip install --target ort 'onnxruntime-gpu[cuda,cudnn]'
export ORT_DYLIB_PATH=$PWD/ort/onnxruntime/capi
tagalign call --bam sample.bam --ref GRCh38.fa -x hifi --device gpu -o sample.vcf.gz
```

`ORT_DYLIB_PATH` names the ONNX Runtime library or the folder that holds it. At the start of a GPU run TagAlign scores a few sites on the GPU and on the CPU and compares the two. With `--device auto` it uses the CPU and says so when no GPU can be used.

`--gpu` on `align` is separate: it moves the alignment step to the GPU and needs a build with `cargo build --release --features cuda` and the CUDA toolkit.

## Classes of structural variant

Each structural variant carries `SVTYPE` and a finer `SVCLASS` in its INFO field.

| `SVCLASS` | Meaning |
| :--- | :--- |
| `DEL` | Deletion |
| `NOVEL_INS` | Insertion of sequence that is not a copy of the flanking reference |
| `DUP_TANDEM` | Tandem duplication |
| `STR_EXP`, `STR_CON` | Expansion or contraction of a short tandem repeat |
| `VNTR_EXP`, `VNTR_CON` | Expansion or contraction of a tandem repeat with a longer unit |
| `INV` | Inversion |
| `SPLIT_DEL` | Deletion found from reads that align in two parts |
| `BND` | Breakend: a junction to another position, with `MATECHROM` and `MATEPOS` |
| `COMPLEX` | More than one of the above at one site |

`bcftools view -i 'SVCLASS~"VNTR"' sample.vcf.gz` lists one class. `HAP_SUPPORT` gives the supporting reads on the two haplotypes.

## Join chromosomes into a whole-genome index

Build one index per chromosome from its GFA file, with the same reference prefix:

```bash
mkdir -p shards
for chrom in chr{1..22} chrX chrY; do
  tagalign index --gfa $chrom.gfa --ref-prefix GRCh38 --out shards/$chrom.tidx
done
```

Then list them in a tab-separated file, one chromosome name and one index path per line, and join them. A relative path is read from the folder of the list.

```bash
for chrom in chr{1..22} chrX chrY; do
  printf '%s\t%s.tidx\n' "$chrom" "$chrom"
done > shards/chroms.tsv

tagalign build-wgs --manifest shards/chroms.tsv --out shards/custom.wgs
tagalign run --reads reads.fastq.gz --index shards/custom.wgs --ref GRCh38.fa --out results
```

Keep `custom.wgs`, its `.router` file and the `.tidx` files together when you move the index. A graph may hold up to 512 haplotypes.

## Read formats

Reads can be FASTQ, FASTA or BAM, gzipped or not; TagAlign tells the format from the content. From a BAM file, secondary and supplementary records are skipped and methylation tags are not carried over. CRAM is not supported. `--reads -` reads standard input.

| Reads | Preset |
| :--- | :--- |
| PacBio HiFi | `-x hifi` |
| Oxford Nanopore R10.4.1 simplex | `-x ont` |
| Oxford Nanopore R10.4.1 duplex | `-x ont-duplex` |
