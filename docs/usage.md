# From FASTQ to a sorted BAM

[TagAlign](../README.md) · [Benchmark conditions](benchmarks.md) · [CLI options](#command-reference)

Run these commands from a TagAlign checkout after `cargo build --release --locked`. The [small example](../README.md#try-the-example) works without a human reference download.

## Build the human pangenome index once

The [HPRC builder](../scripts/build_hprc_wgs_index.sh) downloads the 24 HPRC v1.1 Minigraph–Cactus graphs for chr1–22, X and Y. It converts each graph to GFA, builds one index per chromosome and creates a chromosome router. A sample can reuse this index without a new graph build.

Plan for about **110 GiB of free disk** and **20–21 GiB of RAM per concurrent build worker**. The script uses Bash, curl and vg. If vg is missing, it downloads v1.68.0 into the output directory. Python 3 is required for the optional decoy step.

```bash
bash scripts/build_hprc_wgs_index.sh \
  --out-dir ./hprc_v1.1_tagalign --parallel 2 \
  --ref-fa /path/to/GRCh38.fa
```

Replace the FASTA path with your reference. Passing `--ref-fa` adds a 25th index for decoys, as in the whole-genome benchmark. Omit that line and the preceding backslash for a primary-chromosome build.

**Mitochondrial reads.** The primary graphs exclude chrM. If the decoy index includes chrM, reads assigned to it are reported as unmapped (FLAG 4). This setup does not support mitochondrial variant calling.

The builder writes `hprc_v1.1.wgs`, `hprc_v1.1.wgs.router` and `shards/*.tidx` under the output directory. Keep their relative paths together when moving the index. The script skips existing nonempty chromosome indexes. Use a fresh directory when changing inputs or index parameters.

## Align each sample

The following Bash example assumes you have `samtools` on your path. Replace the FASTQ and read-group fields with your own. In the 90-haplotype benchmark, peak memory for the aligner alone was 82.69 GiB. Allow additional memory and disk for sorting.

```bash
set -o pipefail
./target/release/tagalign align-wgs \
  --wgs ./hprc_v1.1_tagalign/hprc_v1.1.wgs \
  --reads sample.fastq.gz -x hifi -t 24 --format sam --MD \
  -R '@RG\tID:sample_hifi\tSM:sample\tPL:PACBIO' \
  | samtools sort -@ 4 -o sample.bam - &&
samtools index sample.bam
```

| Reads | Preset | Example read-group platform |
| :--- | :--- | :--- |
| PacBio HiFi / CCS | `-x hifi` | `PL:PACBIO` |
| Oxford Nanopore R10.4.1 simplex | `-x ont` | `PL:ONT` |
| Oxford Nanopore R10.4.1 duplex | `-x ont-duplex` | `PL:ONT` |

Reads can be FASTQ, FASTA or BAM (unaligned or aligned), gzipped or not. TagAlign detects the format from the content. Gzip is decoded in-process; if bgzip or pigz is on your `PATH`, TagAlign uses it for faster parallel decompression. From a BAM, secondary and supplementary records are skipped and reverse-strand records are restored to the sequenced orientation, but tags such as `MM`/`ML` are not carried over. CRAM is not supported. To read from standard input, use `--reads -`. `align` and `align-wgs` are interchangeable: each accepts a `.tidx` or a `.wgs` index. Without `-t`, TagAlign uses every available core. Use `--format paf` for PAF output without the BAM pipeline.

## Interpret a record

| Field or option | Meaning |
| :--- | :--- |
| `ph:Z:` | Indexed haplotype path or fragment and interval selected for this read. It does not assign the read to a phased sample haplotype. |
| `hn:i:` | Edit count on the selected haplotype before projection. |
| `--MD` | Request the SAM MD tag for the projected alignment. |
| `--no-supplementary` | Disable split-read supplementary records. By default these carry FLAG 2048 and reciprocal SA tags. |
| `--secondary N` | Emit up to N alternative alignments with FLAG 256. The default is zero. |

In the [bundled example](../README.md#try-the-example), `read_09_hap2_fwd` has a `120I` in its reference CIGAR. With the beta defaults, its `ph` tag identifies the REF walk. The CIGAR describes the insertion relative to the reference, regardless of the selected walk.

TagAlign reports linear coordinates. Inspect the [two-SNP example](../benchmarks/bubble_locus/snp_evidence) for a case where the underlying read sequence and the bases displayed on GRCh38 differ after projection.

## Use your own GFA

For one chromosome, provide the appropriate reference prefix and use `align` with its `.tidx` file. The example assumes the GFA contains GRCh38 and named haplotype walks.

```bash
mkdir -p shards
bin=./target/release/tagalign
"$bin" index --gfa chr20.gfa --ref-prefix GRCh38 \
  --tag-rate 16 --pfp --out shards/chr20.tidx

"$bin" align --index shards/chr20.tidx --reads chr20.fastq.gz \
  --ref-name chr20 -x hifi -t 8 --format sam --MD > chr20.sam
```

For a custom whole-genome panel, build the other chromosome indexes the same way. To add a decoy index, run the [decoy builder](../scripts/build_decoy_shard.py) before assembling the manifest.

```bash
python3 scripts/build_decoy_shard.py \
  --ref GRCh38.fa --out-gfa shards/chrUn_decoys.gfa
./target/release/tagalign index --gfa shards/chrUn_decoys.gfa \
  --ref-prefix GRCh38 --out shards/chrUn_decoys.tidx
```

Use a tab-separated manifest with one chromosome name and one index path per line. The following Bash snippet assumes all 24 primary indexes are in `shards/`. Each relative path is resolved from the manifest directory.

```bash
(
  for chrom in chr{1..22} chrX chrY; do
    printf '%s\t%s.tidx\n' "$chrom" "$chrom"
  done
  if [[ -s shards/chrUn_decoys.tidx ]]; then
    printf 'chrUn_decoys\tchrUn_decoys.tidx\n'
  fi
) > shards/chroms.tsv

./target/release/tagalign build-wgs --manifest shards/chroms.tsv \
  --out shards/custom.wgs --window 61
```

Use `--wgs shards/custom.wgs` in the alignment example above.

## Command reference

```bash
./target/release/tagalign --help
./target/release/tagalign --version
cargo test --release --locked
```

The cloud benchmark scripts keep uploads and shutdown disabled by default. Review `--gcs-out`, `--include-reads` and `--poweroff` before running them. See the [release notes](../CHANGELOG.md) for version-specific behavior.
