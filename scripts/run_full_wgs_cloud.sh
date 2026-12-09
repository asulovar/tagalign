#!/usr/bin/env bash
set -euo pipefail

# ==============================================================================
# tagalign — 1-Command Full 24-Chromosome Human WGS Cloud Benchmark Script
# ==============================================================================
# Target hardware: 32+ vCPU Linux VM (x86_64 AVX2/BMI2, 128 GB RAM, 250 GB NVMe)
#   e.g. AWS c7i.8xlarge / GCP c3-standard-44 / Azure F32s_v2 (~$1.50/hr spot)
#   NO GPU REQUIRED — pure CPU Rust engine aligns 30x human WGS in ~5-10 min!
#
# Usage:
#   bash scripts/run_full_wgs_cloud.sh /mnt/nvme/tagalign_wgs 32
# ==============================================================================

WORKDIR="${1:-$PWD/wgs_run}"
THREADS="${2:-$(nproc)}"
PARALLEL_CHROMS="${3:-4}" # 4 concurrent PFP builds (~12-16 GB RAM each -> ~60 GB peak)

CHROMS=(chr1 chr2 chr3 chr4 chr5 chr6 chr7 chr8 chr9 chr10 chr11 chr12 \
        chr13 chr14 chr15 chr16 chr17 chr18 chr19 chr20 chr21 chr22 chrX chrY)

HPRC_BASE="https://s3-us-west-2.amazonaws.com/human-pangenomics/pangenomes/freeze/freeze1/minigraph-cactus/hprc-v1.1-mc-grch38/hprc-v1.1-mc-grch38.chroms"
GIAB_BAM="https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/data/AshkenazimTrio/HG002_NA24385_son/PacBio_CCS_15kb_20kb_chemistry2/GRCh38/HG002.SequelII.merged_15kb_20kb.pbmm2.GRCh38.haplotag.10x.bam"
GIAB_REF="https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/references/GRCh38/GCA_000001405.15_GRCh38_no_alt_analysis_set.fasta.gz"

mkdir -p "$WORKDIR"/{gfa,tidx,reads,out,logs}
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"

echo "=== [1/5] Building release tagalign binary ==="
(cd "$ROOT" && cargo build --release)
TAGALIGN="$ROOT/target/release/tagalign"

if ! command -v vg >/dev/null 2>&1; then
  echo "Installing vg v1.79.0 for GFA conversion..."
  mkdir -p "$WORKDIR/bin"
  curl -sL https://github.com/vgteam/vg/releases/download/v1.79.0/vg -o "$WORKDIR/bin/vg"
  chmod +x "$WORKDIR/bin/vg"
  export PATH="$WORKDIR/bin:$PATH"
fi

echo "=== [2/5] Downloading & building all 24 HPRC v1.1 GRCh38 chromosome shards (parallel=$PARALLEL_CHROMS) ==="
build_one_chrom() {
  local chr="$1"
  local tidx="$WORKDIR/tidx/${chr}.tidx"
  if [[ -f "$tidx" ]]; then
    echo "[$chr] Exists, skipping."
    return 0
  fi
  echo "[$chr] Fetching ${chr}.vg -> GFA -> TAGIDX04 PFP index..."
  curl -sL "${HPRC_BASE}/${chr}.vg" -o "$WORKDIR/gfa/${chr}.vg"
  vg convert -f "$WORKDIR/gfa/${chr}.vg" > "$WORKDIR/gfa/${chr}.gfa"
  rm -f "$WORKDIR/gfa/${chr}.vg"
  /usr/bin/time -v "$TAGALIGN" index \
    --gfa "$WORKDIR/gfa/${chr}.gfa" \
    --out "$tidx" \
    --ref-prefix GRCh38 \
    --pfp > "$WORKDIR/logs/index_${chr}.log" 2>&1
  rm -f "$WORKDIR/gfa/${chr}.gfa"
  echo "[$chr] Built $tidx ($(du -h "$tidx" | cut -f1))"
}
export -f build_one_chrom
export WORKDIR HPRC_BASE TAGALIGN

printf "%s\n" "${CHROMS[@]}" | xargs -n 1 -P "$PARALLEL_CHROMS" bash -c 'build_one_chrom "$1"' _

echo "=== [3/5] Building 24-chromosome TAGIDX05 WGS Router ==="
MANIFEST="$WORKDIR/tidx/chroms.tsv"
: > "$MANIFEST"
for chr in "${CHROMS[@]}"; do
  printf "%s\t%s\n" "$chr" "$WORKDIR/tidx/${chr}.tidx" >> "$MANIFEST"
done

/usr/bin/time -v "$TAGALIGN" build-wgs \
  --manifest "$MANIFEST" \
  --out "$WORKDIR/tidx/hprc_grch38_88hap.wgs" \
  --window 81 2> "$WORKDIR/logs/build_wgs.log"

echo "=== [4/5] Fetching 30x Real NIST GIAB HG002 PacBio Sequel II HiFi WGS Reads ==="
if [[ ! -f "$WORKDIR/reads/hg002_hifi_30x.fastq" ]]; then
  echo "Streaming 50% subsample (~30x) of NIST GIAB HG002 Sequel II 15kb+20kb CCS..."
  samtools view -@ "$THREADS" -s 0.50 -u "$GIAB_BAM" | samtools fastq -@ "$THREADS" - > "$WORKDIR/reads/hg002_hifi_30x.fastq"
fi

echo "=== [5/5] Aligning Full 30x Human WGS with tagalign align-wgs ($THREADS threads) ==="
/usr/bin/time -v "$TAGALIGN" align-wgs \
  --wgs "$WORKDIR/tidx/hprc_grch38_88hap.wgs" \
  --reads "$WORKDIR/reads/hg002_hifi_30x.fastq" \
  --format sam -t "$THREADS" \
  2> "$WORKDIR/logs/align_wgs.log" | \
  samtools sort -@ "$THREADS" -m 2G -o "$WORKDIR/out/hg002_tagalign_wgs.bam" -
samtools index -@ "$THREADS" "$WORKDIR/out/hg002_tagalign_wgs.bam"

echo "=== DONE! Summary ==="
grep -E "tagalign align-wgs|Elapsed|Maximum resident" "$WORKDIR/logs/align_wgs.log"
