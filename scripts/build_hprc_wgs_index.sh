#!/usr/bin/env bash
# ==============================================================================
# TagAlign — One-Command HPRC v1.1 GRCh38 25-Shard WGS Index Builder (TAGIDX06)
#
# Downloads the 24 public HPRC v1.1 minigraph-cactus GRCh38 chromosome graphs
# (+ optional GRCh38 linear decoy-sink shard), builds all 25 TAGIDX06 .tidx
# shards in parallel, and compiles the 25-shard TAGRTR01 WGS router.
#
# Requirements:
#   - tagalign release binary (built automatically via cargo if absent)
#   - curl, vg (installed automatically locally if absent), python3
#   - Disk: ~110 GiB free (~88 GiB final index + ~15 GiB transient scratch)
#   - RAM: ~20 GiB per parallel worker (default -p 2 -> ~40 GiB; -p 4 -> ~80 GiB)
#
# Usage:
#   bash scripts/build_hprc_wgs_index.sh \
#     --out-dir ./hprc_v1.1_tagalign \
#     [--parallel 4] [--ref-fa /path/to/GRCh38.fa] [--tag-rate 16]
# ==============================================================================
set -euo pipefail

OUT_DIR="./hprc_v1.1_tagalign"
PARALLEL=2
REF_FA=""
TAG_RATE=16

while [[ $# -gt 0 ]]; do
  case "$1" in
    --out-dir|-o) OUT_DIR="$2"; shift 2 ;;
    --parallel|-p) PARALLEL="$2"; shift 2 ;;
    --ref-fa|-r) REF_FA="$2"; shift 2 ;;
    --tag-rate) TAG_RATE="$2"; shift 2 ;;
    -h|--help) sed -n '2,22p' "$0"; exit 0 ;;
    *) echo "Unknown argument: $1" >&2; exit 2 ;;
  esac
done

REPO_DIR="$(cd "$(dirname "$0")/.." && pwd)"
mkdir -p "$OUT_DIR"/{shards,tmp,logs,bin}

TAGALIGN="$REPO_DIR/target/release/tagalign"
if [[ ! -x "$TAGALIGN" ]]; then
  echo ">>> Building TagAlign release binary..."
  (cd "$REPO_DIR" && cargo build --release --locked)
fi

VG_BIN="$(command -v vg || true)"
if [[ -z "$VG_BIN" ]]; then
  VG_BIN="$OUT_DIR/bin/vg"
  if [[ ! -x "$VG_BIN" ]]; then
    echo ">>> Downloading vg v1.68.0 for .vg -> .gfa conversion..."
    curl -sfL --retry 5 "https://github.com/vgteam/vg/releases/download/v1.68.0/vg" -o "$VG_BIN"
    chmod +x "$VG_BIN"
  fi
fi

HPRC_BASE="https://s3-us-west-2.amazonaws.com/human-pangenomics/pangenomes/freeze/freeze1/minigraph-cactus/hprc-v1.1-mc-grch38/hprc-v1.1-mc-grch38.chroms"
CHROMS=(chr1 chr2 chr3 chr4 chr5 chr6 chr7 chr8 chr9 chr10 chr11 chr12 \
        chr13 chr14 chr15 chr16 chr17 chr18 chr19 chr20 chr21 chr22 chrX chrY)

build_shard() {
  local chr="$1"
  local tidx="$OUT_DIR/shards/${chr}.tidx"
  if [[ -s "$tidx" ]]; then
    echo "[$chr] Exists ($(du -h "$tidx" | cut -f1)), skipping."
    return 0
  fi
  local vg_f="$OUT_DIR/tmp/${chr}.vg"
  local gfa_f="$OUT_DIR/tmp/${chr}.gfa"
  echo "[$chr] Downloading & converting HPRC v1.1 ${chr}.vg..."
  curl -sfL --retry 5 "${HPRC_BASE}/${chr}.vg" -o "$vg_f"
  "$VG_BIN" convert -f "$vg_f" > "$gfa_f"
  rm -f "$vg_f"
  echo "[$chr] Indexing TAGIDX06 shard (--tag-rate $TAG_RATE)..."
  "$TAGALIGN" index \
    --gfa "$gfa_f" \
    --ref-prefix GRCh38 \
    --tag-rate "$TAG_RATE" \
    --out "$tidx" \
    2> "$OUT_DIR/logs/index_${chr}.log"
  rm -f "$gfa_f"
  echo "[$chr] Built $tidx ($(du -h "$tidx" | cut -f1))"
}
export -f build_shard
export OUT_DIR HPRC_BASE VG_BIN TAGALIGN TAG_RATE

echo ">>> Building 24 HPRC v1.1 chromosome shards (parallel=$PARALLEL, tag_rate=$TAG_RATE)..."
printf "%s\n" "${CHROMS[@]}" | xargs -n 1 -P "$PARALLEL" bash -c 'build_shard "$1"' _

MANIFEST="$OUT_DIR/wgs_chroms.tsv"
: > "$MANIFEST"
for c in "${CHROMS[@]}"; do
  printf "%s\t%s\n" "$c" "shards/${c}.tidx" >> "$MANIFEST"
done

if [[ -n "$REF_FA" ]]; then
  echo ">>> Building 25th linear GRCh38 decoy-sink shard (chrUn_decoys) from $REF_FA..."
  DECOY_GFA="$OUT_DIR/tmp/chrUn_decoys.gfa"
  DECOY_TIDX="$OUT_DIR/shards/chrUn_decoys.tidx"
  python3 "$REPO_DIR/scripts/build_decoy_shard.py" \
    --ref "$REF_FA" \
    --out-gfa "$DECOY_GFA" \
    --contig-name chrUn_decoys
  "$TAGALIGN" index \
    --gfa "$DECOY_GFA" \
    --ref-prefix GRCh38 \
    --tag-rate "$TAG_RATE" \
    --out "$DECOY_TIDX" \
    2> "$OUT_DIR/logs/index_chrUn_decoys.log"
  rm -f "$DECOY_GFA"
  printf "chrUn_decoys\tshards/chrUn_decoys.tidx\n" >> "$MANIFEST"
else
  echo ">>> No --ref-fa supplied; skipping optional 25th decoy-sink shard."
fi

echo ">>> Building WGS router..."
WGS_OUT="$OUT_DIR/hprc_v1.1.wgs"
"$TAGALIGN" build-wgs --manifest "$MANIFEST" --out "$WGS_OUT" 2> "$OUT_DIR/logs/build_wgs.log"
rm -rf "$OUT_DIR/tmp"

echo "============================================================"
echo "Done! Align long reads with:"
echo "  $TAGALIGN align-wgs --wgs $WGS_OUT --reads reads.fastq.gz -x hifi --format sam --MD -t \$(nproc) | samtools sort -o aligned.bam -"
echo "============================================================"
