#!/usr/bin/env bash
set -euo pipefail

# Tier 2 Benchmark Setup: HPRC v1.1 GRCh38 chr20 (90 haplotypes, ~64 Mb)
# Downloads chr20.vg from HPRC S3 (free egress), converts to GFA/GBZ,
# holds out one diploid sample (HG00438) for strict Leave-One-Out HiFi simulation.

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
DATA="$ROOT/data/tier2_chr20"
VG="$ROOT/bin/vg"
mkdir -p "$DATA"

CHR20_URL="https://s3-us-west-2.amazonaws.com/human-pangenomics/pangenomes/freeze/freeze1/minigraph-cactus/hprc-v1.1-mc-grch38/hprc-v1.1-mc-grch38.chroms/chr20.vg"

if [[ ! -f "$DATA/chr20.vg" ]]; then
  echo "Downloading HPRC v1.1 chr20.vg (~1.28 GB)..."
  curl -L --progress-bar "$CHR20_URL" -o "$DATA/chr20.vg"
fi

if [[ ! -f "$DATA/chr20_full.gfa" ]]; then
  echo "Converting chr20.vg -> chr20_full.gfa..."
  "$VG" convert -f "$DATA/chr20.vg" > "$DATA/chr20_full.gfa"
fi

echo "Done fetching Tier 2 chr20! Next: run LOO filter + simulate_hifi.py on held-out sample."
