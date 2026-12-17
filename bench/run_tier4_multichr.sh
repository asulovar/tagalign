#!/usr/bin/env bash
set -euo pipefail
# Reproducible Tier 4 HPRC chr21 haplotype scaling (H=1,8,22,44,90), chr22 build,
# and 3-chromosome TAGIDX05 WGS router & align-wgs benchmark (chr20 + chr21 + chr22).

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
DATA="$ROOT/data/tier4_multichr"
OUT="$ROOT/results/tier4_multichr"
mkdir -p "$OUT"

TAGALIGN="$ROOT/target/release/tagalign"

# 1. Haplotype scaling curve on HPRC v1.1 chr21 (0 HG002 walks)
for h in 1 8 22 44 90; do
  /usr/bin/time -v "$TAGALIGN" index \
    --gfa "$DATA/chr21.gfa" \
    --out "$OUT/chr21_h${h}.tidx" \
    --ref-prefix GRCh38 --max-haps "$h" --pfp \
    > "$OUT/chr21_h${h}.log" 2>&1
  echo "DISK_BYTES=$(stat -c%s "$OUT/chr21_h${h}.tidx")" >> "$OUT/chr21_h${h}.log"
  if [[ "$h" != "90" ]]; then
    rm -f "$OUT/chr21_h${h}.tidx"
  fi
done

# 2. Full HPRC v1.1 chr22 build (90 haplotypes)
/usr/bin/time -v "$TAGALIGN" index \
  --gfa "$DATA/chr22.gfa" \
  --out "$OUT/chr22_h90.tidx" \
  --ref-prefix GRCh38 --pfp \
  > "$OUT/chr22_h90.log" 2>&1
echo "DISK_BYTES=$(stat -c%s "$OUT/chr22_h90.tidx")" >> "$OUT/chr22_h90.log"

# 3. 3-chromosome TAGIDX05 WGS index (chr20 + chr21 + chr22, router w=61)
cat > "$OUT/chroms_3chr.tsv" <<EOF
chr20	$ROOT/results/tier2_chr20/work/chr20_h88_v4.tidx
chr21	$OUT/chr21_h90.tidx
chr22	$OUT/chr22_h90.tidx
EOF

/usr/bin/time -v "$TAGALIGN" build-wgs \
  --manifest "$OUT/chroms_3chr.tsv" \
  --out "$OUT/hprc_3chr.wgs" \
  --window 61 > "$OUT/build_wgs.log" 2>&1

# 4. Align 9,000 shuffled real GIAB HG002 HiFi reads (3,000 each from chr20/21/22)
/usr/bin/time -v "$TAGALIGN" align-wgs \
  --wgs "$OUT/hprc_3chr.wgs" \
  --reads "$DATA/hg002_3chr_mixed.fastq" \
  --format sam -t 2 \
  > "$OUT/hg002_3chr.sam" 2> "$OUT/align_wgs_2t.log"

/usr/bin/time -v "$TAGALIGN" align-wgs \
  --wgs "$OUT/hprc_3chr.wgs" \
  --reads "$DATA/hg002_3chr_mixed.fastq" \
  --format paf -t 1 \
  > /dev/null 2> "$OUT/align_wgs_1t.log"

/usr/bin/time -v "$TAGALIGN" align-wgs \
  --wgs "$OUT/hprc_3chr.wgs" \
  --reads "$DATA/hg002_3chr_mixed.fastq" \
  --format paf -t 2 \
  > /dev/null 2> "$OUT/align_wgs_2t_warm.log"
