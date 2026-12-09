#!/usr/bin/env bash
set -euo pipefail
# Reproducible Tier 3 Real NIST GIAB HG002 PacBio Sequel II HiFi benchmark (chr20:15M-27M)
# Runs tagalign, minimap2, and vg giraffe (2 threads, SAM/BAM output), evaluates GIAB v4.2.1
# SNPs/indels via bcftools + eval_giab_chr20.py, and GIAB v5.0q T2T-Q100 SVs via Sniffles2 + Truvari.

THREADS="${1:-2}"
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
DATA="$ROOT/data/tier3_giab_chr20"
OUT="$ROOT/results/tier3_giab_chr20"
T2WORK="$ROOT/results/tier2_chr20/work"
mkdir -p "$OUT/sv"

# 1. Align real GIAB HG002 HiFi reads (24,637 reads, 349.34 Mbp) against full 88-hap chr20 index
/usr/bin/time -v "$ROOT/target/release/tagalign" align \
  --index "$T2WORK/chr20_h88_v4.tidx" \
  --reads "$DATA/hg002_hifi_30x.fastq" \
  --format sam --ref-name chr20 -t "$THREADS" \
  2> "$OUT/tagalign.time.log" \
  | samtools sort -@ "$THREADS" -o "$OUT/tagalign.bam" -
samtools index "$OUT/tagalign.bam"

# 2. Base-by-base GRCh38 audit
samtools view -h "$OUT/tagalign.bam" > /tmp/tagalign_tier3_audit.sam
python3 "$ROOT/bench/audit_sam.py" --sam /tmp/tagalign_tier3_audit.sam --ref "$DATA/chr20.fa"
rm -f /tmp/tagalign_tier3_audit.sam

# 3. GIAB v4.2.1 diploid small-variant evaluation (bcftools PacBio CCS)
python3 "$ROOT/bench/eval_giab_chr20.py" \
  --data-dir "$DATA" \
  --results-dir "$OUT" \
  --threads "$THREADS"

# 4. GIAB v5.0q (T2T-Q100) SV evaluation (Sniffles2 + Truvari default sequence matching)
for tool in tagalign minimap2 vg_giraffe; do
  sniffles --input "$OUT/${tool}.bam" \
    --vcf "$OUT/sv/${tool}.sv.vcf.gz" \
    --reference "$DATA/chr20.fa" \
    --threads "$THREADS"
  rm -rf "$OUT/sv/truvari_${tool}_default"
  truvari bench \
    -b "$DATA/sv/giab_sv_chr20_15_27M.vcf.gz" \
    -c "$OUT/sv/${tool}.sv.vcf.gz" \
    -f "$DATA/chr20.fa" \
    --includebed "$DATA/sv/giab_sv_chr20_15_27M.bed" \
    --passonly \
    -o "$OUT/sv/truvari_${tool}_default"
done
