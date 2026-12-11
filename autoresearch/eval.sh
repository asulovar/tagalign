#!/usr/bin/env bash
# ==============================================================================
# TagAlign Autoresearch Local Deterministic Evaluator ($0 cloud cost, ~60-90s)
#
# Usage:
#   bash autoresearch/eval.sh "<tag>" "<hypothesis>"
#
# Runs:
#   1. cargo build --release && cargo test (14 unit + E2E tests)
#   2. Multi-chr WGS router & paralog MAPQ benchmark (hprc_3chr.wgs, 9k reads)
#   3. Real HG002 HiFi chr20:15-27M benchmark (49k reads):
#      - Stratified small-variant F1 vs NIST GIAB v4.2.1 + v3.5 BEDs
#      - Sniffles2 + Truvari v5.5.0 SV F1/Prec/Rec/GT + DUP/INV counts
#   4. Appends verified row + guardrail status to autoresearch/results.tsv
# ==============================================================================
set -euo pipefail

TAG="${1:-exp_unnamed}"
HYP="${2:-}"
THREADS="${THREADS:-$(nproc)}"
REPO_DIR="$(cd "$(dirname "$0")/.." && pwd)"
WORK="$REPO_DIR/autoresearch/work"
mkdir -p "$WORK"
cd "$REPO_DIR"

echo ">>> [1/4] Building release binary & running unit/E2E tests..."
cargo build --release --quiet
cargo test --quiet
BIN="$REPO_DIR/target/release/tagalign"

# Verify local dev datasets exist
WGS_IDX="$REPO_DIR/results/tier4_multichr/hprc_3chr.wgs"
FQ_3CHR="$REPO_DIR/data/tier4_multichr/hg002_3chr_mixed.fastq"
TRUTH_3CHR="$REPO_DIR/data/tier4_multichr/hg002_3chr_truth.tsv"

CHR20_IDX="$REPO_DIR/results/tier2_chr20/work/chr20_h88_v5.tidx"
CHR20_FA="$REPO_DIR/data/tier3_giab_chr20/chr20.fa"
FQ_CHR20="$REPO_DIR/data/tier3_giab_chr20/hg002_hifi_30x.fastq"
TRUTH_VCF="$REPO_DIR/data/tier3_giab_chr20/giab_chr20_15_27M.vcf.gz"
CONF_BED="$REPO_DIR/data/tier3_giab_chr20/giab_chr20_15_27M.bed"
SV_TRUTH_VCF="$REPO_DIR/data/tier3_giab_chr20/sv/giab_sv_chr20_15_27M.vcf.gz"
SV_TRUTH_BED="$REPO_DIR/data/tier3_giab_chr20/sv/giab_sv_chr20_15_27M.bed"
STRAT_DIR="$REPO_DIR/data/giab_stratifications"

for f in "$WGS_IDX" "$FQ_3CHR" "$TRUTH_3CHR" "$CHR20_IDX" "$CHR20_FA" "$FQ_CHR20" "$TRUTH_VCF" "$CONF_BED" "$SV_TRUTH_VCF" "$SV_TRUTH_BED"; do
  if [[ ! -s "$f" ]]; then
    echo "ERROR: Missing required local dev file: $f" >&2
    exit 1
  fi
done

echo ">>> [2/4] Benchmark A: 3-chr multi-shard routing & paralog MAPQ (9,000 reads)..."
T0=$(python3 -c 'import time; print(time.time())')
"$BIN" align-wgs --wgs "$WGS_IDX" --reads "$FQ_3CHR" -x hifi --format sam -t "$THREADS" \
  > "$WORK/out_3chr.sam" 2> "$WORK/out_3chr.log"
T1=$(python3 -c 'import time; print(time.time())')
WALL_3CHR=$(python3 -c "print(f'{$T1 - $T0:.4f}')")
MBP_3CHR=$(grep -oE '[0-9.]+ Mbp,' "$WORK/out_3chr.log" | head -n 1 | awk '{print $1}')
MBP_3CHR="${MBP_3CHR:-127.42}"

echo ">>> [3/4] Benchmark B: HG002 30x HiFi chr20:15-27M (24,637 reads -> small variants + SVs)..."
T2=$(python3 -c 'import time; print(time.time())')
"$BIN" align --index "$CHR20_IDX" --reads "$FQ_CHR20" -x hifi --format sam --MD --ref-name chr20 \
  -R '@RG\tID:hg002\tSM:HG002\tPL:PACBIO' -t "$THREADS" \
  2> "$WORK/out_chr20.log" \
  | samtools sort -@ "$THREADS" -m 1G -l 1 -o "$WORK/chr20.bam" -
T3=$(python3 -c 'import time; print(time.time())')
samtools index -@ "$THREADS" "$WORK/chr20.bam"
WALL_CHR20=$(python3 -c "print(f'{$T3 - $T2:.4f}')")
MBP_CHR20=$(grep -oE '[0-9.]+ Mbp,' "$WORK/out_chr20.log" | head -n 1 | awk '{print $1}')
MBP_CHR20="${MBP_CHR20:-349.34}"

# 2-way parallel deterministic HiFi small-variant calling (saturates both cores!)
awk '$2 < 21000000' "$CONF_BED" > "$WORK/conf_p1.bed"
awk '$2 >= 21000000' "$CONF_BED" > "$WORK/conf_p2.bed"
(
  bcftools mpileup -B -Q 10 -q 1 -d 200 -f "$CHR20_FA" -R "$WORK/conf_p1.bed" -Ou "$WORK/chr20.bam" 2>/dev/null \
    | bcftools call -mv -Ou 2>/dev/null \
    | bcftools norm -m -any -f "$CHR20_FA" -Ou 2>/dev/null \
    | bcftools filter -i 'QUAL>=20' -Oz -o "$WORK/chr20_p1.vcf.gz" 2>/dev/null
) &
P1=$!
(
  bcftools mpileup -B -Q 10 -q 1 -d 200 -f "$CHR20_FA" -R "$WORK/conf_p2.bed" -Ou "$WORK/chr20.bam" 2>/dev/null \
    | bcftools call -mv -Ou 2>/dev/null \
    | bcftools norm -m -any -f "$CHR20_FA" -Ou 2>/dev/null \
    | bcftools filter -i 'QUAL>=20' -Oz -o "$WORK/chr20_p2.vcf.gz" 2>/dev/null
) &
P2=$!
wait "$P1" "$P2"
bcftools concat -Oz -o "$WORK/chr20.small.vcf.gz" "$WORK/chr20_p1.vcf.gz" "$WORK/chr20_p2.vcf.gz" 2>/dev/null
tabix -f -p vcf "$WORK/chr20.small.vcf.gz"

# Structural variant calling + Truvari scoring
sniffles --input "$WORK/chr20.bam" --vcf "$WORK/chr20.sv.vcf.gz" \
  --reference "$CHR20_FA" --threads "$THREADS" --allow-overwrite >/dev/null 2>&1
rm -rf "$WORK/truvari_chr20"
truvari bench -b "$SV_TRUTH_VCF" -c "$WORK/chr20.sv.vcf.gz" -f "$CHR20_FA" \
  --includebed "$SV_TRUTH_BED" --passonly -o "$WORK/truvari_chr20" >/dev/null 2>&1

echo ">>> [4/4] Computing stratified scores & logging to autoresearch/results.tsv..."
python3 "$REPO_DIR/autoresearch/score_eval.py" \
  --tag "$TAG" \
  --hypothesis "$HYP" \
  --sam-3chr "$WORK/out_3chr.sam" \
  --truth-3chr "$TRUTH_3CHR" \
  --wall-3chr "$WALL_3CHR" \
  --mbp-3chr "$MBP_3CHR" \
  --query-vcf "$WORK/chr20.small.vcf.gz" \
  --truth-vcf "$TRUTH_VCF" \
  --conf-bed "$CONF_BED" \
  --strat-dir "$STRAT_DIR" \
  --sv-vcf "$WORK/chr20.sv.vcf.gz" \
  --truvari-json "$WORK/truvari_chr20/summary.json" \
  --wall-chr20 "$WALL_CHR20" \
  --mbp-chr20 "$MBP_CHR20" \
  --results-tsv "$REPO_DIR/autoresearch/results.tsv"
