#!/usr/bin/env bash
# ==============================================================================
# TagAlign v2.2.0-beta — Clean End-to-End TAGIDX06 + Full 30x HG002 WGS Pass
#
# Rebuilds ALL 24 HPRC v1.1 chromosome shards + 25th GRCh38 decoy-sink shard
# using the v2.2.0-beta TAGIDX06 format (with explicit fragment-boundary
# SYM_SEP / FragMeta isolation), rebuilds the 25-shard TAGRTR01 router,
# aligns full 30x HG002 PacBio HiFi WGS, audits 50k real WGS alignments with
# bench/audit_sam.py --require-md, and runs DeepVariant 1.8.0 + hap.py v0.3.12
# + Sniffles2 + Truvari v5.5.0 (NIST CMRG v1.00 + GIAB v5.0q WGS).
#
# Safety defaults: NO cloud upload, NO VCF/read upload, NO poweroff, and NO
# early-abort speed gate unless explicitly opted in via CLI flags.
#
# Usage:
#   bash scripts/run_v22_beta_cloud_pass.sh \
#     [--threads 32] [--parallel-shards 6] [--work-dir "$HOME/wgs_work"] \
#     [--replace-old-shards] [--gcs-out gs://YOUR_BUCKET/wgs_v22_beta] \
#     [--include-reads] [--poweroff] [--speed-gate-min 75]
# ==============================================================================
set -euo pipefail

export PATH="$HOME/bioenv/bin:$HOME/.local/bin:$HOME/.cargo/bin:$PATH"
THREADS=32
PARALLEL_SHARDS=6
WORK_DIR="$HOME/wgs_work"
REPLACE_OLD_SHARDS=0
GCS_OUT=""
INCLUDE_READS=0
ALLOW_POWEROFF=0
SPEED_GATE_MIN=0

while [[ $# -gt 0 ]]; do
  case "$1" in
    --threads|-t) THREADS="$2"; shift 2 ;;
    --parallel-shards|-p) PARALLEL_SHARDS="$2"; shift 2 ;;
    --work-dir|-w) WORK_DIR="$2"; shift 2 ;;
    --replace-old-shards) REPLACE_OLD_SHARDS=1; shift ;;
    --gcs-out) GCS_OUT="$2"; shift 2 ;;
    --include-reads) INCLUDE_READS=1; shift ;;
    --poweroff|--auto-shutdown) ALLOW_POWEROFF=1; shift ;;
    --speed-gate-min) SPEED_GATE_MIN="$2"; shift 2 ;;
    -h|--help)
      sed -n '2,22p' "$0"; exit 0 ;;
    *)
      echo "Unknown argument: $1" >&2
      exit 2 ;;
  esac
done

REPO_DIR="$(cd "$(dirname "$0")/.." && pwd)"
OUT_DIR="$WORK_DIR/benchmarks_wgs_v22"
SHARD_DIR="$WORK_DIR/shards_v22"
GFA_TMP="$WORK_DIR/gfa_v22_tmp"
# shellcheck source=scripts/cloud_safety_lib.sh
source "$REPO_DIR/scripts/cloud_safety_lib.sh"

mkdir -p "$WORK_DIR"/{bams,dv,happy,sv,logs,igv_slices,annot,bin} "$OUT_DIR" "$SHARD_DIR" "$GFA_TMP"
exec > >(tee -a "$OUT_DIR/v22_beta_cloud_pass.log") 2>&1

cleanup_and_shutdown() {
  local rc=$?
  rm -rf "$GFA_TMP" || true
  tagalign_safe_exit_hook "$rc" "TagAlign v2.2.0-beta Pass" "$WORK_DIR" "$OUT_DIR" "$GCS_OUT" "$INCLUDE_READS" "$ALLOW_POWEROFF"
}
trap cleanup_and_shutdown EXIT

echo "============================================================"
echo "TagAlign v2.2.0-beta Clean TAGIDX06 + Full 30x HG002 WGS Pass"
echo "Host: $(hostname) | CPUs: $THREADS | Parallel shard builds: $PARALLEL_SHARDS | RAM: $(free -h | awk '/Mem:/{print $2}')"
echo "Disk free on $WORK_DIR: $(df -h "$WORK_DIR" | awk 'NR==2{print $4 " free / " $2 " total"}')"
echo "Work dir: $WORK_DIR | Out dir: $OUT_DIR | GCS out: ${GCS_OUT:-none} | Poweroff: $ALLOW_POWEROFF"
echo "Started: $(date -u)"
echo "============================================================"

# 0. Build release binary (locked) and record exact provenance & tool versions
cd "$REPO_DIR"
cargo build --release --locked
TAGALIGN="$REPO_DIR/target/release/tagalign"

{
  echo "timestamp_utc=$(date -u +%Y-%m-%dT%H:%M:%SZ)"
  echo "git_commit=$(git rev-parse HEAD)"
  echo "git_status_dirty=$(git status --porcelain | wc -l)"
  echo "tagalign=$("$TAGALIGN" --version)"
  echo "samtools=$(samtools --version | head -n 1)"
  echo "sniffles=$(sniffles --version 2>&1 | head -n 1 || echo missing)"
  echo "truvari=$(truvari version 2>&1 | head -n 1 || echo missing)"
  echo "threads=$THREADS"
  echo "parallel_shards=$PARALLEL_SHARDS"
} | tee "$OUT_DIR/tool_versions.txt"

# Locate vg for .vg -> .gfa conversion (prefer existing VM binary)
VG_BIN=""
for cand in "$WORK_DIR/bin/vg_168" "$WORK_DIR/bin/vg" "$(command -v vg || true)"; do
  if [[ -n "$cand" && -x "$cand" ]]; then
    VG_BIN="$cand"
    break
  fi
done
if [[ -z "$VG_BIN" ]]; then
  echo "Installing vg v1.68.0 for HPRC v1.1 .vg -> .gfa conversion..."
  curl -sfL --retry 5 "https://github.com/vgteam/vg/releases/download/v1.68.0/vg" -o "$WORK_DIR/bin/vg_168"
  chmod +x "$WORK_DIR/bin/vg_168"
  VG_BIN="$WORK_DIR/bin/vg_168"
fi
echo "vg_for_gfa_convert=$("$VG_BIN" version 2>&1 | head -n 1)" | tee -a "$OUT_DIR/tool_versions.txt"

REF_FA="$WORK_DIR/ref/GRCh38.fa"
FQ="$WORK_DIR/reads/hg002_hifi_30x.fastq.gz"
TRUTH_VCF="$WORK_DIR/truth/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz"
TRUTH_BED="$WORK_DIR/truth/HG002_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed"
SV_VCF="$WORK_DIR/truth/HG002_GRCh38_CMRG_SV_v1.00.vcf.gz"
SV_BED="$WORK_DIR/truth/HG002_GRCh38_CMRG_SV_v1.00.bed"
CMRG_GENES="$WORK_DIR/annot/GRCh38_CMRG_benchmark_gene_coordinates.bed"
GENCODE_GTF="$REPO_DIR/scripts/gencode_v46_protein_coding.gtf.gz"
p_threads=$(( (THREADS + 2) / 3 ))

# Optional space cleanup if old TAGIDX05 shards exist and disk is tight (<140 GiB free)
FREE_GIB=$(df -BG "$WORK_DIR" | awk 'NR==2{gsub(/G/,"",$4); print $4}')
if [[ "$REPLACE_OLD_SHARDS" -eq 1 || "$FREE_GIB" -lt 140 ]]; then
  echo ">>> Freeing space from legacy TAGIDX05 shards in $WORK_DIR/shards/ (free=${FREE_GIB}G)..."
  rm -f "$WORK_DIR/shards"/chr*.tidx "$WORK_DIR/shards"/*.wgs "$WORK_DIR/shards"/*.wgs.router || true
  echo ">>> Disk free now: $(df -h "$WORK_DIR" | awk 'NR==2{print $4}')"
fi

# 1. Rebuild ALL 24 HPRC v1.1 chromosome shards in TAGIDX06 format (6 concurrent workers)
echo ">>> [Step 1/7] Building all 24 HPRC v1.1 TAGIDX06 chromosome shards (parallel=$PARALLEL_SHARDS) at $(date -u)..."
HPRC_BASE="https://s3-us-west-2.amazonaws.com/human-pangenomics/pangenomes/freeze/freeze1/minigraph-cactus/hprc-v1.1-mc-grch38/hprc-v1.1-mc-grch38.chroms"
CHROMS=(chr1 chr2 chr3 chr4 chr5 chr6 chr7 chr8 chr9 chr10 chr11 chr12 \
        chr13 chr14 chr15 chr16 chr17 chr18 chr19 chr20 chr21 chr22 chrX chrY)

build_one_v22_shard() {
  local chr="$1"
  local tidx="$SHARD_DIR/${chr}.tidx"
  local tlog="$OUT_DIR/index_${chr}.time.log"
  if [[ -s "$tidx" && -s "$tlog" ]]; then
    # Verify TAGIDX06 magic header before reusing
    local magic
    magic="$(head -c 8 "$tidx" | tr -cd 'A-Z0-9')"
    if [[ "$magic" == "TAGIDX06" ]]; then
      echo "[$chr] Valid TAGIDX06 shard exists ($(du -h "$tidx" | cut -f1)), skipping."
      return 0
    fi
  fi
  local vg_f="$GFA_TMP/${chr}.vg"
  local gfa_f="$GFA_TMP/${chr}.gfa"
  rm -f "$tidx" "$vg_f" "$gfa_f"
  echo "[$chr] Downloading HPRC v1.1 ${chr}.vg & converting to GFA..."
  curl -sfL --retry 5 "${HPRC_BASE}/${chr}.vg" -o "$vg_f"
  "$VG_BIN" convert -f "$vg_f" > "$gfa_f"
  rm -f "$vg_f"
  echo "[$chr] Indexing TAGIDX06 shard..."
  /usr/bin/time -v "$TAGALIGN" index \
    --gfa "$gfa_f" \
    --ref-prefix GRCh38 \
    --out "$tidx" \
    2> "$tlog"
  rm -f "$gfa_f"
  echo "[$chr] Done TAGIDX06: $(du -h "$tidx" | cut -f1) | $(grep 'Elapsed (wall' "$tlog" | sed 's/^[[:space:]]*//')"
}
export -f build_one_v22_shard
export SHARD_DIR OUT_DIR GFA_TMP HPRC_BASE VG_BIN TAGALIGN

t_idx0=$(date +%s)
printf "%s\n" "${CHROMS[@]}" | xargs -n 1 -P "$PARALLEL_SHARDS" bash -c 'build_one_v22_shard "$1"' _
t_idx1=$(date +%s)
if [[ ! -s "$OUT_DIR/index_24shards_wall_sec.txt" || $((t_idx1 - t_idx0)) -gt 60 ]]; then
  echo "$((t_idx1 - t_idx0))" > "$OUT_DIR/index_24shards_wall_sec.txt"
fi
echo ">>> All 24 HPRC v1.1 TAGIDX06 shards ready in $((t_idx1 - t_idx0))s (wall across $PARALLEL_SHARDS workers; recorded build=$(cat "$OUT_DIR/index_24shards_wall_sec.txt")s)."

# Build 25th linear GRCh38 decoy-sink shard in TAGIDX06 + 25-shard TAGRTR01 router
echo ">>> [Step 2/7] Building 25th chrUn_decoys TAGIDX06 shard & 25-shard TAGRTR01 router..."
DECOY_GFA="$GFA_TMP/chrUn_decoys.gfa"
DECOY_TIDX="$SHARD_DIR/chrUn_decoys.tidx"
WGS_V22="$SHARD_DIR/hprc_v1.1_wgs_v22.wgs"
MANIFEST_V22="$SHARD_DIR/wgs_chroms_v22.tsv"

python3 "$REPO_DIR/scripts/build_decoy_shard.py" \
  --ref "$REF_FA" \
  --out-gfa "$DECOY_GFA" \
  --contig-name chrUn_decoys
/usr/bin/time -v "$TAGALIGN" index \
  --gfa "$DECOY_GFA" \
  --ref-prefix GRCh38 \
  --out "$DECOY_TIDX" \
  2> "$OUT_DIR/index_chrUn_decoys.time.log"
rm -f "$DECOY_GFA"

: > "$MANIFEST_V22"
for c in "${CHROMS[@]}"; do
  test -s "$SHARD_DIR/${c}.tidx"
  printf "%s\t%s\n" "$c" "$SHARD_DIR/${c}.tidx" >> "$MANIFEST_V22"
done
printf "chrUn_decoys\t%s\n" "$DECOY_TIDX" >> "$MANIFEST_V22"

/usr/bin/time -v "$TAGALIGN" build-wgs \
  --manifest "$MANIFEST_V22" \
  --out "$WGS_V22" \
  2> "$OUT_DIR/build_wgs_router_v22.time.log"

ls -lb "$SHARD_DIR"/chr*.tidx "${WGS_V22}.router" > "$OUT_DIR/v22_shard_sizes_bytes.txt"
cat "$OUT_DIR/v22_shard_sizes_bytes.txt"

# 2. Pre-warm all 25 TAGIDX06 shards + router into OS RAM page cache
echo ">>> [Step 3/7] Pre-warming 25-shard TAGIDX06 index into OS RAM page cache..."
t_warm0=$(date +%s)
cat "$SHARD_DIR"/chr*.tidx "${WGS_V22}.router" > /dev/null
t_warm1=$(date +%s)
echo "$((t_warm1 - t_warm0))" > "$OUT_DIR/prewarm_sec.txt"
echo ">>> Pre-warm complete in $((t_warm1 - t_warm0))s"

# Optional empirical speed gate
if [[ "$SPEED_GATE_MIN" -gt 0 ]]; then
  echo ">>> [Speed Gate] Testing first 100,000 real HG002 WGS reads (limit <= ${SPEED_GATE_MIN} min)..."
  GATE_FQ="/tmp/tagalign_v22_speed_gate_100k.fq"
  GATE_LOG="$OUT_DIR/speed_gate_100k.log"
  (zcat "$FQ" | head -n 400000 > "$GATE_FQ") || true
  test -s "$GATE_FQ"
  "$TAGALIGN" align-wgs \
    --wgs "$WGS_V22" --reads "$GATE_FQ" -x hifi --format sam --MD \
    -R "@RG\tID:hg002_hifi\tSM:HG002\tPL:PACBIO" -t "$THREADS" \
    > /dev/null 2> "$GATE_LOG"
  rm -f "$GATE_FQ"
  cat "$GATE_LOG"
  python3 - "$GATE_LOG" "$SPEED_GATE_MIN" <<'PY'
import re, sys
txt = open(sys.argv[1]).read()
limit = float(sys.argv[2])
m = re.search(r"\(([0-9.]+)\s+Mbp/s wall\)", txt)
if not m:
    print("ERROR: Could not parse Mbp/s wall from speed gate log!", file=sys.stderr)
    sys.exit(2)
mbps = float(m.group(1))
proj_min = 99430.32 / mbps / 60.0
print(f">>> [Speed Gate] Measured {mbps:.2f} Mbp/s wall -> projected full 30x WGS align = {proj_min:.1f} min (limit <= {limit:.1f} min)")
if proj_min > limit:
    print(f"ERROR: Speed gate FAILED (>{limit:.1f} min projected). Aborting before full run.", file=sys.stderr)
    sys.exit(2)
print(">>> [Speed Gate] PASSED! Proceeding to full 24-chr 30x WGS run...")
PY
fi

# 3. Align full 24-chr 30x HG002 HiFi with TagAlign v2.2.0-beta
BAM="$WORK_DIR/bams/hg002_hifi_tagalign_v22.bam"
rm -f "$BAM" "${BAM}.bai"
echo ">>> [Step 4/7] Aligning full 24-chr 30x HG002 HiFi with $("$TAGALIGN" --version) at $(date -u)..."
t_e2e0=$(date +%s)
/usr/bin/time -v "$TAGALIGN" align-wgs \
  --wgs "$WGS_V22" --reads "$FQ" -x hifi --format sam --MD \
  -R "@RG\tID:hg002_hifi\tSM:HG002\tPL:PACBIO" -t "$THREADS" \
  2> "$OUT_DIR/hg002_hifi_tagalign.time.log" \
  | samtools sort -@ 16 -m 2G -l 1 -o "$BAM" -
samtools index -@ 16 "$BAM"
t_e2e1=$(date +%s)
echo "$((t_e2e1 - t_e2e0))" > "$OUT_DIR/hg002_hifi_tagalign.e2e_sec.txt"
echo ">>> [TagAlign v2.2] End-to-end align+sort+index finished in $((t_e2e1 - t_e2e0))s"
samtools flagstat -@ 16 "$BAM" > "$OUT_DIR/hg002_hifi_tagalign.flagstat.txt"
cat "$OUT_DIR/hg002_hifi_tagalign.flagstat.txt"

# Audit 50,000 complete real HG002 WGS reads (all primary+supp+unmapped records per QNAME!) with bench/audit_sam.py --require-md
echo ">>> [Step 4B/7] Auditing 50,000 complete real HG002 WGS reads with bench/audit_sam.py --require-md..."
AUDIT_FQ="/tmp/v22_wgs_audit_50k.fq"
AUDIT_SAM="/tmp/v22_wgs_audit_50k.sam"
(zcat "$FQ" | head -n 200000 > "$AUDIT_FQ") || true
"$TAGALIGN" align-wgs \
  --wgs "$WGS_V22" --reads "$AUDIT_FQ" -x hifi --format sam --MD \
  -R "@RG\tID:hg002_hifi\tSM:HG002\tPL:PACBIO" -t "$THREADS" \
  > "$AUDIT_SAM" 2> "$OUT_DIR/wgs_audit_50k_align.log"
python3 "$REPO_DIR/bench/audit_sam.py" \
  --sam "$AUDIT_SAM" \
  --ref "$REF_FA" \
  --require-md \
  2>&1 | tee "$OUT_DIR/wgs_50k_sam_audit.log"
rm -f "$AUDIT_FQ" "$AUDIT_SAM"

# 4. 3-way parallel DeepVariant 1.8.0 + Illumina hap.py v0.3.12
echo ">>> [Step 5/7] Running 3-way parallel DeepVariant 1.8.0 + hap.py v0.3.12..."
docker run --rm -v "$WORK_DIR/dv:/dv" google/deepvariant:1.8.0 bash -c \
  "rm -f /dv/hg002_hifi_tagalign_v22.vcf.gz /dv/hg002_hifi_tagalign_v22.vcf.gz.tbi /dv/hg002_hifi_tagalign_v22_p*"
awk '$1 ~ /^chr([1-4])$/' "$TRUTH_BED" > "$WORK_DIR/dv/hg002_hifi_tagalign_v22_p1.bed"
awk '$1 ~ /^chr([5-9]|10|11)$/' "$TRUTH_BED" > "$WORK_DIR/dv/hg002_hifi_tagalign_v22_p2.bed"
awk '$1 ~ /^chr(1[2-9]|2[0-2])$/' "$TRUTH_BED" > "$WORK_DIR/dv/hg002_hifi_tagalign_v22_p3.bed"

pids=()
for part in p1 p2 p3; do
  (
    docker run --rm \
      -e TF_NUM_INTRAOP_THREADS="$p_threads" \
      -e TF_NUM_INTEROP_THREADS=2 \
      -e OMP_NUM_THREADS="$p_threads" \
      -v "$WORK_DIR/ref:/ref:ro" \
      -v "$WORK_DIR/bams:/bams:ro" \
      -v "$WORK_DIR/dv:/dv" \
      google/deepvariant:1.8.0 \
      /opt/deepvariant/bin/run_deepvariant \
        --model_type=PACBIO \
        --ref=/ref/GRCh38.fa \
        --reads="/bams/hg002_hifi_tagalign_v22.bam" \
        --regions="/dv/hg002_hifi_tagalign_v22_${part}.bed" \
        --output_vcf="/dv/hg002_hifi_tagalign_v22_${part}.vcf.gz" \
        --num_shards="$p_threads" \
        > "$WORK_DIR/logs/dv_hg002_hifi_tagalign_v22_${part}.log" 2>&1
  ) &
  pids+=("$!")
done
dv_fail=0
for idx_p in 0 1 2; do
  if ! wait "${pids[$idx_p]}"; then
    echo "ERROR: DeepVariant part p$((idx_p + 1)) failed!" >&2
    tail -n 30 "$WORK_DIR/logs/dv_hg002_hifi_tagalign_v22_p$((idx_p + 1)).log" >&2 || true
    dv_fail=1
  fi
done
[[ "$dv_fail" -eq 0 ]]

docker run --rm -v "$WORK_DIR/dv:/dv" google/deepvariant:1.8.0 bash -c \
  "bcftools concat -O z -o /dv/hg002_hifi_tagalign_v22.vcf.gz /dv/hg002_hifi_tagalign_v22_p1.vcf.gz /dv/hg002_hifi_tagalign_v22_p2.vcf.gz /dv/hg002_hifi_tagalign_v22_p3.vcf.gz && tabix -p vcf /dv/hg002_hifi_tagalign_v22.vcf.gz && rm -f /dv/hg002_hifi_tagalign_v22_p*"

docker run --rm \
  -v "$WORK_DIR/ref:/ref:ro" \
  -v "$WORK_DIR/truth:/truth:ro" \
  -v "$WORK_DIR/strat:/strat:ro" \
  -v "$WORK_DIR/dv:/dv:ro" \
  -v "$WORK_DIR/happy:/happy" \
  jmcdani20/hap.py:v0.3.12 \
  /opt/hap.py/bin/hap.py \
    "/truth/$(basename "$TRUTH_VCF")" \
    "/dv/hg002_hifi_tagalign_v22.vcf.gz" \
    -f "/truth/$(basename "$TRUTH_BED")" \
    -r /ref/GRCh38.fa \
    --stratification /strat/wgs_strat.tsv \
    --pass-only --no-decompose --no-leftshift \
    --engine=vcfeval --threads "$THREADS" \
    -o "/happy/hg002_hifi_tagalign_v22"

cp "$WORK_DIR/happy/hg002_hifi_tagalign_v22.summary.csv" "$OUT_DIR/hg002_hifi_tagalign.summary.csv"
cp "$WORK_DIR/happy/hg002_hifi_tagalign_v22.extended.csv" "$OUT_DIR/hg002_hifi_tagalign.extended.csv"

# 5. Sniffles2 + BOTH NIST CMRG v1.00 AND GIAB v5.0q Whole-Genome SV Truvari
echo ">>> [Step 6/7] Running Sniffles2 + Truvari (CMRG v1.00 + GIAB v5.0q WGS)..."
sniffles --input "$BAM" --vcf "$WORK_DIR/sv/hg002_hifi_tagalign_v22.sv.vcf.gz" \
  --reference "$REF_FA" --threads "$THREADS" --allow-overwrite
rm -rf "$WORK_DIR/sv/truvari_hg002_hifi_tagalign_v22"
truvari bench \
  -b "$SV_VCF" -c "$WORK_DIR/sv/hg002_hifi_tagalign_v22.sv.vcf.gz" -f "$REF_FA" \
  --includebed "$SV_BED" -o "$WORK_DIR/sv/truvari_hg002_hifi_tagalign_v22" --passonly
cp "$WORK_DIR/sv/truvari_hg002_hifi_tagalign_v22/summary.json" "$OUT_DIR/truvari_hg002_hifi_tagalign.json"

python3 - "$WORK_DIR" "$OUT_DIR/sniffles_sv_type_counts.txt" <<'PY'
import gzip, os, re, sys
from collections import Counter

work_dir, out_path = sys.argv[1], sys.argv[2]
lines = []
for label, fname in [
    ("tagalign_v22", "hg002_hifi_tagalign_v22.sv.vcf.gz"),
    ("tagalign_v212", "hg002_hifi_tagalign.sv.vcf.gz"),
    ("minimap2", "hg002_hifi_minimap2.sv.vcf.gz"),
    ("vg_giraffe", "hg002_hifi_vg_giraffe.sv.vcf.gz"),
]:
    svf = os.path.join(work_dir, "sv", fname)
    if not os.path.exists(svf):
        continue
    c = Counter()
    tot = 0
    with gzip.open(svf, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            parts = line.split("\t", 8)
            if len(parts) >= 8 and parts[6] == "PASS":
                tot += 1
                m = re.search(r"SVTYPE=([^;\s]+)", parts[7])
                if m:
                    c[m.group(1)] += 1
    row = (
        f"{label:14s} | Total PASS={tot:6d} | INS={c['INS']:6d} | DEL={c['DEL']:6d} | "
        f"DUP={c['DUP']:4d} | INV={c['INV']:4d} | BND={c['BND']:4d}"
    )
    lines.append(row)
    print(row)
with open(out_path, "w") as out:
    out.write("\n".join(lines) + "\n")
PY

V50Q_DIR="$WORK_DIR/truth/v50q_sv"
mkdir -p "$V50Q_DIR"
V50Q_BASE="https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio/HG002_NA24385_son/v5.0q"
[[ -s "$V50Q_DIR/v5.0q_stvar.vcf.gz" ]] || curl -sfL --retry 5 "$V50Q_BASE/HG002_GRCh38_v5.0q_stvar.vcf.gz" -o "$V50Q_DIR/v5.0q_stvar.vcf.gz"
[[ -s "$V50Q_DIR/v5.0q_stvar.bed" ]] || curl -sfL --retry 5 "$V50Q_BASE/HG002_GRCh38_v5.0q_stvar.benchmark.bed" -o "$V50Q_DIR/v5.0q_stvar.bed"
if [[ ! -s "$V50Q_DIR/v5.0q_sv50.vcf.gz.tbi" ]]; then
  zcat "$V50Q_DIR/v5.0q_stvar.vcf.gz" \
    | awk -F"\t" '/^#/ {print; next} $5!="*" {d=length($4)-length($5); if(d<0) d=-d; if(d>=50) print}' \
    | bgzip -c > "$V50Q_DIR/v5.0q_sv50.vcf.gz"
  tabix -f -p vcf "$V50Q_DIR/v5.0q_sv50.vcf.gz"
fi

rm -rf "$WORK_DIR/sv/truvari_v50q_tagalign_v22"
truvari bench \
  -b "$V50Q_DIR/v5.0q_sv50.vcf.gz" \
  -c "$WORK_DIR/sv/hg002_hifi_tagalign_v22.sv.vcf.gz" \
  -f "$REF_FA" \
  --includebed "$V50Q_DIR/v5.0q_stvar.bed" \
  --pick ac --passonly --dup-to-ins -r 2000 -C 5000 \
  -o "$WORK_DIR/sv/truvari_v50q_tagalign_v22"
cp "$WORK_DIR/sv/truvari_v50q_tagalign_v22/summary.json" "$OUT_DIR/truvari_v50q_wgs_tagalign.json"

# 6. Symmetric discordant variant analysis (temporarily symlink v22 outputs for analyzer compatibility, leaving v212 untouched!)
echo ">>> [Step 7/7] Running symmetric biological analysis + packaging v2.2.0-beta archives..."
[[ -f "$CMRG_GENES" ]] || curl -fL --retry 5 "https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio/HG002_NA24385_son/CMRG_v1.00/GRCh38/SupplementaryFiles/GRCh38_CMRG_benchmark_gene_coordinates.bed" -o "$CMRG_GENES"

ANALYZE_WORK="$WORK_DIR/analyze_v22_view"
rm -rf "$ANALYZE_WORK"
mkdir -p "$ANALYZE_WORK"/{happy,sv}
ln -s "$WORK_DIR/happy/hg002_hifi_tagalign_v22.vcf.gz" "$ANALYZE_WORK/happy/hg002_hifi_tagalign.vcf.gz"
ln -s "$WORK_DIR/happy/hg002_hifi_tagalign_v22.vcf.gz.tbi" "$ANALYZE_WORK/happy/hg002_hifi_tagalign.vcf.gz.tbi"
for other in minimap2 vg_giraffe; do
  [[ -f "$WORK_DIR/happy/hg002_hifi_${other}.vcf.gz" ]] && ln -s "$WORK_DIR/happy/hg002_hifi_${other}.vcf.gz" "$ANALYZE_WORK/happy/"
  [[ -f "$WORK_DIR/happy/hg002_hifi_${other}.vcf.gz.tbi" ]] && ln -s "$WORK_DIR/happy/hg002_hifi_${other}.vcf.gz.tbi" "$ANALYZE_WORK/happy/"
  [[ -d "$WORK_DIR/sv/truvari_hg002_hifi_${other}" ]] && ln -s "$WORK_DIR/sv/truvari_hg002_hifi_${other}" "$ANALYZE_WORK/sv/"
done
ln -s "$WORK_DIR/sv/truvari_hg002_hifi_tagalign_v22" "$ANALYZE_WORK/sv/truvari_hg002_hifi_tagalign"

python3 "$REPO_DIR/scripts/analyze_wgs_rescued_variants.py" \
  --work-dir "$ANALYZE_WORK" \
  --out-dir "$OUT_DIR" \
  --dataset hg002_hifi \
  --cmrg-gene-bed "$CMRG_GENES" \
  --gencode-gtf "$GENCODE_GTF"
rm -rf "$ANALYZE_WORK"

# Save compact IGV slice and free the ~70 GB full BAM
IGV_BED="$OUT_DIR/top_loci_for_igv.bed"
if [[ -s "$WORK_DIR/igv_slices/top_loci_for_igv.bed" ]]; then
  IGV_BED="$WORK_DIR/igv_slices/top_loci_for_igv.bed"
fi
samtools view -@ 16 -b -L "$IGV_BED" -o "$WORK_DIR/igv_slices/hg002_hifi_tagalign_v22_top_loci.bam" "$BAM"
samtools index -@ 8 "$WORK_DIR/igv_slices/hg002_hifi_tagalign_v22_top_loci.bam"
rm -f "$BAM" "${BAM}.bai"

tar -C "$WORK_DIR" -czf "$WORK_DIR/igv_slices.tar.gz" igv_slices
tar -C "$WORK_DIR" -czf "$WORK_DIR/wgs_vcfs.tar.gz" \
  dv/hg002_hifi_tagalign_v22.vcf.gz dv/hg002_hifi_tagalign_v22.vcf.gz.tbi \
  happy/hg002_hifi_tagalign_v22.vcf.gz happy/hg002_hifi_tagalign_v22.vcf.gz.tbi \
  sv/hg002_hifi_tagalign_v22.sv.vcf.gz \
  sv/truvari_hg002_hifi_tagalign_v22 sv/truvari_v50q_tagalign_v22

echo ">>> TagAlign v2.2.0-beta COMPLETE at $(date -u)!"
ls -lh "$OUT_DIR"
