#!/usr/bin/env bash
# ==============================================================================
# vg giraffe v1.79.0 (Rooter) — Author-Recommended HPRC v2.1-eval HiFi WGS Pass
#
# Runs vg v1.79.0 on the EXACT same 7,006,815 HG002 PacBio HiFi 30x reads
# (samtools view -F 2308 -s 42.60) and HPRC Release 2 v2.1 held-out eval graph
# (hprc-v2.1-mc-grch38-eval; ~458 haps, HG002/HG005/NA19240 excluded) on n2-highmem-32:
#   1. KMC v3.2.4 k-mer counting (k=29)
#   2. vg v1.79.0 haplotypes --preset hifi --set-reference GRCh38 (diploid sampling)
#   3. vg v1.79.0 autoindex --workflow lr-giraffe (weighted + recombination-aware)
#   4. 10-read smoke test verifying GRCh38 contig names & non-empty alignments
#   5. Full 30x WGS vg giraffe -b hifi -> sorted+indexed BAM (timed separately)
#   6. 3-way parallel DeepVariant calling + hap.py v0.3.12 (GIAB v4.2.1 + v3.5):
#        (a) Official Giraffe-trained DeepVariant 1.9.0 HiFi model (2025-03-26)
#        (b) Stock DeepVariant 1.8.0 PACBIO model (caller-controlled match)
#   7. Sniffles2 v2.8.1 + Truvari v5.5.0 (NIST CMRG v1.00 + GIAB v5.0q WGS)
#
# Safety defaults: NO upload, NO poweroff unless explicitly opted in.
#
# Usage:
#   bash scripts/run_vg179_cloud_pass.sh \
#     [--threads 32] [--work-dir "$HOME/vg179_work"] \
#     [--gcs-out gs://YOUR_BUCKET/wgs_vg179_beta] [--poweroff]
# ==============================================================================
set -euo pipefail

export PATH="$HOME/bioenv/bin:$HOME/.local/bin:$PATH"
THREADS=32
DV_THREADS=""
GRAPH_MODE="v11-sampled"
WORK_DIR="$HOME/vg179_work"
GCS_READS=""
GCS_OUT=""
INCLUDE_READS=0
ALLOW_POWEROFF=0
PREFLIGHT_ONLY=0

while [[ $# -gt 0 ]]; do
  case "$1" in
    --threads|-t) THREADS="$2"; shift 2 ;;
    --dv-threads) DV_THREADS="$2"; shift 2 ;;
    --graph) GRAPH_MODE="$2"; shift 2 ;;
    --work-dir|-w) WORK_DIR="$2"; shift 2 ;;
    --gcs-reads) GCS_READS="$2"; shift 2 ;;
    --gcs-out) GCS_OUT="$2"; shift 2 ;;
    --include-reads) INCLUDE_READS=1; shift ;;
    --preflight-only) PREFLIGHT_ONLY=1; shift ;;
    --poweroff|--auto-shutdown) ALLOW_POWEROFF=1; shift ;;
    -h|--help)
      sed -n '2,27p' "$0"; exit 0 ;;
    *)
      echo "Unknown argument: $1" >&2
      exit 2 ;;
  esac
done
if [[ -z "$DV_THREADS" ]]; then
  DV_THREADS="$(nproc)"
fi

REPO_DIR="$(cd "$(dirname "$0")/.." && pwd)"
OUT_DIR="$WORK_DIR/benchmarks_vg179"
VG_DIR="$WORK_DIR/vg_hprc_v21_eval"
KMC_TMP="$WORK_DIR/kmc_tmp"
DV_MODEL_DIR="$WORK_DIR/dv_giraffe_model"
if [[ -f "$REPO_DIR/scripts/cloud_safety_lib.sh" ]]; then
  # shellcheck source=scripts/cloud_safety_lib.sh
  source "$REPO_DIR/scripts/cloud_safety_lib.sh"
fi

mkdir -p "$WORK_DIR"/{bin,ref,reads,truth,strat,bams,dv,happy,sv,logs} "$OUT_DIR" "$VG_DIR" "$KMC_TMP" "$DV_MODEL_DIR"
exec > >(tee -a "$OUT_DIR/vg179_cloud_pass.log") 2>&1

cleanup_and_shutdown() {
  local rc=$?
  rm -rf "$KMC_TMP" "$WORK_DIR/vg_tmp" || true
  if declare -F tagalign_safe_exit_hook >/dev/null 2>&1; then
    tagalign_safe_exit_hook "$rc" "vg giraffe v1.79.0 Pass" "$WORK_DIR" "$OUT_DIR" "$GCS_OUT" "$INCLUDE_READS" "$ALLOW_POWEROFF"
  else
    echo "============================================================"
    echo "[vg giraffe v1.79.0 Pass] Exiting with status $rc at $(date -u)"
    tar -C "$WORK_DIR" -czf "$WORK_DIR/wgs_full_benchmarks.tar.gz" "$(basename "$OUT_DIR")" || true
    if [[ -n "$GCS_OUT" ]]; then
      local dest="${GCS_OUT%/}"
      gcloud storage cp "$WORK_DIR/wgs_full_benchmarks.tar.gz" "${dest}/wgs_full_benchmarks.tar.gz" || true
      [[ "$INCLUDE_READS" -eq 1 && -f "$WORK_DIR/wgs_vcfs.tar.gz" ]] && gcloud storage cp "$WORK_DIR/wgs_vcfs.tar.gz" "${dest}/wgs_vcfs.tar.gz" || true
      gcloud storage cp -r "$OUT_DIR" "${dest}/" || true
    fi
    if [[ "$ALLOW_POWEROFF" -eq 1 ]]; then
      echo "[vg giraffe v1.79.0 Pass] --poweroff requested -> powering off VM in 30s..."
      sleep 30
      sudo poweroff || true
    fi
    exit "$rc"
  fi
}
trap cleanup_and_shutdown EXIT

echo "============================================================"
echo "vg giraffe v1.79.0 (Rooter) HPRC v2.1-eval HiFi 30x WGS Pass"
echo "Host: $(hostname) | CPUs: $THREADS | RAM: $(free -h | awk '/Mem:/{print $2}')"
echo "Disk free on $WORK_DIR: $(df -h "$WORK_DIR" | awk 'NR==2{print $4 " free / " $2 " total"}')"
echo "Work dir: $WORK_DIR | Out dir: $OUT_DIR | GCS out: ${GCS_OUT:-none} | Poweroff: $ALLOW_POWEROFF"
echo "Started: $(date -u)"
echo "============================================================"

# ------------------------------------------------------------------------------
# 1. Install system tools, vg v1.79.0, KMC v3.2.4, Sniffles2 v2.8.1, Truvari v5.5.0, Docker images
# ------------------------------------------------------------------------------
echo ">>> [Step 1/7] Installing/verifying toolchain (vg v1.79.0, KMC 3.2.4, samtools, Docker, Sniffles2, Truvari)..."
if ! command -v samtools >/dev/null 2>&1 || ! command -v docker >/dev/null 2>&1 || ! command -v bgzip >/dev/null 2>&1 || ! command -v time >/dev/null 2>&1 || ! command -v aria2c >/dev/null 2>&1; then
  sudo apt-get update -qq
  sudo apt-get install -y -qq samtools bcftools tabix curl time screen python3-venv python3-pip docker.io aria2
  sudo usermod -aG docker "$USER" || true
fi

if [[ ! -x "$HOME/bioenv/bin/sniffles" || ! -x "$HOME/bioenv/bin/truvari" ]]; then
  python3 -m venv "$HOME/bioenv"
  "$HOME/bioenv/bin/pip" install -q --upgrade pip
  "$HOME/bioenv/bin/pip" install -q "sniffles==2.8.1" "truvari==5.5.0"
fi
export PATH="$HOME/bioenv/bin:$WORK_DIR/bin:$PATH"

VG="$WORK_DIR/bin/vg_179"
if [[ ! -x "$VG" ]]; then
  curl -sfL --retry 5 "https://github.com/vgteam/vg/releases/download/v1.79.0/vg" -o "$VG"
  chmod +x "$VG"
fi
VG_VER="$("$VG" version 2>&1 | head -n 1)"
echo "vg_version=$VG_VER"
if [[ "$VG_VER" != *"v1.79.0"* ]]; then
  echo "ERROR: Expected vg v1.79.0 binary, got: $VG_VER" >&2
  exit 1
fi

KMC="$WORK_DIR/bin/kmc"
if [[ ! -x "$KMC" ]]; then
  curl -sfL --retry 5 "https://github.com/refresh-bio/KMC/releases/download/v3.2.4/KMC3.2.4.linux.x64.tar.gz" -o /tmp/kmc.tar.gz
  tar -xzf /tmp/kmc.tar.gz -C /tmp bin/kmc
  mv /tmp/bin/kmc "$KMC"
  chmod +x "$KMC"
  rm -rf /tmp/kmc.tar.gz /tmp/bin
fi

DOCKER="docker"
if ! docker ps >/dev/null 2>&1; then
  DOCKER="sudo docker"
fi
$DOCKER pull google/deepvariant:1.9.0
$DOCKER pull google/deepvariant:1.8.0
$DOCKER pull jmcdani20/hap.py:v0.3.12

# Download official Giraffe-trained DeepVariant 1.9.0 HiFi model (Chang et al., 2025)
DV_MODEL_BASE="https://cgl.gi.ucsc.edu/data/lr-giraffe/deep_variant_models/2025-03-26"
for f in checkpoint-140800-0.98024-1.data-00000-of-00001 checkpoint-140800-0.98024-1.index model.example_info.json; do
  [[ -s "$DV_MODEL_DIR/$f" ]] || curl -sfL --retry 5 "$DV_MODEL_BASE/$f" -o "$DV_MODEL_DIR/$f"
done
cp -f "$DV_MODEL_DIR/model.example_info.json" "$DV_MODEL_DIR/checkpoint-140800-0.98024-1.example_info.json"

{
  echo "timestamp_utc=$(date -u +%Y-%m-%dT%H:%M:%SZ)"
  echo "git_commit=$(cd "$REPO_DIR" && git rev-parse HEAD 2>/dev/null || echo standalone)"
  echo "vg=$VG_VER"
  echo "kmc=$("$KMC" 2>&1 | head -n 1 || true)"
  echo "samtools=$(samtools --version | head -n 1)"
  echo "sniffles=$(sniffles --version 2>&1 | head -n 1)"
  echo "truvari=$(truvari version 2>&1 | head -n 1)"
  echo "threads=$THREADS"
} | tee "$OUT_DIR/tool_versions.txt"

# ------------------------------------------------------------------------------
# 2. Prepare GRCh38 GIABv3 ref, GIAB truths, v3.5 stratifications, & EXACT 30x HG002 HiFi reads
#    (Hardlinks existing files from $HOME/wgs_work when running on your-gcp-project-32 -> saves ~25 min & 45 GB!)
# ------------------------------------------------------------------------------
echo ">>> [Step 2/7] Preparing GRCh38 GIABv3 reference, GIAB truths, and exact 30x HG002 HiFi reads..."
WGS_CACHE="$HOME/wgs_work"
reuse_if_present() {
  local src="$1" dst="$2"
  if [[ ! -s "$dst" && -s "$src" ]]; then
    ln -f "$src" "$dst" 2>/dev/null || cp "$src" "$dst"
    echo ">>> Reused cached file: $src -> $dst"
  fi
}

REF_FA="$WORK_DIR/ref/GRCh38.fa"
reuse_if_present "$WGS_CACHE/ref/GRCh38.fa" "$REF_FA"
reuse_if_present "$WGS_CACHE/ref/GRCh38.fa.fai" "${REF_FA}.fai"
if [[ ! -s "$REF_FA" ]]; then
  curl -sfL --retry 5 "https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/references/GRCh38/GRCh38_GIABv3_no_alt_analysis_set_maskedGRC_decoys_MAP2K3_KMT2C_KCNJ18.fasta.gz" \
    | gzip -dc > "$REF_FA"
  samtools faidx "$REF_FA"
fi
[[ -s "${REF_FA}.fai" ]] || samtools faidx "$REF_FA"

HG002_BASE="https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio/HG002_NA24385_son/NISTv4.2.1/GRCh38"
for f in HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz.tbi HG002_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed; do
  reuse_if_present "$WGS_CACHE/truth/$f" "$WORK_DIR/truth/$f"
  [[ -s "$WORK_DIR/truth/$f" ]] || curl -sfL --retry 5 "$HG002_BASE/$f" -o "$WORK_DIR/truth/$f"
done

SV_BASE="https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio/HG002_NA24385_son/CMRG_v1.00/GRCh38/StructuralVariant"
for f in HG002_GRCh38_CMRG_SV_v1.00.vcf.gz HG002_GRCh38_CMRG_SV_v1.00.vcf.gz.tbi HG002_GRCh38_CMRG_SV_v1.00.bed; do
  reuse_if_present "$WGS_CACHE/truth/$f" "$WORK_DIR/truth/$f"
  [[ -s "$WORK_DIR/truth/$f" ]] || curl -sfL --retry 5 "$SV_BASE/$f" -o "$WORK_DIR/truth/$f"
done

STRAT_BASE="https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/genome-stratifications/v3.5/GRCh38@all"
cat > "$WORK_DIR/strat/wgs_strat.tsv" <<'EOF'
AllDifficult	/strat/alldifficult.bed.gz
Easy_NotInDifficult	/strat/notindifficult.bed.gz
LowMapAndSegDups	/strat/lowmap_segdups.bed.gz
SegDups	/strat/segdups.bed.gz
AllTandemRepeats	/strat/alltandem.bed.gz
Homopolymers_ge7bp	/strat/homopolymers.bed.gz
EOF
for pair in \
  "alldifficult:Union/GRCh38_alldifficultregions.bed.gz" \
  "notindifficult:Union/GRCh38_notinalldifficultregions.bed.gz" \
  "lowmap_segdups:Union/GRCh38_alllowmapandsegdupregions.bed.gz" \
  "segdups:SegmentalDuplications/GRCh38_segdups.bed.gz" \
  "alltandem:LowComplexity/GRCh38_AllTandemRepeats.bed.gz" \
  "homopolymers:LowComplexity/GRCh38_AllHomopolymers_ge7bp_imperfectge11bp_slop5.bed.gz"; do
  name="${pair%%:*}"; rel="${pair#*:}"
  reuse_if_present "$WGS_CACHE/strat/${name}.bed.gz" "$WORK_DIR/strat/${name}.bed.gz"
  [[ -s "$WORK_DIR/strat/${name}.bed.gz" ]] || curl -sfL --retry 5 "$STRAT_BASE/$rel" -o "$WORK_DIR/strat/${name}.bed.gz"
done

FQ="$WORK_DIR/reads/hg002_hifi_30x.fastq.gz"
reuse_if_present "$WGS_CACHE/reads/hg002_hifi_30x.fastq.gz" "$FQ"
if [[ ! -s "$FQ" && -n "$GCS_READS" ]]; then
  echo ">>> Pulling cached 30x HG002 HiFi reads from $GCS_READS..."
  gcloud storage cp "$GCS_READS" "${FQ}.tmp" && mv "${FQ}.tmp" "$FQ" || rm -f "${FQ}.tmp"
fi
if [[ ! -s "$FQ" ]]; then
  echo "Streaming exact deterministic 30x HG002 HiFi subsample (-F 2308 -s 42.60)..."
  curl -fL --retry 5 --retry-delay 5 \
    "https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/data/AshkenazimTrio/HG002_NA24385_son/PacBio_CCS_15kb_20kb_chemistry2/GRCh38/HG002.SequelII.merged_15kb_20kb.pbmm2.GRCh38.haplotag.10x.bam" \
    | samtools view -@ 16 -F 2308 -s 42.60 -u - \
    | samtools fastq -@ 8 - \
    | bgzip -@ 16 -l 1 > "${FQ}.tmp"
  mv "${FQ}.tmp" "$FQ"
fi
ls -lh "$FQ"

# ------------------------------------------------------------------------------
# 3. Build vg v1.79.0 lr-giraffe indexes & verify against both 10 reads and known root-snarl read
#    Primary:  HPRC Release 2 v2.1-eval AF-filtered (.d46.gbz, HG002/HG005/NA19240 excluded)
#    Fallback: HPRC v1.1 GRCh38 haplotype-sampled (--preset hifi, zero HG002) if v2.1 root-snarl bug triggers
# ------------------------------------------------------------------------------
fast_dl() {
  local url="$1" out="$2"
  [[ -s "$out" ]] && return 0
  aria2c -x 16 -s 16 -k 10M --file-allocation=none --allow-overwrite=true \
    -d "$(dirname "$out")" -o "$(basename "$out")" "$url"
}

SMOKE_FQ="$WORK_DIR/reads/vg179_smoke_5k_plus_crash.fq"
if [[ ! -s "$SMOKE_FQ" ]] \
  || ! grep -q "m64012_190920_173625/6030483/ccs" "$SMOKE_FQ" \
  || ! grep -q "m64012_190921_234837/39453651/ccs" "$SMOKE_FQ" \
  || ! grep -q "m64012_190921_234837/83428804/ccs" "$SMOKE_FQ" \
  || [[ "$(wc -l < "$SMOKE_FQ")" -lt 20012 ]]; then
  echo ">>> Building 5,000-read + 3 known root-snarl crash-read stress test ($SMOKE_FQ)..."
  (bgzip -dc -@ 16 "$FQ" | head -n 20000 > "$SMOKE_FQ") || true
  (bgzip -dc -@ 16 "$FQ" | awk '
    /^@m64012_190920_173625\/6030483\/ccs/ || /^@m64012_190921_234837\/39453651\/ccs/ || /^@m64012_190921_234837\/83428804\/ccs/ {
      c=4; found++
    }
    c>0 { print; c--; if (c==0 && found>=3) exit }
  ' >> "$SMOKE_FQ") || true
fi
SMOKE_READS=$(( $(wc -l < "$SMOKE_FQ") / 4 ))
echo ">>> Preflight FASTQ verified: $SMOKE_READS reads in $SMOKE_FQ"
if [[ "$SMOKE_READS" -lt 5003 ]] \
  || ! grep -q "m64012_190920_173625/6030483/ccs" "$SMOKE_FQ" \
  || ! grep -q "m64012_190921_234837/39453651/ccs" "$SMOKE_FQ" \
  || ! grep -q "m64012_190921_234837/83428804/ccs" "$SMOKE_FQ"; then
  echo "ERROR: Preflight FASTQ incomplete (reads=$SMOKE_READS) or missing one of the 3 root-snarl regression reads" >&2
  exit 1
fi

smoke_test_graph() {
  local gbz="$1" dist="$2" minf="$3" zipf="$4" rpaths="$5"
  local sbam="/tmp/vg179_smoke_check.bam"
  rm -f "$sbam"
  if ! "$VG" giraffe \
    -Z "$gbz" -d "$dist" -m "$minf" -z "$zipf" \
    --ref-paths "$rpaths" --sample HG002 \
    -b hifi -f "$SMOKE_FQ" -o sam -t "$THREADS" \
    | sed -u 's/GRCh38#0#//g' \
    | samtools sort -@ 4 -o "$sbam" -; then
    return 1
  fi
  samtools flagstat "$sbam" || return 1
  python3 - "$sbam" "${REF_FA}.fai" <<'PY' || return 1
import subprocess, sys
bam, fai = sys.argv[1], sys.argv[2]
ref_contigs = {line.split("\t")[0] for line in open(fai)}
hdr = subprocess.check_output(["samtools", "view", "-H", bam], text=True)
sqs = [line.split("\t")[1][3:] for line in hdr.splitlines() if line.startswith("@SQ")]
bad = [c for c in sqs if c not in ref_contigs]
print(f"Smoke test @SQ count={len(sqs)}, sample={sqs[:5]}, missing_in_ref={bad[:5]}")
assert len(sqs) >= 24, f"Too few @SQ contigs: {len(sqs)}"
assert not bad, f"BAM @SQ contigs missing from GRCh38.fa.fai: {bad[:10]}"
PY
  rm -f "$sbam"
  return 0
}

mkdir -p "$WORK_DIR/vg_tmp"
NEED_V11=1
if [[ "$GRAPH_MODE" == "v21-d46" ]]; then
  echo ">>> [Step 3/7] Preparing HPRC v2.1-eval.d46 (HG002 held out) with vg v1.79.0 autoindex --workflow lr-giraffe..."
  HPRC_V21_EVAL="https://s3-us-west-2.amazonaws.com/human-pangenomics/pangenomes/freeze/release2/minigraph-cactus/v2.1/benchmark-graphs/hprc-v2.1-mc-grch38-eval"
  D46_PREFIX="$VG_DIR/hprc-v2.1-mc-grch38-eval.d46"
  D46_GBZ="${D46_PREFIX}.gbz"
  fast_dl "$HPRC_V21_EVAL/hprc-v2.1-mc-grch38-eval.d46.gbz" "$D46_GBZ"
  DIST_IDX="$(ls "${D46_PREFIX}"*.dist 2>/dev/null | head -n 1 || true)"
  MIN_IDX="$(ls "${D46_PREFIX}"*.min 2>/dev/null | head -n 1 || true)"
  ZIP_IDX="$(ls "${D46_PREFIX}"*.zipcodes 2>/dev/null | head -n 1 || true)"
  if [[ -z "$DIST_IDX" || -z "$MIN_IDX" || -z "$ZIP_IDX" ]]; then
    /usr/bin/time -v "$VG" autoindex --workflow lr-giraffe --threads "$THREADS" --tmp-dir "$WORK_DIR/vg_tmp" --prefix "$D46_PREFIX" --gbz "$D46_GBZ" \
      2> "$OUT_DIR/vg179_d46_autoindex_lrgiraffe.time.log"
    rm -rf "$WORK_DIR/vg_tmp"/*
    DIST_IDX="$(ls "${D46_PREFIX}"*.dist | head -n 1)"
    MIN_IDX="$(ls "${D46_PREFIX}"*.min | head -n 1)"
    ZIP_IDX="$(ls "${D46_PREFIX}"*.zipcodes | head -n 1)"
  fi
  REF_PATHS="$VG_DIR/grch38_ref_paths_d46.txt"
  "$VG" paths -x "$D46_GBZ" -L -Q GRCh38 > "$REF_PATHS" || true
  [[ -s "$REF_PATHS" ]] || "$VG" paths -x "$D46_GBZ" -L | grep -E '^(GRCh38#0#)?chr([0-9]+|X|Y|M)($|#)' > "$REF_PATHS"
  SAMPLED_GBZ="$D46_GBZ"
  GRAPH_LABEL="hprc-v2.1-mc-grch38-eval.d46"
  if smoke_test_graph "$SAMPLED_GBZ" "$DIST_IDX" "$MIN_IDX" "$ZIP_IDX" "$REF_PATHS"; then
    NEED_V11=0
  else
    echo ">>> WARNING: $GRAPH_LABEL failed root-snarl smoke test; falling back to HPRC v1.1 haplotype-sampled..."
  fi
fi

if [[ "$NEED_V11" -eq 1 ]]; then
  echo ">>> [Step 3/7] Preparing HPRC v1.1 GRCh38 haplotype-sampled (--preset hifi, matched graph with TagAlign v2.2, zero HG002)..."
  V11_DIR="$WORK_DIR/vg_hprc_v11"
  mkdir -p "$V11_DIR"
  HPRC_V11="https://s3-us-west-2.amazonaws.com/human-pangenomics/pangenomes/freeze/freeze1/minigraph-cactus/hprc-v1.1-mc-grch38"
  V11_GBZ="$V11_DIR/hprc-v1.1-mc-grch38.gbz"
  V11_HAPL="$V11_DIR/hprc-v1.1-mc-grch38.hapl"
  fast_dl "$HPRC_V11/hprc-v1.1-mc-grch38.gbz" "$V11_GBZ"
  fast_dl "$HPRC_V11/hprc-v1.1-mc-grch38.hapl" "$V11_HAPL"

  KFF_PREFIX="$VG_DIR/hg002_k29"
  if [[ ! -s "${KFF_PREFIX}.kff" ]]; then
    /usr/bin/time -v "$KMC" -k29 -m128 -okff -t"$THREADS" -hp -fq "$FQ" "$KFF_PREFIX" "$KMC_TMP" \
      2> "$OUT_DIR/vg179_kmc.time.log"
    rm -rf "$KMC_TMP"/*
  fi
  V11_SPFX="$V11_DIR/hprc_v11_hg002_hifi_sampled"
  SAMPLED_GBZ="${V11_SPFX}.gbz"
  if [[ ! -s "$SAMPLED_GBZ" ]]; then
    if ! /usr/bin/time -v "$VG" haplotypes -v 2 -t "$THREADS" \
      --preset hifi --set-reference GRCh38 \
      -i "$V11_HAPL" -k "${KFF_PREFIX}.kff" \
      -g "$SAMPLED_GBZ" "$V11_GBZ" \
      2> "$OUT_DIR/vg179_v11_haplotypes_sample.time.log"; then
      echo ">>> Rebuilding HPRC v1.1 .hapl with vg v1.79.0..."
      /usr/bin/time -v "$VG" index -j "$V11_DIR/full.dist" --no-nested-distance -t "$THREADS" "$V11_GBZ" \
        2> "$OUT_DIR/vg179_v11_full_dist.time.log"
      /usr/bin/time -v "$VG" gbwt -p --num-threads "$THREADS" -r "$V11_DIR/full.ri" -Z "$V11_GBZ" \
        2> "$OUT_DIR/vg179_v11_full_ri.time.log"
      /usr/bin/time -v "$VG" haplotypes -v 2 -t "$THREADS" -d "$V11_DIR/full.dist" -r "$V11_DIR/full.ri" \
        -H "$V11_DIR/hprc_v11_v179.hapl" "$V11_GBZ" \
        2> "$OUT_DIR/vg179_v11_build_hapl.time.log"
      rm -f "$V11_DIR/full.dist" "$V11_DIR/full.ri"
      /usr/bin/time -v "$VG" haplotypes -v 2 -t "$THREADS" \
        --preset hifi --set-reference GRCh38 \
        -i "$V11_DIR/hprc_v11_v179.hapl" -k "${KFF_PREFIX}.kff" \
        -g "$SAMPLED_GBZ" "$V11_GBZ" \
        2> "$OUT_DIR/vg179_v11_haplotypes_sample.time.log"
    fi
  fi
  DIST_IDX="$(ls "${V11_SPFX}"*.dist 2>/dev/null | head -n 1 || true)"
  MIN_IDX="$(ls "${V11_SPFX}"*.min 2>/dev/null | head -n 1 || true)"
  ZIP_IDX="$(ls "${V11_SPFX}"*.zipcodes 2>/dev/null | head -n 1 || true)"
  if [[ -z "$DIST_IDX" || -z "$MIN_IDX" || -z "$ZIP_IDX" ]]; then
    /usr/bin/time -v "$VG" autoindex \
      --workflow lr-giraffe \
      --threads "$THREADS" \
      --tmp-dir "$WORK_DIR/vg_tmp" \
      --prefix "$V11_SPFX" \
      --gbz "$SAMPLED_GBZ" \
      2> "$OUT_DIR/vg179_v11_autoindex_lrgiraffe.time.log"
    rm -rf "$WORK_DIR/vg_tmp"/*
    DIST_IDX="$(ls "${V11_SPFX}"*.dist | head -n 1)"
    MIN_IDX="$(ls "${V11_SPFX}"*.min | head -n 1)"
    ZIP_IDX="$(ls "${V11_SPFX}"*.zipcodes | head -n 1)"
  fi
  REF_PATHS="$V11_DIR/grch38_ref_paths_v11.txt"
  "$VG" paths -x "$SAMPLED_GBZ" -L -Q GRCh38 > "$REF_PATHS" || true
  [[ -s "$REF_PATHS" ]] || "$VG" paths -x "$SAMPLED_GBZ" -L | grep -E '^(GRCh38#0#)?chr([0-9]+|X|Y|M)($|#)' > "$REF_PATHS"
  GRAPH_LABEL="hprc-v1.1-mc-grch38-sampled-hifi"
  echo ">>> [Step 4/7] Smoke testing $GRAPH_LABEL..."
  smoke_test_graph "$SAMPLED_GBZ" "$DIST_IDX" "$MIN_IDX" "$ZIP_IDX" "$REF_PATHS"
fi

echo "$GRAPH_LABEL" > "$OUT_DIR/vg_graph_used.txt"
ls -lb "$SAMPLED_GBZ" "$DIST_IDX" "$MIN_IDX" "$ZIP_IDX" > "$OUT_DIR/vg179_active_index_sizes.txt"
cat "$OUT_DIR/vg179_active_index_sizes.txt"

echo ">>> Pre-warming $GRAPH_LABEL indexes into OS RAM page cache..."
t_warm0=$(date +%s)
cat "$SAMPLED_GBZ" "$DIST_IDX" "$MIN_IDX" "$ZIP_IDX" > /dev/null
t_warm1=$(date +%s)
echo "$((t_warm1 - t_warm0))" > "$OUT_DIR/vg179_prewarm_sec.txt"
echo ">>> Smoke test PASSED on $GRAPH_LABEL! (5,000 reads + 3 root-snarl regression reads + GRCh38 @SQ check)"
if [[ "$PREFLIGHT_ONLY" -eq 1 ]]; then
  echo ">>> --preflight-only requested -> stopping cleanly before full 30x alignment."
  exit 0
fi
echo ">>> Launching full 30x HG002 HiFi WGS alignment..."

# ------------------------------------------------------------------------------
# 5. Full 30x HG002 HiFi WGS Alignment with vg giraffe v1.79.0
# ------------------------------------------------------------------------------
BAM="$WORK_DIR/bams/hg002_hifi_vg179.bam"
rm -f "$BAM" "${BAM}.bai"
echo ">>> [Step 5/7] Aligning full 30x HG002 HiFi with vg giraffe v1.79.0 at $(date -u)..."
t_e2e0=$(date +%s)
/usr/bin/time -v "$VG" giraffe \
  -Z "$SAMPLED_GBZ" \
  -d "$DIST_IDX" \
  -m "$MIN_IDX" \
  -z "$ZIP_IDX" \
  --ref-paths "$REF_PATHS" \
  --sample HG002 \
  -b hifi \
  -f "$FQ" \
  -o sam \
  -t "$THREADS" \
  2> "$OUT_DIR/hg002_hifi_vg179.time.log" \
  | sed -u 's/GRCh38#0#//g' \
  | samtools sort -@ 16 -m 2G -l 1 -o "$BAM" -
samtools index -@ 16 "$BAM"
t_e2e1=$(date +%s)
echo "$((t_e2e1 - t_e2e0))" > "$OUT_DIR/hg002_hifi_vg179.e2e_sec.txt"
echo ">>> [vg giraffe v1.79.0] End-to-end align+sort+index finished in $((t_e2e1 - t_e2e0))s"
samtools flagstat -@ 16 "$BAM" > "$OUT_DIR/hg002_hifi_vg179.flagstat.txt"
cat "$OUT_DIR/hg002_hifi_vg179.flagstat.txt"

# ------------------------------------------------------------------------------
# 6. Parallel DeepVariant + hap.py v0.3.12 (GIAB v4.2.1 + v3.5)
#    6A: Official Giraffe-trained DeepVariant 1.9.0 HiFi model (author setup)
#    6B: Stock DeepVariant 1.8.0 PACBIO model (caller-controlled match)
#    On >=64 vCPUs (e.g. n2-highmem-96), 6A and 6B run CONCURRENTLY (~35 min total!)
# ------------------------------------------------------------------------------
echo ">>> [Step 6/7] Running DeepVariant (Giraffe-trained 1.9.0 + Stock 1.8.0; DV_THREADS=$DV_THREADS) + hap.py v0.3.12..."
TRUTH_VCF="$WORK_DIR/truth/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz"
TRUTH_BED="$WORK_DIR/truth/HG002_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed"

awk '$1 ~ /^chr([1-4])$/' "$TRUTH_BED" > "$WORK_DIR/dv/part_p1.bed"
awk '$1 ~ /^chr([5-9]|10|11)$/' "$TRUTH_BED" > "$WORK_DIR/dv/part_p2.bed"
awk '$1 ~ /^chr(1[2-9]|2[0-2])$/' "$TRUTH_BED" > "$WORK_DIR/dv/part_p3.bed"

run_dv_and_happy() {
  local label="$1"
  local dv_image="$2"
  local extra_dv_args="$3"
  local extra_mount="$4"
  local per_part_threads="$5"

  echo ">>> [DeepVariant:$label] Starting 3-way parallel calling ($dv_image, ${per_part_threads}t/part) at $(date -u)..."
  local pids=()
  for part in p1 p2 p3; do
    (
      # shellcheck disable=SC2086
      $DOCKER run --rm \
        -e TF_NUM_INTRAOP_THREADS="$per_part_threads" \
        -e TF_NUM_INTEROP_THREADS=2 \
        -e OMP_NUM_THREADS="$per_part_threads" \
        -v "$WORK_DIR/ref:/ref:ro" \
        -v "$WORK_DIR/bams:/bams:ro" \
        -v "$WORK_DIR/dv:/dv" \
        $extra_mount \
        "$dv_image" \
        /opt/deepvariant/bin/run_deepvariant \
          --model_type=PACBIO \
          $extra_dv_args \
          --ref=/ref/GRCh38.fa \
          --reads="/bams/hg002_hifi_vg179.bam" \
          --regions="/dv/part_${part}.bed" \
          --output_vcf="/dv/${label}_${part}.vcf.gz" \
          --num_shards="$per_part_threads" \
          > "$WORK_DIR/logs/dv_${label}_${part}.log" 2>&1
    ) &
    pids+=("$!")
  done
  local dv_fail=0
  for idx_p in 0 1 2; do
    if ! wait "${pids[$idx_p]}"; then
      echo "ERROR: DeepVariant [$label] part p$((idx_p + 1)) failed!" >&2
      tail -n 30 "$WORK_DIR/logs/dv_${label}_p$((idx_p + 1)).log" >&2 || true
      dv_fail=1
    fi
  done
  [[ "$dv_fail" -eq 0 ]]

  $DOCKER run --rm -v "$WORK_DIR/dv:/dv" "$dv_image" bash -c \
    "bcftools concat -O z -o /dv/${label}.vcf.gz /dv/${label}_p1.vcf.gz /dv/${label}_p2.vcf.gz /dv/${label}_p3.vcf.gz && tabix -p vcf /dv/${label}.vcf.gz && rm -f /dv/${label}_p*.vcf.gz*"

  $DOCKER run --rm \
    -v "$WORK_DIR/ref:/ref:ro" \
    -v "$WORK_DIR/truth:/truth:ro" \
    -v "$WORK_DIR/strat:/strat:ro" \
    -v "$WORK_DIR/dv:/dv:ro" \
    -v "$WORK_DIR/happy:/happy" \
    jmcdani20/hap.py:v0.3.12 \
    /opt/hap.py/bin/hap.py \
      "/truth/$(basename "$TRUTH_VCF")" \
      "/dv/${label}.vcf.gz" \
      -f "/truth/$(basename "$TRUTH_BED")" \
      -r /ref/GRCh38.fa \
      --stratification /strat/wgs_strat.tsv \
      --pass-only --no-decompose --no-leftshift \
      --engine=vcfeval --threads "$per_part_threads" \
      -o "/happy/${label}"

  cp "$WORK_DIR/happy/${label}.summary.csv" "$OUT_DIR/${label}.summary.csv"
  cp "$WORK_DIR/happy/${label}.extended.csv" "$OUT_DIR/${label}.extended.csv"
  echo ">>> [DeepVariant:$label] Summary:"
  cat "$OUT_DIR/${label}.summary.csv"
}

# 6A: Smoke-test Giraffe-trained DeepVariant 1.9.0 model on 50kb chr20 before full WGS
GIRAFFE_DV_OK=0
echo ">>> [6A] Smoke-testing Giraffe-trained DeepVariant 1.9.0 model on chr20:1000000-1050000..."
if $DOCKER run --rm \
  -v "$WORK_DIR/ref:/ref:ro" \
  -v "$WORK_DIR/bams:/bams:ro" \
  -v "$WORK_DIR/dv:/dv" \
  -v "$DV_MODEL_DIR:/dv_model:ro" \
  google/deepvariant:1.9.0 \
  /opt/deepvariant/bin/run_deepvariant \
    --model_type=PACBIO \
    --customized_model=/dv_model/checkpoint-140800-0.98024-1 \
    --ref=/ref/GRCh38.fa \
    --reads="/bams/hg002_hifi_vg179.bam" \
    --regions="chr20:1000000-1050000" \
    --output_vcf="/dv/smoke_giraffe_dv19.vcf.gz" \
    --num_shards=4 \
    > "$WORK_DIR/logs/dv_giraffe_smoke.log" 2>&1; then
  rm -f "$WORK_DIR/dv/smoke_giraffe_dv19.vcf.gz"*
  GIRAFFE_DV_OK=1
  echo ">>> [6A] Giraffe-trained DeepVariant 1.9.0 smoke test PASSED!"
else
  echo "WARNING: Giraffe-trained DeepVariant 1.9.0 smoke test failed; see $WORK_DIR/logs/dv_giraffe_smoke.log" >&2
  tail -n 30 "$WORK_DIR/logs/dv_giraffe_smoke.log" >&2 || true
fi

if [[ "$GIRAFFE_DV_OK" -eq 1 && "$DV_THREADS" -ge 64 ]]; then
  half_part=$(( DV_THREADS / 6 ))
  echo ">>> Running Giraffe DV 1.9.0 and Stock DV 1.8.0 CONCURRENTLY (6 shards x ${half_part}t = $((6 * half_part)) vCPUs)..."
  run_dv_and_happy \
    "hg002_hifi_vg179_dv_giraffe" \
    "google/deepvariant:1.9.0" \
    "--customized_model=/dv_model/checkpoint-140800-0.98024-1" \
    "-v $DV_MODEL_DIR:/dv_model:ro" \
    "$half_part" &
  pid_g=$!
  run_dv_and_happy \
    "hg002_hifi_vg179_dv_stock" \
    "google/deepvariant:1.8.0" \
    "" \
    "" \
    "$half_part" &
  pid_s=$!
  wait "$pid_g"
  wait "$pid_s"
else
  p_threads=$(( (DV_THREADS + 2) / 3 ))
  if [[ "$GIRAFFE_DV_OK" -eq 1 ]]; then
    run_dv_and_happy \
      "hg002_hifi_vg179_dv_giraffe" \
      "google/deepvariant:1.9.0" \
      "--customized_model=/dv_model/checkpoint-140800-0.98024-1" \
      "-v $DV_MODEL_DIR:/dv_model:ro" \
      "$p_threads"
  fi
  run_dv_and_happy \
    "hg002_hifi_vg179_dv_stock" \
    "google/deepvariant:1.8.0" \
    "" \
    "" \
    "$p_threads"
fi

# ------------------------------------------------------------------------------
# 7. Sniffles2 v2.8.1 + Truvari v5.5.0 (NIST CMRG v1.00 + GIAB v5.0q WGS)
# ------------------------------------------------------------------------------
echo ">>> [Step 7/7] Running Sniffles2 v2.8.1 + Truvari v5.5.0 (CMRG v1.00 + GIAB v5.0q WGS)..."
SV_VCF="$WORK_DIR/truth/HG002_GRCh38_CMRG_SV_v1.00.vcf.gz"
SV_BED="$WORK_DIR/truth/HG002_GRCh38_CMRG_SV_v1.00.bed"
sniffles --input "$BAM" --vcf "$WORK_DIR/sv/hg002_hifi_vg179.sv.vcf.gz" \
  --reference "$REF_FA" --threads "$DV_THREADS" --allow-overwrite

rm -rf "$WORK_DIR/sv/truvari_hg002_hifi_vg179"
truvari bench \
  -b "$SV_VCF" -c "$WORK_DIR/sv/hg002_hifi_vg179.sv.vcf.gz" -f "$REF_FA" \
  --includebed "$SV_BED" -o "$WORK_DIR/sv/truvari_hg002_hifi_vg179" --passonly
cp "$WORK_DIR/sv/truvari_hg002_hifi_vg179/summary.json" "$OUT_DIR/truvari_hg002_hifi_vg179.json"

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

rm -rf "$WORK_DIR/sv/truvari_v50q_vg179"
truvari bench \
  -b "$V50Q_DIR/v5.0q_sv50.vcf.gz" \
  -c "$WORK_DIR/sv/hg002_hifi_vg179.sv.vcf.gz" \
  -f "$REF_FA" \
  --includebed "$V50Q_DIR/v5.0q_stvar.bed" \
  --pick ac --passonly --dup-to-ins -r 2000 -C 5000 \
  -o "$WORK_DIR/sv/truvari_v50q_vg179"
cp "$WORK_DIR/sv/truvari_v50q_vg179/summary.json" "$OUT_DIR/truvari_v50q_wgs_vg179.json"

python3 - "$WORK_DIR/sv/hg002_hifi_vg179.sv.vcf.gz" "$OUT_DIR/sniffles_sv_type_counts_vg179.txt" "$GRAPH_LABEL" <<'PY'
import gzip, re, sys
from collections import Counter
svf, outp, glabel = sys.argv[1], sys.argv[2], sys.argv[3]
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
row = f"vg179_{glabel} | Total PASS={tot:6d} | INS={c['INS']:6d} | DEL={c['DEL']:6d} | DUP={c['DUP']:4d} | INV={c['INV']:4d} | BND={c['BND']:4d}\n"
print(row, end="")
open(outp, "w").write(row)
PY

# Archive VCFs & Truvari outputs cleanly (free ~65 GB BAM)
tar -C "$WORK_DIR" -czf "$WORK_DIR/wgs_vcfs.tar.gz" \
  $(cd "$WORK_DIR" && ls dv/hg002_hifi_vg179_*.vcf.gz* happy/hg002_hifi_vg179_*.vcf.gz* sv/hg002_hifi_vg179.sv.vcf.gz 2>/dev/null || true) \
  sv/truvari_hg002_hifi_vg179 sv/truvari_v50q_vg179
rm -f "$BAM" "${BAM}.bai"

echo ">>> vg giraffe v1.79.0 ($GRAPH_LABEL) Pass COMPLETE at $(date -u)!"
ls -lh "$OUT_DIR"
