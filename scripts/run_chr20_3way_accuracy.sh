#!/usr/bin/env bash
# ==============================================================================
# chr20 3-Way Accuracy & Diagnostic Sweep (TagAlign v2.2 vs minimap2 v2.31 vs vg v1.79.0)
#
# Reuses ALL prebuilt chr20 indexes (1, 90, 458 haplotypes) already on disk in
# ~/scaling_work/ from run_hap_scaling_sweep.sh — ZERO index rebuild time!
#
# Runs on the exact same 155,600 HG002 30x PacBio HiFi chr20 reads:
#   1. Leakage check for HG002, HG003, HG004, HG005, NA19240 on h90 & h458 GFAs
#   2. Emits sorted+indexed GRCh38 chr20 BAMs across all 8 configurations:
#        minimap2_h1, tagalign_h1, tagalign_h90, tagalign_h458,
#        vg_sampled_h90, vg_sampled_h458, vg_direct_h90, vg_direct_h458
#   3. Full per-BAM alignment stats (mapped %, aligned/clipped bp, identity, MAPQ60)
#      + diagnoses exact coordinates of the 2,630 reads unmapped in tagalign_h90
#   4. DeepVariant 1.8.0 (stock PACBIO) on all 8 BAMs + official Giraffe-trained
#      DeepVariant 1.9.0 model on vg_sampled_h90 & vg_sampled_h458 + hap.py v0.3.12
#      (GIAB v4.2.1 + v3.5 stratifications on chr20)
#   5. Sniffles2 v2.8.1 + Truvari v5.5.0 (GIAB v5.0q chr20 SVs + CMRG v1.00 chr20 SVs)
#      + exact Sniffles2 call inspection at chr20:25,544,091
#   6. Uploads chr20_3way_accuracy.tar.gz to GCS and optionally powers off VM.
#
# Usage:
#   bash ~/run_chr20_3way_accuracy.sh \
#     --threads 32 \
#     --gcs-out gs://your-tagalign-results/wgs_scaling_sweep \
#     --poweroff
# ==============================================================================
set -euo pipefail

THREADS=32
WORK_DIR="$HOME/scaling_work"
GCS_OUT=""
ALLOW_POWEROFF=0

while [[ $# -gt 0 ]]; do
  case "$1" in
    --threads|-t) THREADS="$2"; shift 2 ;;
    --work-dir|-w) WORK_DIR="$2"; shift 2 ;;
    --gcs-out) GCS_OUT="$2"; shift 2 ;;
    --poweroff|--auto-shutdown) ALLOW_POWEROFF=1; shift ;;
    -h|--help) sed -n '2,28p' "$0"; exit 0 ;;
    *) echo "Unknown argument: $1" >&2; exit 2 ;;
  esac
done

OUT_DIR="$WORK_DIR/results_chr20_accuracy"
mkdir -p "$WORK_DIR"/{bams,dv,happy,sv,truth,strat,dv_model,logs,tmp} "$OUT_DIR"
exec > >(tee -a "$OUT_DIR/chr20_3way_accuracy.log") 2>&1

cleanup() {
  local rc=$?
  rm -rf "$WORK_DIR/tmp"/* || true
  cp -r "$WORK_DIR/logs" "$OUT_DIR/" 2>/dev/null || true
  echo "============================================================"
  echo "[chr20 3-Way Accuracy] Exiting with status $rc at $(date -u)"
  tar -C "$WORK_DIR" -czf "$WORK_DIR/chr20_3way_accuracy.tar.gz" "$(basename "$OUT_DIR")" || true
  if [[ -n "$GCS_OUT" ]]; then
    local dest="${GCS_OUT%/}"
    gcloud storage cp "$WORK_DIR/chr20_3way_accuracy.tar.gz" "${dest}/chr20_3way_accuracy.tar.gz" || true
    gcloud storage cp -r "$OUT_DIR" "${dest}/" || true
  fi
  if [[ "$ALLOW_POWEROFF" -eq 1 ]]; then
    echo "[chr20 3-Way Accuracy] --poweroff requested -> powering off VM in 30s..."
    sleep 30
    sudo poweroff || true
  fi
  exit "$rc"
}
trap cleanup EXIT

echo "============================================================"
echo "chr20 3-Way Accuracy Sweep: TagAlign v2.2 vs minimap2 v2.31 vs vg v1.79.0"
echo "Host: $(hostname) | CPUs: $THREADS | RAM: $(free -h | awk '/Mem:/{print $2}')"
echo "Disk free: $(df -h "$WORK_DIR" | awk 'NR==2{print $4 " free / " $2 " total"}')"
echo "Started: $(date -u)"
echo "============================================================"

# ------------------------------------------------------------------------------
# 1. Verify existing inputs/indexes & install Docker + Sniffles2 + Truvari
# ------------------------------------------------------------------------------
echo ">>> [Step 1/6] Checking prebuilt indexes and installing callers (Docker, DeepVariant, hap.py, Sniffles2, Truvari)..."

TAGALIGN_BIN="$WORK_DIR/bin/tagalign"
VG="$WORK_DIR/bin/vg_179"
MM2="$WORK_DIR/bin/minimap2"
FQ="$WORK_DIR/reads/hg002_chr20_hifi_30x.fastq.gz"
CHR20_FA="$WORK_DIR/gfa/chr20_grch38.fa"
GFA_90="$WORK_DIR/gfa/chr20_h090_v11.gfa"
GFA_458="$WORK_DIR/gfa/chr20_h458_v21eval.gfa"

for f in "$TAGALIGN_BIN" "$VG" "$MM2" "$FQ" "$CHR20_FA" \
         "$WORK_DIR/idx/chr20_mm2_hifi.mmi" \
         "$WORK_DIR/idx/chr20_tagalign_h1.tidx" \
         "$WORK_DIR/idx/chr20_tagalign_h90.tidx" \
         "$WORK_DIR/idx/chr20_tagalign_h458.tidx"; do
  [[ -s "$f" ]] || { echo "ERROR: Missing required prebuilt file: $f" >&2; exit 1; }
done
[[ -s "${CHR20_FA}.fai" ]] || samtools faidx "$CHR20_FA"

if ! command -v gcc >/dev/null 2>&1 || ! command -v make >/dev/null 2>&1 \
   || ! dpkg -s python3-dev >/dev/null 2>&1 || ! dpkg -s zlib1g-dev >/dev/null 2>&1 \
   || ! command -v docker >/dev/null 2>&1 || ! command -v bcftools >/dev/null 2>&1 \
   || ! dpkg -s python3-venv >/dev/null 2>&1; then
  sudo apt-get update -qq
  sudo apt-get install -y -qq \
    build-essential python3-dev zlib1g-dev libbz2-dev liblzma-dev libcurl4-openssl-dev \
    docker.io python3-venv samtools tabix bcftools curl
fi
sudo systemctl enable --now docker >/dev/null 2>&1 || sudo service docker start >/dev/null 2>&1 || true

if [[ ! -x "$HOME/bioenv/bin/sniffles" || ! -x "$HOME/bioenv/bin/truvari" ]] \
   || ! "$HOME/bioenv/bin/python" -c "import pysam" >/dev/null 2>&1; then
  rm -rf "$HOME/bioenv"
  python3 -m venv "$HOME/bioenv"
  "$HOME/bioenv/bin/pip" install -q --upgrade pip wheel setuptools
  "$HOME/bioenv/bin/pip" install -q "sniffles==2.8.1" "truvari==5.5.0" "pysam"
fi
export PATH="$HOME/bioenv/bin:$WORK_DIR/bin:$PATH"

DOCKER="docker"
if ! docker ps >/dev/null 2>&1; then
  DOCKER="sudo docker"
fi
$DOCKER pull -q google/deepvariant:1.8.0
$DOCKER pull -q jmcdani20/hap.py:v0.3.12

# Official Giraffe-trained DeepVariant 1.9.0 HiFi checkpoint (Chang et al., 2025) — non-fatal optional add-on
DV_MODEL_DIR="$WORK_DIR/dv_model"
DV_MODEL_BASE="https://cgl.gi.ucsc.edu/data/lr-giraffe/deep_variant_models/2025-03-26"
GIRAFFE_DV_READY=1
for f in checkpoint-140800-0.98024-1.data-00000-of-00001 checkpoint-140800-0.98024-1.index model.example_info.json; do
  if [[ ! -s "$DV_MODEL_DIR/$f" ]]; then
    curl -sfL --retry 5 "$DV_MODEL_BASE/$f" -o "$DV_MODEL_DIR/$f" || { echo "WARNING: Could not fetch $f; skipping Giraffe DV 1.9.0"; GIRAFFE_DV_READY=0; }
  fi
done
if [[ "$GIRAFFE_DV_READY" -eq 1 && -s "$DV_MODEL_DIR/model.example_info.json" ]]; then
  cp -f "$DV_MODEL_DIR/model.example_info.json" "$DV_MODEL_DIR/checkpoint-140800-0.98024-1.example_info.json"
  $DOCKER pull -q google/deepvariant:1.9.0 || { echo "WARNING: Could not pull deepvariant:1.9.0"; GIRAFFE_DV_READY=0; }
else
  GIRAFFE_DV_READY=0
fi

{
  echo "timestamp_utc=$(date -u +%Y-%m-%dT%H:%M:%SZ)"
  echo "tagalign=$("$TAGALIGN_BIN" --version 2>&1 | head -n 1)"
  echo "minimap2=$("$MM2" --version 2>&1 | head -n 1)"
  echo "vg=$("$VG" version 2>&1 | head -n 1)"
  echo "samtools=$(samtools --version | head -n 1)"
  echo "sniffles=$(sniffles --version 2>&1 | head -n 1)"
  echo "truvari=$(truvari version 2>&1 | head -n 1)"
} | tee "$OUT_DIR/tool_versions.txt"

# ------------------------------------------------------------------------------
# 2. Sample & Parent Holdout Audit (HG002, HG003, HG004, HG005, NA19240)
# ------------------------------------------------------------------------------
echo ">>> [Step 2/6] Verifying HG002, HG003, HG004, HG005, NA19240 absence in chr20 GFAs..."
python3 - "$GFA_90" "$GFA_458" "$OUT_DIR/holdout_audit.json" <<'PY'
import json, sys
targets = ["HG002", "HG003", "HG004", "HG005", "NA19240"]
out = {}
for label, path in [("h90_v11", sys.argv[1]), ("h458_v21eval", sys.argv[2])]:
    samples = set()
    haps = set()
    with open(path) as fh:
        for line in fh:
            if line.startswith("W\t"):
                p = line.split("\t", 4)
                samples.add(p[1])
                haps.add((p[1], p[2]))
            elif line.startswith("P\t"):
                parts = line.split("\t", 2)[1].split("#")
                samples.add(parts[0])
                haps.add((parts[0], parts[1] if len(parts) > 1 else "0"))
    out[label] = {
        "unique_samples": len(samples),
        "unique_haplotypes": len(haps),
        "target_presence": {t: (t in samples) for t in targets},
    }
    print(f"[holdout_audit] {label}: samples={len(samples)}, haps={len(haps)}, targets={out[label]['target_presence']}")
json.dump(out, open(sys.argv[3], "w"), indent=2)
PY

# ------------------------------------------------------------------------------
# 3. Download & subset GIAB v4.2.1, v3.5 stratifications, CMRG v1.00, GIAB v5.0q to chr20
# ------------------------------------------------------------------------------
echo ">>> [Step 3/6] Fetching chr20 GIAB truths & v3.5 stratifications..."

HG002_BASE="https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio/HG002_NA24385_son/NISTv4.2.1/GRCh38"
for f in HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz.tbi HG002_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed; do
  [[ -s "$WORK_DIR/truth/$f" ]] || curl -sfL --retry 5 "$HG002_BASE/$f" -o "$WORK_DIR/truth/$f"
done

TRUTH_VCF="$WORK_DIR/truth/chr20_v4.2.1_benchmark.vcf.gz"
TRUTH_BED="$WORK_DIR/truth/chr20_v4.2.1_benchmark.bed"
if [[ ! -s "${TRUTH_VCF}.tbi" ]]; then
  bcftools view -r chr20 "$WORK_DIR/truth/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz" \
    | awk '!/^##contig=/ || /ID=chr20[,>]/' \
    | bgzip -c > "$TRUTH_VCF"
  tabix -f -p vcf "$TRUTH_VCF"
fi
awk -F'\t' '$1=="chr20"' "$WORK_DIR/truth/HG002_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed" > "$TRUTH_BED"

# GIAB v3.5 stratifications (subset to chr20 so hap.py with chr20 FASTA has zero contig warnings)
STRAT_BASE="https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/genome-stratifications/v3.5/GRCh38@all"
STRAT_TSV="$WORK_DIR/strat/chr20_strat.tsv"
: > "$STRAT_TSV"
for pair in \
  "AllDifficult:Union/GRCh38_alldifficultregions.bed.gz" \
  "Easy_NotInDifficult:Union/GRCh38_notinalldifficultregions.bed.gz" \
  "LowMapAndSegDups:Union/GRCh38_alllowmapandsegdupregions.bed.gz" \
  "SegDups:SegmentalDuplications/GRCh38_segdups.bed.gz" \
  "AllTandemRepeats:LowComplexity/GRCh38_AllTandemRepeats.bed.gz" \
  "Homopolymers_ge7bp:LowComplexity/GRCh38_AllHomopolymers_ge7bp_imperfectge11bp_slop5.bed.gz"; do
  name="${pair%%:*}"; rel="${pair#*:}"
  raw="$WORK_DIR/strat/raw_${name}.bed.gz"
  c20="$WORK_DIR/strat/chr20_${name}.bed.gz"
  [[ -s "$raw" ]] || curl -sfL --retry 5 "$STRAT_BASE/$rel" -o "$raw"
  if [[ ! -s "$c20" ]]; then
    zcat "$raw" | awk -F'\t' '$1=="chr20"' | bgzip -c > "$c20"
  fi
  printf "%s\t%s\n" "$name" "chr20_${name}.bed.gz" >> "$STRAT_TSV"
done

# GIAB v5.0q chr20 SVs (>=50 bp)
V50Q_BASE="https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio/HG002_NA24385_son/v5.0q"
[[ -s "$WORK_DIR/truth/v5.0q_stvar.vcf.gz" ]] || curl -sfL --retry 5 "$V50Q_BASE/HG002_GRCh38_v5.0q_stvar.vcf.gz" -o "$WORK_DIR/truth/v5.0q_stvar.vcf.gz"
[[ -s "$WORK_DIR/truth/v5.0q_stvar.bed" ]] || curl -sfL --retry 5 "$V50Q_BASE/HG002_GRCh38_v5.0q_stvar.benchmark.bed" -o "$WORK_DIR/truth/v5.0q_stvar.bed"
V50Q_CHR20_VCF="$WORK_DIR/truth/chr20_v5.0q_sv50.vcf.gz"
V50Q_CHR20_BED="$WORK_DIR/truth/chr20_v5.0q_sv50.bed"
if [[ ! -s "${V50Q_CHR20_VCF}.tbi" ]]; then
  zcat "$WORK_DIR/truth/v5.0q_stvar.vcf.gz" \
    | awk -F'\t' '/^##contig=/ {if(/ID=chr20[,>]/) print; next} /^#/ {print; next} $1=="chr20" && $5!="*" {d=length($4)-length($5); if(d<0) d=-d; if(d>=50) print}' \
    | bgzip -c > "$V50Q_CHR20_VCF"
  tabix -f -p vcf "$V50Q_CHR20_VCF"
fi
awk -F'\t' '$1=="chr20"' "$WORK_DIR/truth/v5.0q_stvar.bed" > "$V50Q_CHR20_BED"

# NIST CMRG v1.00 chr20 SVs
CMRG_BASE="https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio/HG002_NA24385_son/CMRG_v1.00/GRCh38/StructuralVariant"
for f in HG002_GRCh38_CMRG_SV_v1.00.vcf.gz HG002_GRCh38_CMRG_SV_v1.00.vcf.gz.tbi HG002_GRCh38_CMRG_SV_v1.00.bed; do
  [[ -s "$WORK_DIR/truth/$f" ]] || curl -sfL --retry 5 "$CMRG_BASE/$f" -o "$WORK_DIR/truth/$f"
done
CMRG_CHR20_VCF="$WORK_DIR/truth/chr20_cmrg_sv.vcf.gz"
CMRG_CHR20_BED="$WORK_DIR/truth/chr20_cmrg_sv.bed"
if [[ ! -s "${CMRG_CHR20_VCF}.tbi" ]]; then
  bcftools view -r chr20 "$WORK_DIR/truth/HG002_GRCh38_CMRG_SV_v1.00.vcf.gz" \
    | awk '!/^##contig=/ || /ID=chr20[,>]/' \
    | bgzip -c > "$CMRG_CHR20_VCF"
  tabix -f -p vcf "$CMRG_CHR20_VCF"
fi
awk -F'\t' '$1=="chr20"' "$WORK_DIR/truth/HG002_GRCh38_CMRG_SV_v1.00.bed" > "$CMRG_CHR20_BED"

# ------------------------------------------------------------------------------
# 4. Emit sorted + indexed GRCh38 chr20 BAMs across all 8 configurations
# ------------------------------------------------------------------------------
echo ">>> [Step 4/6] Emitting sorted+indexed chr20 BAMs across all 8 configurations..."
RG='@RG\tID:hg002_hifi\tSM:HG002\tPL:PACBIO'

# 4a. minimap2 v2.31 (h1, --secondary=no to match scaling sweep)
if [[ ! -s "$WORK_DIR/bams/minimap2_h1.bam.bai" ]]; then
  echo ">>> [BAM] minimap2_h1..."
  "$MM2" -ax map-hifi --secondary=no --MD -Y -R "$RG" -t "$THREADS" "$WORK_DIR/idx/chr20_mm2_hifi.mmi" "$FQ" \
    | samtools sort -@ 8 -m 2G -o "$WORK_DIR/bams/minimap2_h1.bam" -
  samtools index -@ 8 "$WORK_DIR/bams/minimap2_h1.bam"
fi

# 4b. TagAlign v2.2 (h1, h90, h458)
for lbl in h1 h90 h458; do
  bam="$WORK_DIR/bams/tagalign_${lbl}.bam"
  if [[ ! -s "${bam}.bai" ]]; then
    echo ">>> [BAM] tagalign_${lbl}..."
    "$TAGALIGN_BIN" align \
      --index "$WORK_DIR/idx/chr20_tagalign_${lbl}.tidx" \
      --reads "$FQ" -x hifi --format sam --MD --ref-name chr20 -R "$RG" -t "$THREADS" \
      | sed -E 's/GRCh38#0#chr20(#0)?/chr20/g' \
      | samtools sort -@ 8 -m 2G -o "$bam" -
    samtools index -@ 8 "$bam"
    c20_mapped="$(samtools idxstats "$bam" | awk '$1=="chr20"{print $3}')"
    echo ">>> [BAM] tagalign_${lbl} chr20 mapped records = ${c20_mapped:-0}"
    [[ "${c20_mapped:-0}" -gt 100000 ]] || { echo "ERROR: Contig normalization failed on tagalign_${lbl}!" >&2; samtools view -H "$bam" | grep '^@SQ' >&2; exit 1; }
  fi
done

# 4c. vg giraffe v1.79.0 (sampled h90/h458 + direct h90/h458 in parallel pairs!)
emit_vg_bam() {
  local mode="$1"
  local lbl="$2"
  local vg_t="$3"
  local pfx="$WORK_DIR/idx/chr20_vg_${mode}_${lbl}"
  local bam="$WORK_DIR/bams/vg_${mode}_${lbl}.bam"
  [[ -s "${bam}.bai" ]] && return 0

  local gbz dist minf zipf
  gbz="$(ls "${pfx}"*.gbz 2>/dev/null | head -n 1 || true)"
  dist="$(ls "${pfx}"*.dist 2>/dev/null | head -n 1 || true)"
  minf="$(ls "${pfx}"*.min 2>/dev/null | head -n 1 || true)"
  zipf="$(ls "${pfx}"*.zipcodes 2>/dev/null | head -n 1 || true)"
  if [[ -z "$gbz" || -z "$dist" || -z "$minf" || -z "$zipf" ]]; then
    echo "WARNING: Missing vg index files for ${mode}_${lbl}, skipping" >&2
    return 0
  fi

  local rpaths="$WORK_DIR/tmp/refpaths_${mode}_${lbl}.txt"
  "$VG" paths -x "$gbz" -L -Q GRCh38 > "$rpaths" || true
  [[ -s "$rpaths" ]] || "$VG" paths -x "$gbz" -L | grep -E 'chr20' > "$rpaths"
  echo ">>> [BAM] vg_${mode}_${lbl} (${vg_t}t, ref-paths: $(cat "$rpaths" | tr '\n' ' '))..."

  # Normalize GRCh38#0#chr20 (or GRCh38#0#chr20#0) -> chr20 in SAM header and RNAME
  "$VG" giraffe \
    -Z "$gbz" -d "$dist" -m "$minf" -z "$zipf" \
    --ref-paths "$rpaths" --sample HG002 \
    -b hifi -f "$FQ" -o sam -t "$vg_t" \
    | sed -E 's/GRCh38#0#chr20(#0)?/chr20/g' \
    | samtools sort -@ 4 -m 2G -T "$WORK_DIR/tmp/sort_vg_${mode}_${lbl}" -o "$bam" -
  samtools index -@ 4 "$bam"

  # Fail-closed verification that chr20 alignments are present
  local c20_mapped
  c20_mapped="$(samtools idxstats "$bam" | awk '$1=="chr20"{print $3}')"
  echo ">>> [BAM] vg_${mode}_${lbl} chr20 mapped records = ${c20_mapped:-0}"
  [[ "${c20_mapped:-0}" -gt 100000 ]] || { echo "ERROR: Contig normalization failed on vg_${mode}_${lbl}!" >&2; samtools view -H "$bam" | grep '^@SQ' >&2; exit 1; }
}

HALF_T=$(( THREADS / 2 ))
emit_vg_bam sampled h90 "$HALF_T" &
p1=$!
emit_vg_bam sampled h458 "$HALF_T" &
p2=$!
wait "$p1" "$p2"

emit_vg_bam direct h90 "$HALF_T" &
p1=$!
emit_vg_bam direct h458 "$HALF_T" &
p2=$!
wait "$p1" "$p2"

# ------------------------------------------------------------------------------
# 5. Alignment Stats Table & Diagnosis of the 2,630 Unmapped Reads in tagalign_h90
# ------------------------------------------------------------------------------
echo ">>> [Step 5/6] Computing full alignment stats across all 8 BAMs & diagnosing h90 unmapped reads..."
"$HOME/bioenv/bin/python" - "$WORK_DIR/bams" "$OUT_DIR" <<'PY'
import json, os, statistics, sys
import pysam

bam_dir, out_dir = sys.argv[1], sys.argv[2]
configs = [
    "minimap2_h1",
    "tagalign_h1", "tagalign_h90", "tagalign_h458",
    "vg_sampled_h90", "vg_sampled_h458",
    "vg_direct_h90", "vg_direct_h458",
]

stats = {}
for cfg in configs:
    bp = os.path.join(bam_dir, f"{cfg}.bam")
    if not os.path.exists(bp):
        continue
    prim_mapped = prim_unmapped = supp = sec = mapq60 = 0
    total_qlen = aligned_qbp = soft_clip_bp = hard_clip_bp = 0
    idents = []
    with pysam.AlignmentFile(bp, "rb") as bam:
        for r in bam.fetch(until_eof=True):
            if r.is_secondary:
                sec += 1
                continue
            if r.is_supplementary:
                supp += 1
                continue
            qlen = r.query_length or 0
            total_qlen += qlen
            if r.is_unmapped:
                prim_unmapped += 1
                continue
            prim_mapped += 1
            if r.mapping_quality >= 60:
                mapq60 += 1
            alen = r.query_alignment_length
            aligned_qbp += alen
            if r.cigartuples:
                for op, l in r.cigartuples:
                    if op == 4:
                        soft_clip_bp += l
                    elif op == 5:
                        hard_clip_bp += l
            if r.has_tag("NM") and alen > 0:
                nm = r.get_tag("NM")
                cigar_m_i_d = sum(l for op, l in (r.cigartuples or []) if op in (0, 1, 2, 7, 8))
                if cigar_m_i_d > 0:
                    idents.append(max(0.0, 1.0 - nm / cigar_m_i_d))
    tot_prim = prim_mapped + prim_unmapped
    stats[cfg] = {
        "total_primary": tot_prim,
        "primary_mapped": prim_mapped,
        "primary_mapped_pct": round(100.0 * prim_mapped / tot_prim, 4) if tot_prim else 0.0,
        "primary_unmapped": prim_unmapped,
        "supplementary": supp,
        "secondary": sec,
        "mapq60_reads": mapq60,
        "mapq60_pct_of_mapped": round(100.0 * mapq60 / prim_mapped, 3) if prim_mapped else 0.0,
        "total_primary_bp": total_qlen,
        "aligned_bp": aligned_qbp,
        "aligned_bp_pct": round(100.0 * aligned_qbp / total_qlen, 4) if total_qlen else 0.0,
        "soft_clip_bp": soft_clip_bp,
        "soft_clip_pct": round(100.0 * soft_clip_bp / total_qlen, 4) if total_qlen else 0.0,
        "median_identity": round(100.0 * statistics.median(idents), 4) if idents else None,
    }
    print(f"[aln_stats] {cfg:16s}: mapped={prim_mapped}/{tot_prim} ({stats[cfg]['primary_mapped_pct']:.2f}%) supp={supp} mapq60={stats[cfg]['mapq60_pct_of_mapped']:.1f}% aln_bp={stats[cfg]['aligned_bp_pct']:.2f}% clip={stats[cfg]['soft_clip_pct']:.2f}% med_id={stats[cfg]['median_identity']}")

json.dump(stats, open(os.path.join(out_dir, "chr20_alignment_stats.json"), "w"), indent=2)

# Diagnose exact reads unmapped in tagalign_h90 using minimap2_h1 reference positions
h90_unmapped = set()
with pysam.AlignmentFile(os.path.join(bam_dir, "tagalign_h90.bam"), "rb") as bam:
    for r in bam.fetch(until_eof=True):
        if not r.is_secondary and not r.is_supplementary and r.is_unmapped:
            h90_unmapped.add(r.query_name)

bins = {}
centro_25_32mb = 0
telomere_edges = 0
sample_coords = []
with pysam.AlignmentFile(os.path.join(bam_dir, "minimap2_h1.bam"), "rb") as bam:
    for r in bam.fetch(until_eof=True):
        if not r.is_secondary and not r.is_supplementary and r.query_name in h90_unmapped and not r.is_unmapped:
            mb = r.reference_start // 1_000_000
            bins[f"{mb}-{mb+1}Mb"] = bins.get(f"{mb}-{mb+1}Mb", 0) + 1
            if 25_000_000 <= r.reference_start <= 32_500_000:
                centro_25_32mb += 1
            if r.reference_start < 1_000_000 or r.reference_start > 63_400_000:
                telomere_edges += 1
            if len(sample_coords) < 20:
                sample_coords.append([r.query_name, r.reference_start, r.reference_end, r.mapping_quality])

top_bins = sorted(bins.items(), key=lambda kv: -kv[1])[:12]
diag = {
    "h90_unmapped_total": len(h90_unmapped),
    "in_chr20_centromere_25_32.5Mb": centro_25_32mb,
    "in_chr20_centromere_pct": round(100.0 * centro_25_32mb / max(1, len(h90_unmapped)), 2),
    "in_telomere_1Mb_edges": telomere_edges,
    "top_1Mb_bins": top_bins,
    "sample_coords": sample_coords,
}
print(f"[h90_dip_diag] total_unmapped={len(h90_unmapped)}, centromere_25_32.5Mb={centro_25_32mb} ({diag['in_chr20_centromere_pct']}%), top_bins={top_bins[:6]}")
json.dump(diag, open(os.path.join(out_dir, "h90_unmapped_diagnosis.json"), "w"), indent=2)
PY

# ------------------------------------------------------------------------------
# 6. Variant Calling: DeepVariant + hap.py + Sniffles2 + Truvari (all 8 BAMs)
# ------------------------------------------------------------------------------
echo ">>> [Step 6/6] Running DeepVariant (stock 1.8.0 + Giraffe-trained 1.9.0) + hap.py + Sniffles2 + Truvari..."

run_one_dv_happy() {
  local label="$1"
  local bam_base="$2"
  local dv_image="$3"
  local extra_flags="$4"
  local extra_mount="$5"
  local shards="$6"

  local vcf="$WORK_DIR/dv/${label}.vcf.gz"
  if [[ ! -s "$vcf" ]]; then
    echo ">>> [DV] ${label} (${dv_image}, ${shards} shards)..."
    # shellcheck disable=SC2086
    $DOCKER run --rm \
      -v "$WORK_DIR/gfa:/ref:ro" \
      -v "$WORK_DIR/bams:/bams:ro" \
      -v "$WORK_DIR/dv:/dv" \
      $extra_mount \
      "$dv_image" \
      /opt/deepvariant/bin/run_deepvariant \
        --model_type=PACBIO \
        $extra_flags \
        --ref=/ref/chr20_grch38.fa \
        --reads="/bams/${bam_base}.bam" \
        --regions="chr20" \
        --output_vcf="/dv/${label}.vcf.gz" \
        --intermediate_results_dir="/tmp/dv_tmp_${label}" \
        --num_shards="$shards" \
        > "$WORK_DIR/logs/dv_${label}.log" 2>&1
  fi

  if [[ ! -s "$OUT_DIR/${label}.extended.csv" ]]; then
    echo ">>> [hap.py] ${label}..."
    $DOCKER run --rm \
      -v "$WORK_DIR/gfa:/ref:ro" \
      -v "$WORK_DIR/truth:/truth:ro" \
      -v "$WORK_DIR/strat:/strat:ro" \
      -v "$WORK_DIR/dv:/dv:ro" \
      -v "$WORK_DIR/happy:/happy" \
      jmcdani20/hap.py:v0.3.12 \
      /opt/hap.py/bin/hap.py \
        /truth/chr20_v4.2.1_benchmark.vcf.gz \
        "/dv/${label}.vcf.gz" \
        -f /truth/chr20_v4.2.1_benchmark.bed \
        -r /ref/chr20_grch38.fa \
        --stratification /strat/chr20_strat.tsv \
        --pass-only --no-decompose --no-leftshift \
        --engine=vcfeval --threads "$shards" \
        -o "/happy/${label}" \
        > "$WORK_DIR/logs/happy_${label}.log" 2>&1
    cp "$WORK_DIR/happy/${label}.summary.csv" "$OUT_DIR/${label}.summary.csv"
    cp "$WORK_DIR/happy/${label}.extended.csv" "$OUT_DIR/${label}.extended.csv"
  fi
}

run_one_sv() {
  local cfg="$1"
  local bam="$WORK_DIR/bams/${cfg}.bam"
  [[ -s "$bam" ]] || return 0
  local sv_vcf="$WORK_DIR/sv/${cfg}.sv.vcf.gz"
  echo ">>> [SV] Sniffles2 + Truvari on ${cfg}..."
  sniffles --input "$bam" --vcf "$sv_vcf" --reference "$CHR20_FA" --threads "$THREADS" --allow-overwrite \
    > "$WORK_DIR/logs/sniffles_${cfg}.log" 2>&1
  [[ -s "${sv_vcf}.tbi" ]] || tabix -f -p vcf "$sv_vcf"

  rm -rf "$WORK_DIR/sv/truvari_v50q_${cfg}"
  truvari bench \
    -b "$V50Q_CHR20_VCF" -c "$sv_vcf" -f "$CHR20_FA" \
    --includebed "$V50Q_CHR20_BED" \
    --pick ac --passonly --dup-to-ins -r 2000 -C 5000 \
    -o "$WORK_DIR/sv/truvari_v50q_${cfg}" \
    > "$WORK_DIR/logs/truvari_v50q_${cfg}.log" 2>&1
  cp "$WORK_DIR/sv/truvari_v50q_${cfg}/summary.json" "$OUT_DIR/truvari_v50q_${cfg}.json"

  rm -rf "$WORK_DIR/sv/truvari_cmrg_${cfg}"
  truvari bench \
    -b "$CMRG_CHR20_VCF" -c "$sv_vcf" -f "$CHR20_FA" \
    --includebed "$CMRG_CHR20_BED" --passonly \
    -o "$WORK_DIR/sv/truvari_cmrg_${cfg}" \
    > "$WORK_DIR/logs/truvari_cmrg_${cfg}.log" 2>&1
  cp "$WORK_DIR/sv/truvari_cmrg_${cfg}/summary.json" "$OUT_DIR/truvari_cmrg_${cfg}.json"
  cp "$sv_vcf" "$OUT_DIR/${cfg}.sv.vcf.gz"
}

# Run Sniffles2 + Truvari first (~10s per BAM on chr20!)
for cfg in minimap2_h1 tagalign_h1 tagalign_h90 tagalign_h458 vg_sampled_h90 vg_sampled_h458 vg_direct_h90 vg_direct_h458; do
  run_one_sv "$cfg"
done

# Run DeepVariant + hap.py in 2-way parallel pairs (16 shards each = 32 vCPUs saturated!)
run_one_dv_happy "tagalign_h1_dv18" "tagalign_h1" "google/deepvariant:1.8.0" "" "" 16 &
pid1=$!
run_one_dv_happy "minimap2_h1_dv18" "minimap2_h1" "google/deepvariant:1.8.0" "" "" 16 &
pid2=$!
wait "$pid1" "$pid2"

run_one_dv_happy "tagalign_h90_dv18" "tagalign_h90" "google/deepvariant:1.8.0" "" "" 16 &
pid1=$!
run_one_dv_happy "tagalign_h458_dv18" "tagalign_h458" "google/deepvariant:1.8.0" "" "" 16 &
pid2=$!
wait "$pid1" "$pid2"

run_one_dv_happy "vg_sampled_h90_dv18" "vg_sampled_h90" "google/deepvariant:1.8.0" "" "" 16 &
pid1=$!
run_one_dv_happy "vg_sampled_h458_dv18" "vg_sampled_h458" "google/deepvariant:1.8.0" "" "" 16 &
pid2=$!
wait "$pid1" "$pid2"

run_one_dv_happy "vg_direct_h90_dv18" "vg_direct_h90" "google/deepvariant:1.8.0" "" "" 16 &
pid1=$!
run_one_dv_happy "vg_direct_h458_dv18" "vg_direct_h458" "google/deepvariant:1.8.0" "" "" 16 &
pid2=$!
wait "$pid1" "$pid2"

# Also run official Giraffe-trained DeepVariant 1.9.0 model on vg BAMs (non-fatal if checkpoint fails)
if [[ "$GIRAFFE_DV_READY" -eq 1 ]]; then
  GFLAGS="--customized_model=/dv_model/checkpoint-140800-0.98024-1"
  GMOUNT="-v $DV_MODEL_DIR:/dv_model:ro"
  ( run_one_dv_happy "vg_sampled_h90_dv19giraffe" "vg_sampled_h90" "google/deepvariant:1.9.0" "$GFLAGS" "$GMOUNT" 16 || echo "WARNING: dv19giraffe sampled h90 failed" ) &
  pid1=$!
  ( run_one_dv_happy "vg_sampled_h458_dv19giraffe" "vg_sampled_h458" "google/deepvariant:1.9.0" "$GFLAGS" "$GMOUNT" 16 || echo "WARNING: dv19giraffe sampled h458 failed" ) &
  pid2=$!
  wait "$pid1" "$pid2" || true

  run_one_dv_happy "vg_direct_h458_dv19giraffe" "vg_direct_h458" "google/deepvariant:1.9.0" "$GFLAGS" "$GMOUNT" 32 || echo "WARNING: dv19giraffe direct h458 failed"
fi

# ------------------------------------------------------------------------------
# Summarize everything into a single clean JSON + Markdown table
# ------------------------------------------------------------------------------
python3 - "$OUT_DIR" <<'PY'
import csv, glob, gzip, json, os, sys

out_dir = sys.argv[1]
aln_stats = json.load(open(os.path.join(out_dir, "chr20_alignment_stats.json")))

def parse_happy(path):
    if not os.path.exists(path):
        return {}
    res = {}
    with open(path) as f:
        for row in csv.DictReader(f):
            if row["Subtype"] == "*" and row["Filter"] == "PASS":
                sub = row["Subset"]
                if sub in ("*", "Easy_NotInDifficult", "AllDifficult", "AllTandemRepeats", "Homopolymers_ge7bp", "LowMapAndSegDups", "SegDups"):
                    res[f"{row['Type']}:{sub}"] = {
                        "truth": int(row["TRUTH.TOTAL"]),
                        "tp": int(row["TRUTH.TP"]),
                        "fn": int(row["TRUTH.FN"]),
                        "fp": int(row["QUERY.FP"]),
                        "recall": round(float(row["METRIC.Recall"]) * 100, 4),
                        "precision": round(float(row["METRIC.Precision"]) * 100, 4),
                        "f1": round(float(row["METRIC.F1_Score"]) * 100, 4),
                    }
    return res

def parse_bubble_call(vcf_path):
    if not os.path.exists(vcf_path):
        return []
    hits = []
    with gzip.open(vcf_path, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            pos = int(p[1])
            if p[0] == "chr20" and 25_543_000 <= pos <= 25_545_500:
                info = dict(kv.split("=", 1) for kv in p[7].split(";") if "=" in kv)
                gt = p[9].split(":")[0]
                hits.append({
                    "pos": pos, "filter": p[6], "svtype": info.get("SVTYPE"),
                    "svlen": info.get("SVLEN"), "support": info.get("SUPPORT"), "gt": gt,
                })
    return hits

summary = {
    "holdout_audit": json.load(open(os.path.join(out_dir, "holdout_audit.json"))),
    "h90_unmapped_diagnosis": json.load(open(os.path.join(out_dir, "h90_unmapped_diagnosis.json"))),
    "alignment_stats": aln_stats,
    "small_variants": {},
    "structural_variants_v50q": {},
    "structural_variants_cmrg": {},
    "bubble_chr20_25544091_calls": {},
}

for p in sorted(glob.glob(os.path.join(out_dir, "*.extended.csv"))):
    lbl = os.path.basename(p)[:-len(".extended.csv")]
    summary["small_variants"][lbl] = parse_happy(p)

for cfg in aln_stats:
    p50 = os.path.join(out_dir, f"truvari_v50q_{cfg}.json")
    pcm = os.path.join(out_dir, f"truvari_cmrg_{cfg}.json")
    if os.path.exists(p50):
        summary["structural_variants_v50q"][cfg] = json.load(open(p50))
    if os.path.exists(pcm):
        summary["structural_variants_cmrg"][cfg] = json.load(open(pcm))
    summary["bubble_chr20_25544091_calls"][cfg] = parse_bubble_call(os.path.join(out_dir, f"{cfg}.sv.vcf.gz"))

json.dump(summary, open(os.path.join(out_dir, "chr20_3way_accuracy_summary.json"), "w"), indent=2)

lines = [
    "# chr20 3-Way Accuracy Summary (HG002 30x PacBio HiFi)",
    "",
    "| Run | Easy SNP F1 | All SNP F1 | SegDup SNP F1 | All INDEL F1 | v5.0q SV F1 (TP/FP/FN) | Bubble 25.54Mb Call |",
    "|---|---:|---:|---:|---:|---|---|",
]
for lbl, sv_data in summary["small_variants"].items():
    base_cfg = lbl.replace("_dv19giraffe", "").replace("_dv18", "")
    v50 = summary["structural_variants_v50q"].get(base_cfg, {})
    bub = summary["bubble_chr20_25544091_calls"].get(base_cfg, [])
    bub_s = "; ".join(f"{b['svtype']}:{b['svlen']}({b['gt']})" for b in bub) or "none"
    f1_sv = f"{v50.get('f1', 0)*100:.2f}% ({v50.get('TP-base')}/{v50.get('FP')}/{v50.get('FN')})" if v50 else "—"
    lines.append(
        f"| `{lbl}` | {sv_data.get('SNP:Easy_NotInDifficult',{}).get('f1','—')} "
        f"| {sv_data.get('SNP:*',{}).get('f1','—')} "
        f"| {sv_data.get('SNP:SegDups',{}).get('f1','—')} "
        f"| {sv_data.get('INDEL:*',{}).get('f1','—')} "
        f"| {f1_sv} | {bub_s} |"
    )
md = "\n".join(lines) + "\n"
open(os.path.join(out_dir, "chr20_3way_accuracy_table.md"), "w").write(md)
print(md)
PY
echo ">>> chr20 3-Way Accuracy Sweep COMPLETE at $(date -u)!"
