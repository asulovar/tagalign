#!/usr/bin/env bash
# ==============================================================================
# TagAlign v2.0.0 — Resume Right at Step 4 (Zero Re-running of TagAlign/minimap2!)
#   1. Runs biological gene rescue (bundled GENCODE v46 + NIST CMRG 273 genes)
#   2. Slices TagAlign & minimap2 IGV BAMs for top 8 rescued loci & checkpoints to GCS
#   3. Runs Stage B: official vg giraffe v1.68.0 (PMC12633584) on HPRC v1.1 d9 graph
#      + 3-way parallel DeepVariant 1.8.0 + hap.py + Sniffles2/Truvari
#   4. Slices matching vg giraffe IGV BAMs, runs 3-way biological gene rescue,
#      uploads ALL VCFs + IGV BAMs + benchmarks to GCS, and auto-powers off VM
# ==============================================================================
set -euo pipefail

export PATH="$HOME/bioenv/bin:$HOME/.local/bin:$PATH"
THREADS="${1:-32}"
WORK_DIR="${2:-$HOME/wgs_work}"
GCS_OUT="${3:-gs://tagalign-wgs-results/wgs_full}"
REPO_DIR="$(cd "$(dirname "$0")/.." && pwd)"
OUT_DIR="$WORK_DIR/benchmarks_wgs_full"

mkdir -p "$WORK_DIR"/{bams,dv,happy,sv,logs,igv_slices,annot} "$OUT_DIR"
exec > >(tee -a "$OUT_DIR/stageB_resume.log") 2>&1

cleanup_and_shutdown() {
  local rc=$?
  echo "============================================================"
  echo "[TagAlign Stage B] Exiting with status $rc at $(date -u)"
  tar -C "$WORK_DIR" -czf "$WORK_DIR/wgs_full_benchmarks.tar.gz" benchmarks_wgs_full || true
  gcloud storage cp "$WORK_DIR/wgs_full_benchmarks.tar.gz" "${GCS_OUT%/}/wgs_full_benchmarks.tar.gz" || true
  gcloud storage cp -r "$OUT_DIR" "${GCS_OUT%/}/" || true
  if [[ -f "$WORK_DIR/wgs_vcfs.tar.gz" ]]; then
    gcloud storage cp "$WORK_DIR/wgs_vcfs.tar.gz" "${GCS_OUT%/}/wgs_vcfs.tar.gz" || true
  fi
  if [[ -f "$WORK_DIR/igv_slices.tar.gz" ]]; then
    gcloud storage cp "$WORK_DIR/igv_slices.tar.gz" "${GCS_OUT%/}/igv_slices.tar.gz" || true
  fi
  echo "[TagAlign Stage B] Uploads complete -> powering off VM in 30s..."
  sleep 30
  sudo poweroff || true
}
trap cleanup_and_shutdown EXIT

MINIMAP2="$WORK_DIR/bin/minimap2"
REF_FA="$WORK_DIR/ref/GRCh38.fa"
FQ="$WORK_DIR/reads/hg002_hifi_30x.fastq.gz"
TRUTH_VCF="$WORK_DIR/truth/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz"
TRUTH_BED="$WORK_DIR/truth/HG002_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed"
SV_VCF="$WORK_DIR/truth/HG002_GRCh38_CMRG_SV_v1.00.vcf.gz"
SV_BED="$WORK_DIR/truth/HG002_GRCh38_CMRG_SV_v1.00.bed"
BAM="$WORK_DIR/bams/hg002_hifi_tagalign_v2.bam"
CMRG_GENES="$WORK_DIR/annot/GRCh38_CMRG_benchmark_gene_coordinates.bed"
GENCODE_GTF="$REPO_DIR/scripts/gencode_v46_protein_coding.gtf.gz"
IGV_BED="$OUT_DIR/top_loci_for_igv.bed"
p_threads=$(( (THREADS + 2) / 3 ))

echo "============================================================"
echo "TagAlign Stage B + Biological Rescue Resume (Zero Re-alignment of TagAlign!)"
echo "Host: $(hostname) | CPUs: $THREADS | Started: $(date -u)"
echo "============================================================"

# ------------------------------------------------------------------------------
# 1-2. Stage A (skip if already completed and uploaded!)
# ------------------------------------------------------------------------------
if [[ ! -f "$WORK_DIR/igv_slices/hg002_hifi_tagalign_top_loci.bam.bai" ]]; then
  echo ">>> [1/4] Running biological gene-rescue (bundled GENCODE v46 + NIST CMRG 273 genes)..."
  [[ -f "$CMRG_GENES" ]] || curl -fL --retry 5 "https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio/HG002_NA24385_son/CMRG_v1.00/GRCh38/SupplementaryFiles/GRCh38_CMRG_benchmark_gene_coordinates.bed" -o "$CMRG_GENES"

  python3 "$REPO_DIR/scripts/analyze_wgs_rescued_variants.py" \
    --work-dir "$WORK_DIR" \
    --out-dir "$OUT_DIR" \
    --dataset hg002_hifi \
    --cmrg-gene-bed "$CMRG_GENES" \
    --gencode-gtf "$GENCODE_GTF"

  echo ">>> [2/4] Slicing IGV BAMs for top 8 rescued loci & checkpointing Stage A to GCS..."
  cp "$IGV_BED" "$WORK_DIR/igv_slices/"
  if [[ -f "$BAM" && ! -f "$WORK_DIR/igv_slices/hg002_hifi_tagalign_top_loci.bam.bai" ]]; then
    samtools view -@ 16 -b -L "$IGV_BED" -o "$WORK_DIR/igv_slices/hg002_hifi_tagalign_top_loci.bam" "$BAM"
    samtools index -@ 8 "$WORK_DIR/igv_slices/hg002_hifi_tagalign_top_loci.bam"
    samtools fastq -@ 8 -F 2304 "$WORK_DIR/igv_slices/hg002_hifi_tagalign_top_loci.bam" > "$WORK_DIR/igv_slices/top_loci_reads.fq"
    "$MINIMAP2" -ax map-hifi --MD -Y -R "@RG\tID:hg002_hifi\tSM:HG002\tPL:PACBIO" -t "$THREADS" \
      "$WORK_DIR/ref/GRCh38.hifi.mmi" "$WORK_DIR/igv_slices/top_loci_reads.fq" \
      | samtools sort -@ 8 -o "$WORK_DIR/igv_slices/hg002_hifi_minimap2_top_loci.bam" -
    samtools index -@ 8 "$WORK_DIR/igv_slices/hg002_hifi_minimap2_top_loci.bam"
    rm -f "$WORK_DIR/igv_slices/top_loci_reads.fq" "$BAM" "${BAM}.bai"
  fi

  tar -C "$WORK_DIR" -czf "$WORK_DIR/igv_slices.tar.gz" igv_slices
  tar -C "$WORK_DIR" -czf "$WORK_DIR/wgs_vcfs.tar.gz" \
    dv/hg002_hifi_tagalign.vcf.gz dv/hg002_hifi_tagalign.vcf.gz.tbi \
    dv/hg002_hifi_minimap2.vcf.gz dv/hg002_hifi_minimap2.vcf.gz.tbi \
    happy/hg002_hifi_tagalign.vcf.gz happy/hg002_hifi_tagalign.vcf.gz.tbi \
    happy/hg002_hifi_minimap2.vcf.gz happy/hg002_hifi_minimap2.vcf.gz.tbi \
    sv/hg002_hifi_tagalign.sv.vcf.gz sv/hg002_hifi_minimap2.sv.vcf.gz \
    sv/truvari_hg002_hifi_tagalign sv/truvari_hg002_hifi_minimap2
  tar -C "$WORK_DIR" -czf "$WORK_DIR/wgs_full_benchmarks.tar.gz" benchmarks_wgs_full
  gcloud storage cp "$WORK_DIR/wgs_full_benchmarks.tar.gz" "${GCS_OUT%/}/wgs_full_benchmarks.tar.gz" || true
  gcloud storage cp "$WORK_DIR/wgs_vcfs.tar.gz" "${GCS_OUT%/}/wgs_vcfs.tar.gz" || true
  gcloud storage cp "$WORK_DIR/igv_slices.tar.gz" "${GCS_OUT%/}/igv_slices.tar.gz" || true
  gcloud storage cp -r "$OUT_DIR" "${GCS_OUT%/}/" || true
  echo ">>> Stage A biological rescue + VCFs + IGV slices safely uploaded to GCS!"
else
  echo ">>> Skipping already-completed Stage A (IGV slices & rescue already present)."
fi

# ------------------------------------------------------------------------------
# 3. Stage B: Official vg giraffe v1.68.0 (PMC12633584) on HPRC v1.1 d9 graph
# ------------------------------------------------------------------------------
echo ">>> [3/4] Running official vg giraffe v1.68.0 on AF-filtered HPRC v1.1 d9 graph..."
VG168="$WORK_DIR/bin/vg_168"
if [[ ! -x "$VG168" ]]; then
  curl -fL --retry 5 "https://github.com/vgteam/vg/releases/download/v1.68.0/vg" -o "$VG168"
  chmod +x "$VG168"
fi
"$VG168" version

# Free disk space from broken v1.79.0 unfiltered indexes
rm -f "$WORK_DIR/shards/hprc_wgs.gbz" "$WORK_DIR/shards/hprc_wgs_v179.dist" \
      "$WORK_DIR/shards/hprc_wgs.longread.withzip.min" "$WORK_DIR/shards/hprc_wgs.longread.zipcodes"

D9_GBZ="$WORK_DIR/shards/hprc_v1.1_d9.gbz"
D9_DIST="$WORK_DIR/shards/hprc_v1.1_d9.dist"
D9_MIN="$WORK_DIR/shards/hprc_v1.1_d9.longread.withzip.min"
D9_ZIP="$WORK_DIR/shards/hprc_v1.1_d9.longread.zipcodes"
D9_REF="$WORK_DIR/shards/vg_d9_ref_paths.txt"

[[ -s "$D9_GBZ" ]] || curl -fL --retry 5 "https://s3-us-west-2.amazonaws.com/human-pangenomics/pangenomes/freeze/freeze1/minigraph-cactus/hprc-v1.1-mc-grch38/hprc-v1.1-mc-grch38.d9.gbz" -o "$D9_GBZ"
if [[ ! -s "$D9_DIST" ]]; then
  /usr/bin/time -v "$VG168" index -t "$THREADS" -j "$D9_DIST" "$D9_GBZ" \
    2> "$OUT_DIR/vg168_d9_dist.time.log"
fi
# Note: -W (weighted minimizers) OOM-killed at 249.8 GiB RAM on 251 GiB VM; run unweighted (-k 31 -w 50) safely!
if [[ ! -s "$D9_MIN" || ! -s "$D9_ZIP" ]]; then
  rm -f "$D9_MIN" "$D9_ZIP"
  /usr/bin/time -v "$VG168" minimizer -t 16 \
    -d "$D9_DIST" -o "$D9_MIN" -z "$D9_ZIP" \
    -k 31 -w 50 "$D9_GBZ" \
    2> "$OUT_DIR/vg168_d9_minimizer_unweighted.time.log"
fi
"$VG168" paths -L -x "$D9_GBZ" | grep -E '^GRCh38#0#chr([0-9]+|X|Y)$' > "$D9_REF"
ls -l "$D9_GBZ" "$D9_DIST" "$D9_MIN" "$D9_ZIP" > "$OUT_DIR/vg168_d9_index_sizes.txt"

VG_BAM="$WORK_DIR/bams/hg002_hifi_vg_giraffe.bam"
if [[ ! -f "${VG_BAM}.bai" ]]; then
  rm -f "$VG_BAM" "${VG_BAM}.bai"
  echo ">>> Aligning full 24-chr 30x HG002 HiFi with vg giraffe v1.68.0 at $(date -u)..."
  t_vg0=$(date +%s)
  /usr/bin/time -v "$VG168" giraffe \
    -Z "$D9_GBZ" -d "$D9_DIST" -m "$D9_MIN" -z "$D9_ZIP" \
    --ref-paths "$D9_REF" -b hifi -f "$FQ" \
    -o sam --named-coordinates --prune-low-cplx -t "$THREADS" \
    2> "$OUT_DIR/hg002_hifi_vg_giraffe.time.log" \
    | sed 's/GRCh38#0#//g' \
    | samtools addreplacerg -@ 8 -u -r "@RG\tID:hg002_hifi\tSM:HG002\tPL:PACBIO" - \
    | samtools sort -@ 16 -m 2G -l 1 -o "$VG_BAM" -
  samtools index -@ 16 "$VG_BAM"
  t_vg1=$(date +%s)
  echo "$((t_vg1 - t_vg0))" > "$OUT_DIR/hg002_hifi_vg_giraffe.e2e_sec.txt"
  echo ">>> [vg giraffe v1.68.0] End-to-end align+sort+index finished in $((t_vg1 - t_vg0))s"
  samtools flagstat -@ 16 "$VG_BAM" > "$OUT_DIR/hg002_hifi_vg_giraffe.flagstat.txt"
fi

# ------------------------------------------------------------------------------
# 4. Score vg giraffe v1.68.0 (3-way DeepVariant + hap.py + Sniffles2/Truvari + 3-way Rescue)
# ------------------------------------------------------------------------------
echo ">>> [4/4] Running 3-way DeepVariant 1.8.0 + hap.py + Sniffles2/Truvari for vg giraffe v1.68.0..."
docker run --rm -v "$WORK_DIR/dv:/dv" google/deepvariant:1.8.0 bash -c \
  "rm -f /dv/hg002_hifi_vg_giraffe.vcf.gz /dv/hg002_hifi_vg_giraffe.vcf.gz.tbi /dv/hg002_hifi_vg_giraffe_p*"
awk '$1 ~ /^chr([1-4])$/' "$TRUTH_BED" > "$WORK_DIR/dv/hg002_hifi_vg_giraffe_p1.bed"
awk '$1 ~ /^chr([5-9]|10|11)$/' "$TRUTH_BED" > "$WORK_DIR/dv/hg002_hifi_vg_giraffe_p2.bed"
awk '$1 ~ /^chr(1[2-9]|2[0-2])$/' "$TRUTH_BED" > "$WORK_DIR/dv/hg002_hifi_vg_giraffe_p3.bed"

vg_pids=()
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
        --reads="/bams/hg002_hifi_vg_giraffe.bam" \
        --regions="/dv/hg002_hifi_vg_giraffe_${part}.bed" \
        --output_vcf="/dv/hg002_hifi_vg_giraffe_${part}.vcf.gz" \
        --num_shards="$p_threads" \
        > "$WORK_DIR/logs/dv_hg002_hifi_vg_giraffe_${part}.log" 2>&1
  ) &
  vg_pids+=("$!")
done
vg_dv_fail=0
for idx_p in 0 1 2; do
  if ! wait "${vg_pids[$idx_p]}"; then
    echo "ERROR: DeepVariant part p$((idx_p + 1)) failed for vg_giraffe!" >&2
    tail -n 30 "$WORK_DIR/logs/dv_hg002_hifi_vg_giraffe_p$((idx_p + 1)).log" >&2 || true
    vg_dv_fail=1
  fi
done
[[ "$vg_dv_fail" -eq 0 ]]

docker run --rm -v "$WORK_DIR/dv:/dv" google/deepvariant:1.8.0 bash -c \
  "bcftools concat -O z -o /dv/hg002_hifi_vg_giraffe.vcf.gz /dv/hg002_hifi_vg_giraffe_p1.vcf.gz /dv/hg002_hifi_vg_giraffe_p2.vcf.gz /dv/hg002_hifi_vg_giraffe_p3.vcf.gz && tabix -p vcf /dv/hg002_hifi_vg_giraffe.vcf.gz && rm -f /dv/hg002_hifi_vg_giraffe_p*"

docker run --rm \
  -v "$WORK_DIR/ref:/ref:ro" \
  -v "$WORK_DIR/truth:/truth:ro" \
  -v "$WORK_DIR/strat:/strat:ro" \
  -v "$WORK_DIR/dv:/dv:ro" \
  -v "$WORK_DIR/happy:/happy" \
  jmcdani20/hap.py:v0.3.12 \
  /opt/hap.py/bin/hap.py \
    "/truth/$(basename "$TRUTH_VCF")" \
    "/dv/hg002_hifi_vg_giraffe.vcf.gz" \
    -f "/truth/$(basename "$TRUTH_BED")" \
    -r /ref/GRCh38.fa \
    --stratification /strat/wgs_strat.tsv \
    --pass-only --no-decompose --no-leftshift \
    --engine=vcfeval --threads "$THREADS" \
    -o "/happy/hg002_hifi_vg_giraffe"

cp "$WORK_DIR/happy/hg002_hifi_vg_giraffe.summary.csv" "$OUT_DIR/"
cp "$WORK_DIR/happy/hg002_hifi_vg_giraffe.extended.csv" "$OUT_DIR/"

sniffles --input "$VG_BAM" --vcf "$WORK_DIR/sv/hg002_hifi_vg_giraffe.sv.vcf.gz" \
  --reference "$REF_FA" --threads "$THREADS" --allow-overwrite
rm -rf "$WORK_DIR/sv/truvari_hg002_hifi_vg_giraffe"
truvari bench \
  -b "$SV_VCF" -c "$WORK_DIR/sv/hg002_hifi_vg_giraffe.sv.vcf.gz" -f "$REF_FA" \
  --includebed "$SV_BED" -o "$WORK_DIR/sv/truvari_hg002_hifi_vg_giraffe" --passonly
cp "$WORK_DIR/sv/truvari_hg002_hifi_vg_giraffe/summary.json" "$OUT_DIR/truvari_hg002_hifi_vg_giraffe.json"

# Whole-genome NIST GIAB v5.0q SV truth (~28k SVs, ~15s, non-fatal if FTP hiccups)
(
  V50Q_DIR="$WORK_DIR/truth/v50q_sv"
  mkdir -p "$V50Q_DIR"
  V50Q_BASE="https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio/HG002_NA24385_son/v5.0q"
  [[ -s "$V50Q_DIR/v5.0q_stvar.vcf.gz" ]] || curl -sfL "$V50Q_BASE/HG002_GRCh38_v5.0q_stvar.vcf.gz" -o "$V50Q_DIR/v5.0q_stvar.vcf.gz"
  [[ -s "$V50Q_DIR/v5.0q_stvar.bed" ]] || curl -sfL "$V50Q_BASE/HG002_GRCh38_v5.0q_stvar.benchmark.bed" -o "$V50Q_DIR/v5.0q_stvar.bed"
  if [[ ! -s "$V50Q_DIR/v5.0q_sv50.vcf.gz.tbi" ]]; then
    zcat "$V50Q_DIR/v5.0q_stvar.vcf.gz" \
      | awk -F"\t" '/^#/ {print; next} $5!="*" {d=length($4)-length($5); if(d<0) d=-d; if(d>=50) print}' \
      | bgzip -c > "$V50Q_DIR/v5.0q_sv50.vcf.gz"
    tabix -f -p vcf "$V50Q_DIR/v5.0q_sv50.vcf.gz"
  fi
  rm -rf "$WORK_DIR/sv/truvari_v50q_vg_giraffe"
  truvari bench \
    -b "$V50Q_DIR/v5.0q_sv50.vcf.gz" \
    -c "$WORK_DIR/sv/hg002_hifi_vg_giraffe.sv.vcf.gz" \
    -f "$REF_FA" \
    --includebed "$V50Q_DIR/v5.0q_stvar.bed" \
    --pick ac --passonly --dup-to-ins -r 2000 -C 5000 \
    -o "$WORK_DIR/sv/truvari_v50q_vg_giraffe"
  cp "$WORK_DIR/sv/truvari_v50q_vg_giraffe/summary.json" "$OUT_DIR/truvari_v50q_wgs_vg_giraffe.json"
) || true

samtools view -@ 16 -b -L "$IGV_BED" -o "$WORK_DIR/igv_slices/hg002_hifi_vg_giraffe_top_loci.bam" "$VG_BAM"
samtools index -@ 8 "$WORK_DIR/igv_slices/hg002_hifi_vg_giraffe_top_loci.bam"
rm -f "$VG_BAM" "${VG_BAM}.bai"

python3 "$REPO_DIR/scripts/analyze_wgs_rescued_variants.py" \
  --work-dir "$WORK_DIR" \
  --out-dir "$OUT_DIR" \
  --dataset hg002_hifi \
  --cmrg-gene-bed "$CMRG_GENES" \
  --gencode-gtf "$GENCODE_GTF"

tar -C "$WORK_DIR" -czf "$WORK_DIR/igv_slices.tar.gz" igv_slices
tar -C "$WORK_DIR" -czf "$WORK_DIR/wgs_vcfs.tar.gz" \
  dv/hg002_hifi_tagalign.vcf.gz dv/hg002_hifi_tagalign.vcf.gz.tbi \
  dv/hg002_hifi_minimap2.vcf.gz dv/hg002_hifi_minimap2.vcf.gz.tbi \
  dv/hg002_hifi_vg_giraffe.vcf.gz dv/hg002_hifi_vg_giraffe.vcf.gz.tbi \
  happy/hg002_hifi_tagalign.vcf.gz happy/hg002_hifi_tagalign.vcf.gz.tbi \
  happy/hg002_hifi_minimap2.vcf.gz happy/hg002_hifi_minimap2.vcf.gz.tbi \
  happy/hg002_hifi_vg_giraffe.vcf.gz happy/hg002_hifi_vg_giraffe.vcf.gz.tbi \
  sv/hg002_hifi_tagalign.sv.vcf.gz sv/hg002_hifi_minimap2.sv.vcf.gz sv/hg002_hifi_vg_giraffe.sv.vcf.gz \
  sv/truvari_hg002_hifi_tagalign sv/truvari_hg002_hifi_minimap2 sv/truvari_hg002_hifi_vg_giraffe

echo ">>> ALL DONE! Complete 3-way (TagAlign + minimap2 + vg giraffe v1.68.0) archives ready!"
ls -lh "$WORK_DIR/wgs_vcfs.tar.gz" "$WORK_DIR/igv_slices.tar.gz"
