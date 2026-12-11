#!/usr/bin/env bash
# ==============================================================================
# TagAlign v2.0.0 — Final Audited ~1.8h Pass:
#   1. Rebuilds fast-IO + SegDup-calibrated + -y methylation TagAlign binary
#   2. Runs full 24-chr 30x HG002 HiFi alignment (warm OS cache, 32 CPUs)
#   3. Runs 3-way parallel DeepVariant 1.8.0 (32/32 CPUs) + hap.py + Sniffles2/Truvari
#   4. Runs whole-genome biological gene-rescue analysis vs saved minimap2 VCFs
#   5. Extracts matching IGV BAM slices for the top 8 rescued clinical gene loci
#   6. Uploads benchmarks + ALL VCFs + IGV BAM slices to GCS and powers off VM
# ==============================================================================
set -euo pipefail

THREADS="${1:-32}"
WORK_DIR="${2:-$HOME/wgs_work}"
GCS_OUT="${3:-gs://tagalign-wgs-results/wgs_full}"
REPO_DIR="$(cd "$(dirname "$0")/.." && pwd)"
OUT_DIR="$WORK_DIR/benchmarks_wgs_full"

mkdir -p "$WORK_DIR"/{bams,dv,happy,sv,logs,igv_slices,annot} "$OUT_DIR"
exec > >(tee -a "$OUT_DIR/final_pass.log") 2>&1

cleanup_and_shutdown() {
  local rc=$?
  echo "============================================================"
  echo "[TagAlign Final Pass] Exiting with status $rc at $(date -u)"
  tar -C "$WORK_DIR" -czf "$WORK_DIR/wgs_full_benchmarks.tar.gz" benchmarks_wgs_full || true
  gcloud storage cp "$WORK_DIR/wgs_full_benchmarks.tar.gz" "${GCS_OUT%/}/wgs_full_benchmarks.tar.gz" || true
  gcloud storage cp -r "$OUT_DIR" "${GCS_OUT%/}/" || true
  if [[ -f "$WORK_DIR/wgs_vcfs.tar.gz" ]]; then
    gcloud storage cp "$WORK_DIR/wgs_vcfs.tar.gz" "${GCS_OUT%/}/wgs_vcfs.tar.gz" || true
  fi
  if [[ -f "$WORK_DIR/igv_slices.tar.gz" ]]; then
    gcloud storage cp "$WORK_DIR/igv_slices.tar.gz" "${GCS_OUT%/}/igv_slices.tar.gz" || true
  fi
  echo "[TagAlign Final Pass] Uploads complete -> powering off VM in 30s..."
  sleep 30
  sudo poweroff || true
}
trap cleanup_and_shutdown EXIT

echo "============================================================"
echo "TagAlign v2.0.0 Final Pass (Fast-IO + SegDup MAPQ + Biological Rescue)"
echo "Host: $(hostname) | CPUs: $THREADS | RAM: $(free -h | awk '/Mem:/{print $2}')"
echo "Started: $(date -u)"
echo "============================================================"

# 1. Build upgraded TagAlign release binary
cd "$REPO_DIR"
cargo build --release
TAGALIGN="$REPO_DIR/target/release/tagalign"
MINIMAP2="$WORK_DIR/bin/minimap2"
REF_FA="$WORK_DIR/ref/GRCh38.fa"
WGS_IDX="$WORK_DIR/shards/hprc_v1.1_wgs.wgs"
FQ="$WORK_DIR/reads/hg002_hifi_30x.fastq.gz"
TRUTH_VCF="$WORK_DIR/truth/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz"
TRUTH_BED="$WORK_DIR/truth/HG002_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed"
SV_VCF="$WORK_DIR/truth/HG002_GRCh38_CMRG_SV_v1.00.vcf.gz"
SV_BED="$WORK_DIR/truth/HG002_GRCh38_CMRG_SV_v1.00.bed"
"$TAGALIGN" --version

# 2. Archive previous pre-fix TagAlign logs so we keep exact before/after ablation records!
mkdir -p "$OUT_DIR/pre_segdup_fix"
for f in hg002_hifi_tagalign.time.log hg002_hifi_tagalign.summary.csv hg002_hifi_tagalign.extended.csv truvari_hg002_hifi_tagalign.json hg002_hifi_tagalign.flagstat.txt; do
  [[ -f "$OUT_DIR/$f" && ! -f "$OUT_DIR/pre_segdup_fix/$f" ]] && cp "$OUT_DIR/$f" "$OUT_DIR/pre_segdup_fix/$f"
done

# 3. Sequentially warm 24-chr TagAlign index into 251 GB OS page cache (avoids cold HDD seek stalls)
echo ">>> [Step 1/5] Pre-warming 24-chr TagAlign index into OS RAM page cache..."
t_warm0=$(date +%s)
cat "$WORK_DIR/shards"/*.tidx "${WGS_IDX}.router" > /dev/null
t_warm1=$(date +%s)
echo ">>> Index pre-warm complete in $((t_warm1 - t_warm0))s"

# 4. Align full 24-chr 30x HG002 HiFi with upgraded fast-IO + SegDup-fixed TagAlign
BAM="$WORK_DIR/bams/hg002_hifi_tagalign_v2.bam"
rm -f "$BAM" "${BAM}.bai" "$WORK_DIR/bams/hg002_hifi_tagalign.bam" "$WORK_DIR/bams/hg002_hifi_tagalign.bam.bai"
echo ">>> [Step 2/5] Aligning full 24-chr 30x HG002 HiFi with upgraded TagAlign v2.0.0 at $(date -u)..."
t_e2e0=$(date +%s)
/usr/bin/time -v "$TAGALIGN" align-wgs \
  --wgs "$WGS_IDX" --reads "$FQ" -x hifi --format sam --MD \
  -R "@RG\tID:hg002_hifi\tSM:HG002\tPL:PACBIO" -t "$THREADS" \
  2> "$OUT_DIR/hg002_hifi_tagalign.time.log" \
  | samtools sort -@ 16 -m 2G -l 1 -o "$BAM" -
samtools index -@ 16 "$BAM"
t_e2e1=$(date +%s)
echo "$((t_e2e1 - t_e2e0))" > "$OUT_DIR/hg002_hifi_tagalign.e2e_sec.txt"
echo ">>> [TagAlign Fast-IO] End-to-end align+sort+index finished in $((t_e2e1 - t_e2e0))s"
samtools flagstat -@ 16 "$BAM" > "$OUT_DIR/hg002_hifi_tagalign.flagstat.txt"

# 5. Run 3-way parallel DeepVariant 1.8.0 (all 32 CPUs!) + hap.py + Sniffles2/Truvari
echo ">>> [Step 3/5] Running 3-way parallel DeepVariant 1.8.0 (32 CPUs) + hap.py + Sniffles2/Truvari..."
docker run --rm -v "$WORK_DIR/dv:/dv" google/deepvariant:1.8.0 bash -c \
  "rm -f /dv/hg002_hifi_tagalign.vcf.gz /dv/hg002_hifi_tagalign.vcf.gz.tbi /dv/hg002_hifi_tagalign_p*"
p_threads=$(( (THREADS + 2) / 3 ))
awk '$1 ~ /^chr([1-4])$/' "$TRUTH_BED" > "$WORK_DIR/dv/hg002_hifi_tagalign_p1.bed"
awk '$1 ~ /^chr([5-9]|10|11)$/' "$TRUTH_BED" > "$WORK_DIR/dv/hg002_hifi_tagalign_p2.bed"
awk '$1 ~ /^chr(1[2-9]|2[0-2])$/' "$TRUTH_BED" > "$WORK_DIR/dv/hg002_hifi_tagalign_p3.bed"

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
        --reads="/bams/hg002_hifi_tagalign_v2.bam" \
        --regions="/dv/hg002_hifi_tagalign_${part}.bed" \
        --output_vcf="/dv/hg002_hifi_tagalign_${part}.vcf.gz" \
        --num_shards="$p_threads" \
        > "$WORK_DIR/logs/dv_hg002_hifi_tagalign_v2_${part}.log" 2>&1
  ) &
  pids+=("$!")
done
dv_fail=0
for idx_p in 0 1 2; do
  if ! wait "${pids[$idx_p]}"; then
    echo "ERROR: DeepVariant part p$((idx_p + 1)) failed!" >&2
    tail -n 30 "$WORK_DIR/logs/dv_hg002_hifi_tagalign_v2_p$((idx_p + 1)).log" >&2 || true
    dv_fail=1
  fi
done
[[ "$dv_fail" -eq 0 ]]

docker run --rm -v "$WORK_DIR/dv:/dv" google/deepvariant:1.8.0 bash -c \
  "bcftools concat -O z -o /dv/hg002_hifi_tagalign.vcf.gz /dv/hg002_hifi_tagalign_p1.vcf.gz /dv/hg002_hifi_tagalign_p2.vcf.gz /dv/hg002_hifi_tagalign_p3.vcf.gz && tabix -p vcf /dv/hg002_hifi_tagalign.vcf.gz && rm -f /dv/hg002_hifi_tagalign_p*"

docker run --rm \
  -v "$WORK_DIR/ref:/ref:ro" \
  -v "$WORK_DIR/truth:/truth:ro" \
  -v "$WORK_DIR/strat:/strat:ro" \
  -v "$WORK_DIR/dv:/dv:ro" \
  -v "$WORK_DIR/happy:/happy" \
  jmcdani20/hap.py:v0.3.12 \
  /opt/hap.py/bin/hap.py \
    "/truth/$(basename "$TRUTH_VCF")" \
    "/dv/hg002_hifi_tagalign.vcf.gz" \
    -f "/truth/$(basename "$TRUTH_BED")" \
    -r /ref/GRCh38.fa \
    --stratification /strat/wgs_strat.tsv \
    --pass-only --no-decompose --no-leftshift \
    --engine=vcfeval --threads "$THREADS" \
    -o "/happy/hg002_hifi_tagalign"

cp "$WORK_DIR/happy/hg002_hifi_tagalign.summary.csv" "$OUT_DIR/"
cp "$WORK_DIR/happy/hg002_hifi_tagalign.extended.csv" "$OUT_DIR/"

sniffles --input "$BAM" --vcf "$WORK_DIR/sv/hg002_hifi_tagalign.sv.vcf.gz" \
  --reference "$REF_FA" --threads "$THREADS" --allow-overwrite
rm -rf "$WORK_DIR/sv/truvari_hg002_hifi_tagalign"
truvari bench \
  -b "$SV_VCF" -c "$WORK_DIR/sv/hg002_hifi_tagalign.sv.vcf.gz" -f "$REF_FA" \
  --includebed "$SV_BED" -o "$WORK_DIR/sv/truvari_hg002_hifi_tagalign" --passonly
cp "$WORK_DIR/sv/truvari_hg002_hifi_tagalign/summary.json" "$OUT_DIR/truvari_hg002_hifi_tagalign.json"

# 6. Biological Variant Rescue & Clinical Gene Annotation (TagAlign vs minimap2!)
echo ">>> [Step 4/5] Running biological gene-rescue & CMRG clinical annotation..."
CMRG_GENES="$WORK_DIR/annot/GRCh38_CMRG_benchmark_gene_coordinates.bed"
GENCODE_GTF="$WORK_DIR/annot/gencode.v46.basic.annotation.gtf.gz"
[[ -f "$CMRG_GENES" ]] || curl -fL --retry 5 "https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio/HG002_NA24385_son/CMRG_v1.00/GRCh38/SupplementaryFiles/GRCh38_CMRG_benchmark_gene_coordinates.bed" -o "$CMRG_GENES"
[[ -f "$GENCODE_GTF" ]] || curl -fL --retry 5 "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_46/gencode.v46.basic.annotation.gtf.gz" -o "$GENCODE_GTF"

python3 "$REPO_DIR/scripts/analyze_wgs_rescued_variants.py" \
  --work-dir "$WORK_DIR" \
  --out-dir "$OUT_DIR" \
  --dataset hg002_hifi \
  --cmrg-gene-bed "$CMRG_GENES" \
  --gencode-gtf "$GENCODE_GTF"

# 7. Extract matching IGV BAM slices for the Top 8 rescued loci (both TagAlign & minimap2!)
echo ">>> [Step 5/5] Extracting IGV BAM slices for top rescued loci & packaging VCFs..."
IGV_BED="$OUT_DIR/top_loci_for_igv.bed"
cp "$IGV_BED" "$WORK_DIR/igv_slices/"
samtools view -@ 16 -b -L "$IGV_BED" -o "$WORK_DIR/igv_slices/hg002_hifi_tagalign_top_loci.bam" "$BAM"
samtools index -@ 8 "$WORK_DIR/igv_slices/hg002_hifi_tagalign_top_loci.bam"

# Align the exact same locus reads with minimap2 v2.31 (takes ~10s!) for direct side-by-side IGV comparison
samtools fastq -@ 8 -F 2304 "$WORK_DIR/igv_slices/hg002_hifi_tagalign_top_loci.bam" > "$WORK_DIR/igv_slices/top_loci_reads.fq"
"$MINIMAP2" -ax map-hifi --MD -Y -R "@RG\tID:hg002_hifi\tSM:HG002\tPL:PACBIO" -t "$THREADS" \
  "$WORK_DIR/ref/GRCh38.hifi.mmi" "$WORK_DIR/igv_slices/top_loci_reads.fq" \
  | samtools sort -@ 8 -o "$WORK_DIR/igv_slices/hg002_hifi_minimap2_top_loci.bam" -
samtools index -@ 8 "$WORK_DIR/igv_slices/hg002_hifi_minimap2_top_loci.bam"
rm -f "$WORK_DIR/igv_slices/top_loci_reads.fq" "$BAM" "${BAM}.bai"

# Package ALL VCFs and IGV BAM slices for local Mac download
tar -C "$WORK_DIR" -czf "$WORK_DIR/igv_slices.tar.gz" igv_slices
tar -C "$WORK_DIR" -czf "$WORK_DIR/wgs_vcfs.tar.gz" \
  dv/hg002_hifi_tagalign.vcf.gz dv/hg002_hifi_tagalign.vcf.gz.tbi \
  dv/hg002_hifi_minimap2.vcf.gz dv/hg002_hifi_minimap2.vcf.gz.tbi \
  happy/hg002_hifi_tagalign.vcf.gz happy/hg002_hifi_tagalign.vcf.gz.tbi \
  happy/hg002_hifi_minimap2.vcf.gz happy/hg002_hifi_minimap2.vcf.gz.tbi \
  sv/hg002_hifi_tagalign.sv.vcf.gz sv/hg002_hifi_minimap2.sv.vcf.gz \
  sv/truvari_hg002_hifi_tagalign sv/truvari_hg002_hifi_minimap2

echo ">>> ALL DONE! Final packages ready for GCS upload and auto-shutdown."
ls -lh "$WORK_DIR/wgs_vcfs.tar.gz" "$WORK_DIR/igv_slices.tar.gz"
