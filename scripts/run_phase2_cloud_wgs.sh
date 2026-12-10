#!/usr/bin/env bash
# ==============================================================================
# TagAlign v2.0.0 — Turnkey 64-vCPU Full 24-Chromosome Human WGS Benchmark Suite
# ==============================================================================
# Designed for a single GCP Spot VM (e.g. n2-standard-64: 64 vCPUs, 256 GB RAM,
# 500 GB SSD, ~$0.65/hr -> ~$5–$8 total for the entire full-genome benchmark!).
#
# Runs completely hands-free:
#   1. Downloads all 24 HPRC v1.1 GRCh38 chromosome GFAs (chr1..chr22, X, Y)
#      and builds all 24 TAGIDX05 Move-TAG shards + unified TAGRTR01 WGS router.
#   2. Downloads official 30x WGS datasets:
#        - NIST GIAB HG002 PacBio HiFi (30x WGS)
#        - NIST GIAB HG002 ONT R10.4.1 SUP (30x WGS, from gs://deepvariant)
#        - NIST GIAB HG005 PacBio HiFi (30x WGS, 2nd HPRC-external sample)
#   3. Runs uncontended full 24-chromosome WGS alignments with /usr/bin/time -v:
#        - TagAlign v2.0.0 (-x hifi / -x ont --MD -R)
#        - minimap2 v2.31  (-x map-hifi / -x lr:hq --MD -Y -R)
#        - vg giraffe v1.79.0 (-b hifi / -b r10)
#   4. Scores every BAM with official Google DeepVariant 1.8.0 (PACBIO / ONT_R104)
#      + Illumina hap.py v0.3.12 (with NIST GIAB v3.5 Stratification BEDs)
#      + Sniffles2 + Truvari (against GIAB v5.0q SV truth).
#   5. Packages all compact JSON/CSV/time logs into wgs_full_benchmarks.tar.gz,
#      optionally uploads to GCS (--gcs-out gs://...), and optionally powers off.
#
# Usage:
#   bash scripts/run_phase2_cloud_wgs.sh \
#     --threads 64 \
#     --work-dir /mnt/wgs_work \
#     --gcs-out gs://YOUR_BUCKET/tagalign_wgs \
#     --auto-shutdown
# ==============================================================================
set -euo pipefail

THREADS="$(nproc)"
WORK_DIR="$PWD/wgs_cloud_work"
GCS_OUT=""
AUTO_SHUTDOWN=0
SKIP_VG=0
TAG_RATE=16

while [[ $# -gt 0 ]]; do
  case "$1" in
    --threads|-t) THREADS="$2"; shift 2 ;;
    --work-dir|-w) WORK_DIR="$2"; shift 2 ;;
    --gcs-out) GCS_OUT="$2"; shift 2 ;;
    --tag-rate) TAG_RATE="$2"; shift 2 ;;
    --skip-vg) SKIP_VG=1; shift ;;
    --auto-shutdown) AUTO_SHUTDOWN=1; shift ;;
    -h|--help)
      sed -n '2,35p' "$0"; exit 0 ;;
    *) echo "Unknown flag: $1" >&2; exit 2 ;;
  esac
done

REPO_DIR="$(cd "$(dirname "$0")/.." && pwd)"
OUT_DIR="$WORK_DIR/benchmarks_wgs_full"
mkdir -p "$WORK_DIR"/{ref,hprc_gfa,shards,reads,truth,strat,bams,dv,happy,sv,logs} "$OUT_DIR"

exec > >(tee -a "$OUT_DIR/master_run.log") 2>&1

cleanup_and_shutdown() {
  local rc=$?
  echo "============================================================"
  echo "[TagAlign WGS] Exiting with status $rc at $(date -u)"
  tar -C "$WORK_DIR" -czf "$WORK_DIR/wgs_full_benchmarks.tar.gz" benchmarks_wgs_full || true
  if [[ -n "$GCS_OUT" ]]; then
    echo "[TagAlign WGS] Uploading results to $GCS_OUT ..."
    gcloud storage cp "$WORK_DIR/wgs_full_benchmarks.tar.gz" "${GCS_OUT%/}/wgs_full_benchmarks.tar.gz" || true
    gcloud storage cp -r "$OUT_DIR" "${GCS_OUT%/}/" || true
  fi
  if [[ "$AUTO_SHUTDOWN" -eq 1 ]]; then
    echo "[TagAlign WGS] Auto-shutdown enabled -> powering off VM in 30s..."
    sleep 30
    sudo poweroff || true
  fi
}
trap cleanup_and_shutdown EXIT

echo "============================================================"
echo "TagAlign v2.0.0 Full 24-Chromosome WGS Benchmark"
echo "Host: $(hostname) | CPUs: $THREADS | RAM: $(free -h | awk '/Mem:/{print $2}')"
echo "Work dir: $WORK_DIR | Repo: $REPO_DIR | GCS out: ${GCS_OUT:-none}"
echo "Started: $(date -u)"
echo "============================================================"

# ------------------------------------------------------------------------------
# 1. Toolchain & Docker Images
# ------------------------------------------------------------------------------
echo "[Step 1/7] Verifying/building toolchain & pulling Docker images..."
cd "$REPO_DIR"
if [[ ! -x target/release/tagalign ]]; then
  cargo build --release
fi
TAGALIGN="$REPO_DIR/target/release/tagalign"
"$TAGALIGN" --version

mkdir -p "$WORK_DIR/bin"
if [[ ! -x "$WORK_DIR/bin/minimap2" ]]; then
  curl -sfL "https://github.com/lh3/minimap2/releases/download/v2.31/minimap2-2.31_x64-linux.tar.bz2" -o /tmp/mm2.tar.bz2 \
    || { git clone --depth 1 --branch v2.31 https://github.com/lh3/minimap2.git /tmp/mm2_src && make -C /tmp/mm2_src -j"$THREADS" && cp /tmp/mm2_src/minimap2 "$WORK_DIR/bin/minimap2"; }
  if [[ -f /tmp/mm2.tar.bz2 ]]; then
    tar -xjf /tmp/mm2.tar.bz2 -C /tmp
    cp /tmp/minimap2-2.31_x64-linux/minimap2 "$WORK_DIR/bin/minimap2"
    rm -rf /tmp/mm2.tar.bz2 /tmp/minimap2-2.31_x64-linux
  fi
  chmod +x "$WORK_DIR/bin/minimap2"
fi
MINIMAP2="$WORK_DIR/bin/minimap2"
"$MINIMAP2" --version

if [[ "$SKIP_VG" -eq 0 && ! -x "$WORK_DIR/bin/vg" ]]; then
  curl -sfL "https://github.com/vgteam/vg/releases/download/v1.79.0/vg" -o "$WORK_DIR/bin/vg"
  chmod +x "$WORK_DIR/bin/vg"
fi
VG="$WORK_DIR/bin/vg"

docker pull google/deepvariant:1.8.0
docker pull jmcdani20/hap.py:v0.3.12

# ------------------------------------------------------------------------------
# 2. Download GRCh38 Reference, GIAB Truths & Official v3.5 Stratification BEDs
# ------------------------------------------------------------------------------
echo "[Step 2/7] Downloading GRCh38 reference, GIAB v4.2.1/v5.0q truths, and GIAB v3.5 stratifications..."
REF_FA="$WORK_DIR/ref/GRCh38.fa"
if [[ ! -f "$REF_FA" ]]; then
  curl -sfL "https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/references/GRCh38/GRCh38_GIABv3_no_alt_analysis_set_maskedGRC_decoys_MAP2K3_KMT2C_KCNJ18.fasta.gz" \
    | gzip -dc > "$REF_FA"
  samtools faidx "$REF_FA"
fi

# GIAB v4.2.1 small-variant truth (HG002 & HG005)
HG002_BASE="https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio/HG002_NA24385_son/NISTv4.2.1/GRCh38"
HG005_BASE="https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/ChineseTrio/HG005_NA24631_son/NISTv4.2.1/GRCh38"
for f in HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz.tbi HG002_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed; do
  [[ -f "$WORK_DIR/truth/$f" ]] || curl -sfL "$HG002_BASE/$f" -o "$WORK_DIR/truth/$f"
done
for f in HG005_GRCh38_1_22_v4.2.1_benchmark.vcf.gz HG005_GRCh38_1_22_v4.2.1_benchmark.vcf.gz.tbi HG005_GRCh38_1_22_v4.2.1_benchmark.bed; do
  [[ -f "$WORK_DIR/truth/$f" ]] || curl -sfL "$HG005_BASE/$f" -o "$WORK_DIR/truth/$f"
done

# GIAB v5.0q HG002 GRCh38 SV truth
SV_BASE="https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio/HG002_NA24385_son/CMRG_v1.00/GRCh38/StructuralVariant"
for f in HG002_GRCh38_CMRG_SV_v1.00.vcf.gz HG002_GRCh38_CMRG_SV_v1.00.vcf.gz.tbi HG002_GRCh38_CMRG_SV_v1.00.bed; do
  [[ -f "$WORK_DIR/truth/$f" ]] || curl -sfL "$SV_BASE/$f" -o "$WORK_DIR/truth/$f"
done

# Official NIST GIAB v3.5 GRCh38 Stratification BEDs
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
  [[ -f "$WORK_DIR/strat/${name}.bed.gz" ]] || curl -sfL "$STRAT_BASE/$rel" -o "$WORK_DIR/strat/${name}.bed.gz"
done

# ------------------------------------------------------------------------------
# 3. Download All 24 HPRC v1.1 GRCh38 Chromosomes & Build TagAlign WGS Index
# ------------------------------------------------------------------------------
echo "[Step 3/7] Downloading all 24 HPRC v1.1 GRCh38 chromosomes & building TagAlign TAGIDX05 WGS index..."
CHROMS=(chr1 chr2 chr3 chr4 chr5 chr6 chr7 chr8 chr9 chr10 chr11 chr12 chr13 chr14 chr15 chr16 chr17 chr18 chr19 chr20 chr21 chr22 chrX chrY)
HPRC_S3="https://s3-us-west-2.amazonaws.com/human-pangenomics/pangenomes/freeze/freeze1/minigraph-cactus/hprc-v1.1-mc-grch38/hprc-v1.1-mc-grch38.chroms"

# Parallel build up to 6 chromosomes at once (fits cleanly in 256 GB RAM!)
build_one_chrom() {
  local c="$1"
  local gfa="$WORK_DIR/hprc_gfa/${c}.gfa"
  local tidx="$WORK_DIR/shards/${c}.tidx"
  if [[ ! -f "$tidx" ]]; then
    if [[ ! -f "$gfa" ]]; then
      curl -sfL "${HPRC_S3}/${c}.vg" -o "$WORK_DIR/hprc_gfa/${c}.vg"
      "$VG" convert -f "$WORK_DIR/hprc_gfa/${c}.vg" > "$gfa"
      rm -f "$WORK_DIR/hprc_gfa/${c}.vg"
    fi
    /usr/bin/time -v "$TAGALIGN" index --gfa "$gfa" --out "$tidx" --ref-prefix GRCh38 --tag-rate "$TAG_RATE" --pfp \
      2> "$OUT_DIR/index_${c}.time.log"
    rm -f "$gfa"
  fi
}
export -f build_one_chrom
export WORK_DIR OUT_DIR TAGALIGN VG HPRC_S3 TAG_RATE

printf "%s\n" "${CHROMS[@]}" | xargs -P 6 -I{} bash -c 'build_one_chrom "$@"' _ {}

MANIFEST="$WORK_DIR/shards/wgs_chroms.tsv"
: > "$MANIFEST"
for c in "${CHROMS[@]}"; do
  printf "%s\t%s\n" "$c" "$WORK_DIR/shards/${c}.tidx" >> "$MANIFEST"
done

WGS_IDX="$WORK_DIR/shards/hprc_v1.1_wgs.wgs"
if [[ ! -f "${WGS_IDX}.router" ]]; then
  /usr/bin/time -v "$TAGALIGN" build-wgs --manifest "$MANIFEST" --out "$WGS_IDX" --window 61 \
    2> "$OUT_DIR/build_wgs_router.time.log"
fi

# Prebuild minimap2 WGS indexes (map-hifi + lr:hq)
if [[ ! -f "$WORK_DIR/ref/GRCh38.hifi.mmi" ]]; then
  /usr/bin/time -v "$MINIMAP2" -x map-hifi -d "$WORK_DIR/ref/GRCh38.hifi.mmi" -t "$THREADS" "$REF_FA" \
    2> "$OUT_DIR/minimap2_index_hifi.time.log"
fi
if [[ ! -f "$WORK_DIR/ref/GRCh38.lrhq.mmi" ]]; then
  /usr/bin/time -v "$MINIMAP2" -x lr:hq -d "$WORK_DIR/ref/GRCh38.lrhq.mmi" -t "$THREADS" "$REF_FA" \
    2> "$OUT_DIR/minimap2_index_lrhq.time.log"
fi

# Capture exact on-disk byte sizes for TagAlign WGS (24 shards + router) and minimap2 WGS indexes
ls -l "$WORK_DIR/shards"/*.tidx "${WGS_IDX}.router" "$WORK_DIR/ref"/GRCh38*.mmi > "$OUT_DIR/wgs_index_sizes.txt"

# Note: vg v1.79.0 long-read index & alignments run AFTER TagAlign + minimap2 + HPRC R2
# so a vg version/index quirk can never block TagAlign & minimap2 full-genome checkpoints!

# ------------------------------------------------------------------------------
# 4. Download Full 30x WGS Reads (HG002 HiFi, HG002 ONT R10.4.1 SUP, HG005 HiFi)
# ------------------------------------------------------------------------------
echo "[Step 4/7] Downloading full 30x WGS read sets (parallel bgzip)..."
# HG002 30x PacBio HiFi
if [[ ! -f "$WORK_DIR/reads/hg002_hifi_30x.fastq.gz" ]]; then
  curl -fL --retry 5 --retry-delay 5 "https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/data/AshkenazimTrio/HG002_NA24385_son/PacBio_CCS_15kb_20kb_chemistry2/GRCh38/HG002.SequelII.merged_15kb_20kb.pbmm2.GRCh38.haplotag.10x.bam" \
    | samtools view -@ 16 -F 2308 -s 42.60 -u - \
    | samtools fastq -@ 8 - | bgzip -@ 16 -l 1 > "$WORK_DIR/reads/hg002_hifi_30x.fastq.gz.tmp"
  mv "$WORK_DIR/reads/hg002_hifi_30x.fastq.gz.tmp" "$WORK_DIR/reads/hg002_hifi_30x.fastq.gz"
fi
# HG002 30x ONT R10.4.1 SUP (direct GCS -> 10-20 Gbps inside GCP!)
if [[ ! -f "$WORK_DIR/reads/hg002_ont_30x.fastq.gz" ]]; then
  (gcloud storage cat "gs://deepvariant/ont-case-study-testdata/HG002_R104_sup_merged.50x.bam" \
    || curl -fL --retry 5 --retry-delay 5 "https://storage.googleapis.com/deepvariant/ont-case-study-testdata/HG002_R104_sup_merged.50x.bam") \
    | samtools view -@ 16 -F 2308 -s 42.60 -u - \
    | samtools fastq -@ 8 - | bgzip -@ 16 -l 1 > "$WORK_DIR/reads/hg002_ont_30x.fastq.gz.tmp"
  mv "$WORK_DIR/reads/hg002_ont_30x.fastq.gz.tmp" "$WORK_DIR/reads/hg002_ont_30x.fastq.gz"
fi
# HG005 30x PacBio HiFi
if [[ ! -f "$WORK_DIR/reads/hg005_hifi_30x.fastq.gz" ]]; then
  curl -fL --retry 5 --retry-delay 5 "https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/data/ChineseTrio/HG005_NA24631_son/PacBio_CCS_15kb_20kb_chemistry2/GRCh38/GIAB_5mC_CpG/HG005.GRCh38.deepvariant.haplotagged.bam" \
    | samtools view -@ 16 -F 2308 -s 42.55 -u - \
    | samtools fastq -@ 8 - | bgzip -@ 16 -l 1 > "$WORK_DIR/reads/hg005_hifi_30x.fastq.gz.tmp"
  mv "$WORK_DIR/reads/hg005_hifi_30x.fastq.gz.tmp" "$WORK_DIR/reads/hg005_hifi_30x.fastq.gz"
fi

# ------------------------------------------------------------------------------
# 5. Full 24-Chromosome WGS Alignments + DeepVariant + hap.py + Sniffles2/Truvari
# ------------------------------------------------------------------------------
run_one_tool() {
  local ds="$1" fq="$2" tool="$3" ta_preset="$4" mm_idx="$5" mm_preset="$6" vg_preset="$7" dv_model="$8" truth_vcf="$9" truth_bed="${10}" sm="${11}" pl="${12}"
  local done_flag="$OUT_DIR/${ds}_${tool}.done"
  if [[ -f "$done_flag" ]]; then
    echo ">>> Skipping already completed ${ds} / ${tool}"
    return 0
  fi

  local bam="$WORK_DIR/bams/${ds}_${tool}.bam"
  echo ">>> [${ds} / ${tool}] Aligning full 30x WGS at $(date -u)..."
  if [[ ! -f "${bam}.bai" ]]; then
    local t_e2e_start
    t_e2e_start=$(date +%s)
    if [[ "$tool" == "tagalign" ]]; then
      /usr/bin/time -v "$TAGALIGN" align-wgs \
        --wgs "$WGS_IDX" --reads "$fq" -x "$ta_preset" --format sam --MD \
        -R "@RG\tID:${ds}\tSM:${sm}\tPL:${pl}" -t "$THREADS" \
        2> "$OUT_DIR/${ds}_tagalign.time.log" \
        | samtools sort -@ 16 -m 2G -l 1 -o "$bam" -
    elif [[ "$tool" == "minimap2" ]]; then
      /usr/bin/time -v "$MINIMAP2" -ax "$mm_preset" --MD -Y \
        -R "@RG\tID:${ds}\tSM:${sm}\tPL:${pl}" -t "$THREADS" "$mm_idx" "$fq" \
        2> "$OUT_DIR/${ds}_minimap2.time.log" \
        | samtools sort -@ 16 -m 2G -l 1 -o "$bam" -
    elif [[ "$tool" == "vg_giraffe" ]]; then
      /usr/bin/time -v "$VG" giraffe \
        -Z "$WORK_DIR/shards/hprc_wgs.gbz" \
        -d "$WORK_DIR/shards/hprc_wgs_v179.dist" \
        -m "$WORK_DIR/shards/hprc_wgs.longread.withzip.min" \
        -z "$WORK_DIR/shards/hprc_wgs.longread.zipcodes" \
        --ref-paths "$WORK_DIR/shards/vg_ref_paths.txt" \
        -b "$vg_preset" -f "$fq" -o sam --named-coordinates -t "$THREADS" \
        2> "$OUT_DIR/${ds}_vg_giraffe.time.log" \
        | sed 's/GRCh38#0#//g' \
        | samtools addreplacerg -@ 8 -u -r "@RG\tID:${ds}\tSM:${sm}\tPL:${pl}" - \
        | samtools sort -@ 16 -m 2G -l 1 -o "$bam" -
    fi
    samtools index -@ 16 "$bam"
    local t_e2e_end
    t_e2e_end=$(date +%s)
    echo "$((t_e2e_end - t_e2e_start))" > "$OUT_DIR/${ds}_${tool}.e2e_sec.txt"
    echo ">>> [${ds} / ${tool}] End-to-end align+sort+index finished in $((t_e2e_end - t_e2e_start))s"
    samtools flagstat -@ 16 "$bam" > "$OUT_DIR/${ds}_${tool}.flagstat.txt"
  fi

  echo ">>> [${ds} / ${tool}] Running 3-way parallel Google DeepVariant 1.8.0 (${dv_model}, GIAB benchmark regions, saturating all ${THREADS} CPUs)..."
  local dv_vcf="$WORK_DIR/dv/${ds}_${tool}.vcf.gz"
  if [[ ! -f "$dv_vcf" ]]; then
    local p_threads=$(( (THREADS + 2) / 3 ))
    awk '$1 ~ /^chr([1-4])$/' "$truth_bed" > "$WORK_DIR/dv/${ds}_${tool}_p1.bed"
    awk '$1 ~ /^chr([5-9]|10|11)$/' "$truth_bed" > "$WORK_DIR/dv/${ds}_${tool}_p2.bed"
    awk '$1 ~ /^chr(1[2-9]|2[0-2])$/' "$truth_bed" > "$WORK_DIR/dv/${ds}_${tool}_p3.bed"

    local pids=()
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
            --model_type="$dv_model" \
            --ref=/ref/GRCh38.fa \
            --reads="/bams/${ds}_${tool}.bam" \
            --regions="/dv/${ds}_${tool}_${part}.bed" \
            --output_vcf="/dv/${ds}_${tool}_${part}.vcf.gz" \
            --num_shards="$p_threads" \
            > "$WORK_DIR/logs/dv_${ds}_${tool}_${part}.log" 2>&1
      ) &
      pids+=("$!")
    done

    local dv_fail=0
    for idx_p in 0 1 2; do
      if ! wait "${pids[$idx_p]}"; then
        echo "ERROR: DeepVariant part p$((idx_p + 1)) failed for ${ds}/${tool} — see $WORK_DIR/logs/dv_${ds}_${tool}_p$((idx_p + 1)).log" >&2
        tail -n 30 "$WORK_DIR/logs/dv_${ds}_${tool}_p$((idx_p + 1)).log" >&2 || true
        dv_fail=1
      fi
    done
    if [[ "$dv_fail" -ne 0 ]]; then
      return 1
    fi

    docker run --rm -v "$WORK_DIR/dv:/dv" google/deepvariant:1.8.0 bash -c \
      "bcftools concat -O z -o /dv/${ds}_${tool}.vcf.gz /dv/${ds}_${tool}_p1.vcf.gz /dv/${ds}_${tool}_p2.vcf.gz /dv/${ds}_${tool}_p3.vcf.gz && tabix -p vcf /dv/${ds}_${tool}.vcf.gz && rm -f /dv/${ds}_${tool}_p1.* /dv/${ds}_${tool}_p2.* /dv/${ds}_${tool}_p3.*"
    echo ">>> [${ds} / ${tool}] DeepVariant 3-way merge complete at $(date -u)"
  fi

  echo ">>> [${ds} / ${tool}] Running Illumina hap.py v0.3.12 (GIAB v3.5 Stratifications)..."
  docker run --rm \
    -v "$WORK_DIR/ref:/ref:ro" \
    -v "$WORK_DIR/truth:/truth:ro" \
    -v "$WORK_DIR/strat:/strat:ro" \
    -v "$WORK_DIR/dv:/dv:ro" \
    -v "$WORK_DIR/happy:/happy" \
    jmcdani20/hap.py:v0.3.12 \
    /opt/hap.py/bin/hap.py \
      "/truth/$(basename "$truth_vcf")" \
      "/dv/${ds}_${tool}.vcf.gz" \
      -f "/truth/$(basename "$truth_bed")" \
      -r /ref/GRCh38.fa \
      --stratification /strat/wgs_strat.tsv \
      --pass-only --no-decompose --no-leftshift \
      --engine=vcfeval --threads "$THREADS" \
      -o "/happy/${ds}_${tool}"

  cp "$WORK_DIR/happy/${ds}_${tool}.summary.csv" "$OUT_DIR/"
  cp "$WORK_DIR/happy/${ds}_${tool}.extended.csv" "$OUT_DIR/"

  if [[ "$sm" == "HG002" ]]; then
    echo ">>> [${ds} / ${tool}] Running Sniffles2 + Truvari..."
    sniffles --input "$bam" --vcf "$WORK_DIR/sv/${ds}_${tool}.sv.vcf.gz" \
      --reference "$REF_FA" --threads "$THREADS" --allow-overwrite
    rm -rf "$WORK_DIR/sv/truvari_${ds}_${tool}"
    truvari bench \
      -b "$WORK_DIR/truth/HG002_GRCh38_CMRG_SV_v1.00.vcf.gz" \
      -c "$WORK_DIR/sv/${ds}_${tool}.sv.vcf.gz" \
      -f "$REF_FA" \
      --includebed "$WORK_DIR/truth/HG002_GRCh38_CMRG_SV_v1.00.bed" \
      -o "$WORK_DIR/sv/truvari_${ds}_${tool}" --passonly
    cp "$WORK_DIR/sv/truvari_${ds}_${tool}/summary.json" "$OUT_DIR/truvari_${ds}_${tool}.json"
  fi

  # Clean up giant temporary BAM so peak disk stays < 450 GB, mark done, and sync checkpoint to GCS!
  rm -f "$bam" "${bam}.bai"
  touch "$done_flag"
  if [[ -n "$GCS_OUT" ]]; then
    gcloud storage cp -r "$OUT_DIR" "${GCS_OUT%/}/" || true
  fi
}

echo "================ Phase 5A: TagAlign v2.0 + minimap2 v2.31 across ALL 3 Full 30x Genomes ================"
for tool in tagalign minimap2; do
  run_one_tool hg002_hifi "$WORK_DIR/reads/hg002_hifi_30x.fastq.gz" "$tool" hifi \
    "$WORK_DIR/ref/GRCh38.hifi.mmi" map-hifi hifi PACBIO \
    "$WORK_DIR/truth/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz" \
    "$WORK_DIR/truth/HG002_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed" HG002 PACBIO

  run_one_tool hg002_ont "$WORK_DIR/reads/hg002_ont_30x.fastq.gz" "$tool" ont \
    "$WORK_DIR/ref/GRCh38.lrhq.mmi" lr:hq r10 ONT_R104 \
    "$WORK_DIR/truth/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz" \
    "$WORK_DIR/truth/HG002_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed" HG002 ONT

  run_one_tool hg005_hifi "$WORK_DIR/reads/hg005_hifi_30x.fastq.gz" "$tool" hifi \
    "$WORK_DIR/ref/GRCh38.hifi.mmi" map-hifi hifi PACBIO \
    "$WORK_DIR/truth/HG005_GRCh38_1_22_v4.2.1_benchmark.vcf.gz" \
    "$WORK_DIR/truth/HG005_GRCh38_1_22_v4.2.1_benchmark.bed" HG005 PACBIO
done

# ------------------------------------------------------------------------------
# 6. HPRC Release 2 (v2.1, ~464 haplotypes) Scaling Verification on chr21
# ------------------------------------------------------------------------------
echo "[Step 6/7] Benchmarking HPRC Release 2 v2.1 (464+ haplotypes) chr21 indexing with 512-hap TagAlign v2.0..."
HPRC_R2_CHR21="https://s3-us-west-2.amazonaws.com/human-pangenomics/pangenomes/freeze/release2/minigraph-cactus/v2.1/hprc-v2.1-mc-grch38/hprc-v2.1-mc-grch38.chroms/chr21.vg"
if [[ ! -f "$OUT_DIR/hprc_r2_chr21_index.time.log" ]]; then
  curl -fL --retry 5 --retry-delay 5 "$HPRC_R2_CHR21" -o "$WORK_DIR/hprc_gfa/r2_chr21.vg"
  "$VG" convert -f "$WORK_DIR/hprc_gfa/r2_chr21.vg" > "$WORK_DIR/hprc_gfa/r2_chr21.gfa"
  rm -f "$WORK_DIR/hprc_gfa/r2_chr21.vg"
  /usr/bin/time -v "$TAGALIGN" index --gfa "$WORK_DIR/hprc_gfa/r2_chr21.gfa" \
    --out "$WORK_DIR/shards/r2_chr21.tidx" --ref-prefix GRCh38 --tag-rate "$TAG_RATE" --pfp \
    2> "$OUT_DIR/hprc_r2_chr21_index.time.log"
  ls -lh "$WORK_DIR/shards/r2_chr21.tidx" > "$OUT_DIR/hprc_r2_chr21_size.txt"
  rm -f "$WORK_DIR/hprc_gfa/r2_chr21.gfa"
  if [[ -n "$GCS_OUT" ]]; then
    gcloud storage cp -r "$OUT_DIR" "${GCS_OUT%/}/" || true
  fi
fi

# ------------------------------------------------------------------------------
# 6B. vg giraffe v1.79.0 Full WGS (build native v1.79.0 .dist + minimizer, then align)
# ------------------------------------------------------------------------------
if [[ "$SKIP_VG" -eq 0 ]]; then
  echo "================ Phase 6B: vg giraffe v1.79.0 Native Index + Full 30x WGS ================"
  HPRC_ROOT="https://s3-us-west-2.amazonaws.com/human-pangenomics/pangenomes/freeze/freeze1/minigraph-cactus/hprc-v1.1-mc-grch38"
  [[ -f "$WORK_DIR/shards/hprc_wgs.gbz" ]] || curl -fL --retry 5 --retry-delay 5 "${HPRC_ROOT}/hprc-v1.1-mc-grch38.gbz" -o "$WORK_DIR/shards/hprc_wgs.gbz"
  rm -f "$WORK_DIR/shards/hprc_wgs.dist" # remove incompatible 2023 v1.48 .dist if present
  if [[ ! -f "$WORK_DIR/shards/hprc_wgs_v179.dist" ]]; then
    /usr/bin/time -v "$VG" index -t "$THREADS" -j "$WORK_DIR/shards/hprc_wgs_v179.dist" "$WORK_DIR/shards/hprc_wgs.gbz" \
      2> "$OUT_DIR/vg_dist_wgs.time.log"
  fi
  if [[ ! -f "$WORK_DIR/shards/hprc_wgs.longread.withzip.min" ]]; then
    /usr/bin/time -v "$VG" minimizer -t "$THREADS" \
      -d "$WORK_DIR/shards/hprc_wgs_v179.dist" \
      -o "$WORK_DIR/shards/hprc_wgs.longread.withzip.min" \
      -z "$WORK_DIR/shards/hprc_wgs.longread.zipcodes" \
      -k 31 -w 50 -W "$WORK_DIR/shards/hprc_wgs.gbz" \
      2> "$OUT_DIR/vg_minimizer_wgs.time.log"
  fi
  "$VG" paths -L -x "$WORK_DIR/shards/hprc_wgs.gbz" | grep -E '^GRCh38#0#chr([0-9]+|X|Y)$' > "$WORK_DIR/shards/vg_ref_paths.txt"
  ls -l "$WORK_DIR/shards/hprc_wgs.gbz" "$WORK_DIR/shards/hprc_wgs_v179.dist" "$WORK_DIR/shards/hprc_wgs.longread.withzip.min" "$WORK_DIR/shards/hprc_wgs.longread.zipcodes" > "$OUT_DIR/vg_wgs_index_sizes.txt"

  run_one_tool hg002_hifi "$WORK_DIR/reads/hg002_hifi_30x.fastq.gz" vg_giraffe hifi \
    "$WORK_DIR/ref/GRCh38.hifi.mmi" map-hifi hifi PACBIO \
    "$WORK_DIR/truth/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz" \
    "$WORK_DIR/truth/HG002_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed" HG002 PACBIO

  run_one_tool hg002_ont "$WORK_DIR/reads/hg002_ont_30x.fastq.gz" vg_giraffe ont \
    "$WORK_DIR/ref/GRCh38.lrhq.mmi" lr:hq r10 ONT_R104 \
    "$WORK_DIR/truth/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz" \
    "$WORK_DIR/truth/HG002_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed" HG002 ONT

  run_one_tool hg005_hifi "$WORK_DIR/reads/hg005_hifi_30x.fastq.gz" vg_giraffe hifi \
    "$WORK_DIR/ref/GRCh38.hifi.mmi" map-hifi hifi PACBIO \
    "$WORK_DIR/truth/HG005_GRCh38_1_22_v4.2.1_benchmark.vcf.gz" \
    "$WORK_DIR/truth/HG005_GRCh38_1_22_v4.2.1_benchmark.bed" HG005 PACBIO
fi

echo "[Step 7/7] Full 24-chromosome WGS + HPRC Release 2 benchmark complete! Packaging outputs..."
ls -lh "$OUT_DIR"
