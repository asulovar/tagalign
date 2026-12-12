#!/usr/bin/env bash
# ==============================================================================
# TagAlign v2.1.0 — Step 3 Focused Cloud Re-benchmark (~2 hrs, ~$4 on 32 vCPUs)
#
# Reuses ALL existing 24 HPRC v1.1 .tidx shards, GRCh38.fa, HG002 30x HiFi FASTQ,
# AND existing minimap2 v2.31 + vg giraffe v1.68.0 VCFs/Truvari/hap.py outputs!
# Runs ONLY:
#   1. Pull/build TagAlign v2.1.0 release binary (6kb paralog tail, SV-safe MAPQ,
#      DUP/INV + cross-locus split-read rescue, 384/64bp VNTR/TR polish, decoy sink)
#   2. Build 25th linear GRCh38 decoy-sink shard (`chrUn_decoys.tidx`, ~15s) +
#      rebuild 25-shard `.wgs.router` (~48s)
#   3. Archive v2.0.0 TagAlign outputs to benchmarks_wgs_full/v2.0_archive/
#   4. Align full 24-chr 30x HG002 HiFi with TagAlign v2.1.0 (warm OS cache)
#   5. Run 3-way parallel DeepVariant 1.8.0 + hap.py v0.3.12 + Sniffles2 +
#      BOTH CMRG v1.00 AND whole-genome GIAB v5.0q Truvari + SV-type counts
#   6. Re-run 3-way symmetric biological rescue + refresh IGV slices + upload to GCS
#   7. Auto-poweroff VM safely on exit
# ==============================================================================
set -euo pipefail

export PATH="$HOME/bioenv/bin:$HOME/.local/bin:$HOME/.cargo/bin:$PATH"
THREADS="${1:-32}"
WORK_DIR="${2:-$HOME/wgs_work}"
GCS_OUT="${3:-gs://tagalign-wgs-results/wgs_full}"
REPO_DIR="$(cd "$(dirname "$0")/.." && pwd)"
OUT_DIR="$WORK_DIR/benchmarks_wgs_full"

mkdir -p "$WORK_DIR"/{bams,dv,happy,sv,logs,igv_slices,annot,shards} "$OUT_DIR"
exec > >(tee -a "$OUT_DIR/v21_cloud_pass.log") 2>&1

cleanup_and_shutdown() {
  local rc=$?
  echo "============================================================"
  echo "[TagAlign v2.1.0 Pass] Exiting with status $rc at $(date -u)"
  tar -C "$WORK_DIR" -czf "$WORK_DIR/wgs_full_benchmarks.tar.gz" benchmarks_wgs_full || true
  gcloud storage cp "$WORK_DIR/wgs_full_benchmarks.tar.gz" "${GCS_OUT%/}/wgs_full_benchmarks.tar.gz" || true
  gcloud storage cp -r "$OUT_DIR" "${GCS_OUT%/}/" || true
  if [[ -f "$WORK_DIR/wgs_vcfs.tar.gz" ]]; then
    gcloud storage cp "$WORK_DIR/wgs_vcfs.tar.gz" "${GCS_OUT%/}/wgs_vcfs.tar.gz" || true
  fi
  if [[ -f "$WORK_DIR/igv_slices.tar.gz" ]]; then
    gcloud storage cp "$WORK_DIR/igv_slices.tar.gz" "${GCS_OUT%/}/igv_slices.tar.gz" || true
  fi
  echo "[TagAlign v2.1.0 Pass] Uploads complete -> powering off VM in 30s..."
  sleep 30
  sudo poweroff || true
}
trap cleanup_and_shutdown EXIT

echo "============================================================"
echo "TagAlign v2.1.0 Cloud Pass (25-Shard w/ GRCh38 Decoy Sink)"
echo "Host: $(hostname) | CPUs: $THREADS | RAM: $(free -h | awk '/Mem:/{print $2}')"
echo "Started: $(date -u) | truvari=$(command -v truvari) | sniffles=$(command -v sniffles)"
echo "============================================================"

# 1. Build TagAlign v2.1.0 release binary
cd "$REPO_DIR"
cargo build --release
TAGALIGN="$REPO_DIR/target/release/tagalign"
"$TAGALIGN" --version

REF_FA="$WORK_DIR/ref/GRCh38.fa"
FQ="$WORK_DIR/reads/hg002_hifi_30x.fastq.gz"
TRUTH_VCF="$WORK_DIR/truth/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz"
TRUTH_BED="$WORK_DIR/truth/HG002_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed"
SV_VCF="$WORK_DIR/truth/HG002_GRCh38_CMRG_SV_v1.00.vcf.gz"
SV_BED="$WORK_DIR/truth/HG002_GRCh38_CMRG_SV_v1.00.bed"
CMRG_GENES="$WORK_DIR/annot/GRCh38_CMRG_benchmark_gene_coordinates.bed"
GENCODE_GTF="$REPO_DIR/scripts/gencode_v46_protein_coding.gtf.gz"
MINIMAP2="$WORK_DIR/bin/minimap2"
p_threads=$(( (THREADS + 2) / 3 ))

# 2. Archive previous TagAlign outputs cleanly before overwriting
ARCHIVE_DIR="$OUT_DIR/v2.0_archive"
if [[ -f "$OUT_DIR/v2.1.0_archive/hg002_hifi_tagalign.time.log" ]]; then
  ARCHIVE_DIR="$OUT_DIR/v2.1.1_archive"
elif [[ -f "$OUT_DIR/v2.0_archive/hg002_hifi_tagalign.time.log" ]]; then
  ARCHIVE_DIR="$OUT_DIR/v2.1.0_archive"
fi
mkdir -p "$ARCHIVE_DIR"
for f in \
  hg002_hifi_tagalign.time.log \
  hg002_hifi_tagalign.e2e_sec.txt \
  hg002_hifi_tagalign.flagstat.txt \
  hg002_hifi_tagalign.summary.csv \
  hg002_hifi_tagalign.extended.csv \
  truvari_hg002_hifi_tagalign.json \
  truvari_v50q_wgs_tagalign.json \
  wgs_rescued_variants_summary.json \
  tagalign_unique_rescued_genes.tsv \
  tagalign_unique_rescued_svs.tsv; do
  [[ -f "$OUT_DIR/$f" && ! -f "$ARCHIVE_DIR/$f" ]] && cp "$OUT_DIR/$f" "$ARCHIVE_DIR/$f"
done

# 3. Build 25th linear GRCh38 decoy-sink shard (`chrUn_decoys.tidx`) + 25-shard WGS router (reuse if already built!)
echo ">>> [Step 1/6] Ensuring 25th linear GRCh38 decoy-sink shard & 25-shard WGS router..."
DECOY_GFA="$WORK_DIR/shards/chrUn_decoys.gfa"
DECOY_TIDX="$WORK_DIR/shards/chrUn_decoys.tidx"
WGS_V21="$WORK_DIR/shards/hprc_v1.1_wgs_v21.wgs"
MANIFEST_V21="$WORK_DIR/shards/wgs_chroms_v21.tsv"

if [[ ! -s "$DECOY_TIDX" ]]; then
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
fi
ls -lh "$DECOY_TIDX" | tee "$OUT_DIR/decoy_shard_size.txt"

if [[ ! -s "${WGS_V21}.router" || ! -s "$WGS_V21" ]]; then
  : > "$MANIFEST_V21"
  for c in chr1 chr2 chr3 chr4 chr5 chr6 chr7 chr8 chr9 chr10 chr11 chr12 chr13 chr14 chr15 chr16 chr17 chr18 chr19 chr20 chr21 chr22 chrX chrY; do
    if [[ ! -s "$WORK_DIR/shards/${c}.tidx" ]]; then
      echo "ERROR: Missing primary shard $WORK_DIR/shards/${c}.tidx" >&2
      exit 1
    fi
    printf "%s\t%s\n" "$c" "$WORK_DIR/shards/${c}.tidx" >> "$MANIFEST_V21"
  done
  printf "chrUn_decoys\t%s\n" "$DECOY_TIDX" >> "$MANIFEST_V21"

  /usr/bin/time -v "$TAGALIGN" build-wgs \
    --manifest "$MANIFEST_V21" \
    --out "$WGS_V21" \
    2> "$OUT_DIR/build_wgs_router_v21.time.log"
else
  echo ">>> Reusing existing 25-shard router ${WGS_V21}.router"
fi

# 4. Pre-warm all 25 shards + router into 251 GiB OS RAM page cache
echo ">>> [Step 2/6] Pre-warming 25-shard TagAlign index into OS RAM page cache..."
t_warm0=$(date +%s)
cat "$WORK_DIR/shards"/chr*.tidx "${WGS_V21}.router" > /dev/null
t_warm1=$(date +%s)
echo ">>> Pre-warm complete in $((t_warm1 - t_warm0))s"

# 4B. 50-second empirical <1hr WGS speed gate on 100,000 real HG002 HiFi reads (abort early if >62 min projected!)
echo ">>> [Speed Gate] Testing first 100,000 real HG002 WGS reads across all 25 shards..."
GATE_FQ="/tmp/tagalign_speed_gate_100k.fq"
GATE_LOG="$OUT_DIR/speed_gate_100k.log"
(zcat "$FQ" | head -n 400000 > "$GATE_FQ") || true
test -s "$GATE_FQ"
"$TAGALIGN" align-wgs \
  --wgs "$WGS_V21" --reads "$GATE_FQ" -x hifi --format sam --MD \
  -R "@RG\tID:hg002_hifi\tSM:HG002\tPL:PACBIO" -t "$THREADS" \
  > /dev/null 2> "$GATE_LOG"
rm -f "$GATE_FQ"
cat "$GATE_LOG"
python3 - "$GATE_LOG" <<'PY'
import re, sys
txt = open(sys.argv[1]).read()
m = re.search(r"\(([0-9.]+)\s+Mbp/s wall\)", txt)
if not m:
    print("ERROR: Could not parse Mbp/s wall from speed gate log!", file=sys.stderr)
    sys.exit(2)
mbps = float(m.group(1))
proj_min = 99430.32 / mbps / 60.0
print(f">>> [Speed Gate] Measured {mbps:.2f} Mbp/s wall -> projected full 30x WGS align = {proj_min:.1f} min (limit <= 62.0 min)")
if proj_min > 62.0:
    print("ERROR: Speed gate FAILED (>62 min projected). Aborting before full run to save time & GCP cost!", file=sys.stderr)
    sys.exit(2)
print(">>> [Speed Gate] PASSED! Proceeding to full 24-chr 30x WGS run...")
PY

# 5. Align full 24-chr 30x HG002 HiFi with TagAlign
BAM="$WORK_DIR/bams/hg002_hifi_tagalign_v21.bam"
rm -f "$BAM" "${BAM}.bai"
echo ">>> [Step 3/6] Aligning full 24-chr 30x HG002 HiFi with $("$TAGALIGN" --version) at $(date -u)..."
t_e2e0=$(date +%s)
/usr/bin/time -v "$TAGALIGN" align-wgs \
  --wgs "$WGS_V21" --reads "$FQ" -x hifi --format sam --MD \
  -R "@RG\tID:hg002_hifi\tSM:HG002\tPL:PACBIO" -t "$THREADS" \
  2> "$OUT_DIR/hg002_hifi_tagalign.time.log" \
  | samtools sort -@ 16 -m 2G -l 1 -o "$BAM" -
samtools index -@ 16 "$BAM"
t_e2e1=$(date +%s)
echo "$((t_e2e1 - t_e2e0))" > "$OUT_DIR/hg002_hifi_tagalign.e2e_sec.txt"
echo ">>> [TagAlign] End-to-end align+sort+index finished in $((t_e2e1 - t_e2e0))s"
samtools flagstat -@ 16 "$BAM" > "$OUT_DIR/hg002_hifi_tagalign.flagstat.txt"

# 6. 3-way parallel DeepVariant 1.8.0 (all 32 CPUs!) + Illumina hap.py v0.3.12
echo ">>> [Step 4/6] Running 3-way parallel DeepVariant 1.8.0 + hap.py v0.3.12..."
docker run --rm -v "$WORK_DIR/dv:/dv" google/deepvariant:1.8.0 bash -c \
  "rm -f /dv/hg002_hifi_tagalign.vcf.gz /dv/hg002_hifi_tagalign.vcf.gz.tbi /dv/hg002_hifi_tagalign_p*"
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
        --reads="/bams/hg002_hifi_tagalign_v21.bam" \
        --regions="/dv/hg002_hifi_tagalign_${part}.bed" \
        --output_vcf="/dv/hg002_hifi_tagalign_${part}.vcf.gz" \
        --num_shards="$p_threads" \
        > "$WORK_DIR/logs/dv_hg002_hifi_tagalign_v21_${part}.log" 2>&1
  ) &
  pids+=("$!")
done
dv_fail=0
for idx_p in 0 1 2; do
  if ! wait "${pids[$idx_p]}"; then
    echo "ERROR: DeepVariant part p$((idx_p + 1)) failed!" >&2
    tail -n 30 "$WORK_DIR/logs/dv_hg002_hifi_tagalign_v21_p$((idx_p + 1)).log" >&2 || true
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

# 7. Sniffles2 + BOTH NIST CMRG v1.00 AND NIST GIAB v5.0q Whole-Genome SV Truvari!
echo ">>> [Step 5/6] Running Sniffles2 + Truvari (CMRG v1.00 + GIAB v5.0q WGS)..."
sniffles --input "$BAM" --vcf "$WORK_DIR/sv/hg002_hifi_tagalign.sv.vcf.gz" \
  --reference "$REF_FA" --threads "$THREADS" --allow-overwrite
rm -rf "$WORK_DIR/sv/truvari_hg002_hifi_tagalign"
truvari bench \
  -b "$SV_VCF" -c "$WORK_DIR/sv/hg002_hifi_tagalign.sv.vcf.gz" -f "$REF_FA" \
  --includebed "$SV_BED" -o "$WORK_DIR/sv/truvari_hg002_hifi_tagalign" --passonly
cp "$WORK_DIR/sv/truvari_hg002_hifi_tagalign/summary.json" "$OUT_DIR/truvari_hg002_hifi_tagalign.json"

# Record genome-wide Sniffles2 PASS SV type breakdown for all 3 aligners (portable python3, no gawk)
python3 - "$WORK_DIR" "$OUT_DIR/sniffles_sv_type_counts.txt" <<'PY'
import gzip, os, re, sys
from collections import Counter

work_dir, out_path = sys.argv[1], sys.argv[2]
lines = []
for tool in ("tagalign", "minimap2", "vg_giraffe"):
    svf = os.path.join(work_dir, "sv", f"hg002_hifi_{tool}.sv.vcf.gz")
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
        f"{tool:10s} | Total PASS={tot:6d} | INS={c['INS']:6d} | DEL={c['DEL']:6d} | "
        f"DUP={c['DUP']:4d} | INV={c['INV']:4d} | BND={c['BND']:4d}"
    )
    lines.append(row)
    print(row)
with open(out_path, "w") as out:
    out.write("\n".join(lines) + "\n")
PY

# Whole-genome NIST GIAB v5.0q SV Truvari for TagAlign v2.1 (and minimap2 if not yet archived)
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

for tool in tagalign minimap2; do
  if [[ "$tool" == "tagalign" || ! -s "$OUT_DIR/truvari_v50q_wgs_${tool}.json" ]]; then
    rm -rf "$WORK_DIR/sv/truvari_v50q_${tool}"
    truvari bench \
      -b "$V50Q_DIR/v5.0q_sv50.vcf.gz" \
      -c "$WORK_DIR/sv/hg002_hifi_${tool}.sv.vcf.gz" \
      -f "$REF_FA" \
      --includebed "$V50Q_DIR/v5.0q_stvar.bed" \
      --pick ac --passonly --dup-to-ins -r 2000 -C 5000 \
      -o "$WORK_DIR/sv/truvari_v50q_${tool}"
    cp "$WORK_DIR/sv/truvari_v50q_${tool}/summary.json" "$OUT_DIR/truvari_v50q_wgs_${tool}.json"
  fi
done

# 8. Refresh 3-way symmetric biological rescue + IGV slices + package final archives
echo ">>> [Step 6/6] Running 3-way symmetric rescue + refreshing IGV slices & VCF archives..."
[[ -f "$CMRG_GENES" ]] || curl -fL --retry 5 "https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio/HG002_NA24385_son/CMRG_v1.00/GRCh38/SupplementaryFiles/GRCh38_CMRG_benchmark_gene_coordinates.bed" -o "$CMRG_GENES"

python3 "$REPO_DIR/scripts/analyze_wgs_rescued_variants.py" \
  --work-dir "$WORK_DIR" \
  --out-dir "$OUT_DIR" \
  --dataset hg002_hifi \
  --cmrg-gene-bed "$CMRG_GENES" \
  --gencode-gtf "$GENCODE_GTF"

# Keep 3-way matching IGV BED coordinates if vg giraffe slice already exists, while also saving v2.1 BED
cp "$OUT_DIR/top_loci_for_igv.bed" "$WORK_DIR/igv_slices/top_loci_for_igv_v21.bed"
if [[ -s "$WORK_DIR/igv_slices/top_loci_for_igv.bed" ]]; then
  IGV_BED="$WORK_DIR/igv_slices/top_loci_for_igv.bed"
else
  IGV_BED="$OUT_DIR/top_loci_for_igv.bed"
  cp "$IGV_BED" "$WORK_DIR/igv_slices/top_loci_for_igv.bed"
fi
samtools view -@ 16 -b -L "$IGV_BED" -o "$WORK_DIR/igv_slices/hg002_hifi_tagalign_top_loci.bam" "$BAM"
samtools index -@ 8 "$WORK_DIR/igv_slices/hg002_hifi_tagalign_top_loci.bam"
rm -f "$BAM" "${BAM}.bai"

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

echo ">>> TagAlign v2.1.0 COMPLETE! All 3-way archives refreshed and ready for GCS upload."
ls -lh "$WORK_DIR/wgs_vcfs.tar.gz" "$WORK_DIR/igv_slices.tar.gz"
