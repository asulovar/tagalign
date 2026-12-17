#!/usr/bin/env bash
# ==============================================================================
# TagAlign v2.2.0-beta — chr20 30x ONT R10.4.1 SUP 3-Way Scaling & Accuracy Sweep
#
# Reuses ALL prebuilt chr20 TagAlign (.tidx), vg (.gbz/.hapl/direct), GIAB truth,
# Docker images, and bioenv tools already cached on tagalign-scale-32 ($HOME/scaling_work):
#   1. Dynamically discovers & streams public HG002 ONT R10.4.1 5kHz SUP (Dorado v5.0)
#      chr20 reads from AWS Open Data (s3://ont-open-data/giab_2025.01/, fallback giab_2023.05),
#      deterministically subsampled to exact 30x coverage (~1.93 Gbp on chr20).
#   2. Builds ONT-specific minimap2 indexes (lr:hq AND map-ont) and vg v1.79.0 ONT
#      haplotype-sampled indexes (KMC + vg haplotypes --preset ont + autoindex lr-giraffe),
#      timing every step cleanly with /usr/bin/time -v.
#   3. Times alignment scaling on 32 vCPUs across 1, 90, and 458 haplotypes:
#        - TagAlign v2.2 (-x ont): 3 warm replicates on h1, h90, h458
#        - minimap2 v2.31 (-ax lr:hq AND -ax map-ont, --secondary=no): 3 warm reps on h1
#        - vg v1.79.0 (-b r10): timed warm-cache runs for sampled (h90, h458) & direct (h90, h458)
#   4. Emits sorted+indexed GRCh38 chr20 BAMs across all 9 configurations, audits full
#      alignment stats (N50, identity, soft-clip, MAPQ60, mapped %), and runs:
#        - Sniffles2 v2.8.1 + Truvari v5.5.0 (GIAB v5.0q + CMRG v1.00 + chr20:25.54Mb bubble)
#        - Stock DeepVariant 1.8.0 (--model_type=ONT_R104; identical model used for vg & mm2
#          in Chang et al., 2025 PMC12621775) + hap.py v0.3.12 (GIAB v4.2.1 + v3.5 strata).
#   5. Summarizes everything into chr20_ont_3way_summary.json + Markdown table, uploads
#      chr20_ont_3way.tar.gz to GCS, and optionally powers off VM.
#
# Usage:
#   bash ~/run_chr20_ont_3way.sh \
#     --threads 32 \
#     --gcs-out gs://your-tagalign-results/wgs_scaling_sweep \
#     --poweroff
# ==============================================================================
set -euo pipefail

THREADS=32
REPS=3
WORK_DIR="$HOME/scaling_work"
GCS_OUT=""
ALLOW_POWEROFF=0

while [[ $# -gt 0 ]]; do
  case "$1" in
    --threads|-t) THREADS="$2"; shift 2 ;;
    --reps|-r) REPS="$2"; shift 2 ;;
    --work-dir|-w) WORK_DIR="$2"; shift 2 ;;
    --gcs-out) GCS_OUT="$2"; shift 2 ;;
    --poweroff|--auto-shutdown) ALLOW_POWEROFF=1; shift ;;
    -h|--help) sed -n '2,32p' "$0"; exit 0 ;;
    *) echo "Unknown argument: $1" >&2; exit 2 ;;
  esac
done

ONT_DIR="$WORK_DIR/ont_work"
OUT_DIR="$WORK_DIR/results_chr20_ont"
mkdir -p "$ONT_DIR"/{reads,idx,bams,dv,happy,sv,logs,tmp} "$OUT_DIR"
exec > >(tee -a "$OUT_DIR/chr20_ont_3way.log") 2>&1

cleanup() {
  local rc=$?
  rm -rf "$ONT_DIR/tmp"/* || true
  cp -r "$ONT_DIR/logs" "$OUT_DIR/" 2>/dev/null || true
  echo "============================================================"
  echo "[chr20 ONT 3-Way] Exiting with status $rc at $(date -u)"
  tar -C "$WORK_DIR" -czf "$WORK_DIR/chr20_ont_3way.tar.gz" "$(basename "$OUT_DIR")" || true
  if [[ -n "$GCS_OUT" ]]; then
    local dest="${GCS_OUT%/}"
    gcloud storage cp "$WORK_DIR/chr20_ont_3way.tar.gz" "${dest}/chr20_ont_3way.tar.gz" || true
    gcloud storage cp -r "$OUT_DIR" "${dest}/" || true
  fi
  if [[ "$ALLOW_POWEROFF" -eq 1 ]]; then
    echo "[chr20 ONT 3-Way] --poweroff requested -> powering off VM in 30s..."
    sleep 30
    sudo poweroff || true
  fi
  exit "$rc"
}
trap cleanup EXIT

echo "============================================================"
echo "chr20 30x ONT R10.4.1 SUP 3-Way Benchmark: TagAlign vs minimap2 vs vg v1.79.0"
echo "Host: $(hostname) | CPUs: $THREADS | Reps (TA/mm2): $REPS | RAM: $(free -h | awk '/Mem:/{print $2}')"
echo "Disk free: $(df -h "$WORK_DIR" | awk 'NR==2{print $4 " free / " $2 " total"}')"
echo "Started: $(date -u)"
echo "============================================================"

# ------------------------------------------------------------------------------
# 1. Verify cached binaries, indexes, truths, Docker & bioenv
# ------------------------------------------------------------------------------
echo ">>> [Step 1/6] Verifying cached indexes, binaries, truths, Docker & bioenv..."
TAGALIGN_BIN="$WORK_DIR/bin/tagalign"
VG="$WORK_DIR/bin/vg_179"
MM2="$WORK_DIR/bin/minimap2"
KMC="$WORK_DIR/bin/kmc"
CHR20_FA="$WORK_DIR/gfa/chr20_grch38.fa"

for f in "$TAGALIGN_BIN" "$VG" "$MM2" "$KMC" "$CHR20_FA" \
         "$WORK_DIR/idx/chr20_tagalign_h1.tidx" \
         "$WORK_DIR/idx/chr20_tagalign_h90.tidx" \
         "$WORK_DIR/idx/chr20_tagalign_h458.tidx" \
         "$WORK_DIR/truth/chr20_v4.2.1_benchmark.vcf.gz" \
         "$WORK_DIR/truth/chr20_v4.2.1_benchmark.bed" \
         "$WORK_DIR/strat/chr20_strat.tsv" \
         "$WORK_DIR/truth/chr20_v5.0q_sv50.vcf.gz" \
         "$WORK_DIR/truth/chr20_v5.0q_sv50.bed" \
         "$WORK_DIR/truth/chr20_cmrg_sv.vcf.gz" \
         "$WORK_DIR/truth/chr20_cmrg_sv.bed"; do
  [[ -s "$f" ]] || { echo "ERROR: Missing cached file: $f" >&2; exit 1; }
done
[[ -s "${CHR20_FA}.fai" ]] || samtools faidx "$CHR20_FA"

sudo systemctl enable --now docker >/dev/null 2>&1 || sudo service docker start >/dev/null 2>&1 || true
export PATH="$HOME/bioenv/bin:$HOME/.local/bin:$HOME/miniconda3/bin:$WORK_DIR/bin:$PATH"

PYSAM_PY=""
for pycand in "$HOME/bioenv/bin/python" "$(command -v python3)"; do
  if [[ -x "$pycand" ]] && "$pycand" -c "import pysam" >/dev/null 2>&1; then
    PYSAM_PY="$pycand"
    break
  fi
done
if [[ -z "$PYSAM_PY" ]] || ! command -v sniffles >/dev/null 2>&1 || ! command -v truvari >/dev/null 2>&1; then
  sudo apt-get update -qq && sudo apt-get install -y -qq build-essential python3-dev python3-venv zlib1g-dev libbz2-dev liblzma-dev libcurl4-openssl-dev samtools tabix bcftools curl
  python3 -m venv "$HOME/bioenv"
  "$HOME/bioenv/bin/pip" install -q --upgrade pip wheel setuptools
  "$HOME/bioenv/bin/pip" install -q "sniffles==2.8.1" "truvari==5.5.0" "pysam"
  PYSAM_PY="$HOME/bioenv/bin/python"
fi

for cmd in samtools tabix bgzip sniffles truvari; do
  command -v "$cmd" >/dev/null 2>&1 || { echo "ERROR: Missing required tool: $cmd" >&2; exit 1; }
done

DOCKER="docker"
if ! docker ps >/dev/null 2>&1; then
  DOCKER="sudo docker"
fi
$DOCKER image inspect google/deepvariant:1.8.0 >/dev/null 2>&1 || $DOCKER pull -q google/deepvariant:1.8.0
$DOCKER image inspect jmcdani20/hap.py:v0.3.12 >/dev/null 2>&1 || $DOCKER pull -q jmcdani20/hap.py:v0.3.12

{
  echo "timestamp_utc=$(date -u +%Y-%m-%dT%H:%M:%SZ)"
  echo "tagalign=$("$TAGALIGN_BIN" --version 2>&1 | head -n 1)"
  echo "minimap2=$("$MM2" --version 2>&1 | head -n 1)"
  echo "vg=$("$VG" version 2>&1 | head -n 1)"
  echo "kmc=$("$KMC" 2>&1 | head -n 1 || true)"
  echo "samtools=$(samtools --version | head -n 1)"
  echo "sniffles=$(sniffles --version 2>&1 | head -n 1)"
  echo "truvari=$(truvari version 2>&1 | head -n 1)"
  echo "deepvariant=google/deepvariant:1.8.0 (--model_type=ONT_R104)"
} | tee "$OUT_DIR/tool_versions.txt"

# ------------------------------------------------------------------------------
# 2. Discover & stream public HG002 ONT R10.4.1 SUP chr20 reads (~30x)
# ------------------------------------------------------------------------------
ONT_FQ="$ONT_DIR/reads/hg002_chr20_ont_r10_30x.fastq.gz"
if [[ ! -s "$ONT_FQ" ]]; then
  echo ">>> [Step 2/6] Discovering public HG002 ONT R10.4.1 SUP GRCh38 BAM on AWS ont-open-data..."
  BAM_URLS_FILE="$OUT_DIR/ont_source_bam_urls.txt"
  python3 - "$BAM_URLS_FILE" <<'PY'
import subprocess, sys, urllib.request, urllib.parse, xml.etree.ElementTree as ET

out_path = sys.argv[1]
bucket = "https://ont-open-data.s3.amazonaws.com"
# Priority order: 2025.01 Dorado v5.0.0 5kHz SUP (same release cited in Chang et al. 2025!), then 2023.05 SUP
candidate_prefixes = [
    "giab_2025.01/basecalling/sup/HG002/",
    "giab_2025.01/analysis/wf-human-variation/sup/HG002/",
    "giab_2025.01/analysis/",
    "giab_2023.05/analysis/hg002/sup/",
    "giab_2023.05/analysis/hg002/",
]

def list_prefix(prefix, max_pages=10):
    keys = []
    token = None
    for _ in range(max_pages):
        params = {"list-type": "2", "prefix": prefix}
        if token:
            params["continuation-token"] = token
        url = f"{bucket}/?{urllib.parse.urlencode(params)}"
        with urllib.request.urlopen(url, timeout=30) as resp:
            xml_bytes = resp.read()
        root = ET.fromstring(xml_bytes)
        ns = {"s3": "http://s3.amazonaws.com/doc/2006-03-01/"}
        for el in root.findall("s3:Contents", ns):
            k = el.findtext("s3:Key", "", ns)
            sz = int(el.findtext("s3:Size", "0", ns))
            keys.append((k, sz))
        is_trunc = root.findtext("s3:IsTruncated", "false", ns)
        token = root.findtext("s3:NextContinuationToken", None, ns)
        if is_trunc != "true" or not token:
            break
    return keys

def has_grch38_chr20(bam_url):
    try:
        res = subprocess.run(["samtools", "view", "-H", bam_url], capture_output=True, text=True, timeout=30)
        if res.returncode != 0:
            return False
        for line in res.stdout.splitlines():
            if line.startswith("@SQ") and ("SN:chr20\t" in line or "SN:20\t" in line) and "LN:64444167" in line:
                return True
    except Exception:
        pass
    return False

found = []
for pfx in candidate_prefixes:
    try:
        items = list_prefix(pfx)
    except Exception as e:
        print(f"[s3_scan] prefix={pfx} error={e}", file=sys.stderr)
        continue
    key_set = {k for k, _ in items}
    bams = []
    for k, sz in items:
        kl = k.lower()
        if not kl.endswith(".bam"):
            continue
        if sz < 5_000_000_000:  # ignore tiny test/subset BAMs (<5 GB)
            continue
        if ("hg002" in kl or "gm24385" in kl) and ("sup" in kl or "5khz" in kl or "r10" in kl):
            if (k + ".bai") in key_set:
                bams.append((k, sz))
    bams.sort()
    print(f"[s3_scan] prefix={pfx} total_keys={len(items)} matching_indexed_bams={len(bams)}")
    verified = []
    for k, sz in bams:
        url = f"{bucket}/{urllib.parse.quote(k, safe='/')}"
        if has_grch38_chr20(url):
            verified.append((k, sz, url))
        else:
            print(f"[s3_skip] Not GRCh38 chr20 (LN:64444167): {url}")
    if verified:
        found = verified
        break

if not found:
    raise SystemExit("ERROR: Could not find GRCh38-aligned indexed HG002 ONT R10.4.1 SUP BAM on s3://ont-open-data!")

with open(out_path, "w") as out:
    for k, sz, url in found:
        print(f"[s3_found] {sz/1e9:.1f} GB  {url}")
        out.write(url + "\n")
PY

  # Stream chr20 primary reads from flowcell 1 (and flowcell 2 only if <28x)
  RAW_FQ="$ONT_DIR/tmp/raw_chr20_ont.fastq"
  : > "$RAW_FQ"
  TARGET_BP=1933325010   # 30.0x * 64,444,167 bp chr20
  MIN_RAW_BP=1804436676  # 28.0x threshold before pulling flowcell 2
  CUR_BP=0
  FC_IDX=0

  while IFS= read -r bam_url; do
    [[ -n "$bam_url" ]] || continue
    FC_IDX=$((FC_IDX + 1))
    echo ">>> Streaming chr20 primary reads from ONT flowcell #${FC_IDX}: $bam_url"
    # Verify contig name in BAM header (chr20 vs 20)
    region="chr20"
    if ! samtools view -H "$bam_url" | grep -qE '^@SQ.*SN:chr20(\s|$)'; then
      if samtools view -H "$bam_url" | grep -qE '^@SQ.*SN:20(\s|$)'; then
        region="20"
      else
        echo "WARNING: BAM $bam_url does not contain GRCh38 chr20 contig; skipping" >&2
        continue
      fi
    fi
    samtools view -u -F 2308 "$bam_url" "$region" \
      | samtools fastq -n -@ 8 - >> "$RAW_FQ"
    rm -f ./*.bam.bai 2>/dev/null || true

    CUR_BP="$(awk 'NR%4==2{s+=length($0)} END{print s+0}' "$RAW_FQ")"
    echo ">>> Accumulated raw chr20 ONT bases after flowcell #${FC_IDX}: ${CUR_BP} bp (~$(awk -v b="$CUR_BP" 'BEGIN{printf "%.1fx", b/64444167}'))"
    if [[ "$CUR_BP" -ge "$MIN_RAW_BP" ]]; then
      break
    fi
  done < "$BAM_URLS_FILE"

  # Deterministically subsample (seed=42) to exact 30.0x (~1.933 Gbp), filter <200 bp, record full read stats
  python3 - "$RAW_FQ" "$ONT_FQ" "$OUT_DIR/ont_read_stats.json" "$TARGET_BP" <<'PY'
import gzip, json, random, statistics, sys

raw_fq, out_gz, stats_json, target_bp = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4])

# Pass 1: collect valid read lengths (len >= 200 and len(seq) == len(qual))
lengths = []
dropped_short = 0
with open(raw_fq, "r") as fh:
    while True:
        h = fh.readline()
        if not h:
            break
        seq = fh.readline().rstrip("\r\n")
        plus = fh.readline()
        qual = fh.readline().rstrip("\r\n")
        if len(seq) >= 200 and len(seq) == len(qual):
            lengths.append(len(seq))
        else:
            dropped_short += 1

total_raw_bp = sum(lengths)
assert total_raw_bp >= 900_000_000, f"Too few ONT chr20 bases ({total_raw_bp}); aborting!"

# Deterministic shuffle of read indices so we hit exact ~30.0x coverage cleanly
idxs = list(range(len(lengths)))
rng = random.Random(42)
rng.shuffle(idxs)
keep = set()
kept_bp = 0
for idx in idxs:
    if kept_bp >= target_bp:
        break
    keep.add(idx)
    kept_bp += lengths[idx]

# Pass 2: stream selected reads into gzipped FASTQ and compute N50 + mean Q
kept_lens = []
q_means = []
seen_valid = 0
with open(raw_fq, "r") as fh, gzip.open(out_gz, "wt", compresslevel=4) as out:
    while True:
        h = fh.readline()
        if not h:
            break
        seq = fh.readline().rstrip("\r\n")
        plus = fh.readline()
        qual = fh.readline().rstrip("\r\n")
        if len(seq) >= 200 and len(seq) == len(qual):
            if seen_valid in keep:
                # Strip any extra comments after read ID so all aligners see clean identical IDs
                rid = h.split()[0]
                out.write(f"{rid}\n{seq}\n+\n{qual}\n")
                kept_lens.append(len(seq))
                if len(q_means) < 5000:
                    q_means.append(sum(ord(c) - 33 for c in qual) / len(qual))
            seen_valid += 1

kept_lens.sort(reverse=True)
half = sum(kept_lens) / 2.0
acc = 0
n50 = 0
for l in kept_lens:
    acc += l
    if acc >= half:
        n50 = l
        break

stats = {
    "raw_valid_reads": len(lengths),
    "raw_valid_gbp": round(total_raw_bp / 1e9, 4),
    "dropped_short_or_malformed": dropped_short,
    "subsampled_reads": len(kept_lens),
    "subsampled_bp": sum(kept_lens),
    "subsampled_gbp": round(sum(kept_lens) / 1e9, 4),
    "chr20_depth_x": round(sum(kept_lens) / 64_444_167, 2),
    "read_n50_bp": n50,
    "median_read_len_bp": int(statistics.median(kept_lens)),
    "mean_read_len_bp": int(sum(kept_lens) / len(kept_lens)),
    "max_read_len_bp": kept_lens[0],
    "sample5k_median_mean_q": round(statistics.median(q_means), 2) if q_means else None,
}
print("[ont_read_stats]", json.dumps(stats))
json.dump(stats, open(stats_json, "w"), indent=2)
PY
  rm -f "$RAW_FQ"
fi
ls -lh "$ONT_FQ"

# ------------------------------------------------------------------------------
# 3. Build ONT-specific minimap2 (.mmi) & vg v1.79.0 sampled ONT (--preset ont)
# ------------------------------------------------------------------------------
echo ">>> [Step 3/6] Building ONT minimap2 indexes (lr:hq & map-ont) and vg v1.79.0 ONT sampled indexes..."

MMI_LRHQ="$ONT_DIR/idx/chr20_mm2_lrhq.mmi"
MMI_ONT="$ONT_DIR/idx/chr20_mm2_mapont.mmi"
[[ -s "$MMI_LRHQ" ]] || /usr/bin/time -v "$MM2" -x lr:hq -t "$THREADS" -d "$MMI_LRHQ" "$CHR20_FA" 2> "$OUT_DIR/build_mm2_lrhq.time.log"
[[ -s "$MMI_ONT" ]]  || /usr/bin/time -v "$MM2" -x map-ont -t "$THREADS" -d "$MMI_ONT" "$CHR20_FA" 2> "$OUT_DIR/build_mm2_mapont.time.log"

# vg v1.79.0 per-sample ONT preparation: KMC + vg haplotypes --preset ont + vg autoindex --workflow lr-giraffe
KFF_ONT="$ONT_DIR/idx/hg002_chr20_ont_k29.kff"
if [[ ! -s "$KFF_ONT" ]]; then
  rm -rf "$ONT_DIR/tmp/kmc_ont" && mkdir -p "$ONT_DIR/tmp/kmc_ont"
  echo ">>> [vg ONT prep] KMC k=29 on 30x chr20 ONT..."
  /usr/bin/time -v "$KMC" -k29 -m64 -okff -t"$THREADS" -hp -fq \
    "$ONT_FQ" "$ONT_DIR/idx/hg002_chr20_ont_k29" "$ONT_DIR/tmp/kmc_ont" \
    2> "$OUT_DIR/prep_vg_kmc_ont.time.log"
  rm -rf "$ONT_DIR/tmp/kmc_ont"
fi

for lbl in h90 h458; do
  spfx="$WORK_DIR/idx/chr20_vg_sampbase_${lbl}"
  pfx="$ONT_DIR/idx/chr20_vg_sampled_ont_${lbl}"
  SAMP_BASE_GBZ="$(ls "${spfx}"*.gbz 2>/dev/null | head -n 1 || true)"
  SAMP_BASE_HAPL="$(ls "${spfx}"*.hapl 2>/dev/null | head -n 1 || true)"
  if [[ -n "$SAMP_BASE_GBZ" && -n "$SAMP_BASE_HAPL" ]]; then
    if [[ ! -s "${pfx}.longread.zipcodes" ]]; then
      echo ">>> [vg ONT prep] vg haplotypes --preset ont + lr-giraffe autoindex (${lbl})..."
      rm -rf "$ONT_DIR/tmp/vg_ont_${lbl}" && mkdir -p "$ONT_DIR/tmp/vg_ont_${lbl}"
      /usr/bin/time -v "$VG" haplotypes -v 2 -t "$THREADS" \
        --preset ont --set-reference GRCh38 \
        -i "$SAMP_BASE_HAPL" -k "$KFF_ONT" \
        -g "${pfx}.gbz" "$SAMP_BASE_GBZ" \
        2> "$OUT_DIR/prep_vg_hap_ont_${lbl}.time.log"
      /usr/bin/time -v "$VG" autoindex \
        --workflow lr-giraffe \
        --threads "$THREADS" \
        --tmp-dir "$ONT_DIR/tmp/vg_ont_${lbl}" \
        --prefix "$pfx" \
        --gbz "${pfx}.gbz" \
        2> "$OUT_DIR/prep_vg_autoindex_ont_${lbl}.time.log"
      rm -rf "$ONT_DIR/tmp/vg_ont_${lbl}"
    fi
  else
    echo "WARNING: Missing cached vg sampling base for $lbl (gbz=$SAMP_BASE_GBZ hapl=$SAMP_BASE_HAPL)" >&2
  fi
done

# ------------------------------------------------------------------------------
# 4. Timed Alignment Scaling + Sorted BAM Emission (All 9 ONT Configurations)
# ------------------------------------------------------------------------------
echo ">>> [Step 4/6] Timing alignment scaling & emitting sorted GRCh38 chr20 BAMs across all 9 ONT configs..."
RG='@RG\tID:hg002_ont\tSM:HG002\tPL:ONT'

# Pre-warm ONT reads
cat "$ONT_FQ" > /dev/null

# 4a. TagAlign v2.2 (-x ont) across 1, 90, 458 haplotypes (3 warm reps -> /dev/null + BAM emission)
for lbl in h1 h90 h458; do
  tidx="$WORK_DIR/idx/chr20_tagalign_${lbl}.tidx"
  cat "$tidx" > /dev/null
  echo ">>> [Time ${REPS}x] tagalign_ont_${lbl}..."
  for rep in $(seq 1 "$REPS"); do
    tlog="$OUT_DIR/align_tagalign_ont_${lbl}_rep${rep}.time.log"
    if [[ ! -s "$tlog" ]] || ! grep -q "Exit status: 0" "$tlog"; then
      /usr/bin/time -v "$TAGALIGN_BIN" align \
        --index "$tidx" --reads "$ONT_FQ" -x ont --format sam --MD --ref-name chr20 -t "$THREADS" \
        > /dev/null 2> "$tlog"
    fi
  done
  bam="$ONT_DIR/bams/tagalign_ont_${lbl}.bam"
  if [[ ! -s "${bam}.bai" ]]; then
    "$TAGALIGN_BIN" align \
      --index "$tidx" --reads "$ONT_FQ" -x ont --format sam --MD --ref-name chr20 -R "$RG" -t "$THREADS" \
      | sed -E 's/GRCh38#0#chr20(#0)?/chr20/g' \
      | samtools sort -@ 8 -m 2G -o "$bam" -
    samtools index -@ 8 "$bam"
    c20="$(samtools idxstats "$bam" | awk '$1=="chr20"{print $3}')"
    echo ">>> [BAM] tagalign_ont_${lbl} chr20 mapped records = ${c20:-0}"
    [[ "${c20:-0}" -gt 10000 ]] || { echo "ERROR: Too few chr20 records on tagalign_ont_${lbl}!" >&2; exit 1; }
  fi
done

# 4b. minimap2 v2.31 (-ax lr:hq AND -ax map-ont, --secondary=no, 3 warm reps + BAM)
for pair in "lrhq:lr:hq:$MMI_LRHQ" "mapont:map-ont:$MMI_ONT"; do
  key="${pair%%:*}"; rest="${pair#*:}"
  preset="${rest%:*}"; mmi="${rest##*:}"
  cat "$mmi" > /dev/null
  echo ">>> [Time ${REPS}x] minimap2_${key}_h1 (-x ${preset})..."
  for rep in $(seq 1 "$REPS"); do
    tlog="$OUT_DIR/align_minimap2_${key}_h1_rep${rep}.time.log"
    if [[ ! -s "$tlog" ]] || ! grep -q "Exit status: 0" "$tlog"; then
      /usr/bin/time -v "$MM2" -ax "$preset" --secondary=no --MD -Y -t "$THREADS" "$mmi" "$ONT_FQ" \
        > /dev/null 2> "$tlog"
    fi
  done
  bam="$ONT_DIR/bams/minimap2_${key}_h1.bam"
  if [[ ! -s "${bam}.bai" ]]; then
    "$MM2" -ax "$preset" --secondary=no --MD -Y -R "$RG" -t "$THREADS" "$mmi" "$ONT_FQ" \
      | samtools sort -@ 8 -m 2G -o "$bam" -
    samtools index -@ 8 "$bam"
  fi
done

# 4c. vg v1.79.0 (-b r10): warm-cache timed 32-thread alignment + simultaneous BAM emission (no double-run!)
run_vg_ont() {
  local mode="$1"
  local lbl="$2"
  local pfx="$3"
  local cfg="vg_${mode}_ont_${lbl}"
  local bam="$ONT_DIR/bams/${cfg}.bam"
  local tlog="$OUT_DIR/align_${cfg}_rep1.time.log"

  if [[ -s "${bam}.bai" && -s "$tlog" ]] && grep -q "Exit status: 0" "$tlog"; then
    echo ">>> [Resume] ${cfg} already completed cleanly; skipping."
    return 0
  fi

  local gbz dist minf zipf
  gbz="$(ls "${pfx}"*.gbz 2>/dev/null | head -n 1 || true)"
  dist="$(ls "${pfx}"*.dist 2>/dev/null | head -n 1 || true)"
  minf="$(ls "${pfx}"*.min 2>/dev/null | head -n 1 || true)"
  zipf="$(ls "${pfx}"*.zipcodes 2>/dev/null | head -n 1 || true)"
  if [[ -z "$gbz" || -z "$dist" || -z "$minf" || -z "$zipf" ]]; then
    echo "WARNING: Missing vg index for ${cfg}; skipping" >&2
    return 0
  fi

  # Normalize mtimes (gbz < dist < min/zipcodes) so parallel GCS downloads never trip vg timestamp checks
  touch "$gbz" && sleep 0.1 && touch "$dist" && sleep 0.1 && touch "$minf" "$zipf"

  local rpaths="$ONT_DIR/tmp/refpaths_${cfg}.txt"
  "$VG" paths -x "$gbz" -L -Q GRCh38 > "$rpaths" || true
  [[ -s "$rpaths" ]] || "$VG" paths -x "$gbz" -L | grep -E 'chr20' > "$rpaths"
  cat "$gbz" "$dist" "$minf" "$zipf" > /dev/null
  echo ">>> [Time + BAM 32t] ${cfg} (-b r10)..."

  /usr/bin/time -v "$VG" giraffe \
    -Z "$gbz" -d "$dist" -m "$minf" -z "$zipf" \
    --ref-paths "$rpaths" --sample HG002 \
    -b r10 -f "$ONT_FQ" -o sam -t "$THREADS" \
    2> "$tlog" \
    | sed -E 's/GRCh38#0#chr20(#0)?/chr20/g' \
    | samtools sort -@ 4 -m 2G -T "$ONT_DIR/tmp/sort_${cfg}" -o "$bam" -
  samtools index -@ 4 "$bam"
  local c20
  c20="$(samtools idxstats "$bam" | awk '$1=="chr20"{print $3}')"
  echo ">>> [BAM] ${cfg} chr20 mapped records = ${c20:-0}"
  [[ "${c20:-0}" -gt 10000 ]] || { echo "WARNING: Too few chr20 records on ${cfg}!" >&2; rm -f "$bam" "${bam}.bai"; return 1; }
}

run_vg_ont sampled h90  "$ONT_DIR/idx/chr20_vg_sampled_ont_h90"  || echo "WARNING: vg_sampled_ont_h90 failed"
run_vg_ont sampled h458 "$ONT_DIR/idx/chr20_vg_sampled_ont_h458" || echo "WARNING: vg_sampled_ont_h458 failed"
run_vg_ont direct  h90  "$WORK_DIR/idx/chr20_vg_direct_h90"      || echo "WARNING: vg_direct_ont_h90 failed"
run_vg_ont direct  h458 "$WORK_DIR/idx/chr20_vg_direct_h458"     || echo "WARNING: vg_direct_ont_h458 failed"

# ------------------------------------------------------------------------------
# 5. Alignment Stats Across All 9 ONT BAMs
# ------------------------------------------------------------------------------
echo ">>> [Step 5/6] Computing alignment stats across all ONT chr20 BAMs..."
"$PYSAM_PY" - "$ONT_DIR/bams" "$OUT_DIR" <<'PY'
import json, os, statistics, sys
import pysam

bam_dir, out_dir = sys.argv[1], sys.argv[2]
configs = [
    "minimap2_lrhq_h1", "minimap2_mapont_h1",
    "tagalign_ont_h1", "tagalign_ont_h90", "tagalign_ont_h458",
    "vg_sampled_ont_h90", "vg_sampled_ont_h458",
    "vg_direct_ont_h90", "vg_direct_ont_h458",
]

stats = {}
for cfg in configs:
    bp = os.path.join(bam_dir, f"{cfg}.bam")
    if not os.path.exists(bp):
        continue
    prim_mapped = prim_unmapped = supp = sec = mapq60 = 0
    total_qlen = aligned_qbp = soft_clip_bp = 0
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
    print(f"[ont_aln_stats] {cfg:20s}: mapped={prim_mapped}/{tot_prim} ({stats[cfg]['primary_mapped_pct']:.2f}%) supp={supp} mapq60={stats[cfg]['mapq60_pct_of_mapped']:.1f}% aln_bp={stats[cfg]['aligned_bp_pct']:.2f}% clip={stats[cfg]['soft_clip_pct']:.2f}% med_id={stats[cfg]['median_identity']}")

json.dump(stats, open(os.path.join(out_dir, "chr20_ont_alignment_stats.json"), "w"), indent=2)
PY

# ------------------------------------------------------------------------------
# 6. Variant Calling: Sniffles2 + Truvari & DeepVariant 1.8.0 (ONT_R104) + hap.py
# ------------------------------------------------------------------------------
echo ">>> [Step 6/6] Running Sniffles2 + Truvari & DeepVariant 1.8.0 (ONT_R104) + hap.py..."

V50Q_CHR20_VCF="$WORK_DIR/truth/chr20_v5.0q_sv50.vcf.gz"
V50Q_CHR20_BED="$WORK_DIR/truth/chr20_v5.0q_sv50.bed"
CMRG_CHR20_VCF="$WORK_DIR/truth/chr20_cmrg_sv.vcf.gz"
CMRG_CHR20_BED="$WORK_DIR/truth/chr20_cmrg_sv.bed"

run_one_sv() {
  local cfg="$1"
  local bam="$ONT_DIR/bams/${cfg}.bam"
  [[ -s "$bam" ]] || return 0
  local sv_vcf="$ONT_DIR/sv/${cfg}.sv.vcf.gz"
  echo ">>> [SV] Sniffles2 + Truvari on ${cfg}..."
  sniffles --input "$bam" --vcf "$sv_vcf" --reference "$CHR20_FA" --threads "$THREADS" --allow-overwrite \
    > "$ONT_DIR/logs/sniffles_${cfg}.log" 2>&1
  [[ -s "${sv_vcf}.tbi" ]] || tabix -f -p vcf "$sv_vcf"

  rm -rf "$ONT_DIR/sv/truvari_v50q_${cfg}"
  truvari bench \
    -b "$V50Q_CHR20_VCF" -c "$sv_vcf" -f "$CHR20_FA" \
    --includebed "$V50Q_CHR20_BED" \
    --pick ac --passonly --dup-to-ins -r 2000 -C 5000 \
    -o "$ONT_DIR/sv/truvari_v50q_${cfg}" \
    > "$ONT_DIR/logs/truvari_v50q_${cfg}.log" 2>&1
  cp "$ONT_DIR/sv/truvari_v50q_${cfg}/summary.json" "$OUT_DIR/truvari_v50q_${cfg}.json"

  rm -rf "$ONT_DIR/sv/truvari_cmrg_${cfg}"
  truvari bench \
    -b "$CMRG_CHR20_VCF" -c "$sv_vcf" -f "$CHR20_FA" \
    --includebed "$CMRG_CHR20_BED" --passonly \
    -o "$ONT_DIR/sv/truvari_cmrg_${cfg}" \
    > "$ONT_DIR/logs/truvari_cmrg_${cfg}.log" 2>&1
  cp "$ONT_DIR/sv/truvari_cmrg_${cfg}/summary.json" "$OUT_DIR/truvari_cmrg_${cfg}.json"
  cp "$sv_vcf" "$OUT_DIR/${cfg}.sv.vcf.gz"
}

for cfg in minimap2_lrhq_h1 minimap2_mapont_h1 tagalign_ont_h1 tagalign_ont_h90 tagalign_ont_h458 vg_sampled_ont_h90 vg_sampled_ont_h458 vg_direct_ont_h90 vg_direct_ont_h458; do
  run_one_sv "$cfg"
done

run_one_dv_ont() {
  local cfg="$1"
  local shards="$2"
  local bam="$ONT_DIR/bams/${cfg}.bam"
  [[ -s "$bam" ]] || return 0
  local label="${cfg}_dv18ont"
  local vcf="$ONT_DIR/dv/${label}.vcf.gz"

  if [[ ! -s "$vcf" ]]; then
    echo ">>> [DV ONT_R104] ${label} (${shards} shards)..."
    $DOCKER run --rm \
      -v "$WORK_DIR/gfa:/ref:ro" \
      -v "$ONT_DIR/bams:/bams:ro" \
      -v "$ONT_DIR/dv:/dv" \
      google/deepvariant:1.8.0 \
      /opt/deepvariant/bin/run_deepvariant \
        --model_type=ONT_R104 \
        --ref=/ref/chr20_grch38.fa \
        --reads="/bams/${cfg}.bam" \
        --regions="chr20" \
        --output_vcf="/dv/${label}.vcf.gz" \
        --intermediate_results_dir="/tmp/dv_tmp_${label}" \
        --num_shards="$shards" \
        > "$ONT_DIR/logs/dv_${label}.log" 2>&1
  fi

  if [[ ! -s "$OUT_DIR/${label}.extended.csv" ]]; then
    echo ">>> [hap.py] ${label}..."
    $DOCKER run --rm \
      -v "$WORK_DIR/gfa:/ref:ro" \
      -v "$WORK_DIR/truth:/truth:ro" \
      -v "$WORK_DIR/strat:/strat:ro" \
      -v "$ONT_DIR/dv:/dv:ro" \
      -v "$ONT_DIR/happy:/happy" \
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
        > "$ONT_DIR/logs/happy_${label}.log" 2>&1
    cp "$ONT_DIR/happy/${label}.summary.csv" "$OUT_DIR/${label}.summary.csv"
    cp "$ONT_DIR/happy/${label}.extended.csv" "$OUT_DIR/${label}.extended.csv"
  fi
}

# Run DeepVariant ONT_R104 + hap.py in 2-way parallel pairs (16 shards x 2 = 32 vCPUs)
run_one_dv_ont "tagalign_ont_h1"   16 & p1=$!
run_one_dv_ont "minimap2_lrhq_h1"  16 & p2=$!
wait "$p1" "$p2"

run_one_dv_ont "tagalign_ont_h90"  16 & p1=$!
run_one_dv_ont "tagalign_ont_h458" 16 & p2=$!
wait "$p1" "$p2"

run_one_dv_ont "vg_sampled_ont_h90"  16 & p1=$!
run_one_dv_ont "vg_sampled_ont_h458" 16 & p2=$!
wait "$p1" "$p2"

run_one_dv_ont "minimap2_mapont_h1"  16 & p1=$!
run_one_dv_ont "vg_direct_ont_h458"  16 & p2=$!
wait "$p1" "$p2"

# ------------------------------------------------------------------------------
# Summarize timings, alignment stats, small variants, SVs, and bubble calls
# ------------------------------------------------------------------------------
python3 - "$OUT_DIR" <<'PY'
import csv, glob, gzip, json, os, re, statistics, sys

out_dir = sys.argv[1]

def parse_time(path):
    if not os.path.exists(path):
        return None
    txt = open(path).read()
    m_w = re.search(r"Elapsed \(wall clock\) time.*?:\s*([0-9:.]+)", txt)
    m_u = re.search(r"User time \(seconds\):\s*([0-9.]+)", txt)
    m_s = re.search(r"System time \(seconds\):\s*([0-9.]+)", txt)
    m_r = re.search(r"Maximum resident set size \(kbytes\):\s*(\d+)", txt)
    m_e = re.search(r"Exit status:\s*(\d+)", txt)
    if not m_w:
        return None
    parts = [float(x) for x in m_w.group(1).split(":")]
    wall = parts[0]*3600 + parts[1]*60 + parts[2] if len(parts)==3 else parts[0]*60 + parts[1]
    u = float(m_u.group(1)) if m_u else 0.0
    s = float(m_s.group(1)) if m_s else 0.0
    rss = round(int(m_r.group(1)) / (1024*1024), 3) if m_r else None
    ex = int(m_e.group(1)) if m_e else -1
    return {"wall_s": round(wall, 2), "cpu_s": round(u + s, 2), "peak_rss_gib": rss, "exit_status": ex}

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

def parse_bubble(vcf_path):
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
                    "precise": ("PRECISE" in p[7].split(";")),
                })
    return hits

configs = [
    "minimap2_lrhq_h1", "minimap2_mapont_h1",
    "tagalign_ont_h1", "tagalign_ont_h90", "tagalign_ont_h458",
    "vg_sampled_ont_h90", "vg_sampled_ont_h458",
    "vg_direct_ont_h90", "vg_direct_ont_h458",
]

timings = {}
for cfg in configs:
    reps = []
    for lp in sorted(glob.glob(os.path.join(out_dir, f"align_{cfg}_rep*.time.log"))):
        t = parse_time(lp)
        if t and t["exit_status"] == 0:
            reps.append(t)
    if reps:
        timings[cfg] = {
            "n_reps": len(reps),
            "median_wall_s": round(statistics.median(r["wall_s"] for r in reps), 2),
            "median_cpu_s": round(statistics.median(r["cpu_s"] for r in reps), 2),
            "peak_rss_gib": max(r["peak_rss_gib"] for r in reps if r["peak_rss_gib"] is not None),
            "replicates": reps,
        }

prep = {
    "mm2_lrhq_build": parse_time(os.path.join(out_dir, "build_mm2_lrhq.time.log")),
    "mm2_mapont_build": parse_time(os.path.join(out_dir, "build_mm2_mapont.time.log")),
    "vg_kmc_ont": parse_time(os.path.join(out_dir, "prep_vg_kmc_ont.time.log")),
    "vg_hap_ont_h90": parse_time(os.path.join(out_dir, "prep_vg_hap_ont_h90.time.log")),
    "vg_autoindex_ont_h90": parse_time(os.path.join(out_dir, "prep_vg_autoindex_ont_h90.time.log")),
    "vg_hap_ont_h458": parse_time(os.path.join(out_dir, "prep_vg_hap_ont_h458.time.log")),
    "vg_autoindex_ont_h458": parse_time(os.path.join(out_dir, "prep_vg_autoindex_ont_h458.time.log")),
}

aln_stats = json.load(open(os.path.join(out_dir, "chr20_ont_alignment_stats.json")))
read_stats = json.load(open(os.path.join(out_dir, "ont_read_stats.json")))
src_urls = [l.strip() for l in open(os.path.join(out_dir, "ont_source_bam_urls.txt")) if l.strip()]

summary = {
    "source_bam_urls": src_urls,
    "read_stats": read_stats,
    "prep_timings": prep,
    "alignment_timings": timings,
    "alignment_stats": aln_stats,
    "small_variants_dv18_ont_r104": {},
    "structural_variants_v50q": {},
    "structural_variants_cmrg": {},
    "bubble_chr20_25544091_calls": {},
}

for cfg in configs:
    hp = os.path.join(out_dir, f"{cfg}_dv18ont.extended.csv")
    if os.path.exists(hp):
        summary["small_variants_dv18_ont_r104"][cfg] = parse_happy(hp)
    p50 = os.path.join(out_dir, f"truvari_v50q_{cfg}.json")
    pcm = os.path.join(out_dir, f"truvari_cmrg_{cfg}.json")
    if os.path.exists(p50):
        summary["structural_variants_v50q"][cfg] = json.load(open(p50))
    if os.path.exists(pcm):
        summary["structural_variants_cmrg"][cfg] = json.load(open(pcm))
    summary["bubble_chr20_25544091_calls"][cfg] = parse_bubble(os.path.join(out_dir, f"{cfg}.sv.vcf.gz"))

json.dump(summary, open(os.path.join(out_dir, "chr20_ont_3way_summary.json"), "w"), indent=2)

lines = [
    f"# chr20 30x ONT R10.4.1 SUP 3-Way Summary ({read_stats['subsampled_reads']:,} reads, {read_stats['subsampled_gbp']:.2f} Gbp, N50={read_stats['read_n50_bp']:,} bp, {read_stats['chr20_depth_x']}x)",
    "",
    "| Config | Align Wall (s) | Peak RSS (GiB) | Mapped % | Easy SNP F1 | All SNP F1 | SegDup SNP F1 | All INDEL F1 | v5.0q SV F1 (TP/FP/FN) | Bubble 25.54Mb |",
    "|---|---:|---:|---:|---:|---:|---:|---:|---|---|",
]
for cfg in configs:
    t = timings.get(cfg, {})
    st = aln_stats.get(cfg, {})
    sv = summary["small_variants_dv18_ont_r104"].get(cfg, {})
    v50 = summary["structural_variants_v50q"].get(cfg, {})
    bub = summary["bubble_chr20_25544091_calls"].get(cfg, [])
    bub_s = "; ".join(f"{b['svtype']}:{b['svlen']}({b['gt']})" for b in bub) or "none"
    f1_sv = f"{v50.get('f1', 0)*100:.2f}% ({v50.get('TP-base')}/{v50.get('FP')}/{v50.get('FN')})" if v50 else "—"
    lines.append(
        f"| `{cfg}` | {t.get('median_wall_s','—')} | {t.get('peak_rss_gib','—')} | {st.get('primary_mapped_pct','—')} "
        f"| {sv.get('SNP:Easy_NotInDifficult',{}).get('f1','—')} | {sv.get('SNP:*',{}).get('f1','—')} "
        f"| {sv.get('SNP:SegDups',{}).get('f1','—')} | {sv.get('INDEL:*',{}).get('f1','—')} "
        f"| {f1_sv} | {bub_s} |"
    )
md = "\n".join(lines) + "\n"
open(os.path.join(out_dir, "chr20_ont_3way_table.md"), "w").write(md)
print(md)
PY
echo ">>> chr20 30x ONT R10.4.1 SUP 3-Way Sweep COMPLETE at $(date -u)!"
