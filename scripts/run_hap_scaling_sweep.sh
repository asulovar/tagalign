#!/usr/bin/env bash
# ==============================================================================
# 3-Point Pangenome Haplotype Scaling Sweep (chr20, 30x HG002 HiFi, 32 vCPUs)
#
# Measures FROM-SCRATCH index build time/RAM/disk AND 3-replicate warm-cache
# alignment speed (+ TagAlign seed/chain/extend stage CPU) across 3 points:
#   1. H = 1     : GRCh38 chr20 only (linear reference)
#   2. H = 90    : HPRC v1.1 chr20 (88 sample haps + GRCh38 + CHM13; zero HG002)
#   3. H ~ 458   : HPRC Release 2 v2.1-eval chr20 (HG002/HG005/NA19240 excluded)
#
# Tools compared on identical hardware (n2-highmem-32):
#   - minimap2 v2.31 (H = 1)
#   - TagAlign v2.2  (H = 1, 90, ~458)
#   - vg giraffe v1.79.0 (H = 1, 90, ~458 direct; plus H = 90, ~458 sampled)
#
# Usage:
#   bash scripts/run_hap_scaling_sweep.sh \
#     [--threads 32] [--work-dir "$HOME/scaling_work"] \
#     [--tagalign-bin "$HOME/tagalign/target/release/tagalign"] \
#     [--gcs-out gs://YOUR_BUCKET/wgs_scaling_sweep] [--poweroff]
# ==============================================================================
set -euo pipefail

THREADS=32
WORK_DIR="$HOME/scaling_work"
TAGALIGN_BIN=""
GCS_TAGALIGN=""
GCS_OUT=""
ALLOW_POWEROFF=0
REPS=3

while [[ $# -gt 0 ]]; do
  case "$1" in
    --threads|-t) THREADS="$2"; shift 2 ;;
    --work-dir|-w) WORK_DIR="$2"; shift 2 ;;
    --tagalign-bin) TAGALIGN_BIN="$2"; shift 2 ;;
    --gcs-tagalign) GCS_TAGALIGN="$2"; shift 2 ;;
    --reps) REPS="$2"; shift 2 ;;
    --gcs-out) GCS_OUT="$2"; shift 2 ;;
    --poweroff|--auto-shutdown) ALLOW_POWEROFF=1; shift ;;
    -h|--help) sed -n '2,23p' "$0"; exit 0 ;;
    *) echo "Unknown argument: $1" >&2; exit 2 ;;
  esac
done

REPO_DIR="$(cd "$(dirname "$0")/.." && pwd)"
OUT_DIR="$WORK_DIR/results_scaling"
mkdir -p "$WORK_DIR"/{bin,gfa,idx,reads,tmp} "$OUT_DIR"
exec > >(tee -a "$OUT_DIR/scaling_sweep.log") 2>&1

cleanup() {
  local rc=$?
  rm -rf "$WORK_DIR/tmp"/* || true
  echo "============================================================"
  echo "[Scaling Sweep] Exiting with status $rc at $(date -u)"
  tar -C "$WORK_DIR" -czf "$WORK_DIR/scaling_sweep_results.tar.gz" "$(basename "$OUT_DIR")" || true
  if [[ -n "$GCS_OUT" ]]; then
    local dest="${GCS_OUT%/}"
    gcloud storage cp "$WORK_DIR/scaling_sweep_results.tar.gz" "${dest}/scaling_sweep_results.tar.gz" || true
    gcloud storage cp -r "$OUT_DIR" "${dest}/" || true
  fi
  if [[ "$ALLOW_POWEROFF" -eq 1 ]]; then
    echo "[Scaling Sweep] --poweroff requested -> powering off VM in 30s..."
    sleep 30
    sudo poweroff || true
  fi
  exit "$rc"
}
trap cleanup EXIT

echo "============================================================"
echo "TagAlign vs vg v1.79.0 vs minimap2 v2.31 — 3-Point Haplotype Scaling Sweep"
echo "Host: $(hostname) | CPUs: $THREADS | RAM: $(free -h | awk '/Mem:/{print $2}')"
echo "Started: $(date -u)"
echo "============================================================"

# ------------------------------------------------------------------------------
# 1. Verify / install toolchain (TagAlign, vg v1.79.0, minimap2 v2.31, KMC 3.2.4)
# ------------------------------------------------------------------------------
if ! command -v samtools >/dev/null 2>&1 || ! command -v time >/dev/null 2>&1 || ! command -v bgzip >/dev/null 2>&1 || ! command -v bzip2 >/dev/null 2>&1; then
  sudo apt-get update -qq
  sudo apt-get install -y -qq samtools tabix curl time python3 bzip2
fi

if [[ -z "$TAGALIGN_BIN" && -n "$GCS_TAGALIGN" ]]; then
  TAGALIGN_BIN="$WORK_DIR/bin/tagalign"
  gcloud storage cp "$GCS_TAGALIGN" "$TAGALIGN_BIN"
  chmod +x "$TAGALIGN_BIN"
fi
if [[ -z "$TAGALIGN_BIN" ]]; then
  if [[ -x "$REPO_DIR/target/release/tagalign" ]]; then
    TAGALIGN_BIN="$REPO_DIR/target/release/tagalign"
  elif [[ -x "$HOME/tagalign/target/release/tagalign" ]]; then
    TAGALIGN_BIN="$HOME/tagalign/target/release/tagalign"
  else
    echo "ERROR: Could not find tagalign binary. Pass --tagalign-bin or --gcs-tagalign" >&2
    exit 1
  fi
fi

VG="$WORK_DIR/bin/vg_179"
if [[ ! -x "$VG" ]]; then
  curl -sfL --retry 5 "https://github.com/vgteam/vg/releases/download/v1.79.0/vg" -o "$VG"
  chmod +x "$VG"
fi
VG_VER="$("$VG" version 2>&1 | head -n 1)"
[[ "$VG_VER" == *"v1.79.0"* ]] || { echo "ERROR: Unexpected vg version: $VG_VER" >&2; exit 1; }

MM2="$WORK_DIR/bin/minimap2"
if [[ ! -x "$MM2" ]]; then
  if command -v minimap2 >/dev/null 2>&1; then
    MM2="$(command -v minimap2)"
  else
    curl -sfL --retry 5 "https://github.com/lh3/minimap2/releases/download/v2.31/minimap2-2.31_x64-linux.tar.bz2" -o /tmp/mm2.tar.bz2
    tar -xjf /tmp/mm2.tar.bz2 -C /tmp
    mv /tmp/minimap2-2.31_x64-linux/minimap2 "$MM2"
    chmod +x "$MM2"
    rm -rf /tmp/mm2.tar.bz2 /tmp/minimap2-2.31_x64-linux
  fi
fi

KMC="$WORK_DIR/bin/kmc"
if [[ ! -x "$KMC" ]]; then
  curl -sfL --retry 5 "https://github.com/refresh-bio/KMC/releases/download/v3.2.4/KMC3.2.4.linux.x64.tar.gz" -o /tmp/kmc.tar.gz
  tar -xzf /tmp/kmc.tar.gz -C /tmp bin/kmc
  mv /tmp/bin/kmc "$KMC"
  chmod +x "$KMC"
  rm -rf /tmp/kmc.tar.gz /tmp/bin
fi

{
  echo "tagalign=$("$TAGALIGN_BIN" --version 2>&1 | head -n 1)"
  echo "vg=$VG_VER"
  echo "minimap2=$("$MM2" --version 2>&1 | head -n 1)"
  echo "threads=$THREADS"
  echo "reps=$REPS"
} | tee "$OUT_DIR/tool_versions.txt"

# ------------------------------------------------------------------------------
# 2. Fetch 3 chr20 graphs (1, 90, ~458 haps) + 30x HG002 chr20 HiFi reads
# ------------------------------------------------------------------------------
echo ">>> [Step 1/4] Preparing chr20 inputs (GRCh38 1-hap, HPRC v1.1 90-hap, HPRC v2.1-eval ~458-hap) & 30x HG002 chr20 HiFi..."

CHR20_FA="$WORK_DIR/gfa/chr20_grch38.fa"
GFA_1="$WORK_DIR/gfa/chr20_h001_grch38.gfa"
GFA_90="$WORK_DIR/gfa/chr20_h090_v11.gfa"
GFA_458="$WORK_DIR/gfa/chr20_h458_v21eval.gfa"

# HPRC v1.1 chr20 (90 paths)
if [[ ! -s "$GFA_90" ]]; then
  curl -fL --retry 5 \
    "https://s3-us-west-2.amazonaws.com/human-pangenomics/pangenomes/freeze/freeze1/minigraph-cactus/hprc-v1.1-mc-grch38/hprc-v1.1-mc-grch38.chroms/chr20.vg" \
    -o "$WORK_DIR/tmp/chr20_v11.vg"
  "$VG" convert -f "$WORK_DIR/tmp/chr20_v11.vg" > "$GFA_90"
  rm -f "$WORK_DIR/tmp/chr20_v11.vg"
fi

# HPRC v2.1-eval chr20 (~458 paths, HG002/HG005/NA19240 excluded)
if [[ ! -s "$GFA_458" ]]; then
  curl -fL --retry 5 \
    "https://s3-us-west-2.amazonaws.com/human-pangenomics/pangenomes/freeze/release2/minigraph-cactus/v2.1/benchmark-graphs/hprc-v2.1-mc-grch38-eval/hprc-v2.1-mc-grch38-eval.chroms/chr20.vg" \
    -o "$WORK_DIR/tmp/chr20_v21eval.vg"
  "$VG" convert -f "$WORK_DIR/tmp/chr20_v21eval.vg" > "$GFA_458"
  rm -f "$WORK_DIR/tmp/chr20_v21eval.vg"
fi

# GRCh38 chr20 FASTA + 1-haplotype GFA (chunked into <=1024bp nodes so vg & TagAlign share identical 1-hap input)
if [[ ! -s "$CHR20_FA" || ! -s "$GFA_1" ]]; then
  if [[ -s "$HOME/wgs_work/ref/GRCh38.fa" ]]; then
    samtools faidx "$HOME/wgs_work/ref/GRCh38.fa" chr20 > "$CHR20_FA"
  else
    curl -sfL --retry 5 "https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/references/GRCh38/GRCh38_GIABv3_no_alt_analysis_set_maskedGRC_decoys_MAP2K3_KMT2C_KCNJ18.fasta.gz" \
      | gzip -dc > "$WORK_DIR/tmp/GRCh38.fa"
    samtools faidx "$WORK_DIR/tmp/GRCh38.fa" chr20 > "$CHR20_FA"
    rm -f "$WORK_DIR/tmp/GRCh38.fa" "$WORK_DIR/tmp/GRCh38.fa.fai"
  fi
  samtools faidx "$CHR20_FA"
  python3 - "$CHR20_FA" "$GFA_1" <<'PY'
import sys
fa, gfa = sys.argv[1], sys.argv[2]
seq = "".join(line.strip() for line in open(fa) if not line.startswith(">")).upper()
chunk = 1024
with open(gfa, "w") as out:
    out.write("H\tVN:Z:1.1\n")
    nid = 1
    walk = []
    for i in range(0, len(seq), chunk):
        out.write(f"S\t{nid}\t{seq[i:i+chunk]}\n")
        walk.append(f">{nid}")
        if nid > 1:
            out.write(f"L\t{nid-1}\t+\t{nid}\t+\t0M\n")
        nid += 1
    out.write(f"W\tGRCh38\t0\tchr20\t0\t{len(seq)}\t{''.join(walk)}\n")
print(f"Wrote 1-hap GRCh38 chr20 GFA: {len(seq):,} bp across {nid-1:,} nodes")
PY
fi

# Deterministic 30x HG002 chr20 HiFi reads (via remote indexed BAM range query -> ~20s!)
FQ="$WORK_DIR/reads/hg002_chr20_hifi_30x.fastq.gz"
if [[ ! -s "$FQ" ]]; then
  echo ">>> Streaming deterministic 30x HG002 chr20 HiFi reads (-F 2308 -s 42.60)..."
  samtools view -@ 8 -F 2308 -s 42.60 -u \
    "https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/data/AshkenazimTrio/HG002_NA24385_son/PacBio_CCS_15kb_20kb_chemistry2/GRCh38/HG002.SequelII.merged_15kb_20kb.pbmm2.GRCh38.haplotag.10x.bam" \
    chr20 \
    | samtools fastq -@ 8 - \
    | bgzip -@ 8 -l 1 > "${FQ}.tmp"
  mv "${FQ}.tmp" "$FQ"
  rm -f HG002.SequelII.merged_15kb_20kb.pbmm2.GRCh38.haplotag.10x.bam.bai
fi
ls -lh "$FQ"

# Record exact haplotype counts in each GFA
python3 - "$GFA_1" "$GFA_90" "$GFA_458" "$OUT_DIR/graph_stats.json" <<'PY'
import json, sys
stats = {}
for label, path in [("h1_grch38", sys.argv[1]), ("h90_v11", sys.argv[2]), ("h458_v21eval", sys.argv[3])]:
    nodes = edges = walks = 0
    haps = set()
    hg002 = False
    with open(path) as fh:
        for line in fh:
            t = line[0]
            if t == "S":
                nodes += 1
            elif t == "L":
                edges += 1
            elif t == "W":
                walks += 1
                p = line.split("\t", 4)
                haps.add((p[1], p[2]))
                if p[1] == "HG002":
                    hg002 = True
            elif t == "P":
                walks += 1
                name = line.split("\t", 2)[1]
                parts = name.split("#")
                haps.add((parts[0], parts[1] if len(parts) > 1 else "0"))
                if parts[0] == "HG002":
                    hg002 = True
    stats[label] = {"nodes": nodes, "edges": edges, "walks": walks, "unique_haplotypes": len(haps), "contains_HG002": hg002}
    print(f"[graph_stats] {label}: {stats[label]}")
    assert not hg002, f"LEAKAGE DETECTED: HG002 found in {path}!"
json.dump(stats, open(sys.argv[4], "w"), indent=2)
PY

# ------------------------------------------------------------------------------
# 3. Reference / Index Build Timing (From Scratch, Separate From Alignment)
# ------------------------------------------------------------------------------
echo ">>> [Step 2/4] Timing FROM-SCRATCH index builds across 1, 90, ~458 haplotypes..."

# 3a. minimap2 (H = 1)
MMI="$WORK_DIR/idx/chr20_mm2_hifi.mmi"
/usr/bin/time -v "$MM2" -x map-hifi -t "$THREADS" -d "$MMI" "$CHR20_FA" \
  2> "$OUT_DIR/build_minimap2_h1.time.log"
stat -c '%s %n' "$MMI" > "$OUT_DIR/size_minimap2_h1.txt"

# 3b. TagAlign (H = 1, 90, ~458)
for pair in "h1:$GFA_1" "h90:$GFA_90" "h458:$GFA_458"; do
  lbl="${pair%%:*}"; gfa="${pair#*:}"
  tidx="$WORK_DIR/idx/chr20_tagalign_${lbl}.tidx"
  echo ">>> [Build] TagAlign $lbl..."
  /usr/bin/time -v "$TAGALIGN_BIN" index \
    --gfa "$gfa" --out "$tidx" --tag-rate 16 --ref-prefix GRCh38 \
    > "$OUT_DIR/build_tagalign_${lbl}.stdout.log" \
    2> "$OUT_DIR/build_tagalign_${lbl}.time.log"
  stat -c '%s %n' "$tidx" > "$OUT_DIR/size_tagalign_${lbl}.txt"
done

# 3c. vg v1.79.0 direct lr-giraffe build from GFA (H = 1, 90, ~458)
for pair in "h1:$GFA_1" "h90:$GFA_90" "h458:$GFA_458"; do
  lbl="${pair%%:*}"; gfa="${pair#*:}"
  pfx="$WORK_DIR/idx/chr20_vg_direct_${lbl}"
  rm -rf "$WORK_DIR/tmp/vg_direct_${lbl}" && mkdir -p "$WORK_DIR/tmp/vg_direct_${lbl}"
  echo ">>> [Build] vg v1.79.0 autoindex --workflow lr-giraffe (direct) $lbl..."
  if /usr/bin/time -v "$VG" autoindex \
    --workflow lr-giraffe \
    --threads "$THREADS" \
    --tmp-dir "$WORK_DIR/tmp/vg_direct_${lbl}" \
    --prefix "$pfx" \
    --gfa "$gfa" \
    2> "$OUT_DIR/build_vg_direct_${lbl}.time.log"; then
    stat -c '%s %n' "${pfx}"* > "$OUT_DIR/size_vg_direct_${lbl}.txt"
  else
    echo "WARNING: vg direct lr-giraffe build failed on $lbl (logged)"
  fi
  rm -rf "$WORK_DIR/tmp/vg_direct_${lbl}"
done

# 3d. vg v1.79.0 haplotype-sampled build (H = 90, ~458): sampling index + KMC + vg haplotypes --preset hifi + lr-giraffe
mkdir -p "$WORK_DIR/tmp/kmc_chr20"
/usr/bin/time -v "$KMC" -k29 -m64 -okff -t"$THREADS" -hp -fq "$FQ" "$WORK_DIR/idx/hg002_chr20_k29" "$WORK_DIR/tmp/kmc_chr20" \
  2> "$OUT_DIR/build_vg_kmc_chr20.time.log"
rm -rf "$WORK_DIR/tmp/kmc_chr20"

for pair in "h90:$GFA_90" "h458:$GFA_458"; do
  lbl="${pair%%:*}"; gfa="${pair#*:}"
  spfx="$WORK_DIR/idx/chr20_vg_sampbase_${lbl}"
  pfx="$WORK_DIR/idx/chr20_vg_sampled_${lbl}"
  rm -rf "$WORK_DIR/tmp/vg_samp_${lbl}" && mkdir -p "$WORK_DIR/tmp/vg_samp_${lbl}"
  echo ">>> [Build] vg v1.79.0 haplotype-sampled pipeline $lbl..."
  if /usr/bin/time -v "$VG" autoindex \
    --workflow sampling \
    --threads "$THREADS" \
    --tmp-dir "$WORK_DIR/tmp/vg_samp_${lbl}" \
    --prefix "$spfx" \
    --gfa "$gfa" \
    2> "$OUT_DIR/build_vg_sampling_idx_${lbl}.time.log"; then
    SAMP_BASE_GBZ="$(ls "${spfx}"*.gbz 2>/dev/null | head -n 1 || true)"
    SAMP_BASE_HAPL="$(ls "${spfx}"*.hapl 2>/dev/null | head -n 1 || true)"
    if [[ -n "$SAMP_BASE_GBZ" && -n "$SAMP_BASE_HAPL" ]]; then
      /usr/bin/time -v "$VG" haplotypes -v 2 -t "$THREADS" \
        --preset hifi --set-reference GRCh38 \
        -i "$SAMP_BASE_HAPL" -k "$WORK_DIR/idx/hg002_chr20_k29.kff" \
        -g "${pfx}.gbz" "$SAMP_BASE_GBZ" \
        2> "$OUT_DIR/build_vg_hap_sample_${lbl}.time.log"
      /usr/bin/time -v "$VG" autoindex \
        --workflow lr-giraffe \
        --threads "$THREADS" \
        --tmp-dir "$WORK_DIR/tmp/vg_samp_${lbl}" \
        --prefix "$pfx" \
        --gbz "${pfx}.gbz" \
        2> "$OUT_DIR/build_vg_sampled_lr_${lbl}.time.log"
      stat -c '%s %n' "${pfx}"* "$SAMP_BASE_HAPL" > "$OUT_DIR/size_vg_sampled_${lbl}.txt"
    else
      echo "WARNING: vg sampling outputs missing for $lbl (gbz=$SAMP_BASE_GBZ hapl=$SAMP_BASE_HAPL)"
    fi
  else
    echo "WARNING: vg autoindex --workflow sampling failed on $lbl (logged)"
  fi
  rm -rf "$WORK_DIR/tmp/vg_samp_${lbl}"
done

# ------------------------------------------------------------------------------
# 4. 3-Replicate Warm-Cache Alignment Timing Across All Points
# ------------------------------------------------------------------------------
echo ">>> [Step 3/4] Running $REPS warm-cache alignment replicates per condition (32 vCPUs)..."

# Pre-warm reads
cat "$FQ" > /dev/null

# 4a. minimap2 (H = 1)
cat "$MMI" > /dev/null
for rep in $(seq 1 "$REPS"); do
  /usr/bin/time -v "$MM2" -ax map-hifi --secondary=no --MD -Y -t "$THREADS" "$MMI" "$FQ" > /dev/null \
    2> "$OUT_DIR/align_minimap2_h1_rep${rep}.time.log"
done

# 4b. TagAlign (H = 1, 90, ~458)
for lbl in h1 h90 h458; do
  tidx="$WORK_DIR/idx/chr20_tagalign_${lbl}.tidx"
  cat "$tidx" > /dev/null
  for rep in $(seq 1 "$REPS"); do
    echo ">>> [Align] TagAlign $lbl rep $rep/$REPS..."
    /usr/bin/time -v "$TAGALIGN_BIN" align \
      --index "$tidx" --reads "$FQ" -x hifi --format sam --MD -t "$THREADS" > /dev/null \
      2> "$OUT_DIR/align_tagalign_${lbl}_rep${rep}.time.log"
  done
done

# 4c. vg giraffe v1.79.0 (direct & sampled)
run_vg_align_reps() {
  local mode="$1"
  local lbl="$2"
  local pfx="$3"
  local gbz
  gbz="$(ls "${pfx}"*.gbz 2>/dev/null | head -n 1 || true)"
  local dist
  dist="$(ls "${pfx}"*.dist 2>/dev/null | head -n 1 || true)"
  local minf
  minf="$(ls "${pfx}"*.min 2>/dev/null | head -n 1 || true)"
  local zipf
  zipf="$(ls "${pfx}"*.zipcodes 2>/dev/null | head -n 1 || true)"
  [[ -n "$gbz" && -n "$dist" && -n "$minf" && -n "$zipf" ]] || return 0

  local rpaths="$WORK_DIR/tmp/refpaths_${mode}_${lbl}.txt"
  "$VG" paths -x "$gbz" -L -Q GRCh38 > "$rpaths" || true
  [[ -s "$rpaths" ]] || "$VG" paths -x "$gbz" -L | grep -E 'chr20' > "$rpaths"
  cat "$gbz" "$dist" "$minf" "$zipf" > /dev/null
  for rep in $(seq 1 "$REPS"); do
    echo ">>> [Align] vg v1.79.0 ($mode) $lbl rep $rep/$REPS..."
    if ! /usr/bin/time -v "$VG" giraffe \
      -Z "$gbz" -d "$dist" -m "$minf" -z "$zipf" \
      --ref-paths "$rpaths" --sample HG002 \
      -b hifi -f "$FQ" -o sam -t "$THREADS" > /dev/null \
      2> "$OUT_DIR/align_vg_${mode}_${lbl}_rep${rep}.time.log"; then
      echo "WARNING: vg v1.79.0 ($mode) $lbl rep $rep failed (see log)"
      break
    fi
  done
}

for lbl in h1 h90 h458; do
  run_vg_align_reps direct "$lbl" "$WORK_DIR/idx/chr20_vg_direct_${lbl}"
done
for lbl in h90 h458; do
  run_vg_align_reps sampled "$lbl" "$WORK_DIR/idx/chr20_vg_sampled_${lbl}"
done

# ------------------------------------------------------------------------------
# 5. Parse All Logs -> Summary JSON & Markdown Table
# ------------------------------------------------------------------------------
echo ">>> [Step 4/4] Summarizing scaling sweep results..."
python3 - "$OUT_DIR" "$REPS" <<'PY'
import glob, json, os, re, statistics, sys

out_dir, reps = sys.argv[1], int(sys.argv[2])

def parse_time_log(path):
    if not os.path.exists(path):
        return None
    txt = open(path).read()
    def mfloat(pat):
        m = re.search(pat, txt)
        return float(m.group(1)) if m else None
    wall = None
    m = re.search(r"Elapsed \(wall clock\) time.*?:\s*(?:(\d+):)?(\d+):(\d+(?:\.\d+)?)", txt)
    if m:
        h = int(m.group(1) or 0)
        wall = h * 3600 + int(m.group(2)) * 60 + float(m.group(3))
    user = mfloat(r"User time \(seconds\):\s*([\d.]+)")
    sys_s = mfloat(r"System time \(seconds\):\s*([\d.]+)")
    rss_kb = mfloat(r"Maximum resident set size \(kbytes\):\s*(\d+)")
    rec = {
        "wall_s": round(wall, 2) if wall is not None else None,
        "cpu_s": round((user or 0) + (sys_s or 0), 2) if user is not None else None,
        "peak_rss_gib": round(rss_kb / (1024 * 1024), 3) if rss_kb is not None else None,
    }
    ms = re.search(r"stage (?:CPU|sum):.*?seed=([\d.]+)s\s+chain=([\d.]+)s\s+extend=([\d.]+)s", txt)
    if ms:
        rec["seed_cpu_s"] = float(ms.group(1))
        rec["chain_cpu_s"] = float(ms.group(2))
        rec["extend_cpu_s"] = float(ms.group(3))
    mm = re.search(r"Mapped\s+(\d+)/(\d+)\s+reads\s+\(([\d.]+)\s+Mbp", txt)
    if mm:
        rec["mapped_reads"] = int(mm.group(1))
        rec["total_reads"] = int(mm.group(2))
        rec["total_mbp"] = float(mm.group(3))
    return rec

def size_gib(path):
    if not os.path.exists(path):
        return None
    total = sum(int(line.split()[0]) for line in open(path) if line.strip())
    return round(total / (1024 ** 3), 3)

summary = {"graph_stats": json.load(open(os.path.join(out_dir, "graph_stats.json"))), "builds": {}, "alignments": {}}

for f in sorted(glob.glob(os.path.join(out_dir, "build_*.time.log"))):
    key = os.path.basename(f)[len("build_"):-len(".time.log")]
    summary["builds"][key] = parse_time_log(f)
for f in sorted(glob.glob(os.path.join(out_dir, "size_*.txt"))):
    key = os.path.basename(f)[len("size_"):-len(".txt")]
    summary.setdefault("index_size_gib", {})[key] = size_gib(f)

conds = [
    ("minimap2", "h1"),
    ("tagalign", "h1"), ("tagalign", "h90"), ("tagalign", "h458"),
    ("vg_direct", "h1"), ("vg_direct", "h90"), ("vg_direct", "h458"),
    ("vg_sampled", "h90"), ("vg_sampled", "h458"),
]
lines = [
    "# 3-Point chr20 Haplotype Scaling Sweep (HG002 30x HiFi, 32 vCPUs)",
    "",
    "| Tool / Mode | Haplotypes | Index Size (GiB) | Median Align Wall (s) | Median Align CPU (s) | Peak Align RSS (GiB) | TagAlign Seed / Chain / Extend CPU (s) |",
    "|---|---:|---:|---:|---:|---:|---|",
]
for tool, lbl in conds:
    rep_recs = [parse_time_log(os.path.join(out_dir, f"align_{tool}_{lbl}_rep{r}.time.log")) for r in range(1, reps + 1)]
    rep_recs = [r for r in rep_recs if r and r["wall_s"] is not None]
    if not rep_recs:
        continue
    med_wall = round(statistics.median(r["wall_s"] for r in rep_recs), 2)
    med_cpu = round(statistics.median(r["cpu_s"] for r in rep_recs), 2)
    max_rss = round(max(r["peak_rss_gib"] for r in rep_recs), 3)
    stage_str = "—"
    if "extend_cpu_s" in rep_recs[0]:
        ms = round(statistics.median(r["seed_cpu_s"] for r in rep_recs), 1)
        mc = round(statistics.median(r["chain_cpu_s"] for r in rep_recs), 1)
        me = round(statistics.median(r["extend_cpu_s"] for r in rep_recs), 1)
        stage_str = f"{ms} / {mc} / {me}"
    sz = summary.get("index_size_gib", {}).get(f"{tool}_{lbl}", "—")
    summary["alignments"][f"{tool}_{lbl}"] = {
        "median_wall_s": med_wall,
        "median_cpu_s": med_cpu,
        "peak_rss_gib": max_rss,
        "replicates": rep_recs,
    }
    lines.append(f"| `{tool}` | `{lbl}` | {sz} | {med_wall} | {med_cpu} | {max_rss} | {stage_str} |")

json.dump(summary, open(os.path.join(out_dir, "scaling_sweep_summary.json"), "w"), indent=2)
md = "\n".join(lines) + "\n"
open(os.path.join(out_dir, "scaling_sweep_table.md"), "w").write(md)
print(md)
PY
echo ">>> 3-Point Haplotype Scaling Sweep COMPLETE at $(date -u)!"
