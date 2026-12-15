#!/usr/bin/env bash
# ==============================================================================
# Controlled Fixed-Aligner Experiment (chr20:15-27M):
#   GRCh38-only (1 haplotype) vs. Full HPRC v1.1 (90 haplotypes)
#   using the exact same TagAlign v2.2.0-dev binary & TAGIDX06 format.
#
# Caveat (stated explicitly): single chromosome (chr20:15-27M, inside dev window,
# no cross-chromosome routing competition). First-look control on haplotype
# diversity vs. speed, extension work, and locus resolution.
# ==============================================================================
set -euo pipefail

REPO_DIR="$(cd "$(dirname "$0")/.." && pwd)"
cd "$REPO_DIR"
THREADS="${THREADS:-$(nproc)}"
WORK="$REPO_DIR/autoresearch/work/hap_control"
OUT_DIR="$REPO_DIR/benchmarks/chr20_hap_control"
mkdir -p "$WORK" "$OUT_DIR"

BIN="$REPO_DIR/target/release/tagalign"
GFA="$REPO_DIR/data/tier2_chr20/chr20_full.gfa"
FQ="$REPO_DIR/data/tier3_giab_chr20/hg002_hifi_30x.fastq"
REF_FA="$REPO_DIR/data/tier3_giab_chr20/chr20.fa"
SV_TRUTH_VCF="$REPO_DIR/data/tier3_giab_chr20/sv/giab_sv_chr20_15_27M.vcf.gz"
SV_TRUTH_BED="$REPO_DIR/data/tier3_giab_chr20/sv/giab_sv_chr20_15_27M.bed"

echo "=== Building TAGIDX06 shards: GRCh38-only (1 hap) vs HPRC v1.1 (90 haps) ==="
if [[ ! -s "$WORK/chr20_grch38_only.tidx" ]]; then
  /usr/bin/time -v "$BIN" index \
    --gfa "$GFA" --ref-prefix GRCh38 --max-haps 1 \
    --out "$WORK/chr20_grch38_only.tidx" \
    2> "$OUT_DIR/build_1hap.time.log"
fi
if [[ ! -s "$WORK/chr20_hprc90.tidx" ]]; then
  /usr/bin/time -v "$BIN" index \
    --gfa "$GFA" --ref-prefix GRCh38 \
    --out "$WORK/chr20_hprc90.tidx" \
    2> "$OUT_DIR/build_90hap.time.log"
fi

for arm in grch38_only hprc90; do
  IDX="$WORK/chr20_${arm}.tidx"
  echo "=== Running 3 warm timed alignment replicates for $arm ($THREADS threads) ==="
  cat "$IDX" > /dev/null
  for rep in 1 2 3; do
    /usr/bin/time -v "$BIN" align \
      --index "$IDX" --reads "$FQ" -x hifi --format sam --MD --ref-name chr20 -t "$THREADS" \
      > "$WORK/${arm}.sam" \
      2> "$OUT_DIR/align_${arm}_rep${rep}.time.log"
  done

  echo "=== Auditing SAM ($arm) ==="
  python3 "$REPO_DIR/bench/audit_sam.py" \
    --sam "$WORK/${arm}.sam" --ref "$REF_FA" --require-md \
    2>&1 | tee "$OUT_DIR/audit_${arm}.log"

  echo "=== Sorting BAM + Sniffles2 + Truvari ($arm) ==="
  samtools sort -@ "$THREADS" -o "$WORK/${arm}.bam" "$WORK/${arm}.sam"
  samtools index -@ "$THREADS" "$WORK/${arm}.bam"
  rm -f "$WORK/${arm}.sam"
  samtools flagstat "$WORK/${arm}.bam" > "$OUT_DIR/flagstat_${arm}.txt"

  sniffles --input "$WORK/${arm}.bam" --vcf "$WORK/${arm}.sv.vcf.gz" \
    --reference "$REF_FA" --threads "$THREADS" --allow-overwrite
  rm -rf "$WORK/truvari_${arm}"
  truvari bench \
    -b "$SV_TRUTH_VCF" -c "$WORK/${arm}.sv.vcf.gz" -f "$REF_FA" \
    --includebed "$SV_TRUTH_BED" --passonly \
    -o "$WORK/truvari_${arm}"
  cp "$WORK/truvari_${arm}/summary.json" "$OUT_DIR/truvari_${arm}.json"

  echo "=== Checking chr20:25,544,091 (+8.4 kb bubble) read spans ($arm) ==="
  python3 - "$WORK/${arm}.bam" "$OUT_DIR/bubble_25544091_${arm}.json" <<'PY'
import json, re, subprocess, sys
bam, out_json = sys.argv[1], sys.argv[2]
p = subprocess.run(["samtools", "view", bam, "chr20:25543500-25544500"], capture_output=True, text=True, check=True)
span_ins_q = set()
clip_bp_q = set()
all_q = set()
cig_re = re.compile(r"(\d+)([MIDNSHP=X])")
for ln in p.stdout.splitlines():
    f = ln.split("\t")
    q, flg, pos, cig = f[0], int(f[1]), int(f[3]), f[5]
    if flg & 4:
        continue
    all_q.add(q)
    ops = [(int(n), op) for n, op in cig_re.findall(cig)]
    lclip = ops[0][0] if ops and ops[0][1] in "SH" else 0
    rclip = ops[-1][0] if ops and ops[-1][1] in "SH" else 0
    ref = pos
    max_ins = 0
    for n, op in ops:
        if op == "I" and 25543500 <= ref <= 25544500 and n > max_ins:
            max_ins = n
        if op in "MDN=X":
            ref += n
    if max_ins >= 5000 and lclip < 1000 and rclip < 1000:
        span_ins_q.add(q)
    if (lclip >= 1000 and abs(pos - 25544091) <= 1000) or (rclip >= 1000 and abs(ref - 25544091) <= 1000):
        clip_bp_q.add(q)
res = {
    "distinct_molecules": len(all_q),
    "unclipped_ge5kb_ins_molecules": len(span_ins_q),
    "breakpoint_clipped_ge1kb_molecules": len(clip_bp_q),
}
json.dump(res, open(out_json, "w"), indent=2)
print(json.dumps(res))
PY
done

echo "=== Summarizing GRCh38-only vs 90-hap control ==="
python3 - "$OUT_DIR" "$WORK" <<'PY'
import json, os, re, statistics, sys
out_dir, work = sys.argv[1], sys.argv[2]

def parse_align(path):
    txt = open(path).read()
    m = re.search(
        r"Mapped (\d+)/(\d+) reads \(([0-9.]+) Mbp, (\d+) supp, ext_failed=(\d+)/(\d+), mapq_rev=(\d+)\) in ([0-9.]+)s \(([0-9.]+) Mbp/s wall\) \| stage sum: seed=([0-9.]+)s chain=([0-9.]+)s extend=([0-9.]+)s",
        txt,
    )
    u = re.search(r"User time \(seconds\): ([0-9.]+)", txt)
    rss = re.search(r"Maximum resident set size \(kbytes\): (\d+)", txt)
    return {
        "mapped": int(m.group(1)),
        "total": int(m.group(2)),
        "mbp": float(m.group(3)),
        "supp": int(m.group(4)),
        "ext_failed": int(m.group(5)),
        "ext_attempts": int(m.group(6)),
        "mapq_rev": int(m.group(7)),
        "wall_s": float(m.group(8)),
        "mbps_wall": float(m.group(9)),
        "seed_s": float(m.group(10)),
        "chain_s": float(m.group(11)),
        "extend_s": float(m.group(12)),
        "user_cpu_s": float(u.group(1)) if u else None,
        "peak_rss_gib": round(int(rss.group(1)) / (1024 * 1024), 3) if rss else None,
    }

summary = {}
for arm in ("grch38_only", "hprc90"):
    reps = [parse_align(os.path.join(out_dir, f"align_{arm}_rep{r}.time.log")) for r in (1, 2, 3)]
    tidx_bytes = os.path.getsize(os.path.join(work, f"chr20_{arm}.tidx"))
    tr = json.load(open(os.path.join(out_dir, f"truvari_{arm}.json")))
    bub = json.load(open(os.path.join(out_dir, f"bubble_25544091_{arm}.json")))
    summary[arm] = {
        "tidx_mib": round(tidx_bytes / (1024 * 1024), 2),
        "replicates": reps,
        "median_wall_s": round(statistics.median(r["wall_s"] for r in reps), 3),
        "median_user_cpu_s": round(statistics.median(r["user_cpu_s"] for r in reps), 2),
        "median_seed_s": round(statistics.median(r["seed_s"] for r in reps), 2),
        "median_chain_s": round(statistics.median(r["chain_s"] for r in reps), 2),
        "median_extend_s": round(statistics.median(r["extend_s"] for r in reps), 2),
        "mapped": reps[0]["mapped"],
        "total": reps[0]["total"],
        "supp": reps[0]["supp"],
        "ext_attempts": reps[0]["ext_attempts"],
        "ext_failed": reps[0]["ext_failed"],
        "mapq_rev": reps[0]["mapq_rev"],
        "peak_rss_gib": max(r["peak_rss_gib"] for r in reps),
        "truvari_chr20_sv": {
            "f1": round(tr["f1"] * 100, 2),
            "precision": round(tr["precision"] * 100, 2),
            "recall": round(tr["recall"] * 100, 2),
            "tp_base": tr["TP-base"],
            "fp": tr["FP"],
            "fn": tr["FN"],
            "gt_concordance": round(tr["gt_concordance"] * 100, 2),
        },
        "bubble_25544091": bub,
    }
with open(os.path.join(out_dir, "grch38_vs_90hap_summary.json"), "w") as f:
    json.dump(summary, f, indent=2)
print(json.dumps(summary, indent=2))
PY
