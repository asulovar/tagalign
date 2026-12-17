#!/usr/bin/env python3
"""
Automated head-to-head benchmark runner for tagalign vs vg Giraffe (-b hifi) vs minimap2 (-x map-hifi).

Measures:
  - Index build time, peak RSS, and total index disk size
  - Mapping wall time, CPU time, throughput (Mbp/s and Mbp/s/thread), peak RSS
  - Placement accuracy (50bp, 250bp, >=50% overlap), MAPQ=60 FP rate, clipped/unmapped bases
"""

import argparse
import json
import os
import re
import subprocess
import time
from pathlib import Path

from eval_alignments import evaluate, load_paf_primary, load_sam_primary, load_truth


def run_timed(cmd: list[str], stdout_path: Path | None = None) -> dict:
    """Run command under /usr/bin/time -v to capture exact wall time, CPU time, and peak RSS."""
    full_cmd = ["/usr/bin/time", "-v"] + cmd
    t0 = time.perf_counter()
    if stdout_path is not None:
        with open(stdout_path, "wb") as out_fh:
            proc = subprocess.run(full_cmd, stdout=out_fh, stderr=subprocess.PIPE, check=False)
    else:
        proc = subprocess.run(full_cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, check=False)
    wall = time.perf_counter() - t0
    stderr = proc.stderr.decode("utf-8", errors="replace")
    if proc.returncode != 0:
        raise RuntimeError(f"Command failed (rc={proc.returncode}): {' '.join(cmd)}\n{stderr[-2000:]}")

    def extract_float(pattern):
        m = re.search(pattern, stderr)
        return float(m.group(1)) if m else 0.0

    user_s = extract_float(r"User time \(seconds\):\s*([0-9.]+)")
    sys_s = extract_float(r"System time \(seconds\):\s*([0-9.]+)")
    max_rss_kb = extract_float(r"Maximum resident set size \(kbytes\):\s*([0-9.]+)")

    return {
        "wall_s": round(wall, 3),
        "cpu_s": round(user_s + sys_s, 3),
        "max_rss_mb": round(max_rss_kb / 1024.0, 2),
    }


def total_bytes(paths: list[Path]) -> int:
    return sum(p.stat().st_size for p in paths if p.exists())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-dir", required=True, type=Path)
    ap.add_argument("--results-dir", required=True, type=Path)
    ap.add_argument("--threads", type=int, default=2)
    ap.add_argument("--vg-bin", type=Path, default=Path("bin/vg"))
    ap.add_argument("--tagalign-bin", type=Path, default=Path("target/release/tagalign"))
    ap.add_argument("--run-tagalign", action="store_true")
    args = ap.parse_args()

    args.results_dir.mkdir(parents=True, exist_ok=True)
    work_dir = args.results_dir / "work"
    work_dir.mkdir(parents=True, exist_ok=True)

    gbz = args.data_dir / "mhc_loo.gbz"
    gfa = args.data_dir / "mhc_loo.gfa"
    ref_fa = args.data_dir / "ref_grch38.fa"
    reads_fq = args.data_dir / "hifi_loo.fastq"
    truth_tsv = args.data_dir / "hifi_loo_truth.tsv"

    truth = load_truth(truth_tsv)
    total_mb = sum(t["read_len"] for t in truth.values()) / 1e6
    print(f"Benchmark dataset: {len(truth)} reads, {total_mb:.2f} Mbp total, threads={args.threads}")

    report = {
        "dataset": str(args.data_dir),
        "num_reads": len(truth),
        "total_mbp": round(total_mb, 3),
        "threads": args.threads,
        "tools": {},
    }

    # 1. minimap2 (-x map-hifi) linear baseline
    print("\n[1/2] Benchmarking minimap2 (-x map-hifi, linear GRCh38)...")
    mm2_idx = work_dir / "ref_grch38.mmi"
    mm2_sam = work_dir / "minimap2.sam"
    mm2_idx_stats = run_timed(["minimap2", "-x", "map-hifi", "-t", str(args.threads), "-d", str(mm2_idx), str(ref_fa)])
    mm2_map_stats = run_timed(
        ["minimap2", "-ax", "map-hifi", "-t", str(args.threads), str(mm2_idx), str(reads_fq)],
        stdout_path=mm2_sam,
    )
    mm2_acc = evaluate(truth, load_sam_primary(mm2_sam))
    report["tools"]["minimap2_linear"] = {
        "index": {**mm2_idx_stats, "size_mb": round(total_bytes([mm2_idx]) / 1e6, 2)},
        "map": {
            **mm2_map_stats,
            "mbp_per_s": round(total_mb / max(1e-6, mm2_map_stats["wall_s"]), 2),
            "mbp_per_cpu_s": round(total_mb / max(1e-6, mm2_map_stats["cpu_s"]), 2),
        },
        "accuracy": mm2_acc,
    }

    # 2. vg giraffe (-b hifi) pangenome baseline
    print("[2/2] Benchmarking vg giraffe (-b hifi, pangenome GBZ)...")
    vg_dist = work_dir / "mhc_loo.dist"
    vg_min = work_dir / "mhc_loo.longread.withzip.min"
    vg_zip = work_dir / "mhc_loo.longread.zipcodes"
    vg_sam = work_dir / "vg_giraffe.sam"

    # Build Giraffe long-read indexes cleanly using vg autoindex / vg index + minimizer
    # Or time index build separately from mapping:
    vg_dist_stats = run_timed([str(args.vg_bin), "index", "-t", str(args.threads), "-j", str(vg_dist), str(gbz)])
    vg_min_stats = run_timed([
        str(args.vg_bin), "minimizer", "-t", str(args.threads),
        "-d", str(vg_dist), "-o", str(vg_min), "-z", str(vg_zip),
        "-k", "31", "-w", "50", str(gbz),
    ])
    vg_idx_wall = round(vg_dist_stats["wall_s"] + vg_min_stats["wall_s"], 3)
    vg_idx_cpu = round(vg_dist_stats["cpu_s"] + vg_min_stats["cpu_s"], 3)
    vg_idx_rss = max(vg_dist_stats["max_rss_mb"], vg_min_stats["max_rss_mb"])
    vg_idx_size_mb = round(total_bytes([gbz, vg_dist, vg_min, vg_zip]) / 1e6, 2)

    vg_map_stats = run_timed(
        [
            str(args.vg_bin), "giraffe",
            "-b", "hifi",
            "-t", str(args.threads),
            "-Z", str(gbz),
            "-d", str(vg_dist),
            "-m", str(vg_min),
            "-z", str(vg_zip),
            "-f", str(reads_fq),
            "-o", "sam",
            "--ref-paths", str(args.data_dir / "ref_paths.txt"),
        ],
        stdout_path=vg_sam,
    )
    vg_acc = evaluate(truth, load_sam_primary(vg_sam))
    report["tools"]["vg_giraffe_hifi"] = {
        "index": {
            "wall_s": vg_idx_wall,
            "cpu_s": vg_idx_cpu,
            "max_rss_mb": vg_idx_rss,
            "size_mb": vg_idx_size_mb,
        },
        "map": {
            **vg_map_stats,
            "mbp_per_s": round(total_mb / max(1e-6, vg_map_stats["wall_s"]), 2),
            "mbp_per_cpu_s": round(total_mb / max(1e-6, vg_map_stats["cpu_s"]), 2),
        },
        "accuracy": vg_acc,
    }

    # 3. Optional: tagalign
    if args.run_tagalign and args.tagalign_bin.exists():
        print("[3] Benchmarking tagalign...")
        ta_idx = work_dir / "mhc_loo.tidx"
        ta_paf = work_dir / "tagalign.paf"
        ta_idx_stats = run_timed([str(args.tagalign_bin), "index", "--gfa", str(gfa), "--out", str(ta_idx)])
        ta_map_stats = run_timed(
            [str(args.tagalign_bin), "align", "--index", str(ta_idx), "--reads", str(reads_fq), "-t", str(args.threads)],
            stdout_path=ta_paf,
        )
        ta_acc = evaluate(truth, load_paf_primary(ta_paf))
        report["tools"]["tagalign"] = {
            "index": {**ta_idx_stats, "size_mb": round(total_bytes([ta_idx]) / 1e6, 2)},
            "map": {
                **ta_map_stats,
                "mbp_per_s": round(total_mb / max(1e-6, ta_map_stats["wall_s"]), 2),
                "mbp_per_cpu_s": round(total_mb / max(1e-6, ta_map_stats["cpu_s"]), 2),
            },
            "accuracy": ta_acc,
        }

    out_json = args.results_dir / "benchmark_summary.json"
    with open(out_json, "w") as fh:
        json.dump(report, fh, indent=2)

    # Print formatted table
    print("\n=== BENCHMARK SUMMARY ===")
    header = (
        f"{'Tool':<18} | {'Map(s)':>7} | {'Mbp/s':>6} | {'Mbp/cpu-s':>9} | {'RAM(MB)':>8} | "
        f"{'Idx(MB)':>7} | {'Acc50%':>7} | {'Acc250%':>7} | {'Ov50%':>7} | {'MQ60 FP%':>8} | {'Clip%':>6}"
    )
    print(header)
    print("-" * len(header))
    for name, d in report["tools"].items():
        m, a, ix = d["map"], d["accuracy"], d["index"]
        print(
            f"{name:<18} | {m['wall_s']:>7.2f} | {m['mbp_per_s']:>6.2f} | {m['mbp_per_cpu_s']:>9.2f} | "
            f"{m['max_rss_mb']:>8.1f} | {ix['size_mb']:>7.2f} | {a['acc_50bp_pct']:>7.2f} | "
            f"{a['acc_250bp_pct']:>7.2f} | {a['acc_ov50_pct']:>7.2f} | {a['mapq60_fp_pct']:>8.3f} | "
            f"{a['clipped_bases_pct']:>6.2f}"
        )


if __name__ == "__main__":
    main()
