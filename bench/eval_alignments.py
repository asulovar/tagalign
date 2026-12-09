#!/usr/bin/env python3
"""
Unified alignment evaluator for SAM/BAM/PAF outputs against LOO ground-truth TSV.

Scores any aligner (vg giraffe, minimap2, tagalign) identically on:
  - Mapping rate & clipped-base fraction
  - Placement accuracy (within 50 bp and 250 bp tolerance, or >=50% interval overlap)
  - MAPQ=60 false-positive rate (headline metric from 2025 vg Giraffe paper)
  - MAPQ calibration buckets (0, 1-19, 20-39, 40-59, 60)
"""

import argparse
import json
import re
from pathlib import Path

CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=X])")


def parse_cigar_stats(cigar: str):
    if cigar == "*":
        return 0, 0, 0
    ref_span = 0
    aligned_q = 0
    clipped_q = 0
    for length_s, op in CIGAR_RE.findall(cigar):
        length = int(length_s)
        if op in ("M", "=", "X"):
            ref_span += length
            aligned_q += length
        elif op in ("D", "N"):
            ref_span += length
        elif op == "I":
            aligned_q += length
        elif op in ("S", "H"):
            clipped_q += length
    return ref_span, aligned_q, clipped_q


def load_truth(path: Path):
    truth = {}
    with open(path) as fh:
        header = fh.readline()
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            rid = parts[0]
            truth[rid] = {
                "hap_name": parts[1],
                "hap_start": int(parts[2]),
                "hap_end": int(parts[3]),
                "strand": parts[4],
                "ref_name": parts[5],
                "ref_start": int(parts[6]),
                "ref_end": int(parts[7]),
                "read_len": int(parts[8]),
            }
    return truth


def load_sam_primary(path: Path):
    """Parse primary alignments from SAM."""
    alns = {}
    with open(path) as fh:
        for line in fh:
            if not line or line[0] == "@":
                continue
            parts = line.rstrip("\n").split("\t")
            rid = parts[0]
            flag = int(parts[1])
            # Skip secondary (0x100) and supplementary (0x800)
            if flag & 0x900:
                continue
            if flag & 0x4:
                alns[rid] = None
                continue
            rname = parts[2]
            pos = int(parts[3]) - 1  # 0-based
            mapq = int(parts[4])
            cigar = parts[5]
            strand = "-" if (flag & 0x10) else "+"
            ref_span, aligned_q, clipped_q = parse_cigar_stats(cigar)
            alns[rid] = {
                "ref_name": rname,
                "ref_start": pos,
                "ref_end": pos + ref_span,
                "strand": strand,
                "mapq": mapq,
                "aligned_q": aligned_q,
                "clipped_q": clipped_q,
            }
    return alns


def load_paf_primary(path: Path):
    """Parse primary alignments from PAF (highest mapq / alignment block length per read)."""
    alns = {}
    with open(path) as fh:
        for line in fh:
            if not line or line[0] == "#":
                continue
            parts = line.rstrip("\n").split("\t")
            rid = parts[0]
            qlen = int(parts[1])
            qstart = int(parts[2])
            qend = int(parts[3])
            strand = parts[4]
            tname = parts[5]
            tstart = int(parts[7])
            tend = int(parts[8])
            mapq = int(parts[11])
            is_secondary = any(t == "tp:A:S" for t in parts[12:])
            if is_secondary:
                continue
            aligned_q = qend - qstart
            clipped_q = qlen - aligned_q
            cand = {
                "ref_name": tname,
                "ref_start": tstart,
                "ref_end": tend,
                "strand": strand,
                "mapq": mapq,
                "aligned_q": aligned_q,
                "clipped_q": clipped_q,
            }
            if rid not in alns or cand["aligned_q"] > alns[rid]["aligned_q"]:
                alns[rid] = cand
    return alns


def interval_overlap_frac(a0, a1, b0, b1):
    ov = max(0, min(a1, b1) - max(a0, b0))
    denom = max(1, max(a1 - a0, b1 - b0))
    return ov / denom


def evaluate(truth: dict, alns: dict):
    total_reads = len(truth)
    total_bases = sum(t["read_len"] for t in truth.values())
    mapped = 0
    correct_50 = 0
    correct_250 = 0
    correct_ov50 = 0
    mapq60_total = 0
    mapq60_wrong = 0
    total_clipped = 0
    total_unmapped_bases = 0

    for rid, t in truth.items():
        a = alns.get(rid)
        if a is None:
            total_unmapped_bases += t["read_len"]
            continue
        mapped += 1
        total_clipped += a["clipped_q"]

        # Check strand + interval proximity
        same_strand = (a["strand"] == t["strand"])
        start_diff = abs(a["ref_start"] - t["ref_start"])
        end_diff = abs(a["ref_end"] - t["ref_end"])
        ov = interval_overlap_frac(a["ref_start"], a["ref_end"], t["ref_start"], t["ref_end"])

        is_c50 = same_strand and (start_diff <= 50 or end_diff <= 50) and ov >= 0.8
        is_c250 = same_strand and (start_diff <= 250 or end_diff <= 250) and ov >= 0.5
        is_ov50 = same_strand and ov >= 0.5

        if is_c50:
            correct_50 += 1
        if is_c250:
            correct_250 += 1
        if is_ov50:
            correct_ov50 += 1

        if a["mapq"] >= 60:
            mapq60_total += 1
            if not is_ov50:
                mapq60_wrong += 1

    return {
        "total_reads": total_reads,
        "mapped_reads": mapped,
        "mapped_pct": round(100.0 * mapped / max(1, total_reads), 3),
        "acc_50bp_pct": round(100.0 * correct_50 / max(1, total_reads), 3),
        "acc_250bp_pct": round(100.0 * correct_250 / max(1, total_reads), 3),
        "acc_ov50_pct": round(100.0 * correct_ov50 / max(1, total_reads), 3),
        "mapq60_reads": mapq60_total,
        "mapq60_wrong": mapq60_wrong,
        "mapq60_fp_pct": round(100.0 * mapq60_wrong / max(1, mapq60_total), 4),
        "clipped_bases_pct": round(100.0 * total_clipped / max(1, total_bases), 3),
        "unmapped_bases_pct": round(100.0 * total_unmapped_bases / max(1, total_bases), 3),
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--truth", required=True, type=Path)
    ap.add_argument("--aln", required=True, type=Path)
    ap.add_argument("--fmt", choices=["sam", "paf"], default="sam")
    ap.add_argument("--name", default="aligner")
    args = ap.parse_args()

    truth = load_truth(args.truth)
    alns = load_sam_primary(args.aln) if args.fmt == "sam" else load_paf_primary(args.aln)
    metrics = evaluate(truth, alns)
    metrics["name"] = args.name
    print(json.dumps(metrics, indent=2))


if __name__ == "__main__":
    main()
