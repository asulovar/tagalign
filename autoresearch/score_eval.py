#!/usr/bin/env python3
"""
TagAlign Autoresearch Deterministic Evaluator (autoresearch/score_eval.py)

Scores two fast, real-data local benchmarks ($0 cloud cost):
  A) 3-Chromosome Multi-Shard Routing & Paralog MAPQ (chr20 + chr21 + chr22)
     - Chrom placement accuracy, ±2 kb position accuracy, and high-MAPQ (>=20)
       misplacement rate (direct proxy for cross-chromosome SegDup FPs).
  B) HG002 HiFi chr20:15-27M Stratified Small-Variant + SV Accuracy
     - Stratified against official NIST GIAB v3.5 BEDs (All, Easy, AllTandemRepeats, SegDups)
     - Truvari v5.5.0 SV F1/Prec/Rec/GT + Sniffles2 PASS INS/DEL/DUP/INV/BND counts.

Outputs JSON summary to stdout and appends a row to autoresearch/results.tsv.
"""
import argparse
import bisect
import gzip
import json
import os
import re
import subprocess
import sys
from collections import defaultdict


def open_text(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path, "r")


def load_bed_intervals(path):
    """Load sorted, merged BED intervals per chrom."""
    raw = defaultdict(list)
    with open_text(path) as fh:
        for line in fh:
            if not line or line[0] == "#" or line.startswith("track") or line.startswith("browser"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 3:
                continue
            raw[p[0]].append((int(p[1]), int(p[2])))
    merged = {}
    for c, ivs in raw.items():
        ivs.sort()
        out = []
        for s, e in ivs:
            if out and s <= out[-1][1]:
                out[-1] = (out[-1][0], max(out[-1][1], e))
            else:
                out.append((s, e))
        starts = [x[0] for x in out]
        merged[c] = (starts, out)
    return merged


def in_bed(bed_map, chrom, pos0):
    entry = bed_map.get(chrom)
    if not entry:
        return False
    starts, ivs = entry
    i = bisect.bisect_right(starts, pos0) - 1
    return i >= 0 and pos0 < ivs[i][1]


def score_3chr_sam(sam_path, truth_tsv):
    truth = {}
    with open(truth_tsv) as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) >= 3:
                truth[p[0]] = (p[1], int(p[2]))

    total = len(truth)
    mapped = 0
    chrom_ok = 0
    pos_ok = 0
    wrong_total = 0
    wrong_mq20 = 0
    wrong_mq60 = 0
    wrong_mq_sum = 0
    seen = set()

    with open(sam_path) as fh:
        for line in fh:
            if not line or line[0] == "@":
                continue
            p = line.split("\t", 6)
            if len(p) < 5:
                continue
            flag = int(p[1])
            if flag & (256 | 2048):  # primary only
                continue
            qname = p[0]
            if qname not in truth or qname in seen:
                continue
            seen.add(qname)
            if flag & 4:
                continue
            mapped += 1
            rname = p[2]
            pos = int(p[3])
            mq = int(p[4])
            tc, tp = truth[qname]
            if rname == tc:
                chrom_ok += 1
                if abs(pos - tp) <= 2000:
                    pos_ok += 1
                elif abs(pos - tp) > 5000:
                    wrong_total += 1
                    wrong_mq_sum += mq
                    if mq >= 20:
                        wrong_mq20 += 1
                    if mq >= 60:
                        wrong_mq60 += 1
            else:
                wrong_total += 1
                wrong_mq_sum += mq
                if mq >= 20:
                    wrong_mq20 += 1
                if mq >= 60:
                    wrong_mq60 += 1

    denom = max(total, 1)
    return {
        "total_reads": total,
        "mapped_pct": round(100.0 * mapped / denom, 4),
        "chrom_acc_pct": round(100.0 * chrom_ok / denom, 4),
        "pos_acc_pct": round(100.0 * pos_ok / denom, 4),
        "wrong_total": wrong_total,
        "wrong_mq20": wrong_mq20,
        "wrong_mq60": wrong_mq60,
        "wrong_mq20_pct": round(100.0 * wrong_mq20 / denom, 4),
        "mean_mapq_wrong": round(wrong_mq_sum / max(wrong_total, 1), 2),
    }


def load_vcf_variants(vcf_path, conf_bed, region_chrom="chr20", rstart=15000000, rend=27000000):
    """Load normalized biallelic/decomposed variants inside benchmark confident BED."""
    snps = set()
    indels = set()
    with open_text(vcf_path) as fh:
        for line in fh:
            if not line or line[0] == "#":
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 10:
                continue
            chrom = p[0]
            if chrom != region_chrom:
                continue
            pos = int(p[1])
            if pos < rstart or pos > rend:
                continue
            if not in_bed(conf_bed, chrom, pos - 1):
                continue
            flt = p[6]
            if flt not in (".", "PASS"):
                continue
            ref = p[3].upper()
            alts = p[4].upper().split(",")
            gt = p[9].split(":")[0]
            if gt in ("0/0", "0|0", "./.", ".|.", "."):
                continue
            # Check which ALT alleles are actually called in GT
            called_idxs = set()
            for tok in re.split(r"[/|]", gt):
                if tok.isdigit() and int(tok) > 0:
                    called_idxs.add(int(tok) - 1)
            for idx in called_idxs:
                if idx >= len(alts):
                    continue
                alt = alts[idx]
                if alt == "*" or alt == ref:
                    continue
                if len(ref) == 1 and len(alt) == 1:
                    snps.add((chrom, pos, ref, alt))
                else:
                    # Trim common prefix/suffix for canonical comparison
                    r, a, p0 = ref, alt, pos
                    while len(r) > 1 and len(a) > 1 and r[-1] == a[-1]:
                        r, a = r[:-1], a[:-1]
                    while len(r) > 1 and len(a) > 1 and r[0] == a[0]:
                        r, a, p0 = r[1:], a[1:], p0 + 1
                    if abs(len(r) - len(a)) < 50:
                        indels.add((chrom, p0, r, a))
    return snps, indels


def f1_stats(truth_set, query_set, strata_bed=None):
    if strata_bed is not None:
        t = {v for v in truth_set if in_bed(strata_bed, v[0], v[1] - 1)}
        q = {v for v in query_set if in_bed(strata_bed, v[0], v[1] - 1)}
    else:
        t, q = truth_set, query_set
    tp = len(t & q)
    fp = len(q - t)
    fn = len(t - q)
    prec = tp / max(tp + fp, 1)
    rec = tp / max(tp + fn, 1)
    f1 = 2 * prec * rec / max(prec + rec, 1e-12)
    return {
        "tp": tp,
        "fp": fp,
        "fn": fn,
        "prec_pct": round(prec * 100.0, 3),
        "rec_pct": round(rec * 100.0, 3),
        "f1_pct": round(f1 * 100.0, 3),
    }


def count_sv_types(sv_vcf):
    cnt = defaultdict(int)
    total = 0
    with open_text(sv_vcf) as fh:
        for line in fh:
            if not line or line[0] == "#":
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) >= 8 and p[6] in ("PASS", "."):
                total += 1
                m = re.search(r"SVTYPE=([^;\t]+)", p[7])
                if m:
                    cnt[m.group(1)] += 1
    return {
        "total_pass": total,
        "INS": cnt["INS"],
        "DEL": cnt["DEL"],
        "DUP": cnt["DUP"],
        "INV": cnt["INV"],
        "BND": cnt["BND"],
    }


def get_git_sha():
    try:
        return subprocess.check_output(["git", "rev-parse", "--short", "HEAD"], text=True).strip()
    except Exception:
        return "nogit"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tag", required=True)
    ap.add_argument("--hypothesis", default="")
    ap.add_argument("--sam-3chr", required=True)
    ap.add_argument("--truth-3chr", required=True)
    ap.add_argument("--wall-3chr", type=float, required=True)
    ap.add_argument("--mbp-3chr", type=float, required=True)
    ap.add_argument("--query-vcf", required=True)
    ap.add_argument("--truth-vcf", required=True)
    ap.add_argument("--conf-bed", required=True)
    ap.add_argument("--strat-dir", required=True)
    ap.add_argument("--sv-vcf", required=True)
    ap.add_argument("--truvari-json", required=True)
    ap.add_argument("--wall-chr20", type=float, required=True)
    ap.add_argument("--mbp-chr20", type=float, required=True)
    ap.add_argument("--results-tsv", required=True)
    args = ap.parse_args()

    m3 = score_3chr_sam(args.sam_3chr, args.truth_3chr)

    conf_bed = load_bed_intervals(args.conf_bed)
    t_snps, t_indels = load_vcf_variants(args.truth_vcf, conf_bed)
    q_snps, q_indels = load_vcf_variants(args.query_vcf, conf_bed)

    strata_files = {
        "Easy": os.path.join(args.strat_dir, "notindifficult.chr20_15_27M.bed"),
        "AllDifficult": os.path.join(args.strat_dir, "alldifficult.chr20_15_27M.bed"),
        "AllTandemRepeats": os.path.join(args.strat_dir, "alltandem.chr20_15_27M.bed"),
        "LowMapAndSegDups": os.path.join(args.strat_dir, "lowmap_segdups.chr20_15_27M.bed"),
    }
    small = {
        "SNP": {"All": f1_stats(t_snps, q_snps)},
        "INDEL": {"All": f1_stats(t_indels, q_indels)},
    }
    for name, path in strata_files.items():
        if not os.path.exists(path):
            raise FileNotFoundError(
                f"Required stratification BED '{name}' not found at {path}; "
                "refusing to substitute overall F1 for a missing objective."
            )
        b = load_bed_intervals(path)
        small["SNP"][name] = f1_stats(t_snps, q_snps, b)
        small["INDEL"][name] = f1_stats(t_indels, q_indels, b)

    tv = json.load(open(args.truvari_json))
    sv_counts = count_sv_types(args.sv_vcf)
    sv_f1 = round(tv.get("f1", 0.0) * 100.0, 3)
    sv_prec = round(tv.get("precision", 0.0) * 100.0, 3)
    sv_rec = round(tv.get("recall", 0.0) * 100.0, 3)
    sv_gt = round(tv.get("gt_concordance", 0.0) * 100.0, 3)

    mbp_sec = round((args.mbp_3chr + args.mbp_chr20) / max(args.wall_3chr + args.wall_chr20, 0.01), 2)

    # Composite objective (0-100): heavily rewards fixing our 3 real v2.0 gaps
    #   25% paralog MAPQ calibration (100 - 20 * wrong_mq20_pct, clamped >=0)
    #   20% chr20 All SNP F1
    #   20% chr20 AllTandemRepeats Indel F1
    #   15% chr20 All Indel F1
    #   20% chr20 Truvari SV F1
    mq_term = max(0.0, 100.0 - 20.0 * m3["wrong_mq20_pct"])
    if "AllTandemRepeats" not in small["INDEL"]:
        raise KeyError("Missing required objective stratum 'AllTandemRepeats'")
    tr_indel_f1 = small["INDEL"]["AllTandemRepeats"]["f1_pct"]
    composite = round(
        0.25 * mq_term
        + 0.20 * small["SNP"]["All"]["f1_pct"]
        + 0.20 * tr_indel_f1
        + 0.15 * small["INDEL"]["All"]["f1_pct"]
        + 0.20 * sv_f1,
        4,
    )

    # Guardrail check against first baseline row in results.tsv (if present)
    guardrail = "BASELINE"
    delta_score = 0.0
    if os.path.exists(args.results_tsv):
        lines = [l.strip().split("\t") for l in open(args.results_tsv) if l.strip()]
        if len(lines) >= 2:
            hdr = lines[0]
            base = dict(zip(hdr, lines[1]))
            base_score = float(base["composite_score"])
            base_speed = float(base["mbp_per_sec"])
            base_easy_snp = float(base["easy_snp_f1"])
            base_easy_ind = float(base["easy_indel_f1"])
            delta_score = round(composite - base_score, 4)
            ok_speed = mbp_sec >= 0.90 * base_speed
            ok_easy = (
                small["SNP"]["Easy"]["f1_pct"] >= base_easy_snp - 0.05
                and small["INDEL"]["Easy"]["f1_pct"] >= base_easy_ind - 0.05
            )
            if not ok_speed:
                guardrail = "FAIL_SPEED"
            elif not ok_easy:
                guardrail = "FAIL_EASY"
            elif composite > base_score:
                guardrail = "PASS_IMPROVED"
            else:
                guardrail = "PASS_NO_GAIN"

    header = [
        "tag",
        "git_sha",
        "composite_score",
        "delta_vs_base",
        "guardrail",
        "mbp_per_sec",
        "chrom_acc_pct",
        "wrong_mq20",
        "wrong_mq20_pct",
        "all_snp_f1",
        "easy_snp_f1",
        "lowmap_snp_f1",
        "all_indel_f1",
        "easy_indel_f1",
        "tr_indel_f1",
        "sv_f1",
        "sv_prec",
        "sv_rec",
        "sv_gt",
        "sv_dup_inv",
        "hypothesis",
    ]
    write_hdr = not os.path.exists(args.results_tsv) or os.path.getsize(args.results_tsv) == 0
    row = [
        args.tag,
        get_git_sha(),
        f"{composite:.4f}",
        f"{delta_score:+.4f}",
        guardrail,
        f"{mbp_sec:.2f}",
        f"{m3['chrom_acc_pct']:.3f}",
        str(m3["wrong_mq20"]),
        f"{m3['wrong_mq20_pct']:.4f}",
        f"{small['SNP']['All']['f1_pct']:.3f}",
        f"{small['SNP']['Easy']['f1_pct']:.3f}",
        f"{small['SNP'].get('LowMapAndSegDups', {}).get('f1_pct', 0.0):.3f}",
        f"{small['INDEL']['All']['f1_pct']:.3f}",
        f"{small['INDEL']['Easy']['f1_pct']:.3f}",
        f"{tr_indel_f1:.3f}",
        f"{sv_f1:.3f}",
        f"{sv_prec:.3f}",
        f"{sv_rec:.3f}",
        f"{sv_gt:.3f}",
        f"{sv_counts['DUP']}/{sv_counts['INV']}",
        args.hypothesis.replace("\t", " "),
    ]
    with open(args.results_tsv, "a") as fh:
        if write_hdr:
            fh.write("\t".join(header) + "\n")
        fh.write("\t".join(row) + "\n")

    summary = {
        "tag": args.tag,
        "git_sha": get_git_sha(),
        "composite_score": composite,
        "delta_vs_base": delta_score,
        "guardrail": guardrail,
        "speed": {
            "mbp_per_sec": mbp_sec,
            "wall_3chr_s": round(args.wall_3chr, 2),
            "wall_chr20_s": round(args.wall_chr20, 2),
        },
        "bench_3chr": m3,
        "bench_chr20_small": small,
        "bench_chr20_sv": {
            "f1_pct": sv_f1,
            "prec_pct": sv_prec,
            "rec_pct": sv_rec,
            "gt_pct": sv_gt,
            "tp": tv.get("TP-base", 0),
            "fp": tv.get("FP", 0),
            "fn": tv.get("FN", 0),
            "sniffles_counts": sv_counts,
        },
    }
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
