#!/usr/bin/env python3
"""
Tier 3 Real GIAB HG002 PacBio Sequel II HiFi Benchmark Evaluator (chr20:15M-27M, 29.1x):
  1. Primary alignment metrics & pairwise concordance (tagalign vs vg giraffe vs minimap2)
  2. Identical bcftools mpileup (-X pacbio-ccs) + call diploid SNP & Indel calling
  3. Exact bcftools norm + bcftools isec Precision / Recall / F1 against NIST GIAB v4.2.1 truth
"""

import argparse
import json
import os
import re
import subprocess
import sys
from pathlib import Path

CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=X])")


def run_cmd(cmd, shell=False):
    res = subprocess.run(cmd, shell=shell, text=True, capture_output=True)
    if res.returncode != 0:
        raise RuntimeError(f"Command failed ({res.returncode}): {cmd}\nSTDERR:\n{res.stderr}")
    return res.stdout


def load_bam_primary(bam_path: Path):
    """Stream primary alignments from BAM via samtools view -F 0x900."""
    p = subprocess.Popen(
        ["samtools", "view", "-F", "0x900", str(bam_path)],
        stdout=subprocess.PIPE,
        text=True,
    )
    reads = {}
    tot = mapped = mq20 = mq60 = 0
    tot_bases = clipped_bases = aln_bases = nm_sum = 0
    for line in p.stdout:
        c = line.rstrip("\n").split("\t")
        rn = c[0]
        flag = int(c[1])
        tot += 1
        qlen = len(c[9])
        tot_bases += qlen
        if flag & 4:
            continue
        mapped += 1
        strand = "-" if (flag & 16) else "+"
        pos = int(c[3]) - 1
        mq = int(c[4])
        if mq >= 20:
            mq20 += 1
        if mq == 60:
            mq60 += 1
        clip = 0
        rlen = 0
        qaln = 0
        for n_s, op in CIGAR_RE.findall(c[5]):
            n = int(n_s)
            if op in ("S", "H"):
                clip += n
            elif op in ("M", "=", "X"):
                rlen += n
                qaln += n
            elif op == "I":
                qaln += n
            elif op in ("D", "N"):
                rlen += n
        clipped_bases += clip
        aln_bases += qaln
        nm = None
        for tag in c[11:]:
            if tag.startswith("NM:i:"):
                nm = int(tag[5:])
                break
        if nm is not None:
            nm_sum += nm
        reads[rn] = (strand, pos, pos + rlen, mq)
    p.wait()
    stats = {
        "total_reads": tot,
        "mapped_reads": mapped,
        "mapped_pct": round(100.0 * mapped / max(1, tot), 3),
        "mapq20_pct": round(100.0 * mq20 / max(1, tot), 3),
        "mapq60_pct": round(100.0 * mq60 / max(1, tot), 3),
        "clipped_pct": round(100.0 * clipped_bases / max(1, tot_bases), 3),
        "mean_divergence_pct": round(100.0 * nm_sum / max(1, aln_bases), 3),
    }
    return reads, stats


def concordance(a, b):
    both = set(a.keys()) & set(b.keys())
    agree_250 = agree_ov50 = both_mq20 = agree_mq20 = 0
    for rn in both:
        sa, pa0, pa1, mqa = a[rn]
        sb, pb0, pb1, mqb = b[rn]
        same_s = sa == sb
        ok250 = same_s and abs(pa0 - pb0) <= 250 and abs(pa1 - pb1) <= 250
        ov = max(0, min(pa1, pb1) - max(pa0, pb0))
        ok50 = same_s and ov >= 0.5 * max(1, min(pa1 - pa0, pb1 - pb0))
        if ok250:
            agree_250 += 1
        if ok50:
            agree_ov50 += 1
        if mqa >= 20 and mqb >= 20:
            both_mq20 += 1
            if ok50:
                agree_mq20 += 1
    return {
        "shared_mapped": len(both),
        "agree_250bp_pct": round(100.0 * agree_250 / max(1, len(both)), 3),
        "agree_ov50_pct": round(100.0 * agree_ov50 / max(1, len(both)), 3),
        "both_mq20": both_mq20,
        "agree_mq20_pct": round(100.0 * agree_mq20 / max(1, both_mq20), 3),
    }


def call_and_eval_variants(name: str, bam: Path, ref_fa: Path, truth_norm_vcf: Path, bed: Path, out_dir: Path):
    norm_vcf = out_dir / f"{name}.norm.vcf.gz"
    need_call = (not norm_vcf.exists()) or (bam.stat().st_mtime > norm_vcf.stat().st_mtime)
    if need_call:
        # Identical PacBio CCS/HiFi bcftools diploid variant calling pipeline across all aligners!
        cmd = (
            f"bcftools mpileup -X pacbio-ccs --threads 2 -Ou -f {ref_fa} -R {bed} "
            f"-q 10 -Q 10 -a FORMAT/AD,FORMAT/DP {bam} | "
            f"bcftools call --threads 2 -mv -Ou | "
            f"bcftools filter -i 'QUAL>=20' -Ou | "
            f"bcftools norm -f {ref_fa} -m -any -Oz -o {norm_vcf} && "
            f"tabix -f -p vcf {norm_vcf}"
        )
        run_cmd(cmd, shell=True)
    else:
        print(f"[eval] Reusing up-to-date {norm_vcf} (re-filtering strictly against {bed})", flush=True)

    results = {}
    for vtype in ("snps", "indels"):
        t_sub = out_dir / f"truth.{vtype}.vcf.gz"
        c_sub = out_dir / f"{name}.{vtype}.vcf.gz"
        if (not t_sub.exists()) or (bed.stat().st_mtime > t_sub.stat().st_mtime) or (truth_norm_vcf.stat().st_mtime > t_sub.stat().st_mtime):
            run_cmd(
                f"bcftools view -v {vtype} -R {bed} -Oz -o {t_sub} {truth_norm_vcf} && tabix -f -p vcf {t_sub}",
                shell=True,
            )
        run_cmd(
            f"bcftools view -v {vtype} -R {bed} -Oz -o {c_sub} {norm_vcf} && tabix -f -p vcf {c_sub}",
            shell=True,
        )
        isec_dir = out_dir / f"isec_{name}_{vtype}"
        run_cmd(f"rm -rf {isec_dir} && bcftools isec -p {isec_dir} {t_sub} {c_sub}", shell=True)

        def count_vcf(p):
            n = 0
            with open(p) as f:
                for line in f:
                    if line and line[0] != "#":
                        n += 1
            return n

        fn = count_vcf(isec_dir / "0000.vcf")
        fp = count_vcf(isec_dir / "0001.vcf")
        tp = count_vcf(isec_dir / "0002.vcf")
        prec = tp / max(1, tp + fp)
        rec = tp / max(1, tp + fn)
        f1 = 2 * prec * rec / max(1e-12, prec + rec)
        results[vtype] = {
            "TP": tp,
            "FP": fp,
            "FN": fn,
            "precision_pct": round(100.0 * prec, 3),
            "recall_pct": round(100.0 * rec, 3),
            "f1_pct": round(100.0 * f1, 3),
        }
    return results


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--work", required=True)
    ap.add_argument("--ref", required=True)
    ap.add_argument("--truth-vcf", required=True)
    ap.add_argument("--bed", required=True)
    args = ap.parse_args()

    work = Path(args.work)
    ref_fa = Path(args.ref)
    truth_vcf = Path(args.truth_vcf)
    bed = Path(args.bed)

    # Normalize GIAB v4.2.1 truth VCF whenever missing or BED updated
    truth_norm = work / "giab_truth.norm.vcf.gz"
    if (not truth_norm.exists()) or (bed.stat().st_mtime > truth_norm.stat().st_mtime):
        run_cmd(
            f"bcftools norm -f {ref_fa} -m -any -R {bed} -Oz -o {truth_norm} {truth_vcf} && tabix -f -p vcf {truth_norm}",
            shell=True,
        )

    bams = {
        "tagalign": work / "tagalign.bam",
        "minimap2": work / "minimap2.bam",
        "vg_giraffe": work / "vg_giraffe.bam",
    }

    report = {"alignment_stats": {}, "concordance": {}, "giab_v4_2_1_variants": {}}
    loaded = {}
    for name, bp in bams.items():
        if not bp.exists():
            continue
        print(f"[eval] Loading primary alignments from {bp}...", flush=True)
        reads, stats = load_bam_primary(bp)
        loaded[name] = reads
        report["alignment_stats"][name] = stats

    if "tagalign" in loaded and "vg_giraffe" in loaded:
        report["concordance"]["tagalign_vs_vg_giraffe"] = concordance(loaded["tagalign"], loaded["vg_giraffe"])
    if "tagalign" in loaded and "minimap2" in loaded:
        report["concordance"]["tagalign_vs_minimap2"] = concordance(loaded["tagalign"], loaded["minimap2"])
    if "vg_giraffe" in loaded and "minimap2" in loaded:
        report["concordance"]["vg_giraffe_vs_minimap2"] = concordance(loaded["vg_giraffe"], loaded["minimap2"])

    for name, bp in bams.items():
        if not bp.exists():
            continue
        print(f"[eval] Calling & scoring diploid variants against GIAB v4.2.1 for {name}...", flush=True)
        report["giab_v4_2_1_variants"][name] = call_and_eval_variants(
            name, bp, ref_fa, truth_norm, bed, work
        )

    out_json = work / "giab_eval_report.json"
    out_json.write_text(json.dumps(report, indent=2))
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
