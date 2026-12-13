#!/usr/bin/env python3
"""
Generate supplementary deep-dive publication figures for TagAlign v2.1.2 directly
from the full 24-chromosome + decoy WGS benchmark logs (`wgs_full_benchmarks.tar.gz`).

Outputs (300 DPI PNG + SVG in docs/figures/ and optional artifact directory, plus
a compact reproducible JSON summary at benchmarks/wgs_full_parsed_summary.json):
  - figS1_error_and_indel_spectrum.{png,svg}
      a) GIAB v3.5 Indel F1 across Deletion & Insertion size classes (1-5, 6-15, >=16 bp)
      b) Precision vs Recall diagnostic across all 6 GIAB v3.5 genomic stratifications
  - figS2_ablation_stage_cpu.{png,svg}
      a) Full-WGS stage-CPU breakdown (Route, Seed, Chain, Extend) across 5 releases
      b) Paired speed and accuracy trajectory (v2.0-pre -> v2.0.0 -> v2.1.0 -> v2.1.1 -> v2.1.2)
  - figS3_25shard_wgs_scaling.{png,svg}
      a) Per-chromosome 25-shard disk footprint & peak build RAM (chr1-22, X, Y, chrUn_decoys)
      b) Pangenome Move-TAG run-length compression & linear index scaling across 24 chromosomes
"""

import argparse
import csv
import json
import os
import re
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 8.5,
    "axes.titlesize": 9.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 8.5,
    "xtick.labelsize": 7.8,
    "ytick.labelsize": 7.8,
    "legend.fontsize": 7.6,
    "axes.linewidth": 0.75,
    "axes.edgecolor": "#334155",
    "xtick.color": "#334155",
    "ytick.color": "#334155",
    "text.color": "#0F172A",
    "svg.fonttype": "none",
    "pdf.fonttype": 42,
})

# Unified Nature Methods colorblind-safe palette
C_TA = "#0F766E"        # TagAlign v2.1.2 (deep teal)
C_TA_MID = "#14B8A6"
C_TA_LIGHT = "#99F6E4"
C_MM2 = "#D97706"       # minimap2 v2.31 (warm amber)
C_VG = "#9D174D"        # vg giraffe v1.68 (deep berry)
C_CORAL = "#E11D48"
C_SLATE = "#475569"
C_MUTED = "#94A3B8"
C_GRID = "#E2E8F0"
C_BLUE = "#2563EB"


def clean_ax(ax, grid_axis="x"):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    if grid_axis:
        ax.grid(axis=grid_axis, color=C_GRID, linewidth=0.6, linestyle="-", zorder=0)
    ax.set_axisbelow(True)


def panel_label(ax, letter, title, y=1.05):
    ax.text(
        -0.02, y, letter, transform=ax.transAxes,
        fontsize=11.5, fontweight="bold", color="#0F172A", ha="right", va="bottom",
    )
    ax.text(
        0.015, y, title, transform=ax.transAxes,
        fontsize=9.3, fontweight="bold", color="#0F172A", ha="left", va="bottom",
    )


def save_fig(fig, stem, out_dirs):
    for d in out_dirs:
        os.makedirs(d, exist_ok=True)
        fig.savefig(os.path.join(d, f"{stem}.png"), dpi=300, facecolor="white")
        fig.savefig(os.path.join(d, f"{stem}.svg"), facecolor="white")
    plt.close(fig)
    print(f"Saved {stem}.{{png,svg}}")


def parse_elapsed_sec(s):
    parts = [float(x) for x in s.strip().split(":")]
    if len(parts) == 2:
        return parts[0] * 60.0 + parts[1]
    if len(parts) == 3:
        return parts[0] * 3600.0 + parts[1] * 60.0 + parts[2]
    return float(s)


def parse_all_benchmarks(raw_dir):
    """Parse raw benchmarks_wgs_full directory into a compact structured dict."""
    summary = {
        "indel_size_spectrum": {},
        "stratifications": {"SNP": {}, "INDEL": {}},
        "ablation_versions": [],
        "chrom_shards": [],
    }

    # 1. Indel size spectrum + GIAB v3.5 stratifications across all 3 aligners
    size_bins = ["D1_5", "D6_15", "D16_PLUS", "I1_5", "I6_15", "I16_PLUS"]
    subsets = [
        "*", "Easy_NotInDifficult", "Homopolymers_ge7bp",
        "AllTandemRepeats", "AllDifficult", "LowMapAndSegDups", "SegDups",
    ]
    for tool in ("tagalign", "minimap2", "vg_giraffe"):
        with open(os.path.join(raw_dir, f"hg002_hifi_{tool}.extended.csv")) as fh:
            for r in csv.DictReader(fh):
                if r["Filter"] != "PASS":
                    continue
                if r["Type"] == "INDEL" and r["Subset"] == "*" and r["Subtype"] in size_bins:
                    summary["indel_size_spectrum"].setdefault(r["Subtype"], {})[tool] = {
                        "f1": round(float(r["METRIC.F1_Score"]) * 100.0, 4),
                        "precision": round(float(r["METRIC.Precision"]) * 100.0, 4),
                        "recall": round(float(r["METRIC.Recall"]) * 100.0, 4),
                        "fp": int(float(r["QUERY.FP"])),
                        "fn": int(float(r["TRUTH.FN"])),
                        "total": int(float(r["TRUTH.TOTAL"])),
                    }
                if r["Subtype"] == "*" and r["Type"] in ("SNP", "INDEL") and r["Subset"] in subsets:
                    summary["stratifications"][r["Type"]].setdefault(r["Subset"], {})[tool] = {
                        "f1": round(float(r["METRIC.F1_Score"]) * 100.0, 4),
                        "precision": round(float(r["METRIC.Precision"]) * 100.0, 4),
                        "recall": round(float(r["METRIC.Recall"]) * 100.0, 4),
                        "fp": int(float(r["QUERY.FP"])),
                        "fn": int(float(r["TRUTH.FN"])),
                        "total": int(float(r["TRUTH.TOTAL"])),
                    }

    # 2. Five-version full-WGS ablation trajectory
    version_specs = [
        ("v2.0-pre", "Pre-SegDup\nfix", os.path.join(raw_dir, "pre_segdup_fix")),
        ("v2.0.0",   "Fast-IO +\nSegDup MAPQ", os.path.join(raw_dir, "v2.0_archive")),
        ("v2.1.0",   "Decoy + TR\n+ 6kb tails", os.path.join(raw_dir, "v2.1.0_archive")),
        ("v2.1.1",   "Bounded\ntails (1kb)", os.path.join(raw_dir, "v2.1.1_archive")),
        ("v2.1.2",   "Final\n(2kb SV cap)", raw_dir),
    ]
    for ver, note, d in version_specs:
        tlog = open(os.path.join(d, "hg002_hifi_tagalign.time.log")).read()
        m_st = re.search(
            r"stage CPU: route=([\d.]+)s seed=([\d.]+)s chain=([\d.]+)s extend=([\d.]+)s",
            tlog,
        )
        m_el = re.search(r"Elapsed \(wall clock\) time.*?: (\S+)", tlog)
        m_us = re.search(r"User time \(seconds\): ([\d.]+)", tlog)
        m_rm = re.search(r"Maximum resident set size \(kbytes\): (\d+)", tlog)
        metrics = {}
        with open(os.path.join(d, "hg002_hifi_tagalign.extended.csv")) as fh:
            for r in csv.DictReader(fh):
                if r["Filter"] == "PASS" and r["Subtype"] == "*":
                    key = (r["Type"], r["Subset"])
                    metrics[key] = {
                        "f1": float(r["METRIC.F1_Score"]) * 100.0,
                        "fp": int(float(r["QUERY.FP"])),
                        "fn": int(float(r["TRUTH.FN"])),
                    }
        cmrg = json.load(open(os.path.join(d, "truvari_hg002_hifi_tagalign.json")))
        summary["ablation_versions"].append({
            "version": ver,
            "note": note,
            "wall_min": round(parse_elapsed_sec(m_el.group(1)) / 60.0, 2),
            "cpu_hrs": round(float(m_us.group(1)) / 3600.0, 2),
            "ram_gib": round(int(m_rm.group(1)) / 1048576.0, 2),
            "route_s": round(float(m_st.group(1)), 1),
            "seed_s": round(float(m_st.group(2)), 1),
            "chain_s": round(float(m_st.group(3)), 1),
            "extend_s": round(float(m_st.group(4)), 1),
            "snp_f1": round(metrics[("SNP", "*")]["f1"], 3),
            "indel_f1": round(metrics[("INDEL", "*")]["f1"], 3),
            "tr_indel_f1": round(metrics[("INDEL", "AllTandemRepeats")]["f1"], 3),
            "segdup_snp_f1": round(metrics[("SNP", "SegDups")]["f1"], 3),
            "segdup_snp_fp": metrics[("SNP", "SegDups")]["fp"],
            "cmrg_sv_f1": round(cmrg["f1"] * 100.0, 2),
            "cmrg_sv_fp": int(cmrg["FP"]),
        })

    # 3. Per-chromosome 25-shard index footprint, build RAM, and Move-TAG compression
    tidx_bytes = {}
    with open(os.path.join(raw_dir, "wgs_index_sizes.txt")) as fh:
        for line in fh:
            m = re.search(r"\s(\d+)\s+\w+\s+\d+\s+[\d:]+\s+\S+/(chr\w+)\.tidx$", line.strip())
            if m:
                tidx_bytes[m.group(2)] = int(m.group(1))
    # chrUn_decoys.tidx logged as 112M in v21_cloud_pass.log
    tidx_bytes.setdefault("chrUn_decoys", int(112 * 1024 * 1024))

    chrom_order = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY", "chrUn_decoys"]
    for c in chrom_order:
        txt = open(os.path.join(raw_dir, f"index_{c}.time.log")).read()
        m_el = re.search(r"Elapsed \(wall clock\) time.*?: (\S+)", txt)
        m_rm = re.search(r"Maximum resident set size \(kbytes\): (\d+)", txt)
        m_ref = re.search(r"ref=GRCh38#0#\S+\s+(\d+)\s+bp", txt)
        m_haps = re.search(r"(\d+)\s+logical haps", txt)
        m_pfp = re.search(r"Parsed\s+([\d.]+)\s+Mbp.*?([\d.]+)%\s+locus-unique", txt)
        m_rows = re.search(r"Built\s+(\d+)\s+Sampled Move-TAG rows.*?avg run\s+([\d.]+)\)", txt)
        summary["chrom_shards"].append({
            "chrom": c,
            "ref_mbp": round(int(m_ref.group(1)) / 1e6, 2) if m_ref else 0.0,
            "haps": int(m_haps.group(1)) if m_haps else 1,
            "pangenome_gbp": round(float(m_pfp.group(1)) / 1e3, 2) if m_pfp else (
                round(int(m_ref.group(1)) / 1e9, 4) if m_ref else 0.0
            ),
            "locus_unique_pct": float(m_pfp.group(2)) if m_pfp else None,
            "move_rows_m": round(int(m_rows.group(1)) / 1e6, 2) if m_rows else None,
            "avg_run_len": float(m_rows.group(2)) if m_rows else None,
            "tidx_gib": round(tidx_bytes[c] / (1024.0 ** 3), 3),
            "build_min": round(parse_elapsed_sec(m_el.group(1)) / 60.0, 2),
            "peak_ram_gib": round(int(m_rm.group(1)) / 1048576.0, 2),
        })

    return summary


# =============================================================================
# FIGURE S1: Indel Size-Class F1 & Precision-vs-Recall Stratification Diagnostic
# =============================================================================
def make_figS1(data, out_dirs):
    fig, (ax1, ax2) = plt.subplots(
        1, 2, figsize=(13.2, 5.3), dpi=300, facecolor="white",
        gridspec_kw={"width_ratios": [1.08, 1.05], "wspace": 0.28},
    )

    # ── Panel a: Indel F1 across Deletion & Insertion size classes
    bins = ["D1_5", "D6_15", "D16_PLUS", "I1_5", "I6_15", "I16_PLUS"]
    labels = [
        "Del 1–5 bp\n(245.6k)", "Del 6–15 bp\n(27.8k)", "Del ≥16 bp\n(6.5k)",
        "Ins 1–5 bp\n(234.2k)", "Ins 6–15 bp\n(24.8k)", "Ins ≥16 bp\n(5.6k)",
    ]
    x = np.arange(len(bins))
    w = 0.25

    ta_vals = [data["indel_size_spectrum"][b]["tagalign"]["f1"] for b in bins]
    mm_vals = [data["indel_size_spectrum"][b]["minimap2"]["f1"] for b in bins]
    vg_vals = [data["indel_size_spectrum"][b]["vg_giraffe"]["f1"] for b in bins]

    ax1.bar(x - w, ta_vals, width=w, color=C_TA, edgecolor="white", linewidth=0.6,
            label="TagAlign v2.1.2", zorder=3)
    ax1.bar(x, mm_vals, width=w, color=C_MM2, edgecolor="white", linewidth=0.6,
            label="minimap2 v2.31", zorder=3)
    ax1.bar(x + w, vg_vals, width=w, color=C_VG, edgecolor="white", linewidth=0.6,
            label="vg giraffe v1.68", zorder=3)

    # Subtle vertical separator & top group labels in clear white headroom
    ax1.axvline(2.5, color="#CBD5E1", linestyle="--", linewidth=0.9, zorder=1)
    ax1.text(1.0, 100.38, "Deletions", ha="center", va="bottom", fontsize=8.0,
             fontweight="bold", color=C_SLATE)
    ax1.text(4.0, 100.38, "Insertions", ha="center", va="bottom", fontsize=8.0,
             fontweight="bold", color=C_SLATE)

    for xi, (tv, mv, vv) in enumerate(zip(ta_vals, mm_vals, vg_vals)):
        ax1.text(xi - w, tv + 0.14, f"{tv:.1f}", ha="center", va="bottom",
                 fontsize=6.5, fontweight="bold", color=C_TA)
        ax1.text(xi, mv + 0.14, f"{mv:.1f}", ha="center", va="bottom",
                 fontsize=6.4, color="#B45309")
        ax1.text(xi + w, vv + 0.14, f"{vv:.1f}", ha="center", va="bottom",
                 fontsize=6.5, fontweight="bold", color=C_VG)

    # Callout on 6-15 bp deletion gap placed cleanly in open white space above vg bar
    ax1.annotate(
        "−6.43% vs TagAlign\n(graph surjection)",
        xy=(1 + w, vg_vals[1] + 0.55), xytext=(1.58, 95.8),
        fontsize=6.9, color=C_VG, fontweight="bold", ha="center",
        bbox=dict(boxstyle="round,pad=0.22", facecolor="#FFF1F2", edgecolor="#FBCFE8", lw=0.7),
        arrowprops=dict(arrowstyle="->", color=C_VG, lw=0.85, connectionstyle="arc3,rad=0.15"),
        zorder=6,
    )

    ax1.set_xticks(x)
    ax1.set_xticklabels(labels, fontsize=7.5)
    ax1.set_ylim(91.0, 101.1)
    ax1.set_ylabel("GIAB v3.5 Indel F1 Score (%)")
    ax1.legend(frameon=False, loc="lower center", bbox_to_anchor=(0.50, 1.005), ncol=3,
               columnspacing=1.1, handletextpad=0.45)
    clean_ax(ax1, grid_axis="y")
    panel_label(ax1, "a", "Whole-genome Indel F1 across deletion & insertion sizes", y=1.10)

    # ── Panel b: Precision vs Recall diagnostic across all 6 GIAB v3.5 stratifications
    strat_order = [
        ("Easy_NotInDifficult", "Easy"),
        ("Homopolymers_ge7bp", "Homopolymers ≥7 bp"),
        ("AllTandemRepeats", "Tandem Repeats"),
        ("AllDifficult", "All Difficult"),
        ("LowMapAndSegDups", "LowMap + SegDups"),
        ("SegDups", "SegDups"),
    ]
    y_pos = np.arange(len(strat_order))
    offsets = {"tagalign": 0.22, "minimap2": 0.0, "vg_giraffe": -0.22}
    colors = {"tagalign": C_TA, "minimap2": C_MM2, "vg_giraffe": C_VG}

    for idx, (key, lbl) in enumerate(strat_order):
        for tool in ("tagalign", "minimap2", "vg_giraffe"):
            rec = data["stratifications"]["SNP"][key][tool]
            p, r = rec["precision"], rec["recall"]
            yy = idx + offsets[tool]
            ax2.plot([p, r], [yy, yy], color=colors[tool], linewidth=1.6, alpha=0.68, zorder=2)
            ax2.scatter(p, yy, color=colors[tool], s=36, marker="o", zorder=4,
                        edgecolors="white", linewidths=0.5)
            ax2.scatter(r, yy, color="white", s=34, marker="D", zorder=4,
                        edgecolors=colors[tool], linewidths=1.2)

        ta_snp = data["stratifications"]["SNP"][key]["tagalign"]
        mm_snp = data["stratifications"]["SNP"][key]["minimap2"]
        if key == "SegDups":
            ax2.annotate(
                f"TagAlign SegDups: P={ta_snp['precision']:.1f}% | R={ta_snp['recall']:.1f}%\n"
                f"15,829 FPs (95.5% of all genome-wide SNP FPs)",
                xy=(ta_snp["precision"], idx + 0.22),
                xytext=(87.1, 3.65),
                ha="left", va="center", fontsize=6.8, fontweight="bold", color=C_TA,
                bbox=dict(boxstyle="round,pad=0.28", facecolor="#F0FDFA", edgecolor=C_TA_MID, lw=0.7),
                arrowprops=dict(arrowstyle="->", color=C_TA, lw=0.9, connectionstyle="arc3,rad=0.14"),
                zorder=6,
            )
        elif key == "Easy_NotInDifficult":
            ax2.text(
                99.05, idx + 0.02,
                f"Easy: TA {ta_snp['fp']} FP | MM2 {mm_snp['fp']} FP",
                ha="right", va="center", fontsize=6.8, color=C_SLATE,
            )

    handles = [
        plt.Line2D([0], [0], color=C_TA, marker="o", lw=1.6, ms=5.5, label="TagAlign v2.1.2"),
        plt.Line2D([0], [0], color=C_MM2, marker="o", lw=1.6, ms=5.5, label="minimap2 v2.31"),
        plt.Line2D([0], [0], color=C_VG, marker="o", lw=1.6, ms=5.5, label="vg giraffe v1.68"),
        plt.Line2D([0], [0], color=C_SLATE, marker="o", lw=0, ms=5.5, label="Precision (●)"),
        plt.Line2D([0], [0], color=C_SLATE, marker="D", mfc="white", lw=0, ms=5.2, label="Recall (◇)"),
    ]
    ax2.legend(handles=handles, frameon=False, loc="upper left", bbox_to_anchor=(0.01, 0.98),
               fontsize=7.2, ncol=1, handletextpad=0.5)

    ax2.set_yticks(y_pos)
    ax2.set_yticklabels([lbl for _, lbl in strat_order])
    ax2.invert_yaxis()
    ax2.set_xlim(86.5, 100.5)
    ax2.set_ylim(5.65, -0.55)
    ax2.set_xlabel("GIAB v3.5 SNP Precision (●) vs Recall (◇) (%)")
    clean_ax(ax2, grid_axis="x")
    panel_label(ax2, "b", "SNP Precision vs Recall error decomposition by stratum", y=1.10)

    fig.subplots_adjust(left=0.06, right=0.985, top=0.83, bottom=0.14)
    save_fig(fig, "figS1_error_and_indel_spectrum", out_dirs)


# =============================================================================
# FIGURE S2: 5-Release Full-WGS Stage-CPU Breakdown & Accuracy Trajectory
# =============================================================================
def make_figS2(data, out_dirs):
    vers = data["ablation_versions"]
    fig = plt.figure(figsize=(13.4, 6.4), dpi=300, facecolor="white")
    gs = fig.add_gridspec(3, 2, width_ratios=[1.10, 1.0], height_ratios=[1.0, 1.0, 1.15],
                          wspace=0.26, hspace=0.58)

    # ── Panel a (left full height): Stacked stage-CPU breakdown across all 5 full-WGS runs
    ax_cpu = fig.add_subplot(gs[:, 0])
    x = np.arange(len(vers))
    xlabels = [f"{v['version']}\n({v['note']})" for v in vers]

    route_h = np.array([v["route_s"] / 3600.0 for v in vers])
    seed_h = np.array([v["seed_s"] / 3600.0 for v in vers])
    chain_h = np.array([v["chain_s"] / 3600.0 for v in vers])
    extend_h = np.array([v["extend_s"] / 3600.0 for v in vers])

    w = 0.54
    ax_cpu.bar(x, route_h, width=w, color="#0284C7", edgecolor="white", lw=0.6, label="Route (sharded router)", zorder=3)
    ax_cpu.bar(x, seed_h, width=w, bottom=route_h, color="#0D9488", edgecolor="white", lw=0.6, label="Seed (Move-TAG)", zorder=3)
    ax_cpu.bar(x, chain_h, width=w, bottom=route_h + seed_h, color="#F59E0B", edgecolor="white", lw=0.6, label="Chain (sparse DP)", zorder=3)
    ax_cpu.bar(x, extend_h, width=w, bottom=route_h + seed_h + chain_h, color="#334155", edgecolor="white", lw=0.6, label="Extend (CIGAR / polish)", zorder=3)

    totals = route_h + seed_h + chain_h + extend_h
    for xi, (tot, v) in enumerate(zip(totals, vers)):
        fw = "bold" if v["version"] == "v2.1.2" else "normal"
        col = C_TA if v["version"] == "v2.1.2" else "#0F172A"
        ax_cpu.text(xi, tot + 0.8, f"{tot:.1f}h\n({v['wall_min']:.0f}m)",
                    ha="center", va="bottom", fontsize=7.2, fontweight=fw, color=col)

    ax_cpu.axhline(49.39, color=C_MM2, linestyle="--", linewidth=1.1, zorder=2)
    ax_cpu.text(4.42, 49.39 + 0.6, "minimap2 v2.31 (49.4 CPU-h)", ha="right", va="bottom",
                fontsize=7.1, fontweight="bold", color="#B45309")

    ax_cpu.annotate(
        "Unbounded 6 kb tail DP\ninflated extend 2.9×",
        xy=(1.73, 33.5), xytext=(0.72, 36.5),
        fontsize=7.1, color=C_CORAL, fontweight="bold", ha="center",
        arrowprops=dict(arrowstyle="->", color=C_CORAL, lw=0.9),
    )
    ax_cpu.annotate(
        "Extend 13.4h (< v2.0.0)\nRoute+Seed+Chain = 11.7%",
        xy=(4.0, 20.6), xytext=(3.82, 37.5),
        fontsize=7.0, color=C_TA, fontweight="bold", ha="center",
        bbox=dict(boxstyle="round,pad=0.22", facecolor="#F0FDFA", edgecolor=C_TA_MID, lw=0.7),
        arrowprops=dict(arrowstyle="->", color=C_TA, lw=0.9),
    )

    ax_cpu.set_xticks(x)
    ax_cpu.set_xticklabels(xlabels, fontsize=7.2)
    ax_cpu.set_ylim(0, 55.5)
    ax_cpu.set_ylabel("Total Stage CPU Time (CPU-hours, 99.43 Gbp)")
    ax_cpu.legend(frameon=False, loc="upper left", bbox_to_anchor=(0.01, 0.87), fontsize=7.1)
    clean_ax(ax_cpu, grid_axis="y")
    panel_label(ax_cpu, "a", "Bounded tail DP cuts CPU to 15.1h (3.3× below minimap2)", y=1.04)

    # ── Panel b (top right): Single-axis SegDup SNP False Positives (−50%)
    ax_b = fig.add_subplot(gs[0, 1])
    sd_fp = [v["segdup_snp_fp"] / 1000.0 for v in vers]
    bar_cols_b = [C_CORAL if i < 2 else C_TA for i in range(len(vers))]
    ax_b.bar(x, sd_fp, width=0.50, color=bar_cols_b, alpha=0.88, edgecolor="white", lw=0.6, zorder=3)
    for xi, fpk in enumerate(sd_fp):
        ax_b.text(xi, fpk + 0.9, f"{fpk:.1f}k", ha="center", va="bottom",
                  fontsize=7.1, fontweight="bold", color=bar_cols_b[xi])
    ax_b.set_xticks(x)
    ax_b.set_xticklabels([v["version"] for v in vers], fontsize=7.3)
    ax_b.set_ylim(0, 38.5)
    ax_b.set_ylabel("SegDup SNP FPs (×10³)")
    clean_ax(ax_b, grid_axis="y")
    panel_label(ax_b, "b", "Decoy sink & MAPQ fix cut SegDup SNP FPs by 50%", y=1.10)

    # ── Panel c (middle right): Single-axis Tandem Repeat Indel F1 (+1.8%)
    ax_tr = fig.add_subplot(gs[1, 1])
    tr_f1 = [v["tr_indel_f1"] for v in vers]
    ax_tr.plot(x, tr_f1, color=C_TA, marker="s", linewidth=2.0, markersize=5.8, zorder=4)
    ax_tr.axhline(99.41, color=C_MM2, linestyle="--", linewidth=1.0, zorder=2, label="minimap2 (99.41%)")
    ax_tr.text(0.05, 99.41 + 0.08, "minimap2 (99.41%)", ha="left", va="bottom",
               fontsize=6.7, fontweight="bold", color="#B45309")
    for xi, tr in enumerate(tr_f1):
        dy = 0.24 if xi < 2 else -0.34
        va = "bottom" if xi < 2 else "top"
        ax_tr.text(xi, tr + dy, f"{tr:.2f}%", ha="center", va=va,
                   fontsize=7.0, fontweight="bold", color=C_TA if xi >= 2 else "#334155")
    ax_tr.set_xticks(x)
    ax_tr.set_xticklabels([v["version"] for v in vers], fontsize=7.3)
    ax_tr.set_ylim(96.8, 100.1)
    ax_tr.set_ylabel("TR Indel F1 (%)")
    clean_ax(ax_tr, grid_axis="y")
    panel_label(ax_tr, "c", "64 bp TR polish jumps Tandem Repeat Indel F1 to 99.32%", y=1.10)

    # ── Panel d (bottom right): Single-axis CMRG Dark-Gene SV F1 & FP trajectory
    ax_c = fig.add_subplot(gs[2, 1])
    sv_f1 = [v["cmrg_sv_f1"] for v in vers]
    sv_fp = [v["cmrg_sv_fp"] for v in vers]

    ax_c.plot(x, sv_f1, color=C_TA, marker="D", linewidth=2.1, markersize=6.0,
              label="TagAlign", zorder=4)
    ax_c.axhline(91.94, color=C_MM2, linestyle="--", linewidth=1.1, label="minimap2 (91.94%)", zorder=2)
    ax_c.axhline(84.86, color=C_VG, linestyle=":", linewidth=1.15, label="vg giraffe (84.86%)", zorder=2)

    for xi, (f1v, fpv) in enumerate(zip(sv_f1, sv_fp)):
        dy = 0.60 if xi != 3 else -0.75
        va = "bottom" if xi != 3 else "top"
        ax_c.text(xi, f1v + dy, f"{f1v:.2f}%\n({fpv} FP)", ha="center", va=va,
                  fontsize=6.7, fontweight="bold", color=C_TA if xi == 4 else "#0F172A")

    ax_c.annotate(
        "1 kb cap split\n1–2 kb SVs",
        xy=(2.90, sv_f1[3] - 0.08), xytext=(1.55, 87.3),
        fontsize=6.8, color=C_SLATE, ha="center",
        arrowprops=dict(arrowstyle="->", color=C_SLATE, lw=0.8),
    )

    ax_c.set_xticks(x)
    ax_c.set_xticklabels([v["version"] for v in vers], fontsize=7.3)
    ax_c.set_ylim(83.2, 97.2)
    ax_c.set_ylabel("CMRG SV F1 (%)")
    ax_c.legend(frameon=False, loc="lower center", bbox_to_anchor=(0.50, 0.99),
                fontsize=6.8, ncol=3, columnspacing=0.85, handletextpad=0.35)
    clean_ax(ax_c, grid_axis="y")
    panel_label(ax_c, "d", "2 kb SV polish cap restores #1 CMRG SV accuracy (93.5%, 6 FPs)", y=1.18)

    fig.subplots_adjust(left=0.06, right=0.98, top=0.91, bottom=0.10)
    save_fig(fig, "figS2_ablation_stage_cpu", out_dirs)


# =============================================================================
# FIGURE S3: Per-Chromosome 25-Shard Index Footprint, Build RAM & Compression
# =============================================================================
def make_figS3(data, out_dirs):
    shards = data["chrom_shards"]
    fig = plt.figure(figsize=(13.4, 5.6), dpi=300, facecolor="white")
    gs = fig.add_gridspec(1, 2, width_ratios=[1.42, 1.04], wspace=0.25)

    # ── Panel a (left): Two clean stacked single-axis panels (Build RAM on top, Disk Size on bottom)
    gs_left = gs[0, 0].subgridspec(2, 1, height_ratios=[1.0, 1.0], hspace=0.22)
    ax_ram = fig.add_subplot(gs_left[0])
    ax_dsk = fig.add_subplot(gs_left[1], sharex=ax_ram)

    x = np.arange(len(shards))
    short_names = [
        s["chrom"].replace("chr", "") if s["chrom"] != "chrUn_decoys" else "Decoys"
        for s in shards
    ]
    disk_gib = [s["tidx_gib"] for s in shards]
    ram_gib = [s["peak_ram_gib"] for s in shards]
    bar_colors = [C_TA if s["chrom"] != "chrUn_decoys" else C_BLUE for s in shards]
    ram_colors = [C_CORAL if s["chrom"] in ("chr1", "chr2") else "#FB7185" for s in shards]

    # Top: Peak Build RAM per shard (single axis)
    ax_ram.bar(x, ram_gib, width=0.66, color=ram_colors, alpha=0.90, edgecolor="white", linewidth=0.4, zorder=3)
    ax_ram.axhline(20.04, color=C_CORAL, linestyle="--", linewidth=1.0, alpha=0.85, zorder=2)
    ax_ram.text(24.3, 20.6, "Max shard build RAM: 20.0 GiB (chr1) — fits on 32 GiB workstation",
                ha="right", va="bottom", fontsize=7.0, fontweight="bold", color=C_CORAL)
    ax_ram.set_ylabel("Peak Build RAM (GiB)", fontsize=7.6, color="#0F172A")
    ax_ram.set_ylim(0, 24.5)
    plt.setp(ax_ram.get_xticklabels(), visible=False)
    clean_ax(ax_ram, grid_axis="y")
    panel_label(ax_ram, "a", "25 chromosome shards cap peak build RAM at 20.0 GiB (chr1)", y=1.08)

    # Bottom: Compressed .tidx Disk Size per shard (single axis)
    ax_dsk.bar(x, disk_gib, width=0.66, color=bar_colors, alpha=0.88, edgecolor="white", linewidth=0.4, zorder=3)
    tot_disk = sum(disk_gib)
    ax_dsk.text(
        0.985, 0.92,
        f"25 shards total: {tot_disk:.1f} GiB + 2.0 GiB router\n"
        f"Sequential build: 4.6 h (≤24 min parallel)\n"
        f"Decoy sink: 194 contigs, 0.11 GiB (4.6 s)",
        transform=ax_dsk.transAxes, ha="right", va="top", fontsize=7.1, color="#0F172A",
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#F8FAFC", edgecolor="#CBD5E1", lw=0.7),
    )
    ax_dsk.set_xticks(x)
    ax_dsk.set_xticklabels(short_names, fontsize=6.9, rotation=45, ha="right")
    ax_dsk.set_ylabel(".tidx Disk Size (GiB)", fontsize=7.6, color="#0F172A")
    ax_dsk.set_ylim(0, 8.2)
    clean_ax(ax_dsk, grid_axis="y")

    # ── Panel b: Linear scaling & Move-TAG run-length compression across 24 HPRC chromosomes
    ax2 = fig.add_subplot(gs[0, 1])
    hprc = [s for s in shards if s["chrom"] != "chrUn_decoys"]
    auto = [s for s in hprc if s["chrom"] not in ("chrX", "chrY")]

    ref_mbp = np.array([s["ref_mbp"] for s in hprc])
    tidx_g = np.array([s["tidx_gib"] for s in hprc])
    avg_run = np.array([s["avg_run_len"] for s in hprc])
    tot_pan_gbp = sum(s["pangenome_gbp"] for s in hprc)

    auto_ref = np.array([s["ref_mbp"] for s in auto])
    auto_tidx = np.array([s["tidx_gib"] for s in auto])
    slope, intercept = np.polyfit(auto_ref, auto_tidx, 1)
    r2 = np.corrcoef(auto_ref, auto_tidx)[0, 1] ** 2
    xs = np.linspace(0, 260, 100)
    ax2.plot(xs, slope * xs + intercept, color=C_SLATE, linestyle="--", linewidth=1.1, zorder=2,
             label=f"Autosomal fit (chr1–22): {slope*1000:.1f} MiB/Mbp (R²={r2:.4f})")

    sc = ax2.scatter(ref_mbp, tidx_g, c=avg_run, cmap="viridis", s=54,
                     edgecolors="#0F172A", linewidths=0.55, zorder=4, vmin=65, vmax=105)
    cbar = fig.colorbar(sc, ax=ax2, pad=0.02, fraction=0.048)
    cbar.set_label("Avg Move-TAG Run Length (bases/run)", fontsize=7.4)
    cbar.ax.tick_params(labelsize=7.0)

    # Clean non-overlapping chromosome labels
    label_specs = {
        "chr1": ("chr1", (-8, -14), "bold"),
        "chr2": ("chr2", (-14, 7), "normal"),
        "chr6": ("chr6", (8, -10), "normal"),
        "chr19": ("chr19", (10, -10), "normal"),
        "chr21": ("chr21", (-34, 3), "normal"),
        "chrX": ("chrX", (8, -6), "normal"),
        "chrY": ("chrY (20 haps)", (8, 7), "bold"),
    }
    for s in hprc:
        if s["chrom"] in label_specs:
            txt_lbl, (dx, dy), fw = label_specs[s["chrom"]]
            ax2.annotate(
                txt_lbl, (s["ref_mbp"], s["tidx_gib"]),
                xytext=(dx, dy), textcoords="offset points",
                fontsize=6.9, fontweight=fw, color="#0F172A",
            )

    ax2.text(
        0.03, 0.96,
        f"24 HPRC v1.1 chroms (up to 90 haps):\n"
        f"{tot_pan_gbp:.1f} Gbp pangenome → {sum(tidx_g):.1f} GiB .tidx\n"
        f"Median Move-TAG run: {np.median(avg_run):.1f} bp",
        transform=ax2.transAxes, ha="left", va="top", fontsize=7.2, color="#0F172A",
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#F0FDFA", edgecolor=C_TA_MID, lw=0.7),
    )

    ax2.set_xlabel("GRCh38 Chromosome Reference Length (Mbp)")
    ax2.set_ylabel("Compressed Pangenome .tidx Size (GiB)")
    ax2.set_xlim(0, 266)
    ax2.set_ylim(0, 7.6)
    ax2.legend(frameon=False, loc="lower right", fontsize=6.9)
    clean_ax(ax2, grid_axis="both")
    panel_label(ax2, "b", "253.8 Gbp of HPRC haplotypes compress to 85.4 GiB (~95 bp/run)", y=1.04)

    fig.subplots_adjust(left=0.055, right=0.95, top=0.89, bottom=0.13)
    save_fig(fig, "figS3_25shard_wgs_scaling", out_dirs)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--raw-dir",
        default="/home/antigravity/tagalign/benchmarks/wgs_full_extracted/benchmarks_wgs_full",
        help="Path to extracted benchmarks_wgs_full directory (if present, refreshes JSON cache)",
    )
    parser.add_argument(
        "--summary-json",
        default="/home/antigravity/tagalign/benchmarks/wgs_full_parsed_summary.json",
        help="Compact committed JSON summary cache",
    )
    parser.add_argument(
        "--artifact-dir",
        default="/home/antigravity/.gemini/jetski/brain/v1/default/jetski_remote_agents_3p_devbox/c62e25de-2a6a-43e3-bcf0-2a1293ce1b8c/figures",
    )
    args = parser.parse_args()

    if os.path.isdir(args.raw_dir):
        data = parse_all_benchmarks(args.raw_dir)
        os.makedirs(os.path.dirname(args.summary_json), exist_ok=True)
        with open(args.summary_json, "w") as out:
            json.dump(data, out, indent=2)
        print(f"Wrote compact summary cache -> {args.summary_json}")
    else:
        with open(args.summary_json) as fh:
            data = json.load(fh)
        print(f"Loaded summary cache <- {args.summary_json}")

    out_dirs = ["/home/antigravity/tagalign/docs/figures"]
    if args.artifact_dir:
        out_dirs.append(args.artifact_dir)

    make_figS1(data, out_dirs)
    make_figS2(data, out_dirs)
    make_figS3(data, out_dirs)


if __name__ == "__main__":
    main()
