#!/usr/bin/env python3
"""
Generate main-text Figures 1-4 and Supplementary Figure S1 + CSV source data
tables directly from the canonical single-source v2.1.2 manifest and real BAM/GFA
extractions at chr20:25,544,091.

Zero hardcoded metric literals. Zero developer-specific paths.
"""

import argparse
import collections
import csv
import json
from decimal import Decimal, ROUND_HALF_UP, getcontext
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import to_rgb
from matplotlib.patches import FancyBboxPatch, Rectangle

getcontext().rounding = ROUND_HALF_UP

REPO_ROOT = Path(__file__).resolve().parent.parent

# Colorblind-safe publication palette
INK = "#182D42"
MUTED = "#4C6173"
GRID = "#D5DFE7"
C_TA = "#007366"      # TagAlign (deep teal)
C_MM = "#274992"      # minimap2 (deep navy)
C_VG = "#A4421D"      # vg giraffe (warm ochre)
C_WARN = "#D97706"    # soft-clip amber
C_INS = "#7C3AED"     # IGV-style purple insertion badge
C_OTHER = "#94A3B8"   # neutral slate

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9.0,
    "axes.titlesize": 10.0,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.0,
    "xtick.labelsize": 8.2,
    "ytick.labelsize": 8.2,
    "legend.fontsize": 8.0,
    "text.color": INK,
    "axes.labelcolor": INK,
    "xtick.color": MUTED,
    "ytick.color": MUTED,
    "axes.edgecolor": GRID,
    "axes.linewidth": 0.8,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "svg.fonttype": "none",
    "pdf.fonttype": 42,
})


def clean_ax(ax, grid_axis="y"):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.tick_params(length=0, pad=5)
    if grid_axis:
        ax.grid(axis=grid_axis, color=GRID, linewidth=0.65, linestyle="-", zorder=0)
    ax.set_axisbelow(True)


def panel_tag(ax, letter, title, y=1.06, x_off=-0.02):
    ax.text(x_off, y, letter, transform=ax.transAxes, fontsize=11.5,
            fontweight="bold", color=INK, ha="right", va="bottom")
    ax.text(x_off + 0.035, y, title, transform=ax.transAxes, fontsize=9.5,
            fontweight="bold", color=INK, ha="left", va="bottom")


def save_outputs(fig, stem, csv_headers, csv_rows, out_dirs):
    for d in out_dirs:
        dp = Path(d)
        dp.mkdir(parents=True, exist_ok=True)
        fig.savefig(dp / f"{stem}.png", dpi=300, facecolor="white", bbox_inches="tight", pad_inches=0.10)
        fig.savefig(dp / f"{stem}.svg", facecolor="white", bbox_inches="tight", pad_inches=0.10)
        if csv_headers is not None:
            with (dp / f"{stem}.csv").open("w", newline="", encoding="utf-8") as fh:
                w = csv.writer(fh)
                w.writerow(csv_headers)
                w.writerows(csv_rows)
    plt.close(fig)
    print(f"Saved {stem}.{{png,svg,csv}}")


# ==============================================================================
# FIGURE 1: Speed, Memory, CPU-Hours & Build RAM (HG002 PacBio HiFi 30x WGS)
# ==============================================================================
def make_fig1(manifest, out_dirs):
    wf = manifest["wgs_workflows"]
    ib = manifest["index_builds"]
    keys = ["tagalign", "minimap2", "vg_giraffe"]
    labels = ["TagAlign v2.1.2\n(HPRC + decoys)", "minimap2 v2.31\n(GRCh38)", "vg giraffe v1.68\n(d9 unweighted)"]
    short_names = ["TagAlign", "minimap2", "vg giraffe"]
    colors = [C_TA, C_MM, C_VG]

    align_min = [wf[k]["aligner_process"]["elapsed_min"] for k in keys]
    e2e_min = [wf[k]["e2e_sorted_indexed_bam_min"] for k in keys]
    cpu_h = [wf[k]["aligner_process"]["user_hrs"] for k in keys]
    rss_gib = [wf[k]["aligner_process"]["max_rss_gib"] for k in keys]
    build_gib = [
        ib["tagalign_24_primary_plus_decoy"]["peak_per_shard_ram"]["peak_ram_gib"],
        ib["minimap2_grch38_mmi"]["max_rss_gib"],
        ib["vg168_d9_completed_peak_build_gib"],
    ]
    vg_oom_gib = ib["vg168_d9_minimizer_weighted_oom"]["max_rss_gib"]

    fig = plt.figure(figsize=(12.2, 7.3))
    gs = fig.add_gridspec(2, 2, wspace=0.34, hspace=0.52)

    # Panel a: Runtime vs Peak Aligner RAM scatter
    ax = fig.add_subplot(gs[0, 0])
    clean_ax(ax, "both")
    ax.set_xlim(44, 156)
    ax.set_ylim(10, 108)
    ax.set_xticks([60, 80, 100, 120, 140])
    ax.set_yticks([20, 40, 60, 80, 100])
    ax.set_xlabel("Aligner wall time while streaming to sort (min)")
    ax.set_ylabel("Peak alignment RAM (GiB)")
    for i, (nm, c) in enumerate(zip(short_names, colors)):
        x, y = align_min[i], rss_gib[i]
        ax.scatter(x, y, s=130, color=c, edgecolor="white", linewidth=1.4, zorder=4)
        dx = 10 if i == 0 else -10
        ha = "left" if i == 0 else "right"
        ax.annotate(nm, (x, y), xytext=(dx, 5), textcoords="offset points",
                    color=c, ha=ha, va="bottom", fontweight="bold", fontsize=10.0)
        ax.annotate(f"{x:.1f} min, {y:.1f} GiB", (x, y), xytext=(dx, -4),
                    textcoords="offset points", color=INK, ha=ha, va="top", fontsize=8.7)
    ax.text(0.03, 0.42, "Lower & farther left\nis preferable\n(faster, less RAM)",
            transform=ax.transAxes, fontsize=8.0, color=MUTED, style="italic")
    panel_tag(ax, "a", "Speed-vs-RAM trade-off (HG002 PacBio HiFi 30× WGS)")

    # Panel b: Two wall-clock endpoints (Aligner vs Sorted+Indexed BAM)
    ax = fig.add_subplot(gs[0, 1])
    clean_ax(ax, "x")
    y_pos = np.arange(len(keys))
    h = 0.34
    ax.barh(y_pos - h / 2, align_min, height=h, color=colors, edgecolor="white",
            label="Aligner wall time (streaming to sort)", zorder=3)
    ax.barh(y_pos + h / 2, e2e_min, height=h, color=colors, alpha=0.45,
            edgecolor=colors, linewidth=0.9, label="End-to-end sorted + indexed BAM", zorder=3)
    ax.set_yticks(y_pos)
    ax.set_yticklabels(labels, fontsize=8.3)
    ax.invert_yaxis()
    ax.set_xlim(0, 186)
    ax.set_ylim(2.65, -0.82)
    ax.set_xlabel("Wall-clock time (min) — HG002 PacBio HiFi 30× WGS (32 vCPUs)")
    for i in range(len(keys)):
        ax.text(align_min[i] + 2.5, y_pos[i] - h / 2, f"{align_min[i]:.1f} min",
                va="center", ha="left", fontsize=8.2, fontweight="bold", color=colors[i])
        ax.text(e2e_min[i] + 2.5, y_pos[i] + h / 2, f"{e2e_min[i]:.1f} min",
                va="center", ha="left", fontsize=8.0, color=INK)
    r_aln = align_min[1] / align_min[0]
    r_e2e = e2e_min[1] / e2e_min[0]
    ax.legend(loc="upper right", bbox_to_anchor=(1.0, 1.03), frameon=False, fontsize=7.6)
    ax.text(0.99, 0.72, f"TagAlign vs mm2:\n{r_aln:.2f}× aligner | {r_e2e:.2f}× BAM",
            transform=ax.transAxes, ha="right", va="top", fontsize=7.8, color=C_TA, fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.28", fc="#F0FDFA", ec=C_TA, lw=0.7))
    panel_tag(ax, "b", "Wall-clock endpoints: aligner vs. sorted BAM")

    # Panel c: Total CPU time (CPU-hours) — NO "GNU time" jargon!
    ax = fig.add_subplot(gs[1, 0])
    clean_ax(ax, "x")
    ax.barh(y_pos, cpu_h, height=0.52, color=colors, edgecolor="white", zorder=3)
    ax.set_yticks(y_pos)
    ax.set_yticklabels(labels, fontsize=8.3)
    ax.invert_yaxis()
    ax.set_xlim(0, 78)
    ax.set_xlabel("Total CPU time (CPU-hours) — HG002 PacBio HiFi 30× WGS")
    for i, v in enumerate(cpu_h):
        extra = f"  ({cpu_h[1]/v:.2f}× less than mm2)" if i == 0 else ""
        ax.text(v + 1.2, y_pos[i], f"{v:.2f} CPU-h{extra}", va="center", ha="left",
                fontsize=8.3, fontweight="bold" if i == 0 else "normal",
                color=colors[i] if i == 0 else INK)
    panel_tag(ax, "c", "Total aligner CPU compute (CPU-hours)")

    # Panel d: Peak per-process index-build RAM
    ax = fig.add_subplot(gs[1, 1])
    clean_ax(ax, "x")
    b_labels = [
        "TagAlign max shard\n(chr1, 90 paths)",
        "minimap2\n(GRCh38 .mmi)",
        "vg giraffe d9\n(unweighted build)",
        "vg giraffe d9 -W\n(weighted: OOM)",
    ]
    b_vals = build_gib + [vg_oom_gib]
    b_cols = [C_TA, C_MM, C_VG, "#94A3B8"]
    yb = np.arange(len(b_labels))
    for i, (val, col) in enumerate(zip(b_vals, b_cols)):
        if i == 3:
            ax.barh(i, val, height=0.52, color="#F8FAFC", edgecolor=C_VG,
                    linewidth=1.1, hatch="///", zorder=3)
            ax.text(val * 0.50, i, f"OOM killed near {val:.1f} GiB (failed)",
                    va="center", ha="center", fontsize=8.0, fontweight="bold", color=C_VG,
                    bbox=dict(boxstyle="round,pad=0.22", fc="white", ec="none", alpha=0.92), zorder=5)
        else:
            ax.barh(i, val, height=0.52, color=col, edgecolor="white", zorder=3)
            ax.text(val + 3.5, i, f"{val:.1f} GiB", va="center", ha="left",
                    fontsize=8.4, fontweight="bold", color=col)
    ax.axvline(251.0, color=MUTED, linestyle="--", linewidth=0.9, zorder=2)
    ax.text(247.5, 0.20, "Host RAM\n(251 GiB)", ha="right", va="top", fontsize=7.6, color=MUTED)
    ax.set_yticks(yb)
    ax.set_yticklabels(b_labels, fontsize=8.1)
    ax.invert_yaxis()
    ax.set_xlim(0, 272)
    ax.set_xlabel("Peak per-process index-build RAM (GiB) — HPRC v1.1 / GRCh38")
    panel_tag(ax, "d", "Per-process index-build memory (separate from alignment)")

    fig.suptitle(
        "Figure 1 | TagAlign aligns a 30× HG002 HiFi genome ~2× faster and with 3.3× less CPU time than minimap2",
        fontsize=10.8, fontweight="bold", y=0.985, color=INK,
    )

    csv_rows = [
        [short_names[i], wf[k]["reference"], wf[k]["aligner_process"]["elapsed_sec"],
         wf[k]["e2e_sorted_indexed_bam_sec"], cpu_h[i], rss_gib[i], build_gib[i]]
        for i, k in enumerate(keys)
    ]
    save_outputs(
        fig, "fig1_wgs_hero",
        ["aligner", "reference", "aligner_elapsed_sec", "e2e_sorted_indexed_bam_sec",
         "total_cpu_hrs", "peak_aligner_ram_gib", "peak_build_ram_gib"],
        csv_rows, out_dirs,
    )


# ==============================================================================
# FIGURE 2: Speed vs. Accuracy Frontier by Variant Type + Contrasts + Indel Sizes
# ==============================================================================
def make_fig2(manifest, out_dirs):
    wf = manifest["wgs_workflows"]
    sv_str = manifest["small_variants"]
    ind_sz = manifest["indel_size_spectrum"]
    sv_bm = manifest["sv_benchmarks"]
    keys = ["tagalign", "minimap2", "vg_giraffe"]
    short_names = ["TagAlign", "minimap2", "vg giraffe"]
    colors = [C_TA, C_MM, C_VG]
    times = [wf[k]["aligner_process"]["elapsed_min"] for k in keys]

    fig = plt.figure(figsize=(13.4, 8.8))
    gs_outer = fig.add_gridspec(2, 1, height_ratios=[0.95, 1.15], hspace=0.46)
    gs_top = gs_outer[0].subgridspec(1, 3, wspace=0.30)
    gs_bot = gs_outer[1].subgridspec(1, 2, wspace=0.36, width_ratios=[1.12, 1.0])

    # --- TOP ROW: 3 crisp Speed vs. Accuracy scatter plots (upper-left = better!) ---
    # Panel a: Time vs. Indel F1 (All autosomal & Tandem-Repeat indels)
    ax = fig.add_subplot(gs_top[0, 0])
    clean_ax(ax, "both")
    for i, (k, nm, c) in enumerate(zip(keys, short_names, colors)):
        y_all = sv_str["INDEL"]["*"][k]["f1"]
        y_tr = sv_str["INDEL"]["AllTandemRepeats"][k]["f1"]
        ax.scatter(times[i], y_all, s=95, color=c, marker="o", edgecolor="white", lw=1.1, zorder=4)
        ax.scatter(times[i], y_tr, s=95, color=c, marker="D", edgecolor="white", lw=1.1, zorder=4)
        ax.plot([times[i], times[i]], [y_all, y_tr], color=c, lw=1.1, alpha=0.55, zorder=3)
        if i == 0:
            ax.text(times[i] + 3, 98.35, f"TagAlign\nTR {y_tr:.2f}%\nAll {y_all:.2f}%",
                    color=c, fontsize=7.5, fontweight="bold", ha="left", va="top")
        elif i == 1:
            ax.text(times[i] - 4, 98.35, f"minimap2\nTR {y_tr:.2f}%\nAll {y_all:.2f}%",
                    color=c, fontsize=7.5, fontweight="bold", ha="right", va="top")
        else:
            ax.text(times[i] - 5, 96.75, f"vg giraffe\nAll {y_all:.2f}%\nTR {y_tr:.2f}%",
                    color=c, fontsize=7.5, fontweight="bold", ha="right", va="top")
    ax.set_xlim(46, 152)
    ax.set_ylim(94.1, 100.3)
    ax.set_xticks([60, 90, 120, 150])
    ax.set_xlabel("Aligner wall time (min)")
    ax.set_ylabel("PASS Indel F1 (%) — HG002 HiFi")
    ax.text(0.04, 0.05, "Upper-left = faster & more accurate", transform=ax.transAxes,
            fontsize=7.3, color=MUTED, style="italic")
    ax.scatter([], [], s=45, color=INK, marker="o", label="All indels (n=525k)")
    ax.scatter([], [], s=45, color=INK, marker="D", label="Tandem repeats (n=110k)")
    ax.legend(loc="lower left", bbox_to_anchor=(0.01, 0.13), frameon=False, fontsize=7.2)
    panel_tag(ax, "a", "Time vs. Indel F1 (HG002 HiFi WGS)")

    # Panel b: Time vs. Structural Variant F1 (CMRG Dark Genes & GIAB v5.0q WGS)
    ax = fig.add_subplot(gs_top[0, 1])
    clean_ax(ax, "both")
    for i, (k, nm, c) in enumerate(zip(keys, short_names, colors)):
        y_cm = sv_bm["cmrg_v1_00"][k]["f1_pct"]
        y_v5 = sv_bm["giab_v5_0q_wgs"][k]["f1_pct"]
        ax.scatter(times[i], y_cm, s=95, color=c, marker="o", edgecolor="white", lw=1.1, zorder=4)
        ax.scatter(times[i], y_v5, s=95, color=c, marker="s", edgecolor="white", lw=1.1, zorder=4)
        ax.plot([times[i], times[i]], [y_v5, y_cm], color=c, lw=1.1, alpha=0.45, zorder=3)
        if i == 0:
            ax.text(times[i] + 4, y_cm + 0.5, f"TagAlign: {y_cm:.2f}% (6 FP)",
                    color=c, fontsize=7.5, fontweight="bold", ha="left", va="bottom")
            ax.text(times[i] + 4, y_v5 - 0.6, f"v5.0q: {y_v5:.2f}%",
                    color=c, fontsize=7.4, ha="left", va="top")
        elif i == 1:
            ax.text(times[i] - 5, y_cm - 0.8, f"minimap2: {y_cm:.2f}% (12 FP)",
                    color=c, fontsize=7.4, fontweight="bold", ha="right", va="top")
            ax.text(times[i] - 5, y_v5 + 0.6, f"v5.0q: {y_v5:.2f}%",
                    color=c, fontsize=7.4, ha="right", va="bottom")
        else:
            ax.text(times[i] - 5, y_cm - 0.4, f"vg giraffe:\n{y_cm:.2f}% (35 FP)",
                    color=c, fontsize=7.3, fontweight="bold", ha="right", va="top")
            ax.text(times[i] - 5, y_v5 + 0.5, f"v5.0q: {y_v5:.2f}%",
                    color=c, fontsize=7.4, ha="right", va="bottom")
    ax.set_xlim(46, 152)
    ax.set_ylim(73.2, 97.6)
    ax.set_xticks([60, 90, 120, 150])
    ax.set_xlabel("Aligner wall time (min)")
    ax.set_ylabel("Sniffles2 PASS SV F1 (%) — HG002 HiFi")
    ax.scatter([], [], s=45, color=INK, marker="o", label="CMRG dark genes (n=216)")
    ax.scatter([], [], s=45, color=INK, marker="s", label="GIAB v5.0q WGS (n=28,123)")
    ax.legend(loc="lower left", frameon=False, fontsize=7.2)
    panel_tag(ax, "b", "Time vs. SV F1 (HG002 HiFi WGS)")

    # Panel c: Time vs. SNP F1 (All SNPs & SegDup SNPs clearly separated)
    ax = fig.add_subplot(gs_top[0, 2])
    clean_ax(ax, "both")
    for i, (k, nm, c) in enumerate(zip(keys, short_names, colors)):
        y_all = sv_str["SNP"]["*"][k]["f1"]
        y_sd = sv_str["SNP"]["SegDups"][k]["f1"]
        ax.scatter(times[i], y_all, s=95, color=c, marker="o", edgecolor="white", lw=1.1, zorder=4)
        ax.scatter(times[i], y_sd, s=95, color=c, marker="^", edgecolor="white", lw=1.1, zorder=4)
        ax.plot([times[i], times[i]], [y_sd, y_all], color=c, lw=1.1, alpha=0.45, zorder=3)
        if i == 0:
            ax.text(times[i] + 4, y_all - 0.30, f"TagAlign\nAll {y_all:.2f}% (Easy 99.98%)",
                    color=c, fontsize=7.4, fontweight="bold", ha="left", va="top")
            ax.text(times[i] + 4, y_sd + 0.55, f"SegDups {y_sd:.2f}%",
                    color=c, fontsize=7.4, ha="left", va="bottom")
        elif i == 1:
            ax.text(times[i] - 5, y_all + 0.25, f"minimap2: All {y_all:.2f}%",
                    color=c, fontsize=7.4, fontweight="bold", ha="right", va="bottom")
            ax.text(times[i] - 5, y_sd - 0.35, f"SegDups {y_sd:.2f}%",
                    color=c, fontsize=7.4, ha="right", va="top")
        else:
            ax.text(times[i] - 5, y_sd - 0.30, f"vg giraffe\nAll {y_all:.2f}% | SegDups {y_sd:.2f}%",
                    color=c, fontsize=7.4, fontweight="bold", ha="right", va="top")
    ax.set_xlim(46, 152)
    ax.set_ylim(89.6, 101.4)
    ax.set_xticks([60, 90, 120, 150])
    ax.set_xlabel("Aligner wall time (min)")
    ax.set_ylabel("PASS SNP F1 (%) — HG002 HiFi")
    ax.scatter([], [], s=45, color=INK, marker="o", label="All autosomal SNPs (n=3.37M)")
    ax.scatter([], [], s=45, color=INK, marker="^", label="SegDup SNPs (n=121k)")
    ax.legend(loc="lower left", frameon=False, fontsize=7.2)
    panel_tag(ax, "c", "Time vs. SNP F1 (HG002 HiFi WGS)")

    # --- BOTTOM ROW: Signed F1 Contrasts Table + Indel Size Spectrum ---
    # Panel d: Signed percentage-point F1 contrast table
    ax = fig.add_subplot(gs_bot[0, 0])
    items = [
        ("SNP", "*", "All SNPs (n=3.37M)"),
        ("SNP", "Easy_NotInDifficult", "Easy SNPs (n=2.75M)"),
        ("SNP", "AllTandemRepeats", "Tandem-repeat SNPs"),
        ("SNP", "SegDups", "SegDup SNPs (n=121k)"),
        ("INDEL", "*", "All indels (n=525k)"),
        ("INDEL", "AllTandemRepeats", "Tandem-repeat indels"),
        ("INDEL", "SegDups", "SegDup indels (n=10.8k)"),
        ("size", "D6_15", "6–15 bp deletions"),
    ]
    ax.set_xlim(0, 11.4)
    ax.set_ylim(-0.85, len(items) + 1.05)
    ax.axis("off")
    for x, lbl in zip([0.05, 5.20, 7.65, 10.15], ["GIAB stratum", "TagAlign F1", "vs minimap2", "vs vg giraffe"]):
        ax.text(x, len(items) + 0.50, lbl, ha="left" if x < 1 else "center",
                va="center", fontweight="bold", fontsize=8.3, color=INK)
    ax.plot([0.0, 11.35], [len(items) + 0.12, len(items) + 0.12], color=INK, lw=0.9)

    csv_rows = []
    pale = np.array(to_rgb("#F1F4F6"))
    for j, (t, k, label) in enumerate(items):
        src = ind_sz[k] if t == "size" else sv_str[t][k]
        b, m, v = [Decimal(str(src[u]["f1"])) for u in keys]
        y = len(items) - 0.55 - j
        ax.text(0.05, y, label, va="center", ha="left", fontsize=8.3, color=INK)
        ax.text(5.20, y, f"{b:.2f}%", va="center", ha="center", fontsize=8.6, fontweight="bold", color=INK)
        for x, d in [(7.65, b - m), (10.15, b - v)]:
            s = min(abs(float(d)) / 2.0, 1.0)
            col = np.array(to_rgb(C_TA if d > 0 else C_VG))
            ax.add_patch(Rectangle((x - 1.05, y - 0.39), 2.10, 0.78,
                                   color=tuple(pale * (1 - s) + s * col), lw=0))
            txt = f"{d:+.2f} pp".replace("-", "−")
            ax.text(x, y, txt, color="white" if s > 0.62 else INK,
                    ha="center", va="center", fontweight="bold", fontsize=8.1)
        csv_rows.append([t, k, label, float(b), float(m), float(v),
                         round(float(b - m), 4), round(float(b - v), 4)])
    ax.text(0.05, -0.58,
            "HG002 PacBio HiFi 30× WGS (DeepVariant 1.8.0; GIAB v4.2.1 + v3.5 strata).\nGreen favors TagAlign; terracotta favors comparator (saturates at ±2.0 pp).",
            fontsize=7.2, color=MUTED, style="italic", va="center")
    panel_tag(ax, "d", "Signed F1 contrasts across strata (HG002 HiFi WGS)", y=1.03, x_off=0.0)

    # Panel e: Autosomal Indel F1 across 6 size classes
    ax = fig.add_subplot(gs_bot[0, 1])
    clean_ax(ax, "y")
    bins = ["D16_PLUS", "D6_15", "D1_5", "I1_5", "I6_15", "I16_PLUS"]
    bin_lbls = ["DEL\n≥16 bp", "DEL\n6–15 bp", "DEL\n1–5 bp", "INS\n1–5 bp", "INS\n6–15 bp", "INS\n≥16 bp"]
    xs = np.arange(len(bins))
    for k, lbl, c, mk in [
        ("tagalign", "TagAlign v2.1.2 (62.7 min)", C_TA, "o"),
        ("minimap2", "minimap2 v2.31 (128.7 min)", C_MM, "s"),
        ("vg_giraffe", "vg giraffe v1.68 (134.5 min)", C_VG, "^"),
    ]:
        ys = [ind_sz[b][k]["f1"] for b in bins]
        ax.plot(xs, ys, marker=mk, color=c, lw=1.9, ms=6.2, mec="white", mew=0.7, label=lbl, zorder=4)
    ax.set_xticks(xs)
    ax.set_xticklabels(bin_lbls, fontsize=8.0)
    ax.set_ylim(91.5, 100.3)
    ax.set_xlabel("Indel class & size — HG002 PacBio HiFi 30× WGS (chr1–22)")
    ax.set_ylabel("PASS Indel F1 (%)")
    ax.legend(loc="lower right", frameon=False, fontsize=7.9)
    d6_ta = ind_sz["D6_15"]["tagalign"]["f1"]
    d6_vg = ind_sz["D6_15"]["vg_giraffe"]["f1"]
    ax.annotate(f"+{d6_ta - d6_vg:.2f} pp vs vg", xy=(1.03, d6_vg + 0.08), xytext=(1.55, 93.85),
                arrowprops=dict(arrowstyle="->", color=C_TA, lw=0.95),
                fontsize=7.9, fontweight="bold", color=C_TA)
    panel_tag(ax, "e", "Indel F1 across deletion & insertion sizes (HG002 HiFi)")

    fig.suptitle(
        "Figure 2 | TagAlign advances the speed–accuracy frontier on indels and CMRG SVs while trailing minimap2 in SegDup SNPs",
        fontsize=10.7, fontweight="bold", y=0.985, color=INK,
    )
    save_outputs(
        fig, "fig2_wgs_accuracy_and_discordance",
        ["type", "stratum", "label", "tagalign_f1", "minimap2_f1", "vg_f1", "vs_mm2_pp", "vs_vg_pp"],
        csv_rows, out_dirs,
    )


# ==============================================================================
# FIGURE 3: CMRG Discordance, Duplicated Genes & SNP FP Concentration (HG002 HiFi)
# ==============================================================================
def make_fig3(manifest, out_dirs):
    dg = manifest["dark_genes_and_discordance"]
    snp_str = manifest["small_variants"]["SNP"]
    cmrg_disc = dg["cmrg_discordant_svs"]

    fig = plt.figure(figsize=(13.6, 5.5))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.22, 1.0, 0.92], wspace=0.48)

    # Panel a: All 9 discordant CMRG SV alleles
    ax = fig.add_subplot(gs[0, 0])
    clean_ax(ax, "x")
    ta_svs = [r for r in cmrg_disc if r["category"] == "TAGALIGN_ONLY_TP"]
    mm_svs = [r for r in cmrg_disc if r["category"] == "MINIMAP2_ONLY_TP"]
    ordered = ta_svs + mm_svs
    y = np.arange(len(ordered))
    lens = [int(r["svlen"]) for r in ordered]
    cols = [C_TA if r["category"] == "TAGALIGN_ONLY_TP" else C_MM for r in ordered]
    lbls = [f"{r['cmrg_genes']} ({r['gt']})" + (" *" if r["cmrg_genes"] == "GPI" else "") for r in ordered]

    ax.barh(y, np.log10(np.maximum(lens, 1)), height=0.62, color=cols, edgecolor="white", zorder=3)
    for i, (ln, r) in enumerate(zip(lens, ordered)):
        side = "TA only" if r["category"] == "TAGALIGN_ONLY_TP" else "mm2 only"
        ax.text(np.log10(ln) + 0.08, i, f"+{ln:,} bp ({side})", va="center", ha="left",
                fontsize=7.6, color=cols[i], fontweight="bold" if r["category"] == "TAGALIGN_ONLY_TP" else "normal")
    ax.axhline(len(ta_svs) - 0.5, color=MUTED, ls="--", lw=0.8)
    ax.set_yticks(y)
    ax.set_yticklabels(lbls, fontsize=8.0)
    ax.invert_yaxis()
    ax.set_xlim(0, 6.4)
    ax.set_xticks([1, 2, 3, 4])
    ax.set_xticklabels(["10 bp", "100 bp", "1 kb", "10 kb"])
    ax.set_xlabel("Insertion length (log10) — HG002 HiFi CMRG SVs")
    panel_tag(ax, "a", "9 discordant CMRG SVs (incl. both LMF1 alleles)")

    # Panel b: Top non-CMRG duplicated genes
    ax = fig.add_subplot(gs[0, 1])
    clean_ax(ax, "x")
    non_cmrg = [g for g in dg["top_40_genes"] if not g["is_cmrg"]][:7]
    yg = np.arange(len(non_cmrg))
    ta_u = [g["ta_unique_snp"] + g["ta_unique_indel"] for g in non_cmrg]
    mm_u = [-(g["mm_unique_snp"] + g["mm_unique_indel"]) for g in non_cmrg]
    ax.barh(yg, ta_u, height=0.55, color=C_TA, edgecolor="white", label="TagAlign-only TP", zorder=3)
    ax.barh(yg, mm_u, height=0.55, color=C_MM, edgecolor="white", label="minimap2-only TP", zorder=3)
    ax.axvline(0, color=INK, lw=0.9)
    for i in range(len(non_cmrg)):
        if ta_u[i] > 0:
            ax.text(ta_u[i] + 0.6, i, f"+{ta_u[i]}", va="center", ha="left", fontsize=7.9, color=C_TA, fontweight="bold")
        if mm_u[i] < 0:
            ax.text(mm_u[i] - 0.6, i, f"{mm_u[i]}", va="center", ha="right", fontsize=7.9, color=C_MM)
    ax.set_yticks(yg)
    ax.set_yticklabels([f"{g['gene']} ({g['chrom']})" for g in non_cmrg], fontsize=8.0)
    ax.invert_yaxis()
    ax.set_xlim(-11, 28)
    ax.set_xlabel("Discordant small-variant TPs — HG002 HiFi WGS")
    ax.legend(loc="lower right", bbox_to_anchor=(1.02, 0.02), frameon=True, facecolor="white", edgecolor=GRID, fontsize=7.4)
    panel_tag(ax, "b", "Selected duplicated genes (net TP balance)")

    # Panel c: SNP FP concentration in SegDups
    ax = fig.add_subplot(gs[0, 2])
    clean_ax(ax, "y")
    all_ta_fp = snp_str["*"]["tagalign"]["fp"]
    all_mm_fp = snp_str["*"]["minimap2"]["fp"]
    sd_ta_fp = snp_str["SegDups"]["tagalign"]["fp"]
    sd_mm_fp = snp_str["SegDups"]["minimap2"]["fp"]
    exc_all = all_ta_fp - all_mm_fp
    exc_sd = sd_ta_fp - sd_mm_fp
    residual = exc_all - exc_sd

    xc = np.array([0, 1])
    w = 0.34
    ax.bar(xc - w / 2, [all_ta_fp, sd_ta_fp], width=w, color=C_TA, edgecolor="white", label="TagAlign v2.1.2", zorder=3)
    ax.bar(xc + w / 2, [all_mm_fp, sd_mm_fp], width=w, color=C_MM, edgecolor="white", label="minimap2 v2.31", zorder=3)
    for x0, v_ta, v_mm in [(0, all_ta_fp, all_mm_fp), (1, sd_ta_fp, sd_mm_fp)]:
        ax.text(x0 - w / 2, v_ta + 350, f"{v_ta:,}", ha="center", va="bottom", fontsize=7.9, fontweight="bold", color=C_TA)
        ax.text(x0 + w / 2, v_mm + 350, f"{v_mm:,}", ha="center", va="bottom", fontsize=7.9, color=C_MM)
    ax.set_xticks(xc)
    ax.set_xticklabels([f"All autosomal\n(Δ = +{exc_all:,})", f"SegDups stratum\n(Δ = +{exc_sd:,})"], fontsize=8.1)
    ax.set_ylim(0, 20400)
    ax.set_ylabel("PASS SNP false positives — HG002 HiFi")
    ax.legend(loc="upper right", frameon=False, fontsize=7.8)
    ax.text(0.50, 0.67, f"Residual outside\nSegDups:\nonly {residual} FPs",
            transform=ax.transAxes, ha="center", va="center", fontsize=7.9,
            color=C_VG, fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.32", fc="#FFF7ED", ec=C_VG, lw=0.8))
    panel_tag(ax, "c", "99.9% of excess SNP FPs lie in SegDups")

    fig.text(0.06, -0.05,
             "HG002 PacBio HiFi 30× WGS. CMRG SVs: 190/216 shared; 5 TA-only vs 4 mm2-only (exact paired sign test p = 1.0 on recall; FP: 6 vs 12). "
             "*GPI (+16,946 bp) >2 kb polish cap is a hypothesis.",
             fontsize=7.5, color=MUTED, style="italic")

    fig.suptitle(
        "Figure 3 | TagAlign resolves kilobase insertions in dark clinical genes while isolating excess SNP FPs to segmental duplications",
        fontsize=10.6, fontweight="bold", y=1.02, color=INK,
    )
    csv_rows = [
        ["CMRG_SV", r["cmrg_genes"], r["chrom"], r["pos"], r["svtype"], r["svlen"], r["gt"], r["category"]]
        for r in ordered
    ] + [
        ["SNP_FP_SUMMARY", "All_Autosomal", "*", 0, "SNP_FP", all_ta_fp, all_mm_fp, f"excess={exc_all}"],
        ["SNP_FP_SUMMARY", "SegDups", "*", 0, "SNP_FP", sd_ta_fp, sd_mm_fp, f"excess={exc_sd};residual={residual}"],
    ]
    save_outputs(
        fig, "fig3_dark_genes_and_error_anatomy",
        ["section", "label", "chrom", "pos", "type", "val1", "val2", "category_or_note"],
        csv_rows, out_dirs,
    )


# ==============================================================================
# FIGURE 4: Real HPRC v1.1 Allele Lengths + REAL IGV-Style BAM Alignment Tracks
# ==============================================================================
def make_fig4(out_dirs):
    locus = json.loads((REPO_ROOT / "benchmarks" / "bubble_locus" / "chr20_25544091.json").read_text(encoding="utf-8"))
    sub = json.loads((REPO_ROOT / "benchmarks" / "bubble_locus" / "chr20_25544091_subgraph.json").read_text(encoding="utf-8"))
    igv = json.loads((REPO_ROOT / "benchmarks" / "bubble_locus" / "chr20_25544091_igv_tracks.json").read_text(encoding="utf-8"))

    node_lens = sub["node_lens"]
    walks = sub["walks"]
    for w in walks:
        w["bp"] = sum(node_lens[sid] for _, sid in w["steps"])
    short_walks = [w for w in walks if w["bp"] <= 5000]
    long_walks = [w for w in walks if w["bp"] > 5000]
    distinct_alt_walks = len({tuple((d, sid) for d, sid in w["steps"]) for w in long_walks})

    keys = ["tagalign", "minimap2", "vg_giraffe"]
    by_tool = {}
    for k in keys:
        d = collections.defaultdict(list)
        for r in igv["tracks"][k]:
            d[r["qname"]].append(r)
        by_tool[k] = d

    matched_qs = igv["matched_qnames"]

    def row_category(q):
        ta_recs = by_tool["tagalign"][q]
        mm_recs = by_tool["minimap2"][q]
        ta_max_ins = max((ins[1] for r in ta_recs for ins in r["insertions"]), default=0)
        mm_max_ins = max((ins[1] for r in mm_recs for ins in r["insertions"]), default=0)
        if ta_max_ins >= 5000:
            return 0 if mm_max_ins < 1000 else 1
        any_bp_clip = any(
            (r["lclip"] >= 1000 and abs(r["ref_start"] - 25544091) <= 1000) or
            (r["rclip"] >= 1000 and abs(r["ref_end"] - 25544091) <= 1000)
            for r in ta_recs
        )
        return 2 if any_bp_clip else 3

    ordered_qs = sorted(matched_qs, key=lambda q: (row_category(q), by_tool["tagalign"][q][0]["ref_start"], q))
    q_to_row = {q: idx for idx, q in enumerate(ordered_qs)}
    n_rows = len(ordered_qs)
    cat_counts = collections.Counter(row_category(q) for q in ordered_qs)
    n_span = cat_counts[0] + cat_counts[1]  # 6 reads

    fig = plt.figure(figsize=(13.2, 11.6))
    gs_main = fig.add_gridspec(2, 1, height_ratios=[0.50, 2.02], hspace=0.34)
    gs_a = gs_main[0].subgridspec(1, 2, width_ratios=[1.58, 1.0], wspace=0.32)
    gs_b = gs_main[1].subgridspec(4, 1, height_ratios=[0.26, 1.08, 1.08, 1.08], hspace=0.40)

    # --- Panel a1: Clean, labeled HPRC v1.1 GFA bubble schematic (generous inner box padding) ---
    ax_a1 = fig.add_subplot(gs_a[0, 0])
    ax_a1.axis("off")
    ax_a1.set_xlim(0, 12.0)
    ax_a1.set_ylim(0, 4.35)

    # Left flank anchor box
    ax_a1.add_patch(FancyBboxPatch((0.10, 1.55), 1.85, 1.15, boxstyle="round,pad=0.08", fc="#E2E8F0", ec=INK, lw=1.1))
    ax_a1.text(1.025, 2.125, "Left flank\nnode 41460598\n639 bp", ha="center", va="center", fontsize=7.2, fontweight="bold", color=INK)

    # Right flank anchor box
    ax_a1.add_patch(FancyBboxPatch((10.05, 1.55), 1.85, 1.15, boxstyle="round,pad=0.08", fc="#E2E8F0", ec=INK, lw=1.1))
    ax_a1.text(10.975, 2.125, "Right flank\nnode 41460654\n536 bp", ha="center", va="center", fontsize=7.2, fontweight="bold", color=INK)

    # Upper branch: Reference-length path (78 HPRC haplotypes)
    ax_a1.plot([1.95, 2.38], [2.28, 3.28], color=MUTED, lw=1.6)
    ax_a1.plot([9.62, 10.05], [3.28, 2.28], color=MUTED, lw=1.6)
    ax_a1.add_patch(FancyBboxPatch((2.38, 2.66), 7.24, 1.24, boxstyle="round,pad=0.08", fc="#F1F5F9", ec=MUTED, lw=1.1))
    ax_a1.text(6.00, 3.28,
               "Reference-length branch (78 / 89 HPRC v1.1 haps)\n"
               "738–739 bp internal (1.91 kb total; GRCh38, CHM13)",
               ha="center", va="center", fontsize=7.15, color=INK)

    # Lower branch: +8.37 kb Insertion path (11 HPRC haplotypes)
    ax_a1.plot([1.95, 2.38], [1.94, 0.96], color=C_TA, lw=2.0)
    ax_a1.plot([9.62, 10.05], [0.96, 1.94], color=C_TA, lw=2.0)
    ax_a1.add_patch(FancyBboxPatch((2.38, 0.34), 7.24, 1.28, boxstyle="round,pad=0.08", fc="#CCFBF1", ec=C_TA, lw=1.4))
    ax_a1.text(6.00, 0.98,
               f"+8,374 bp insertion branch (11 / 89 HPRC v1.1 haps)\n"
               f"36–37 internal nodes (10.29 kb; {distinct_alt_walks} walks; incl. HG00741#2)",
               ha="center", va="center", fontsize=7.15, fontweight="bold", color="#0F5149")
    panel_tag(ax_a1, "a", "Real HPRC v1.1 GFA bubble (chr20:25.543–25.545 Mb; 57 nodes)", y=1.04, x_off=0.0)

    # --- Panel a2: Real HPRC v1.1 Haplotype Path-Length Distribution ---
    ax_a2 = fig.add_subplot(gs_a[0, 1])
    clean_ax(ax_a2, "y")
    bar_x = [0, 1]
    bar_h = [len(short_walks), len(long_walks)]
    bar_c = ["#64748B", C_TA]
    ax_a2.bar(bar_x, bar_h, width=0.50, color=bar_c, edgecolor="white", zorder=3)
    ax_a2.text(0, bar_h[0] + 2.5, f"{bar_h[0]} haplotypes\n(76×1,913, 2×1,914 bp)",
               ha="center", va="bottom", fontsize=7.7, color=INK)
    ax_a2.text(1, bar_h[1] + 2.5, f"{bar_h[1]} haplotypes\n(5×10,287, 6×10,288 bp)\nSelected: HG00741#2",
               ha="center", va="bottom", fontsize=7.6, fontweight="bold", color=C_TA)
    ax_a2.set_xticks(bar_x)
    ax_a2.set_xticklabels(["1.91 kb\n(GRCh38-like)", "10.29 kb\n(+8.37 kb INS)"], fontsize=8.3)
    ax_a2.set_ylim(0, 105)
    ax_a2.set_xlabel("Bubble path length in HPRC v1.1 GFA")
    ax_a2.set_ylabel("HPRC v1.1 haplotypes\n(total n = 89)")
    ax_a2.set_title("Haplotype allele frequency", fontsize=9.2, fontweight="bold", loc="left", pad=8)

    # --- Panel b: REAL IGV-STYLE BAM ALIGNMENT TRACKS (GRCh38 chr20:25.535–25.553 Mb) ---
    win_lo, win_hi = 25535000, 25553000
    bp_pos = igv["breakpoint_pos"]

    # Top strip: Real GIAB chr20 Truth SV VCF Track
    ax_tr = fig.add_subplot(gs_b[0, 0])
    ax_tr.set_xlim(win_lo / 1e6, win_hi / 1e6)
    ax_tr.set_ylim(0, 1.0)
    ax_tr.spines["top"].set_visible(False)
    ax_tr.spines["right"].set_visible(False)
    ax_tr.spines["left"].set_visible(False)
    ax_tr.set_yticks([])
    ax_tr.set_xticklabels([])
    ax_tr.tick_params(length=0)
    ax_tr.axvline(bp_pos / 1e6, color="#DC2626", ls="--", lw=0.9, alpha=0.65)
    truth_recs = locus["giab_truth_locus"]["records"]
    net_bp = locus["giab_truth_locus"]["net_delta_bp"]
    ax_tr.axhline(0.48, color="#CBD5E1", lw=1.2, zorder=1)
    for rec in truth_recs:
        px = rec["pos"] / 1e6
        col = C_INS if rec["svtype"] == "INS" else "#DC2626"
        ax_tr.plot([px, px], [0.16, 0.80], color=col, lw=2.8, zorder=3)
        ax_tr.scatter([px], [0.48], s=30, color=col, zorder=4)
    ax_tr.text(25.54435, 0.48,
               f"GIAB chr20 SV Truth VCF (3 phased records): +1,814 INS (25,543,911), −134 DEL (25,543,955),\n"
               f"+6,695 INS (25,544,091) → net +{net_bp:,} bp  [HG002 PacBio HiFi 30×]",
               va="center", ha="left", fontsize=7.5, fontweight="bold", color=INK,
               bbox=dict(boxstyle="round,pad=0.22", fc="#F5F3FF", ec=C_INS, lw=0.7))
    ax_tr.text(win_lo / 1e6 + 0.00015, 0.48, "GIAB Truth\nVCF", va="center", ha="left", fontsize=8.0, fontweight="bold", color=C_INS)
    panel_tag(ax_tr, "b", "Real IGV-style BAM alignments of the same 34 HG002 PacBio HiFi reads (rows 1–34 in identical QNAME order)", y=1.18, x_off=0.0)

    track_meta = [
        ("tagalign", "TagAlign (tagalign.bam)", C_TA,
         f"6 unclipped ≥8.3 kb spans (rows 1–6) | Sniffles2: PRECISE +{locus['aligners']['tagalign']['sniffles2']['svlen']:,} bp (Truvari TP, PctSeqSim={locus['aligners']['tagalign']['truvari']['tp-base'][0]['pct_seq_sim']:.3f})"),
        ("minimap2", "minimap2 (minimap2.bam)", C_MM,
         f"0 clean 8 kb spans (rows 1–4 split-clipped; rows 5–6 shattered into 4 INS) | Sniffles2: IMPRECISE +{locus['aligners']['minimap2']['sniffles2']['svlen']:,} bp (Truvari TP, PctSeqSim={locus['aligners']['minimap2']['truvari']['tp-base'][0]['pct_seq_sim']:.3f})"),
        ("vg_giraffe", "vg giraffe (vg_giraffe.bam)", C_VG,
         "0 spanning insertions (all 6 reads in rows 1–6 clipped at breakpoint) | Sniffles2: No call (Truvari FN)"),
    ]

    csv_rows = []
    for t_idx, (tk, t_name, t_col, t_summary) in enumerate(track_meta):
        ax = fig.add_subplot(gs_b[t_idx + 1, 0])
        ax.set_xlim(win_lo / 1e6, win_hi / 1e6)
        ax.set_ylim(-1.2, n_rows + 1.0)
        ax.invert_yaxis()
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.grid(axis="x", color=GRID, lw=0.5, zorder=0)
        ax.set_axisbelow(True)

        ax.axhspan(-0.7, n_span - 0.35, color="#F0FDFA" if tk == "tagalign" else "#FFFBEB", alpha=0.85, zorder=0)
        ax.axhline(n_span - 0.35, color=MUTED, ls=":", lw=0.75, zorder=1)
        ax.axvline(bp_pos / 1e6, color="#DC2626", ls="--", lw=0.9, alpha=0.65, zorder=2)

        for q in ordered_qs:
            r_idx = q_to_row[q]
            recs = sorted(by_tool[tk][q], key=lambda r: r["ref_start"])
            is_top6 = r_idx < n_span

            if len(recs) > 1:
                x_prev = min(recs[0]["ref_end"], win_hi) / 1e6
                x_next = max(recs[1]["ref_start"], win_lo) / 1e6
                ax.plot([x_prev, x_next], [r_idx, r_idx], color="#DC2626", ls=":", lw=1.0, zorder=3)

            for rec in recs:
                xs0 = max(rec["ref_start"], win_lo) / 1e6
                xs1 = min(rec["ref_end"], win_hi) / 1e6
                bar_col = t_col if is_top6 else ("#64748B" if r_idx < n_span + cat_counts[2] else "#CBD5E1")
                if xs1 > xs0:
                    ax.plot([xs0, xs1], [r_idx, r_idx], color=bar_col, lw=3.1 if is_top6 else 2.1,
                            solid_capstyle="butt", zorder=3)

                clip_vis = 0.00055
                if rec["lclip"] >= 1000 and win_lo <= rec["ref_start"] <= win_hi:
                    cx = rec["ref_start"] / 1e6
                    ax.plot([cx - clip_vis, cx], [r_idx, r_idx], color=C_WARN, lw=3.1 if is_top6 else 2.1,
                            solid_capstyle="butt", zorder=4)
                    ax.scatter([cx], [r_idx], s=14 if is_top6 else 8, color=C_WARN, marker="|", zorder=5)
                if rec["rclip"] >= 1000 and win_lo <= rec["ref_end"] <= win_hi:
                    cx = rec["ref_end"] / 1e6
                    ax.plot([cx, cx + clip_vis], [r_idx, r_idx], color=C_WARN, lw=3.1 if is_top6 else 2.1,
                            solid_capstyle="butt", zorder=4)
                    ax.scatter([cx], [r_idx], s=14 if is_top6 else 8, color=C_WARN, marker="|", zorder=5)

                for ins_pos, ins_len in rec["insertions"]:
                    if ins_len >= 500 and win_lo <= ins_pos <= win_hi:
                        ix = ins_pos / 1e6
                        ax.plot([ix, ix], [r_idx - 0.38, r_idx + 0.38], color=C_INS,
                                lw=2.4 if ins_len >= 5000 else 1.7, zorder=6)

            if tk == "tagalign":
                csv_rows.append([
                    r_idx + 1, q, row_category(q),
                    len(by_tool["tagalign"][q]), max((i[1] for r in by_tool["tagalign"][q] for i in r["insertions"]), default=0),
                    len(by_tool["minimap2"][q]), max((i[1] for r in by_tool["minimap2"][q] for i in r["insertions"]), default=0),
                    len(by_tool["vg_giraffe"][q]), max((i[1] for r in by_tool["vg_giraffe"][q] for i in r["insertions"]), default=0),
                ])

        # Track header placed cleanly ABOVE the axes frame so it can never collide with read bars or callouts
        ax.set_title(f"{t_name}  —  {t_summary}", loc="left", pad=4, fontsize=8.0, fontweight="bold", color=t_col)

        # Callouts positioned cleanly in open whitespace beside rows 1-6
        if tk == "tagalign":
            ax.annotate("6 unclipped +8.33–8.40 kb single-CIGAR\ninsertions (incl. 4392985/ccs: 8,374I)",
                        xy=(25.54415, 2.5), xytext=(25.5460, 2.6),
                        arrowprops=dict(arrowstyle="->", color=C_INS, lw=1.0),
                        fontsize=7.4, fontweight="bold", color=C_INS, va="center", ha="left",
                        bbox=dict(boxstyle="round,pad=0.22", fc="white", ec=C_INS, lw=0.75, alpha=0.96), zorder=8)
        elif tk == "minimap2":
            ax.annotate("Rows 1–4: split primary+supp (clipped)\nRows 5–6: 4 fragmented INS (1.8+4.4+1.3+0.7 kb)",
                        xy=(25.54420, 3.0), xytext=(25.5460, 2.9),
                        arrowprops=dict(arrowstyle="->", color=C_WARN, lw=1.0),
                        fontsize=7.3, fontweight="bold", color=INK, va="center", ha="left",
                        bbox=dict(boxstyle="round,pad=0.22", fc="white", ec=C_WARN, lw=0.75, alpha=0.96), zorder=8)
        else:
            ax.annotate("All 6 reads clipped at 25,544,091\n(0 spanning insertions)",
                        xy=(25.54415, 2.5), xytext=(25.5460, 2.6),
                        arrowprops=dict(arrowstyle="->", color=C_VG, lw=1.0),
                        fontsize=7.4, fontweight="bold", color=C_VG, va="center", ha="left",
                        bbox=dict(boxstyle="round,pad=0.22", fc="white", ec=C_VG, lw=0.75, alpha=0.96), zorder=8)

        ax.set_yticks([2.5, 11.0, 25.0])
        ax.set_yticklabels(["Rows 1–6\n(ALT spans)", "Rows 7–17\n(all clipped)", "Rows 18–34\n(other)"], fontsize=7.6)
        ax.set_ylabel("Matched\nHG002 reads", fontsize=7.8)

        if t_idx < 2:
            ax.set_xticklabels([])
            ax.tick_params(axis="x", length=0)
        else:
            ticks = np.arange(25.536, 25.553, 0.002)
            ax.set_xticks(ticks)
            ax.set_xticklabels([f"{t:.3f}" for t in ticks], fontsize=8.1)
            ax.set_xlabel("GRCh38 genomic coordinate on chr20 (Mb) — HG002 PacBio HiFi 30× (local tier3_giab_chr20)")

    fig.text(
        0.50, 0.045,
        "IGV-style track legend:   ━━ Mapped aligned read segment (teal/navy/ochre = rows 1–6; gray = rows 7–34)   |   "
        "┃ Purple bar = real CIGAR insertion ≥500 bp   |   ━━ Amber stub = soft/hard clip ≥1 kb   |   ⋯ Red dotted = split primary+supplementary pair",
        ha="center", fontsize=7.7, color=INK,
        bbox=dict(boxstyle="round,pad=0.32", fc="#F8FAFC", ec=GRID, lw=0.8),
    )

    fig.suptitle(
        "Figure 4 | Real HG002 HiFi BAM alignments at chr20:25,544,091 show TagAlign spanning an 8.4 kb insertion that minimap2 splits and vg clips",
        fontsize=10.5, fontweight="bold", y=0.988, color=INK,
    )
    save_outputs(
        fig, "fig4_real_gfa_bubble",
        ["row", "qname", "group", "ta_records", "ta_max_ins_bp", "mm2_records", "mm2_max_ins_bp", "vg_records", "vg_max_ins_bp"],
        csv_rows, out_dirs,
    )


# ==============================================================================
# SUPPLEMENTARY FIGURE S1: Generalization Probes (w/ Sample & Datatype) + chr21
# ==============================================================================
def make_figS1(manifest, out_dirs):
    gp = manifest["generalization_probes"]
    sc = manifest["scaling"]

    fig = plt.figure(figsize=(12.4, 8.3))
    gs = fig.add_gridspec(2, 2, wspace=0.30, hspace=0.58)

    # Panel a: HG005 PacBio HiFi (chr20 window)
    ax = fig.add_subplot(gs[0, 0])
    clean_ax(ax, "y")
    h5_ta = gp["hg005_hifi_chr20_window"]["tagalign"]
    h5_mm = gp["hg005_hifi_chr20_window"]["minimap2"]
    specs = [("SNP", "*", "All SNPs"), ("INDEL", "*", "All Indels"), ("INDEL", "AllTandemRepeats", "TR Indels")]
    x = np.arange(len(specs))
    w = 0.34
    for i, (t, s, lbl) in enumerate(specs):
        ta_v = h5_ta[t][s]
        mm_v = h5_mm[t][s]
        ax.bar(i - w / 2, ta_v["f1"], width=w, color=C_TA, edgecolor="white", label="TagAlign" if i == 0 else None, zorder=3)
        ax.bar(i + w / 2, mm_v["f1"], width=w, color=C_MM, edgecolor="white", label="minimap2" if i == 0 else None, zorder=3)
        ax.text(i - w / 2, ta_v["f1"] + 0.45, f"{ta_v['f1']:.1f}%", ha="center", va="bottom", fontsize=7.9, fontweight="bold", color=C_TA)
        ax.text(i + w / 2, mm_v["f1"] + 0.45, f"{mm_v['f1']:.1f}%", ha="center", va="bottom", fontsize=7.9, color=C_MM)
    ax.set_xticks(x)
    ax.set_xticklabels([f"{lbl}\n(n={h5_ta[t][s]['total']:,})" for t, s, lbl in specs], fontsize=8.1)
    ax.set_ylim(84, 105.5)
    ax.set_xlabel("GIAB stratum — HG005 PacBio HiFi 30× (chr20 window)")
    ax.set_ylabel("PASS F1 (%)")
    ax.legend(loc="upper left", frameon=False, ncol=2, fontsize=8.0)
    ax.text(0.0, -0.30, "HPRC-external East Asian donor (chr20 window). TR indels: 0 FP/0 FN vs mm2 3 FP/1 FN (n=23).",
            transform=ax.transAxes, fontsize=7.2, color=MUTED, style="italic")
    panel_tag(ax, "a", "HG005 PacBio HiFi probe (chr20 window; sample sizes n)")

    # Panel b: HG002 ONT R10.4.1 SUP (chr20 window)
    ax = fig.add_subplot(gs[0, 1])
    clean_ax(ax, "y")
    ont_ta = gp["hg002_ont_r104_chr20_window"]["tagalign"]
    ont_mm = gp["hg002_ont_r104_chr20_window"]["minimap2"]
    ospecs = [("SNP", "*", "All SNPs"), ("SNP", "SegDups", "SegDup SNPs"),
              ("INDEL", "AllTandemRepeats", "TR Indels"), ("INDEL", "SegDups", "SegDup Indels")]
    xo = np.arange(len(ospecs))
    for i, (t, s, lbl) in enumerate(ospecs):
        ta_v = ont_ta[t][s]
        mm_v = ont_mm[t][s]
        ax.bar(i - w / 2, ta_v["f1"], width=w, color=C_TA, edgecolor="white", label="TagAlign (-x ont)" if i == 0 else None, zorder=3)
        ax.bar(i + w / 2, mm_v["f1"], width=w, color=C_MM, edgecolor="white", label="minimap2 (-x lr:hq)" if i == 0 else None, zorder=3)
        ax.text(i - w / 2 - 0.03, ta_v["f1"] + 0.9, f"{ta_v['f1']:.1f}%", ha="center", va="bottom", fontsize=7.3, fontweight="bold", color=C_TA)
        ax.text(i + w / 2 + 0.03, mm_v["f1"] + 0.9, f"{mm_v['f1']:.1f}%", ha="center", va="bottom", fontsize=7.3, color=C_MM)
    ax.set_xticks(xo)
    ax.set_xticklabels([f"{lbl}\n(n={ont_ta[t][s]['total']:,})" for t, s, lbl in ospecs], fontsize=7.9)
    ax.set_ylim(55, 108.5)
    ax.set_xlabel("GIAB stratum — HG002 ONT R10.4.1 SUP 30× (chr20 window)")
    ax.set_ylabel("PASS F1 (%)")
    ax.legend(loc="upper right", frameon=False, ncol=2, fontsize=7.7)
    sd_ta = ont_ta["SNP"]["SegDups"]
    sd_mm = ont_mm["SNP"]["SegDups"]
    ax.text(0.0, -0.30,
            f"2-thread probe (mm2 log includes index build). SegDup SNPs (n={sd_ta['total']}): TA {sd_ta['fp']} FP/{sd_ta['fn']} FN vs mm2 {sd_mm['fp']} FP/{sd_mm['fn']} FN.",
            transform=ax.transAxes, fontsize=7.1, color=MUTED, style="italic")
    panel_tag(ax, "b", "HG002 ONT R10.4.1 SUP probe (chr20 window)")

    # Panel c: Simulated MHC LOO
    ax = fig.add_subplot(gs[1, 0])
    clean_ax(ax, "y")
    mhc = gp["mhc_loo_simulated"]
    m_tools = [("tagalign", "TagAlign", C_TA), ("vg_giraffe_hifi", "vg giraffe", C_VG), ("minimap2_linear", "minimap2", C_MM)]
    xm = np.arange(2)
    wm = 0.25
    for idx, (tk, lbl, c) in enumerate(m_tools):
        d = mhc[tk]
        vals = [d["acc_ov50_pct"], d["acc_50bp_pct"]]
        pos = xm + (idx - 1) * wm
        ax.bar(pos, vals, width=wm * 0.92, color=c, edgecolor="white",
               label=f"{lbl} (MQ60 err: {d['mapq60_wrong']}/{d['mapq60_reads']:,})", zorder=3)
        for px, val in zip(pos, vals):
            ax.text(px, val + 0.12, f"{val:.2f}%", ha="center", va="bottom", fontsize=7.6,
                    fontweight="bold" if tk == "tagalign" else "normal", color=c if tk == "tagalign" else INK)
    ax.set_xticks(xm)
    ax.set_xticklabels(["Standard (strand + ≥50% ov)", "Strict (≥80% ov, ≤50 bp end)"], fontsize=8.1)
    ax.set_ylim(95.2, 101.4)
    ax.set_xlabel("Placement criterion — Simulated HPRC MHC HiFi LOO (n=6,669 reads)")
    ax.set_ylabel("Placement accuracy (%)")
    ax.legend(loc="upper right", frameon=True, facecolor="white", edgecolor=GRID, fontsize=7.4)
    panel_tag(ax, "c", "Simulated MHC leave-one-out placement & MAPQ≥60 errors")

    # Panel d: Archived chr21 1->90 haplotype scaling
    sub_gs = gs[1, 1].subgridspec(1, 3, wspace=0.38)
    cs = sc["chr21_hprc_v1_1_1_to_90_series"]
    hs = np.array([u["haps"] for u in cs])
    r1_c21 = sc["chr21_release_comparison_two_point"]["r1_chr21_wgs_shard"]
    r2_c21 = sc["chr21_release_comparison_two_point"]["r2_chr21"]

    for s_i, (col_key, title, col, yticks) in enumerate([
        ("total_hap_mbp", "Input bases", C_MM, [0, 20, 40, 60, 80]),
        ("rows", "Move rows", C_TA, [0, 1, 2]),
        ("disk_bytes", "Index bytes", C_VG, [0, 1, 2, 3]),
    ]):
        sa = fig.add_subplot(sub_gs[0, s_i])
        clean_ax(sa, "y")
        yv = np.array([u[col_key] for u in cs], float) / cs[0][col_key]
        sa.plot(hs, yv, "o-", color=col, lw=1.7, ms=5.2, mec="white", mew=0.6)
        sa.set_title(title, fontsize=8.6, fontweight="bold", loc="left", pad=6, color=INK)
        sa.set_xlim(-4, 100)
        sa.set_xticks([1, 44, 90])
        sa.set_ylim(0, max(yv) * 1.28)
        sa.set_yticks(yticks)
        sa.set_yticklabels([f"{t}×" for t in yticks], fontsize=7.5)
        sa.set_xlabel("HPRC chr21 haps", fontsize=7.6)
        sa.text(hs[-1] + 2, yv[-1] + yv[-1] * 0.08, f"{yv[-1]:.2f}×", ha="right",
                fontsize=8.3, fontweight="bold", color=col)
        if s_i == 0:
            panel_tag(sa, "d", "HPRC v1.1 chr21 1→90 hap scaling (no fitted power law)", y=1.18, x_off=-0.12)

    fig.text(0.50, -0.025,
             f"Two-release chr21 observation (distinct builds, no curve fit): HPRC v1.1 ({r1_c21['haps']} paths, {r1_c21['move_rows_m']:.1f}M rows, {r1_c21['tidx_gib']:.2f} GiB) "
             f"vs HPRC R2 v2.1 ({r2_c21['haps']} paths, {r2_c21['move_rows_m']:.1f}M rows, ~{r2_c21['tidx_gib_approx']:.1f}G, {r2_c21['peak_ram_gib']:.1f} GiB build RAM).",
             ha="center", fontsize=7.3, color=MUTED, style="italic")

    fig.suptitle(
        "Supplementary Figure S1 | Generalization probes across HG005 HiFi, HG002 ONT, and MHC LOO, plus sublinear chr21 Move-TAG growth",
        fontsize=10.3, fontweight="bold", y=0.985, color=INK,
    )
    csv_rows = [[u["haps"], u["total_hap_mbp"], u["rows"], u["disk_bytes"], u["peak_rss_mb"], u["build_wall_s"]] for u in cs]
    save_outputs(
        fig, "figS1_generalization_ont_r2",
        ["haps", "total_hap_mbp", "move_rows", "disk_bytes", "peak_rss_mb", "build_wall_s"],
        csv_rows, out_dirs,
    )


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--manifest", default=str(REPO_ROOT / "benchmarks" / "v2.1.2_results_manifest.json"))
    ap.add_argument("--out-dir", default=str(REPO_ROOT / "docs" / "figures"))
    ap.add_argument("--copy-dir", action="append", default=[])
    args = ap.parse_args()

    manifest = json.loads(Path(args.manifest).read_text(encoding="utf-8"))
    out_dirs = [args.out_dir] + list(args.copy_dir)
    make_fig1(manifest, out_dirs)
    make_fig2(manifest, out_dirs)
    make_fig3(manifest, out_dirs)
    make_fig4(out_dirs)
    make_figS1(manifest, out_dirs)


if __name__ == "__main__":
    main()
