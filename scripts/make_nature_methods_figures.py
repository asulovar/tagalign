#!/usr/bin/env python3
"""
Generate the complete publication-grade figure suite for the TagAlign v2.1.2 Technical White Paper.
Every panel uses a declarative 2-3 second takeaway headline, clear plain-English callouts,
colorblind-safe Nature palette, neutral tool naming, and 300 DPI PNG + vector SVG outputs.

Main Figures (4):
  - fig1_wgs_hero.{png,svg}
  - fig2_wgs_accuracy_and_discordance.{png,svg}
  - fig3_dark_genes_and_error_anatomy.{png,svg}
  - fig4_real_gfa_bubble.{png,svg}
Supplementary Figure S1 (regional generalization):
  - figS1_generalization_ont_r2.{png,svg}
"""

import argparse
import collections
import json
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as patches
from matplotlib.path import Path
import numpy as np

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 8.4,
    "axes.titlesize": 9.3,
    "axes.titleweight": "bold",
    "axes.labelsize": 8.4,
    "xtick.labelsize": 7.7,
    "ytick.labelsize": 7.7,
    "legend.fontsize": 7.5,
    "axes.linewidth": 0.75,
    "axes.edgecolor": "#334155",
    "xtick.color": "#334155",
    "ytick.color": "#334155",
    "text.color": "#0F172A",
    "svg.fonttype": "none",
    "pdf.fonttype": 42,
})

# Colorblind-safe palette
C_TA = "#0F766E"        # TagAlign v2.1.2 (deep teal)
C_TA_MID = "#14B8A6"
C_TA_LIGHT = "#CCFBF1"
C_MM2 = "#D97706"       # minimap2 v2.31 (warm amber)
C_MM2_LIGHT = "#FEF3C7"
C_VG = "#9D174D"        # vg giraffe v1.68 (deep berry)
C_VG_LIGHT = "#FCE7F3"
C_CORAL = "#E11D48"
C_BLUE = "#2563EB"
C_SLATE = "#475569"
C_MUTED = "#94A3B8"
C_GRID = "#E2E8F0"


def clean_ax(ax, grid_axis="x"):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    if grid_axis:
        ax.grid(axis=grid_axis, color=C_GRID, linewidth=0.58, linestyle="-", zorder=0)
    ax.set_axisbelow(True)


def panel_label(ax, letter, title, y=1.05, fs=8.9):
    ax.text(
        -0.02, y, letter, transform=ax.transAxes,
        fontsize=11.5, fontweight="bold", color="#0F172A", ha="right", va="bottom",
    )
    ax.text(
        0.015, y, title, transform=ax.transAxes,
        fontsize=fs, fontweight="bold", color="#0F172A", ha="left", va="bottom",
    )


def save_fig(fig, stem, out_dirs):
    for d in out_dirs:
        os.makedirs(d, exist_ok=True)
        fig.savefig(os.path.join(d, f"{stem}.png"), dpi=300, facecolor="white")
        fig.savefig(os.path.join(d, f"{stem}.svg"), facecolor="white")
    plt.close(fig)
    print(f"Saved {stem}.{{png,svg}}")


# =============================================================================
# MAIN FIGURE 1: Architecture + Full-WGS Speed, Compute Cost & Build RAM
# =============================================================================
def make_fig1(out_dirs):
    fig = plt.figure(figsize=(13.4, 7.7), dpi=300, facecolor="white")
    gs = fig.add_gridspec(2, 3, height_ratios=[0.62, 1.38], hspace=0.48, wspace=0.36)

    # ── Panel a: Instant-read architecture flow
    ax_a = fig.add_subplot(gs[0, :])
    ax_a.set_xlim(0, 100)
    ax_a.set_ylim(0, 26)
    ax_a.axis("off")

    ax_a.text(0.0, 24.5, "a", fontsize=11.5, fontweight="bold", color="#0F172A", ha="left", va="center")
    ax_a.text(
        1.9, 24.5,
        "How TagAlign eliminates graph traversal: flat cache-line Move-TAG index across 90 unfiltered HPRC haplotypes",
        fontsize=9.2, fontweight="bold", color="#0F172A", ha="left", va="center",
    )

    stages = [
        (1.0, 22.8, "1. Canonicalize & Shard (PFP)",
         "Orient nodes fwd (φ: V → V⁺)\n25 chrom shards (≤20 GiB RAM)\n253.8 Gbp → 85.5 GiB (95 bp/run)", C_TA),
        (26.2, 22.8, "2. Flat Move-TAG Table",
         "16 B/row (4 rows / L1 cache line)\nO(1) LF-step + 4¹¹ jump table\nZero-copy mmap load in 0.005 s", "#0D9488"),
        (51.4, 22.8, "3. Route & Haplotype Chain",
         "w=61 collision-free router\n512-bit hap_mask chaining f(i)\nRoute+Seed+Chain = 11.7% CPU", "#0369A1"),
        (76.6, 22.4, "4. Drop-In BAM + Hap Tags",
         "64 bp TR polish (2 kb SV cap)\nchrUn_decoys null in MAPQ\nStandard BAM + ph:Z: / hn:i:", "#1E293B"),
    ]
    for x0, w, title, body, accent in stages:
        ax_a.add_patch(patches.Rectangle(
            (x0, 2.0), w, 18.8, facecolor="#F8FAFC", edgecolor="#CBD5E1", linewidth=0.85, zorder=2
        ))
        ax_a.add_patch(patches.Rectangle(
            (x0, 19.3), w, 1.5, facecolor=accent, edgecolor="none", zorder=3
        ))
        ax_a.text(x0 + 1.0, 16.5, title, fontsize=8.0, fontweight="bold", color="#0F172A", va="center", zorder=4)
        ax_a.text(x0 + 1.0, 8.6, body, fontsize=7.0, color="#334155", va="center", linespacing=1.42, zorder=4)

    for xa in (24.0, 49.2, 74.4):
        ax_a.annotate(
            "", xy=(xa + 2.0, 11.4), xytext=(xa, 11.4),
            arrowprops=dict(arrowstyle="-|>", color=C_SLATE, lw=1.4, mutation_scale=11),
            zorder=5,
        )

    # ── Panel b: Wall Time (2-second takeaway!)
    ax_b = fig.add_subplot(gs[1, 0])
    tools = ["TagAlign\nv2.1.2", "minimap2\nv2.31", "vg giraffe\nv1.68.0"]
    y = np.arange(len(tools))
    align_min = [62.68, 128.67, 134.53]
    e2e_min = [77.12, 141.23, 144.80]
    h = 0.34

    ax_b.barh(y - h / 2, align_min, height=h, color=[C_TA, C_MM2, C_VG],
              edgecolor="white", lw=0.6, label="Alignment only", zorder=3)
    ax_b.barh(y + h / 2, e2e_min, height=h, color=[C_TA, C_MM2, C_VG], alpha=0.40,
              edgecolor=[C_TA, C_MM2, C_VG], lw=0.8, label="End-to-end sorted BAM", zorder=3)

    for yi, (al, e2) in enumerate(zip(align_min, e2e_min)):
        ax_b.text(al + 2.5, yi - h / 2, f"{al:.0f}m", va="center", ha="left",
                  fontsize=7.8, fontweight="bold" if yi == 0 else "normal",
                  color=C_TA if yi == 0 else "#0F172A")
        ax_b.text(e2 + 2.5, yi + h / 2, f"{e2:.0f}m", va="center", ha="left",
                  fontsize=7.4, color=C_SLATE)

    ax_b.text(
        104, 0.02, "2.05× faster than minimap2\n2.15× faster than vg giraffe",
        ha="left", va="center", fontsize=7.0, fontweight="bold", color=C_TA,
        bbox=dict(boxstyle="round,pad=0.30", facecolor="#F0FDFA", edgecolor=C_TA_MID, lw=0.75),
    )

    ax_b.set_yticks(y)
    ax_b.set_yticklabels(tools, fontweight="bold")
    ax_b.invert_yaxis()
    ax_b.set_xlim(0, 202)
    ax_b.set_xlabel("Wall Time (min; 30× HG002 HiFi, 32 vCPUs)")
    ax_b.legend(frameon=False, loc="lower center", bbox_to_anchor=(0.48, 1.01), ncol=2, fontsize=7.1)
    clean_ax(ax_b, grid_axis="x")
    panel_label(ax_b, "b", "2× faster WGS alignment (1h 03m vs 2h 09m)", y=1.10, fs=8.5)

    # ── Panel c: Compute Cost (CPU-hours + cloud cost!)
    ax_c = fig.add_subplot(gs[1, 1])
    cpu_hrs = [14.99, 49.39, 61.55]
    bars_c = ax_c.bar(np.arange(3), cpu_hrs, width=0.52, color=[C_TA, C_MM2, C_VG],
                      edgecolor="white", lw=0.7, zorder=3)
    for xi, (val, bar) in enumerate(zip(cpu_hrs, bars_c)):
        lbl = f"{val:.1f} CPU-h\n(3.3× / 4.1× less)" if xi == 0 else f"{val:.1f} CPU-h"
        ax_c.text(bar.get_x() + bar.get_width() / 2, val + 1.6, lbl,
                  ha="center", va="bottom", fontsize=7.4,
                  fontweight="bold" if xi == 0 else "normal",
                  color=C_TA if xi == 0 else "#0F172A")

    ax_c.set_xticks(np.arange(3))
    ax_c.set_xticklabels(tools, fontweight="bold")
    ax_c.set_ylim(0, 74)
    ax_c.set_ylabel("Total Compute (User CPU-hours, 99.43 Gbp)")
    clean_ax(ax_c, grid_axis="y")
    panel_label(ax_c, "c", "3.3×–4.1× less CPU (negative pangenome tax)", y=1.10, fs=8.5)

    # ── Panel d: Build RAM (20 GiB vs OOM!)
    ax_d = fig.add_subplot(gs[1, 2])
    idx_labels = ["minimap2\n(linear)", "TagAlign\n(25 shards)", "vg giraffe\n(d9 unwt.)", "vg giraffe\n(d9 -W)"]
    idx_ram = [11.7, 20.0, 58.7, 249.8]
    idx_cols = [C_MM2, C_TA, C_VG, "#E11D48"]
    bars_d = ax_d.bar(np.arange(4), idx_ram, width=0.56, color=idx_cols,
                      edgecolor="white", lw=0.7, zorder=3)
    bars_d[3].set_hatch("///")
    bars_d[3].set_alpha(0.82)

    ax_d.axhline(251.0, color=C_SLATE, linestyle="--", lw=0.9, zorder=2)
    ax_d.text(0.05, 255.0, "251 GiB VM RAM ceiling", fontsize=6.9, color=C_SLATE, va="bottom")

    for xi, val in enumerate(idx_ram):
        txt = f"{val:.0f} GiB\n(OOM killed)" if xi == 3 else (f"{val:.0f} GiB\n(fits 32G RAM)" if xi == 1 else f"{val:.1f} GiB")
        ax_d.text(xi, val + 4.5, txt, ha="center", va="bottom", fontsize=7.0,
                  fontweight="bold" if xi in (1, 3) else "normal",
                  color=C_TA if xi == 1 else ("#BE123C" if xi == 3 else "#0F172A"))

    ax_d.set_xticks(np.arange(4))
    ax_d.set_xticklabels(idx_labels, fontsize=7.1, fontweight="bold")
    ax_d.set_ylim(0, 298)
    ax_d.set_ylabel("Peak Index Build RAM (GiB)")
    clean_ax(ax_d, grid_axis="y")
    panel_label(ax_d, "d", "Builds in 20 GiB RAM (vg -W OOMs at 250 GiB)", y=1.10, fs=8.4)

    fig.subplots_adjust(left=0.075, right=0.985, top=0.94, bottom=0.09)
    save_fig(fig, "fig1_wgs_hero", out_dirs)


# =============================================================================
# MAIN FIGURE 2: Full-WGS Accuracy, Indel Size Spectrum & Linear-Scale Discordance
# =============================================================================
def make_fig2(parsed_data, dark_data, out_dirs):
    fig = plt.figure(figsize=(13.6, 9.1), dpi=300, facecolor="white")
    gs = fig.add_gridspec(2, 2, height_ratios=[1.02, 1.05], width_ratios=[1.08, 1.02],
                          hspace=0.40, wspace=0.28)

    # ── Panel a: Stratified SNPs & Indels
    ax_a = fig.add_subplot(gs[0, 0])
    strata = [
        ("Easy_NotInDifficult", "Easy\n(2.75M)"),
        ("Homopolymers_ge7bp",  "Homopol.\n(≥7 bp)"),
        ("AllTandemRepeats",    "Tandem\nRepeats"),
        ("AllDifficult",        "All\nDifficult"),
        ("SegDups",             "SegDups\n(121k)"),
    ]
    # Replace ax_a with two crisp side-by-side single-metric grouped bar sub-panels (SNP F1 | Indel F1)
    ax_a.remove()
    gs_a = gs[0, 0].subgridspec(1, 2, wspace=0.14)
    ax_a1 = fig.add_subplot(gs_a[0, 0])
    ax_a2 = fig.add_subplot(gs_a[0, 1], sharey=ax_a1)

    y = np.arange(len(strata))
    hb = 0.25
    for ax_sub, ty, subtitle in ((ax_a1, "SNP", "SNP F1 (%)"), (ax_a2, "INDEL", "Indel F1 (%)")):
        ta_v = [parsed_data["stratifications"][ty][k]["tagalign"]["f1"] for k, _ in strata]
        mm_v = [parsed_data["stratifications"][ty][k]["minimap2"]["f1"] for k, _ in strata]
        vg_v = [parsed_data["stratifications"][ty][k]["vg_giraffe"]["f1"] for k, _ in strata]

        ax_sub.barh(y - hb, ta_v, height=hb, color=C_TA, edgecolor="white", lw=0.45, label="TagAlign v2.1.2", zorder=3)
        ax_sub.barh(y,      mm_v, height=hb, color=C_MM2, edgecolor="white", lw=0.45, label="minimap2 v2.31", zorder=3)
        ax_sub.barh(y + hb, vg_v, height=hb, color=C_VG, edgecolor="white", lw=0.45, label="vg giraffe v1.68", zorder=3)

        for i, (tv, mv, vv) in enumerate(zip(ta_v, mm_v, vg_v)):
            ax_sub.text(tv + 0.14, i - hb, f"{tv:.1f}", va="center", ha="left", fontsize=6.0, fontweight="bold", color=C_TA)
            ax_sub.text(mv + 0.14, i,      f"{mv:.1f}", va="center", ha="left", fontsize=5.8, color="#B45309")
            ax_sub.text(vv + 0.14, i + hb, f"{vv:.1f}", va="center", ha="left", fontsize=5.9, fontweight="bold" if (ty == "INDEL" and i == 2) else "normal", color=C_VG)

        ax_sub.set_xlim(90.0, 102.2)
        ax_sub.set_xticks([90, 92, 94, 96, 98, 100])
        ax_sub.set_xlabel(subtitle, fontsize=7.6, fontweight="bold", color="#0F172A")
        clean_ax(ax_sub, grid_axis="x")

    ax_a1.set_yticks(y)
    ax_a1.set_yticklabels([lbl for _, lbl in strata], fontsize=7.2)
    ax_a1.invert_yaxis()
    plt.setp(ax_a2.get_yticklabels(), visible=False)
    ax_a2.tick_params(axis="y", length=0)

    # Single clean legend above the pair
    handles_a, labels_a = ax_a1.get_legend_handles_labels()
    ax_a1.legend(handles_a, labels_a, frameon=False, loc="lower left", bbox_to_anchor=(0.0, 1.005),
                 ncol=3, fontsize=6.9, columnspacing=0.85, handletextpad=0.35)
    panel_label(ax_a1, "a", "Matches minimap2 outside SegDups; +4.4% over vg in TRs", y=1.10, fs=8.7)

    # ── Panel b: Indel Size Spectrum
    ax_b = fig.add_subplot(gs[0, 1])
    bins = ["D1_5", "D6_15", "D16_PLUS", "I1_5", "I6_15", "I16_PLUS"]
    blabels = ["Del 1–5\n(246k)", "Del 6–15\n(27.8k)", "Del ≥16\n(6.5k)",
               "Ins 1–5\n(234k)", "Ins 6–15\n(24.8k)", "Ins ≥16\n(5.6k)"]
    xb = np.arange(len(bins))
    wb = 0.25
    ta_b = [parsed_data["indel_size_spectrum"][b]["tagalign"]["f1"] for b in bins]
    mm_b = [parsed_data["indel_size_spectrum"][b]["minimap2"]["f1"] for b in bins]
    vg_b = [parsed_data["indel_size_spectrum"][b]["vg_giraffe"]["f1"] for b in bins]

    ax_b.bar(xb - wb, ta_b, width=wb, color=C_TA, edgecolor="white", lw=0.5, label="TagAlign v2.1.2", zorder=3)
    ax_b.bar(xb, mm_b, width=wb, color=C_MM2, edgecolor="white", lw=0.5, label="minimap2 v2.31", zorder=3)
    ax_b.bar(xb + wb, vg_b, width=wb, color=C_VG, edgecolor="white", lw=0.5, label="vg giraffe v1.68", zorder=3)
    ax_b.axvline(2.5, color="#CBD5E1", linestyle="--", lw=0.9, zorder=1)
    ax_b.text(1.0, 100.38, "Deletions", ha="center", va="bottom", fontsize=7.8, fontweight="bold", color=C_SLATE)
    ax_b.text(4.0, 100.38, "Insertions", ha="center", va="bottom", fontsize=7.8, fontweight="bold", color=C_SLATE)

    for xi, (tv, mv, vv) in enumerate(zip(ta_b, mm_b, vg_b)):
        ax_b.text(xi - wb, tv + 0.14, f"{tv:.1f}", ha="center", va="bottom", fontsize=6.4, fontweight="bold", color=C_TA)
        ax_b.text(xi, mv + 0.14, f"{mv:.1f}", ha="center", va="bottom", fontsize=6.3, color="#B45309")
        ax_b.text(xi + wb, vv + 0.14, f"{vv:.1f}", ha="center", va="bottom", fontsize=6.4, fontweight="bold", color=C_VG)

    ax_b.annotate(
        "TagAlign +6.43% over vg\n(avoids graph surjection loss)",
        xy=(1 + wb, vg_b[1] + 0.52), xytext=(1.58, 95.8),
        fontsize=6.7, color=C_VG, fontweight="bold", ha="center",
        bbox=dict(boxstyle="round,pad=0.22", facecolor="#FFF1F2", edgecolor="#FBCFE8", lw=0.7),
        arrowprops=dict(arrowstyle="->", color=C_VG, lw=0.85, connectionstyle="arc3,rad=0.15"),
        zorder=6,
    )
    ax_b.set_xticks(xb)
    ax_b.set_xticklabels(blabels, fontsize=7.3)
    ax_b.set_ylim(91.0, 101.15)
    ax_b.set_ylabel("GIAB v3.5 Indel F1 (%)")
    ax_b.legend(frameon=False, loc="lower center", bbox_to_anchor=(0.50, 1.005), ncol=3,
                columnspacing=0.9, handletextpad=0.4, fontsize=7.1)
    clean_ax(ax_b, grid_axis="y")
    panel_label(ax_b, "b", "No surjection drop: matches minimap2 across all indel sizes", y=1.10, fs=8.7)

    # ── Panel c: CMRG & GIAB v5.0q SVs
    ax_c = fig.add_subplot(gs[1, 0])
    sv_groups = ["F1", "Precision", "Recall", "F1", "Precision", "Recall"]
    ta_sv = [93.53, 97.01, 90.28, 83.78, 91.39, 77.34]
    mm_sv = [91.94, 94.17, 89.81, 85.33, 93.22, 78.68]
    vg_sv = [84.86, 84.09, 85.65, 76.49, 80.30, 73.02]
    xc = np.arange(len(sv_groups))
    wc = 0.25

    ax_c.bar(xc - wc, ta_sv, width=wc, color=C_TA, edgecolor="white", lw=0.5, label="TagAlign v2.1.2", zorder=3)
    ax_c.bar(xc, mm_sv, width=wc, color=C_MM2, edgecolor="white", lw=0.5, label="minimap2 v2.31", zorder=3)
    ax_c.bar(xc + wc, vg_sv, width=wc, color=C_VG, edgecolor="white", lw=0.5, label="vg giraffe v1.68", zorder=3)
    ax_c.axvline(2.5, color="#CBD5E1", linestyle="--", lw=0.9, zorder=1)

    for xi, (tv, mv, vv) in enumerate(zip(ta_sv, mm_sv, vg_sv)):
        ax_c.text(xi - wc, tv + 0.55, f"{tv:.1f}", ha="center", va="bottom", fontsize=6.4, fontweight="bold", color=C_TA)
        ax_c.text(xi, mv + 0.55, f"{mv:.1f}", ha="center", va="bottom", fontsize=6.3, color="#B45309")
        ax_c.text(xi + wc, vv + 0.55, f"{vv:.1f}", ha="center", va="bottom", fontsize=6.3, color=C_VG)

    ax_c.text(1.0, 102.3, "CMRG Dark Genes (216 SVs)", ha="center", va="bottom",
              fontsize=7.6, fontweight="bold", color="#0F172A")
    ax_c.text(1.0, 99.6, "FPs: TagAlign 6 (2× < mm2, 6× < vg)", ha="center", va="bottom",
              fontsize=6.7, color=C_TA, fontweight="bold")
    ax_c.text(4.0, 102.3, "Whole-Genome v5.0q (28.1k SVs)", ha="center", va="bottom",
              fontsize=7.6, fontweight="bold", color="#0F172A")
    ax_c.text(4.0, 99.6, "FPs: TA 1,848 | mm2 1,463 | vg 4,523", ha="center", va="bottom",
              fontsize=6.6, color=C_SLATE)

    ax_c.set_xticks(xc)
    ax_c.set_xticklabels(sv_groups, fontsize=7.5)
    ax_c.set_ylim(68, 105.5)
    ax_c.set_ylabel("Truvari v5.5.0 Score (%)")
    clean_ax(ax_c, grid_axis="y")
    panel_label(ax_c, "c", "Highest dark-gene SV accuracy (93.5% F1, only 6 FPs)", y=1.06, fs=8.7)

    # ── Panel d: True linear-scale pairwise discordance
    gs_d = gs[1, 1].subgridspec(2, 1, height_ratios=[1.95, 1.0], hspace=0.50)
    ax_d1 = fig.add_subplot(gs_d[0])
    ax_d2 = fig.add_subplot(gs_d[1])

    sv_rows = [
        ("SNPs vs minimap2",     5318,  1063, C_MM2, ""),
        ("SNPs vs vg giraffe",   4041,  2725, C_VG,  ""),
        ("Indels vs minimap2",    818,   274, C_MM2, ""),
        ("Indels vs vg giraffe", 10737, 21039, C_VG, " (2.0× more)"),
    ]
    y1 = np.arange(len(sv_rows))
    for i, (lbl, left_n, right_n, lcol, note) in enumerate(sv_rows):
        ax_d1.barh(i, -left_n, height=0.58, color=lcol, alpha=0.88, edgecolor="white", lw=0.5, zorder=3)
        ax_d1.barh(i, right_n, height=0.58, color=C_TA, alpha=0.90, edgecolor="white", lw=0.5, zorder=3)
        ax_d1.text(-left_n - 600, i, f"{left_n:,}", ha="right", va="center",
                   fontsize=7.2, fontweight="bold", color=lcol)
        ax_d1.text(right_n + 600, i, f"+{right_n:,}{note}", ha="left", va="center",
                   fontsize=7.2, fontweight="bold", color=C_TA)

    ax_d1.axvline(0, color="#0F172A", lw=0.9, zorder=4)
    ax_d1.text(-900, -0.78, "← Other aligner only", ha="right", va="center",
               fontsize=7.0, fontweight="bold", color=C_SLATE)
    ax_d1.text(900, -0.78, "TagAlign only →", ha="left", va="center",
               fontsize=7.0, fontweight="bold", color=C_TA)
    ax_d1.set_yticks(y1)
    ax_d1.set_yticklabels([r[0] for r in sv_rows], fontsize=7.4)
    ax_d1.set_ylim(3.55, -1.05)
    ax_d1.set_xlim(-17500, 32500)
    ax_d1.set_xticks([-15000, -10000, -5000, 0, 5000, 10000, 15000, 20000, 25000])
    ax_d1.set_xticklabels(["15k", "10k", "5k", "0", "5k", "10k", "15k", "20k", "25k"], fontsize=7.0)
    ax_d1.set_xlabel("Unique true small variants (linear scale)", fontsize=7.1)
    clean_ax(ax_d1, grid_axis="x")
    panel_label(ax_d1, "d", "Unique truth variants: +21k indels & 2.7× CMRG SVs over vg", y=1.10, fs=8.7)

    cmrg_rows = [
        ("CMRG SVs vs minimap2",   4,  5, C_MM2, " (1.25×)"),
        ("CMRG SVs vs vg giraffe", 6, 16, C_VG,  " (2.7× more)"),
    ]
    y2 = np.arange(len(cmrg_rows))
    for i, (lbl, left_n, right_n, lcol, note) in enumerate(cmrg_rows):
        ax_d2.barh(i, -left_n, height=0.56, color=lcol, alpha=0.88, edgecolor="white", lw=0.5, zorder=3)
        ax_d2.barh(i, right_n, height=0.56, color=C_TA, alpha=0.90, edgecolor="white", lw=0.5, zorder=3)
        ax_d2.text(-left_n - 0.6, i, f"{left_n}", ha="right", va="center",
                   fontsize=7.3, fontweight="bold", color=lcol)
        ax_d2.text(right_n + 0.6, i, f"+{right_n}{note}", ha="left", va="center",
                   fontsize=7.3, fontweight="bold", color=C_TA)

    ax_d2.axvline(0, color="#0F172A", lw=0.9, zorder=4)
    ax_d2.set_yticks(y2)
    ax_d2.set_yticklabels([r[0] for r in cmrg_rows], fontsize=7.4)
    ax_d2.invert_yaxis()
    ax_d2.set_xlim(-12, 26)
    ax_d2.set_xticks([-10, -5, 0, 5, 10, 15, 20])
    ax_d2.set_xticklabels(["10", "5", "0", "5", "10", "15", "20"], fontsize=7.0)
    ax_d2.set_xlabel("Unique true CMRG SVs (linear scale)", fontsize=7.1)
    clean_ax(ax_d2, grid_axis="x")

    fig.subplots_adjust(left=0.095, right=0.985, top=0.91, bottom=0.07)
    save_fig(fig, "fig2_wgs_accuracy_and_discordance", out_dirs)


# =============================================================================
# MAIN FIGURE 3: Biological Dark-Gene Landscape & Stratified SNP FP Breakdown
# =============================================================================
def make_fig3(parsed_data, dark_data, out_dirs):
    fig = plt.figure(figsize=(13.6, 7.6), dpi=300, facecolor="white")
    gs = fig.add_gridspec(2, 2, width_ratios=[1.18, 1.00], height_ratios=[0.90, 1.30],
                          wspace=0.32, hspace=0.40)

    # ── Panel a: Clinical CMRG SV loci
    ax_sv = fig.add_subplot(gs[0, 0])
    cmrg_loci = [
        ("ABR (17p13.3; Miller–Dieker)",        +2, "+2,104 bp & +61 bp INS (+1 indel)", "TA"),
        ("SLC6A3 (5p15.33; DAT1 VNTR)",         +1, "+1,331 bp INS (neuropsychiatric)",  "TA"),
        ("EEF1A2 (20q13.33; DEE33 epilepsy)",   +1, "+1,321 bp INS (subtelomeric)",      "TA"),
        ("LMF1 (16p13.3; hypertriglycerid.)",    0, "Compound het: TA +2,285 | mm2 +2,289", "BOTH"),
        ("HNF1A (12q24.31; MODY3 diabetes)",    -1, "+126 bp INS (minimap2-only)",       "MM2"),
        ("GTF2IRD2 (7q11.23; Williams SegDup)", -1, "+588 bp INS (minimap2-only)",       "MM2"),
        ("GPI (19q13.11; >2 kb polish cap)",    -1, "+16,946 bp INS (minimap2-only)",    "MM2"),
    ]
    ys = np.arange(len(cmrg_loci))
    for i, (lbl, val, desc, side) in enumerate(cmrg_loci):
        if side == "TA":
            ax_sv.barh(i, val, height=0.58, color=C_TA, edgecolor="white", lw=0.6, zorder=3)
            ax_sv.text(val + 0.08, i, desc, ha="left", va="center", fontsize=6.9,
                       fontweight="bold", color=C_TA)
        elif side == "MM2":
            ax_sv.barh(i, val, height=0.58, color=C_MM2, edgecolor="white", lw=0.6, zorder=3)
            ax_sv.text(0.08, i, desc, ha="left", va="center", fontsize=6.9, color="#B45309")
        else:
            ax_sv.barh(i, -0.45, height=0.52, color=C_MM2, alpha=0.8, edgecolor="white", lw=0.5, zorder=3)
            ax_sv.barh(i, +0.45, height=0.52, color=C_TA, alpha=0.8, edgecolor="white", lw=0.5, zorder=3)
            ax_sv.text(0.55, i, desc, ha="left", va="center", fontsize=6.8, color=C_SLATE, style="italic")

    ax_sv.axvline(0, color="#0F172A", lw=0.9, zorder=4)
    ax_sv.text(-0.08, -0.82, "← minimap2-only", ha="right", va="center", fontsize=6.9, fontweight="bold", color="#B45309")
    ax_sv.text(0.08,  -0.82, "TagAlign-only →", ha="left",  va="center", fontsize=6.9, fontweight="bold", color=C_TA)
    ax_sv.set_yticks(ys)
    ax_sv.set_yticklabels([r[0] for r in cmrg_loci], fontsize=7.4)
    ax_sv.set_ylim(6.55, -1.15)
    ax_sv.set_xlim(-1.45, 5.25)
    ax_sv.set_xticks([-1, 0, 1, 2])
    ax_sv.set_xticklabels(["1", "0", "1", "2"], fontsize=7.1)
    ax_sv.set_xlabel("Unique CMRG SV True Positives (TagAlign 5 vs minimap2 4; 190 shared)", fontsize=7.2)
    clean_ax(ax_sv, grid_axis="x")
    panel_label(ax_sv, "a", "Resolves 1–2.3 kb clinical insertions in ABR, SLC6A3 & EEF1A2", y=1.06, fs=8.7)

    # ── Panel b: Human-specific SegDup & CNV gene families
    ax_g = fig.add_subplot(gs[1, 0])
    gene_map = {g["gene"]: g for g in dark_data["top_40_genes"]}
    featured = [
        ("NSF",     "17q21.31 H1/H2 inv. / tauopathy"),
        ("RSPH10B", "7p22.1 ciliary paralog"),
        ("PDE4DIP", "1q21.1 Olduvai / DUF1220 SegDup"),
        ("FAM86B2", "8p23.1 polymorphic duplicon"),
        ("RGPD5",   "2q13 RANBP2-like (1 CDS)"),
        ("RGPD6",   "2q13 RANBP2-like SegDup"),
        ("SPAG11A", "8p23.1 β-defensin CNV (2 CDS)"),
        ("TXNRD2",  "22q11.2 DiGeorge locus"),
        ("DEFB4A",  "8p23.1 β-defensin immune (1 CDS)"),
        ("BTRC",    "10q24.32 CMRG gene"),
        ("GOLGA8G", "15q13.1 core duplicon"),
    ]
    yg = np.arange(len(featured))
    for i, (gname, bio) in enumerate(featured):
        rec = gene_map[gname]
        ta_tot = rec["ta_unique_snp"] + rec["ta_unique_indel"]
        mm_tot = rec["mm_unique_snp"] + rec["mm_unique_indel"]
        elim_fp = rec["ta_elim_fp_snp"] + rec["ta_elim_fp_indel"]
        ax_g.barh(i, -mm_tot, height=0.60, color=C_MM2, alpha=0.88, edgecolor="white", lw=0.5, zorder=3)
        ax_g.barh(i, ta_tot, height=0.60, color=C_TA, alpha=0.90, edgecolor="white", lw=0.5, zorder=3)
        if mm_tot > 0:
            ax_g.text(-mm_tot - 0.4, i, f"{mm_tot}", ha="right", va="center",
                      fontsize=7.0, fontweight="bold", color="#B45309")
        fp_txt = f"  [−{elim_fp} mm2 FP]" if elim_fp > 0 else ""
        ax_g.text(ta_tot + 0.45, i, f"+{ta_tot}{fp_txt}", ha="left", va="center",
                  fontsize=7.0, fontweight="bold", color=C_TA)

    ax_g.axvline(0, color="#0F172A", lw=0.9, zorder=4)
    ax_g.text(-0.4, -0.85, "← minimap2-only", ha="right", va="center", fontsize=6.9, fontweight="bold", color="#B45309")
    ax_g.text(0.4,  -0.85, "TagAlign-only →", ha="left",  va="center", fontsize=6.9, fontweight="bold", color=C_TA)
    ax_g.set_yticks(yg)
    ax_g.set_yticklabels([f"{g}  ({bio})" for g, bio in featured], fontsize=7.2)
    ax_g.set_ylim(len(featured) - 0.35, -1.20)
    ax_g.set_xlim(-8.5, 31.5)
    ax_g.set_xticks([-5, 0, 5, 10, 15, 20, 25])
    ax_g.set_xticklabels(["5", "0", "5", "10", "15", "20", "25"], fontsize=7.2)
    ax_g.set_xlabel("Unique True Small Variants per Gene", fontsize=7.3)
    clean_ax(ax_g, grid_axis="x")
    panel_label(ax_g, "b", "Unlocks dark variants in 17q21.31, 8p23.1, 1q21.1 & 2q13 genes", y=1.05, fs=8.7)

    # ── Panel c: 1-second Horizontal Grouped Bar Chart of SNP False Positives by Genomic Region
    ax_p = fig.add_subplot(gs[:, 1])
    fp_strata = [
        ("Easy_NotInDifficult", "Easy Genome\n(2.75M SNPs)"),
        ("Homopolymers_ge7bp",  "Homopolymers ≥7 bp\n(99.9k SNPs)"),
        ("AllTandemRepeats",    "Tandem Repeats\n(85.8k SNPs)"),
        ("SegDups",             "SegDups\n(121k SNPs)"),
    ]
    yp = np.arange(len(fp_strata))
    hp = 0.25
    ta_fp = [parsed_data["stratifications"]["SNP"][k]["tagalign"]["fp"] for k, _ in fp_strata]
    mm_fp = [parsed_data["stratifications"]["SNP"][k]["minimap2"]["fp"] for k, _ in fp_strata]
    vg_fp = [parsed_data["stratifications"]["SNP"][k]["vg_giraffe"]["fp"] for k, _ in fp_strata]

    ax_p.barh(yp - hp, ta_fp, height=hp, color=C_TA, edgecolor="white", lw=0.5, label="TagAlign v2.1.2", zorder=3)
    ax_p.barh(yp,      mm_fp, height=hp, color=C_MM2, edgecolor="white", lw=0.5, label="minimap2 v2.31", zorder=3)
    ax_p.barh(yp + hp, vg_fp, height=hp, color=C_VG, edgecolor="white", lw=0.5, label="vg giraffe v1.68", zorder=3)

    for i, (tv, mv, vv) in enumerate(zip(ta_fp, mm_fp, vg_fp)):
        ta_lbl = f"{tv:,} (95.5% of all FPs)" if i == 3 else f"{tv:,}"
        ax_p.text(tv + 260, i - hp, ta_lbl, va="center", ha="left", fontsize=7.2, fontweight="bold", color=C_TA)
        ax_p.text(mv + 260, i,      f"{mv:,}", va="center", ha="left", fontsize=7.0, color="#B45309")
        ax_p.text(vv + 260, i + hp, f"{vv:,}", va="center", ha="left", fontsize=7.0, color=C_VG)

    # Clear 2-second callout box in the open space of the top 3 clean strata
    ax_p.text(
        0.97, 0.72,
        "Outside SegDups (~2.7 Gbp):\n"
        "TagAlign has FEWER SNP FPs than vg giraffe\n"
        "in every non-SegDup stratum\n"
        "• Easy: 181 vs 299 FPs\n"
        "• Homopolymers: 510 vs 567 FPs\n"
        "• Tandem Repeats: 750 vs 1,478 (2× fewer)",
        transform=ax_p.transAxes, ha="right", va="top", fontsize=7.1, color="#0F172A",
        bbox=dict(boxstyle="round,pad=0.38", facecolor="#F8FAFC", edgecolor="#CBD5E1", lw=0.75),
        zorder=5,
    )

    # Clear root-cause callout pointing directly to the SegDups bar
    ax_p.annotate(
        "Why 95.5% of TagAlign FPs isolate here:\n"
        "1. Cross-chr shard routing (top-2 shards)\n"
        "2. Unmasked GRCh38 false duplications\n"
        "(True variant recall stays high: 95.6%)",
        xy=(11800, 3 - hp - 0.14), xytext=(11800, 2.02),
        ha="center", va="center", fontsize=7.0, fontweight="bold", color=C_TA,
        bbox=dict(boxstyle="round,pad=0.36", facecolor="#F0FDFA", edgecolor=C_TA_MID, lw=0.8),
        arrowprops=dict(arrowstyle="->", color=C_TA, lw=1.0),
        zorder=6,
    )

    ax_p.set_yticks(yp)
    ax_p.set_yticklabels([lbl for _, lbl in fp_strata], fontsize=7.6)
    ax_p.invert_yaxis()
    ax_p.set_xlim(0, 26800)
    ax_p.set_xticks([0, 5000, 10000, 15000, 20000, 25000])
    ax_p.set_xticklabels(["0", "5k", "10k", "15k", "20k", "25k"], fontsize=7.3)
    ax_p.set_xlabel("SNP False Positives (lower is better; GIAB v3.5, PASS)", fontsize=7.6)
    ax_p.legend(frameon=False, loc="upper right", bbox_to_anchor=(0.98, 0.99), fontsize=7.4)
    clean_ax(ax_p, grid_axis="x")
    panel_label(ax_p, "c", "95.5% of TagAlign SNP FPs isolate to one stratum: SegDups", y=1.03, fs=8.5)

    fig.subplots_adjust(left=0.22, right=0.98, top=0.92, bottom=0.08)
    save_fig(fig, "fig3_dark_genes_and_error_anatomy", out_dirs)


# =============================================================================
# MAIN FIGURE 4: 100% REAL GFA Snarl Topology + 89-Haplotype Matrix + Pileups
# =============================================================================
def topo_order_gfa(sub):
    walks = sub["walks"]
    node_lens = sub["node_lens"]
    adj = collections.defaultdict(set)
    indeg = {nid: 0 for nid in node_lens}
    for w in walks:
        ids = [nid for _, nid in w["steps"]]
        for a, b in zip(ids[:-1], ids[1:]):
            if b not in adj[a]:
                adj[a].add(b)
                indeg[b] = indeg.get(b, 0) + 1

    grch38_steps = [nid for _, nid in next(w["steps"] for w in walks if w["hap"] == "GRCh38#0")]
    grch38_set = set(grch38_steps)

    ready = sorted([n for n, d in indeg.items() if d == 0], key=lambda x: (x not in grch38_set, int(x)))
    order, seen = [], set()
    while ready:
        cur = ready.pop(0)
        if cur in seen:
            continue
        seen.add(cur)
        order.append(cur)
        for nxt in sorted(adj[cur], key=lambda x: (x not in grch38_set, int(x))):
            indeg[nxt] -= 1
            if indeg[nxt] == 0:
                ready.append(nxt)
    for n in sorted(node_lens, key=int):
        if n not in seen:
            order.append(n)
    return order, grch38_set


def make_fig4(sub_path, bubble_json_path, out_dirs):
    sub = json.load(open(sub_path))
    bub = json.load(open(bubble_json_path))

    order, grch38_set = topo_order_gfa(sub)
    node_lens = sub["node_lens"]
    walks = sub["walks"]

    node_freq = collections.Counter()
    alt_walks = [w for w in walks if sum(node_lens[n] for _, n in w["steps"]) > 5000]
    ref_walks = [w for w in walks if sum(node_lens[n] for _, n in w["steps"]) <= 5000]
    for w in walks:
        for _, n in w["steps"]:
            node_freq[n] += 1
    alt_only_nodes = set()
    for w in alt_walks:
        for _, n in w["steps"]:
            if n not in grch38_set and node_freq[n] <= len(alt_walks):
                alt_only_nodes.add(n)

    widths = np.array([max(1.2, np.log2(node_lens[n] + 1.0) ** 1.25) for n in order])
    gap = 0.28
    x_starts = np.zeros(len(order))
    for i in range(1, len(order)):
        x_starts[i] = x_starts[i - 1] + widths[i - 1] + gap
    total_x = x_starts[-1] + widths[-1]
    node_x = {n: (x_starts[i], widths[i]) for i, n in enumerate(order)}

    fig = plt.figure(figsize=(13.6, 9.2), dpi=300, facecolor="white")
    gs = fig.add_gridspec(3, 3, height_ratios=[0.52, 0.86, 1.38], hspace=0.35, wspace=0.14)

    # ── Panel a1: Real GFA segment-and-edge graph
    ax_gfa = fig.add_subplot(gs[0, :])
    ax_gfa.set_xlim(-2.0, total_x + 2.0)
    ax_gfa.set_ylim(-3.1, 3.0)
    ax_gfa.axis("off")

    ax_gfa.text(-0.012, 1.06, "a", transform=ax_gfa.transAxes,
                fontsize=11.5, fontweight="bold", color="#0F172A", ha="right", va="bottom")
    ax_gfa.text(
        0.008, 1.06,
        "Direct ALT-haplotype anchoring spans an 8.4 kb bubble without soft-clipping (chr20:25,544,091; 57 real GFA segments)",
        transform=ax_gfa.transAxes, fontsize=9.0, fontweight="bold", color="#0F172A", ha="left", va="bottom",
    )

    node_y = {}
    for n in order:
        if node_freq[n] >= 75:
            node_y[n] = 0.25
        elif n in alt_only_nodes:
            node_y[n] = -0.95
        elif n in grch38_set:
            node_y[n] = 1.20
        else:
            in_alt = any(n in [x for _, x in w["steps"]] for w in alt_walks)
            node_y[n] = -1.70 if in_alt else 1.85

    edge_counts = collections.Counter()
    for w in walks:
        ids = [nid for _, nid in w["steps"]]
        for a, b in zip(ids[:-1], ids[1:]):
            edge_counts[(a, b)] += 1

    for (a, b), cnt in edge_counts.items():
        xa0, wa = node_x[a]
        xb0, wb = node_x[b]
        x1, y1 = xa0 + wa, node_y[a]
        x2, y2 = xb0, node_y[b]
        is_alt_edge = (a in alt_only_nodes) or (b in alt_only_nodes)
        ec = C_TA if is_alt_edge else "#94A3B8"
        lw = 1.25 if is_alt_edge else (1.1 if cnt >= 20 else 0.55)
        alpha = 0.82 if is_alt_edge else (0.70 if cnt >= 20 else 0.45)
        xm = 0.5 * (x1 + x2)
        verts = [(x1, y1), (xm, y1), (xm, y2), (x2, y2)]
        codes = [Path.MOVETO, Path.CURVE4, Path.CURVE4, Path.CURVE4]
        ax_gfa.add_patch(patches.PathPatch(
            Path(verts, codes), facecolor="none", edgecolor=ec, lw=lw, alpha=alpha, zorder=2
        ))

    for n in order:
        x0, w = node_x[n]
        yc = node_y[n]
        h = 0.50 if node_lens[n] >= 100 else 0.34
        if node_freq[n] >= 75:
            fc, ec = "#334155", "#0F172A"
        elif n in alt_only_nodes:
            fc, ec = C_TA, "#0F766E"
        elif n in grch38_set:
            fc, ec = "#94A3B8", "#475569"
        else:
            fc, ec = C_CORAL, "#9F1239"
        ax_gfa.add_patch(patches.Rectangle(
            (x0, yc - h / 2), w, h, facecolor=fc, edgecolor=ec, lw=0.65, zorder=4
        ))

    labeled_nodes = [
        ("41460598", "41460598\n639 bp", 0.96, "bottom", "#0F172A"),
        ("41460654", "41460654\n536 bp", 0.96, "bottom", "#0F172A"),
        ("41460610", "508 bp", -1.42, "top", C_TA),
        ("41460624", "993 bp", -1.42, "top", C_TA),
        ("41460626", "931 bp", -0.48, "bottom", C_TA),
        ("41460628", "1,178 bp", -1.42, "top", C_TA),
        ("41460631", "1,197 bp", -0.48, "bottom", C_TA),
        ("41460633", "41460633 (1,894 bp)", -1.42, "top", C_TA),
        ("41460636", "1,088 bp", -0.48, "bottom", C_TA),
    ]
    for nid, txt, ytxt, va, col in labeled_nodes:
        if nid in node_x:
            x0, w = node_x[nid]
            ax_gfa.text(x0 + w / 2, ytxt, txt, ha="center", va=va,
                        fontsize=6.5, fontweight="bold", color=col)

    ax_gfa.text(total_x * 0.50, 2.38, "GRCh38 / CHM13 reference branch (78/89 haplotypes; 20 nodes, 1,913 bp)",
                ha="center", va="bottom", fontsize=7.5, fontweight="bold", color=C_SLATE)
    ax_gfa.text(total_x * 0.44, -2.98, "ALT structural insertion branch (11/89 haplotypes; 36–37 nodes, +8,374–8,375 bp; 6 sub-alleles)",
                ha="center", va="bottom", fontsize=7.5, fontweight="bold", color=C_TA)

    # ── Panel a2: 89-haplotype odgi-style 1D path matrix
    ax_mat = fig.add_subplot(gs[1, :])

    def walk_sort_key(w):
        bp = sum(node_lens[n] for _, n in w["steps"])
        is_alt = 1 if bp > 5000 else 0
        pri = 0 if w["hap"] == "GRCh38#0" else (1 if w["hap"] == "CHM13#0" else 2)
        return (is_alt, pri, len(w["steps"]), w["hap"])

    sorted_walks = sorted(walks, key=walk_sort_key)
    n_ref, n_alt = len(ref_walks), len(alt_walks)
    alt_scale = 2.2
    y_div = n_ref + 2.5
    alt_start_y = y_div + 3.0

    for r_idx, w in enumerate(sorted_walks):
        is_alt = sum(node_lens[n] for _, n in w["steps"]) > 5000
        if not is_alt:
            y_row, rh = float(r_idx), 0.88
        else:
            y_row, rh = alt_start_y + (r_idx - n_ref) * alt_scale, 1.75
        step_set = {nid for _, nid in w["steps"]}
        ax_mat.plot([0, total_x], [y_row, y_row], color="#F1F5F9", lw=0.45, zorder=1)
        for n in step_set:
            x0, wd = node_x[n]
            col = "#475569" if node_freq[n] >= 75 else (C_TA if n in alt_only_nodes else ("#94A3B8" if n in grch38_set else C_CORAL))
            ax_mat.add_patch(patches.Rectangle((x0, y_row - rh / 2), wd, rh, facecolor=col, edgecolor="none", zorder=3))

    ax_mat.axhline(y_div, color="#334155", linestyle="--", lw=0.8, zorder=4)

    y_alt_end = alt_start_y + (n_alt - 1) * alt_scale
    y_read = y_alt_end + 11.5
    ax_mat.axhline(y_read - 5.2, color="#CBD5E1", lw=0.75, zorder=2)
    rep_alt = next(w for w in alt_walks if w["hap"] == "HG00741#2")
    for _, n in rep_alt["steps"]:
        x0, wd = node_x[n]
        ax_mat.add_patch(patches.Rectangle((x0, y_read - 2.6), wd, 5.2, facecolor=C_CORAL, edgecolor="none", alpha=0.92, zorder=4))

    ax_mat.set_yticks([1.0, n_ref * 0.52, alt_start_y + (n_alt - 1) * alt_scale * 0.5, y_read])
    ax_mat.set_yticklabels([
        "GRCh38#0 / CHM13#0",
        "78 REF haplotypes\n(1,913–1,914 bp)",
        "11 ALT haplotypes\n(+8,374–8,375 bp)",
        "HG002 read (8374I)\nph:HG00741#2 hn:9",
    ], fontsize=7.1, fontweight="bold")
    ax_mat.invert_yaxis()
    ax_mat.set_xlim(-2.0, total_x + 2.0)
    ax_mat.set_ylim(y_read + 6.5, -2.5)
    ax_mat.set_xticks([0, total_x * 0.25, total_x * 0.5, total_x * 0.75, total_x])
    ax_mat.set_xticklabels([
        "Left flank (41460598)", "25%", "Topological GFA node order (57 real segments, log-scaled bp)",
        "75%", "Right flank (41460654)",
    ], fontsize=7.0)
    tlabels = ax_mat.get_xticklabels()
    tlabels[0].set_ha("left")
    tlabels[-1].set_ha("right")
    ax_mat.spines["top"].set_visible(False)
    ax_mat.spines["right"].set_visible(False)
    ax_mat.spines["left"].set_visible(False)
    ax_mat.tick_params(axis="y", length=0)

    leg_m = [
        patches.Patch(facecolor="#475569", label="Shared flank"),
        patches.Patch(facecolor="#94A3B8", label="REF backbone"),
        patches.Patch(facecolor=C_TA, label="ALT +8.37 kb segments"),
        patches.Patch(facecolor=C_CORAL, label="Nested SNP/indel / HG002 read"),
    ]
    ax_mat.legend(handles=leg_m, frameon=False, loc="lower center", bbox_to_anchor=(0.50, 1.015),
                  ncol=4, fontsize=7.1, columnspacing=1.1, handlelength=1.2)

    # ── Panels b-d: Empirical read pileups with 2-second takeaway headlines!
    bp_pos = bub["giab_truth_sv"]["pos"]
    panels_info = [
        ("b", "TagAlign: 6 full spans → PRECISE +8,373 bp", "tagalign",
         "Sniffles2: PRECISE +8,373 bp (GIAB TP)",
         "σ_pos = 0.0 bp  |  σ_len = 20.9 bp  |  Full ≥5 kb spans: 6", C_TA, "#F0FDFA"),
        ("c", "minimap2: 0 spans, 19 clips → IMPRECISE", "minimap2",
         "Sniffles2: IMPRECISE +8,553 bp",
         "σ_pos = 90.0 bp  |  σ_len = 89.9 bp  |  Full spans: 0 (Clips: 19)", "#B45309", "#FFFBEB"),
        ("d", "vg giraffe: 0 spans, 17 clips → MISSED", "vg_giraffe",
         "Sniffles2: MISSED (False Negative)",
         "Full spans: 0  |  Clips ≥1 kb: 17  |  Ref reads: 17", C_VG, "#FFF1F2"),
    ]
    status_order = {"ref_allele": 0, "breakpoint_clipped": 1, "partial_ins_span": 2, "full_ins_span": 3}
    status_color = {
        "ref_allele": "#CBD5E1",
        "breakpoint_clipped": C_CORAL,
        "partial_ins_span": C_MM2,
        "full_ins_span": C_TA,
    }

    for col_idx, (let, title, key, line1, line2, hcol, hbg) in enumerate(panels_info):
        ax = fig.add_subplot(gs[2, col_idx])
        reads = bub["aligners"][key]["pileup"]["reads"]
        reads_sorted = sorted(reads, key=lambda r: (status_order.get(r["cls"], 0), r["start"]))

        for yi, r in enumerate(reads_sorted):
            x0 = (r["start"] - bp_pos) / 1000.0
            x1 = (r["end"] - bp_pos) / 1000.0
            st = r["cls"]
            c = status_color[st]
            lw = 3.2 if st == "full_ins_span" else (2.7 if st in ("breakpoint_clipped", "partial_ins_span") else 2.2)
            ax.hlines(yi + 1, max(x0, -10.5), min(x1, 10.5), color=c, lw=lw, zorder=3)
            if st == "full_ins_span":
                ax.scatter(0.0, yi + 1, color="#0F172A", marker="D", s=22, edgecolors="white", lw=0.5, zorder=5)
            elif st == "partial_ins_span":
                ax.scatter(0.0, yi + 1, color="#B45309", marker="D", s=22, edgecolors="white", lw=0.5, zorder=5)
            elif st == "breakpoint_clipped":
                if r.get("rclip", 0) >= 500:
                    ax.scatter(min(x1, 10.4), yi + 1, color="#9F1239", marker=">", s=16, zorder=5)
                if r.get("lclip", 0) >= 500:
                    ax.scatter(max(x0, -10.4), yi + 1, color="#9F1239", marker="<", s=16, zorder=5)

        ax.vlines(0.0, 0, 38.2, color="#334155", linestyle=":", lw=1.0, zorder=2)
        ax.add_patch(patches.Rectangle((-10.5, 38.2), 21.0, 5.8, facecolor=hbg, edgecolor="none", zorder=4))
        ax.axhline(38.2, color="#E2E8F0", lw=0.7, zorder=5)
        ax.text(-10.1, 41.8, line1, fontsize=7.1, fontweight="bold", color=hcol, va="center", zorder=6)
        ax.text(-10.1, 39.4, line2, fontsize=6.4, color="#334155", va="center", zorder=6)

        ax.set_xlim(-10.5, 10.5)
        ax.set_ylim(0, 44.0)
        ax.set_xlabel("Position relative to chr20:25,544,091 (kb)", fontsize=7.6)
        if col_idx == 0:
            ax.set_ylabel("HG002 HiFi reads (sorted by allele)", fontsize=7.8)
        else:
            ax.set_yticklabels([])
        clean_ax(ax, grid_axis="x")
        panel_label(ax, let, title, y=1.03, fs=8.3)

    handles_p = [
        patches.Patch(facecolor=C_TA, label="Full ≥5 kb INS-spanning read (0 clip)"),
        plt.Line2D([0], [0], color="#0F172A", marker="D", lw=0, ms=4.8, label="Exact 8.37 kb INS in CIGAR"),
        patches.Patch(facecolor=C_MM2, label="Truncated / partial INS span (1–5 kb)"),
        patches.Patch(facecolor=C_CORAL, label="Breakpoint soft-clipped (≥1 kb) / split"),
        patches.Patch(facecolor="#CBD5E1", label="Reference haplotype allele (0/1 het)"),
    ]
    fig.legend(handles=handles_p, loc="lower center", bbox_to_anchor=(0.52, 0.008),
               ncol=5, frameon=False, fontsize=7.2, columnspacing=1.1, handlelength=1.3)

    fig.subplots_adjust(left=0.115, right=0.985, top=0.945, bottom=0.075)
    save_fig(fig, "fig4_real_gfa_bubble", out_dirs)


# =============================================================================
# SUPPLEMENTARY FIGURE S1: Cross-Platform, Ancestry, MHC LOO & 464-Hap Scaling
# =============================================================================
def make_figS1(out_dirs):
    fig, axes = plt.subplots(2, 2, figsize=(13.0, 8.0), dpi=300, facecolor="white")
    (ax_a, ax_b), (ax_c, ax_d) = axes

    # ── Panel a: MHC LOO
    m_tools = ["TagAlign\n(Move-TAG)", "vg giraffe\n(GBZ)", "minimap2\n(linear)"]
    m_errs = [0.52, 1.43, 1.88]
    m_accs = ["99.10% acc", "97.90% acc", "97.36% acc"]
    bars = ax_a.bar(np.arange(3), m_errs, width=0.46, color=[C_TA, C_VG, C_MM2], edgecolor="white", lw=0.7, zorder=3)
    for i, (e, acc) in enumerate(zip(m_errs, m_accs)):
        ax_a.text(i, e + 0.07, f"{e:.2f}% err\n({acc})", ha="center", va="bottom",
                  fontsize=7.3, fontweight="bold" if i == 0 else "normal",
                  color=C_TA if i == 0 else "#0F172A")
    ax_a.annotate(
        "3.6× fewer MAPQ 60\nerrors vs minimap2",
        xy=(0.08, 0.98), xytext=(0.45, 1.98),
        fontsize=7.2, fontweight="bold", color=C_TA, ha="center",
        bbox=dict(boxstyle="round,pad=0.25", facecolor="#F0FDFA", edgecolor=C_TA_MID, lw=0.7),
        arrowprops=dict(arrowstyle="->", color=C_TA, lw=0.9),
    )
    ax_a.set_xticks(np.arange(3))
    ax_a.set_xticklabels(m_tools, fontweight="bold")
    ax_a.set_ylim(0, 2.55)
    ax_a.set_ylabel("MAPQ 60 Mis-Mapping Rate (%)")
    clean_ax(ax_a, grid_axis="y")
    panel_label(ax_a, "a", "MHC/HLA LOO: 3.6× fewer MAPQ 60 errors than minimap2", y=1.06, fs=8.7)

    # ── Panel b: ONT R10.4.1 SUP
    cats = ["SegDups\nSNP F1", "AllDifficult\nSNP F1", "chr20 SV\nTruvari F1"]
    ta_ont = [80.81, 89.01, 80.79]
    mm_ont = [65.35, 77.93, 78.61]
    x = np.arange(3)
    w = 0.34
    ax_b.bar(x - w / 2, ta_ont, width=w, color=C_TA, edgecolor="white", lw=0.6, label="TagAlign -x ont (55.6 s; 9.8× faster)", zorder=3)
    ax_b.bar(x + w / 2, mm_ont, width=w, color=C_MM2, edgecolor="white", lw=0.6, label="minimap2 -x lr:hq (544.4 s)", zorder=3)
    for xi, (tv, mv) in enumerate(zip(ta_ont, mm_ont)):
        ax_b.text(xi - w / 2, tv + 1.0, f"{tv:.1f}%", ha="center", va="bottom", fontsize=7.3, fontweight="bold", color=C_TA)
        ax_b.text(xi + w / 2, mv + 1.0, f"{mv:.1f}%", ha="center", va="bottom", fontsize=7.2, color="#B45309")
        if tv - mv > 5:
            ax_b.text(xi, tv + 6.5, f"+{tv-mv:.1f}%", ha="center", va="bottom", fontsize=7.6, fontweight="bold", color=C_TA)
    ax_b.set_xticks(x)
    ax_b.set_xticklabels(cats, fontweight="bold")
    ax_b.set_ylim(55, 112)
    ax_b.set_ylabel("F1 Score (%)")
    ax_b.legend(frameon=False, loc="upper right", fontsize=7.1)
    clean_ax(ax_b, grid_axis="y")
    panel_label(ax_b, "b", "ONT R10.4.1 (chr20): 9.8× faster & +15.5% SegDup SNP F1", y=1.06, fs=8.7)

    # ── Panel c: HG005 HiFi
    c_cats = ["AllTandemRepeats\nIndel F1", "AllDifficult\nSNP F1"]
    ta_h5 = [100.00, 80.08]
    mm_h5 = [92.15, 75.37]
    xc = np.arange(2)
    ax_c.bar(xc - w / 2, ta_h5, width=w, color=C_TA, edgecolor="white", lw=0.6, label="TagAlign (32.6 s; 11.6× vs mm2, 31.3× vs vg)", zorder=3)
    ax_c.bar(xc + w / 2, mm_h5, width=w, color=C_MM2, edgecolor="white", lw=0.6, label="minimap2 (377.4 s)", zorder=3)
    for xi, (tv, mv) in enumerate(zip(ta_h5, mm_h5)):
        ax_c.text(xi - w / 2, tv + 0.9, f"{tv:.1f}%", ha="center", va="bottom", fontsize=7.4, fontweight="bold", color=C_TA)
        ax_c.text(xi + w / 2, mv + 0.9, f"{mv:.1f}%", ha="center", va="bottom", fontsize=7.3, color="#B45309")
    ax_c.set_xticks(xc)
    ax_c.set_xticklabels(c_cats, fontweight="bold")
    ax_c.set_ylim(66, 113)
    ax_c.set_ylabel("F1 Score (%)")
    ax_c.legend(frameon=False, loc="upper right", fontsize=7.1)
    clean_ax(ax_c, grid_axis="y")
    panel_label(ax_c, "c", "HG005 HiFi (chr20): 11.6× faster & 100% TR Indel F1", y=1.06, fs=8.7)

    # ── Panel d: HPRC Release 2 464-hap scaling
    haps = np.array([88, 464])
    actual_gb = np.array([1.55, 6.00])
    linear_gb = actual_gb[0] * (haps / haps[0])
    xs = np.linspace(88, 464, 100)
    ax_d.plot(xs, actual_gb[0] * (xs / 88.0), color=C_MUTED, linestyle="--", lw=1.4, label="Linear O(H) scaling (5.27× → 8.17 GiB)")
    ax_d.plot(xs, actual_gb[0] * (xs / 88.0) ** 0.812, color=C_TA, lw=2.3, label="TagAlign Move-TAG (r ∝ H^0.81 → 6.00 GiB)")
    ax_d.fill_between(xs, actual_gb[0] * (xs / 88.0) ** 0.812, actual_gb[0] * (xs / 88.0), color=C_TA_LIGHT, alpha=0.45)
    ax_d.scatter(haps, actual_gb, color=C_TA, s=55, edgecolors="white", lw=0.8, zorder=5)
    ax_d.scatter([464], [linear_gb[1]], color=C_MUTED, s=45, zorder=4)

    ax_d.annotate("HPRC v1.1\n88 haps: 1.55 GiB", xy=(88, 1.55), xytext=(115, 3.8),
                  fontsize=7.1, color="#0F172A", arrowprops=dict(arrowstyle="->", color=C_SLATE, lw=0.8))
    ax_d.annotate(
        "HPRC Release 2 (464 haps, 5.27×)\n6.00 GiB disk (3.86× sublinear)\n12.8 GiB peak RAM | 25.5 min build",
        xy=(464, 6.00), xytext=(225, 1.35),
        fontsize=7.1, fontweight="bold", color=C_TA,
        bbox=dict(boxstyle="round,pad=0.30", facecolor="#F0FDFA", edgecolor=C_TA_MID, lw=0.75),
        arrowprops=dict(arrowstyle="->", color=C_TA, lw=0.95),
    )
    ax_d.set_xlim(50, 505)
    ax_d.set_ylim(0, 9.6)
    ax_d.set_xlabel("Indexed Haplotypes on chr21 (HPRC v1.1 → Release 2 v2.1)")
    ax_d.set_ylabel("TagAlign Index Size on Disk (GiB)")
    ax_d.legend(frameon=False, loc="upper left", fontsize=7.1)
    clean_ax(ax_d, grid_axis="both")
    panel_label(ax_d, "d", "HPRC R2 (464 haps): 5.3× genomes in 3.9× disk (12.8 GiB RAM)", y=1.06, fs=8.4)

    fig.subplots_adjust(left=0.065, right=0.98, top=0.92, bottom=0.08, hspace=0.38, wspace=0.25)
    save_fig(fig, "figS1_generalization_ont_r2", out_dirs)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--parsed-json", default="/home/antigravity/tagalign/benchmarks/wgs_full_parsed_summary.json")
    parser.add_argument("--dark-json", default="/home/antigravity/tagalign/benchmarks/wgs_dark_genes_summary.json")
    parser.add_argument("--subgraph-json", default="/home/antigravity/tagalign/benchmarks/bubble_locus/chr20_25544091_subgraph.json")
    parser.add_argument("--bubble-json", default="/home/antigravity/tagalign/benchmarks/bubble_locus/chr20_25544091.json")
    parser.add_argument(
        "--artifact-dir",
        default="/home/antigravity/.gemini/jetski/brain/v1/default/jetski_remote_agents_3p_devbox/c62e25de-2a6a-43e3-bcf0-2a1293ce1b8c/figures",
    )
    args = parser.parse_args()

    parsed = json.load(open(args.parsed_json))
    dark = json.load(open(args.dark_json))
    out_dirs = ["/home/antigravity/tagalign/docs/figures"]
    if args.artifact_dir:
        out_dirs.append(args.artifact_dir)

    make_fig1(out_dirs)
    make_fig2(parsed, dark, out_dirs)
    make_fig3(parsed, dark, out_dirs)
    make_fig4(args.subgraph_json, args.bubble_json, out_dirs)
    make_figS1(out_dirs)


if __name__ == "__main__":
    main()
