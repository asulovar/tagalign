#!/usr/bin/env python3
"""
Generate the complete publication-grade figure suite for TagAlign v2.1.2
(Nature Methods visual aesthetic: clean typography, colorblind-safe palette,
zero PowerPoint boxes, Sequence Tube Map bubble visualization, 300 DPI PNG + SVG).

Outputs (saved to docs/figures/ and mirrored to artifact figures directory):
  - fig1_wgs_hero.{png,svg}              (Architecture + 32-vCPU Full-WGS Speed, CPU-hrs, Build RAM)
  - fig2_wgs_smallvar.{png,svg}          (GIAB v3.5 Stratified SNPs & Indels + Speed-vs-Accuracy Pareto)
  - fig3_wgs_sv_and_symmetry.{png,svg}   (CMRG Dark-Gene SVs, GIAB v5.0q WGS SVs, Symmetric 3-Way Discordance)
  - fig4_generalization_ont_r2.{png,svg} (MHC LOO, ONT R10.4.1, HG005 HiFi, HPRC R2 464-hap Sublinear Scaling)
  - fig5_bubble_resolution.{png,svg}     (Redesigned Sequence Tube Map + IGV Read Pileups at chr20:25,544,091)
"""

import argparse
import json
import os
import shutil
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as patches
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

# Colorblind-safe Nature palette
C_TA = "#0F766E"        # TagAlign v2.1.2 (deep teal)
C_TA_MID = "#14B8A6"    # TagAlign accent
C_TA_LIGHT = "#99F6E4"  # TagAlign soft tint
C_MM2 = "#D97706"       # minimap2 v2.31 (warm amber)
C_MM2_LIGHT = "#FDE68A"
C_VG = "#9D174D"        # vg giraffe v1.68 (deep berry/plum)
C_VG_LIGHT = "#FBCFE8"
C_CORAL = "#E11D48"     # highlight / read overlay
C_SLATE = "#475569"
C_MUTED = "#94A3B8"
C_GRID = "#E2E8F0"


def clean_ax(ax, grid_axis="x"):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    if grid_axis:
        ax.grid(axis=grid_axis, color=C_GRID, linewidth=0.6, linestyle="-", zorder=0)
    ax.set_axisbelow(True)


def panel_label(ax, letter, title, y=1.05):
    ax.text(
        -0.02, y, letter, transform=ax.transAxes,
        fontsize=11.5, fontweight="bold", color="#0F172A", ha="right", va="bottom"
    )
    ax.text(
        0.015, y, title, transform=ax.transAxes,
        fontsize=9.3, fontweight="bold", color="#0F172A", ha="left", va="bottom"
    )


def save_fig(fig, stem, out_dirs):
    for d in out_dirs:
        os.makedirs(d, exist_ok=True)
        fig.savefig(os.path.join(d, f"{stem}.png"), dpi=300, facecolor="white")
        fig.savefig(os.path.join(d, f"{stem}.svg"), facecolor="white")
    plt.close(fig)
    print(f"Saved {stem}.{{png,svg}}")


# =============================================================================
# FIGURE 1: Hero Full-WGS Speed, Compute Efficiency, Build RAM & Architecture
# =============================================================================
def make_fig1(out_dirs):
    fig = plt.figure(figsize=(13.2, 7.8), dpi=300, facecolor="white")
    gs = fig.add_gridspec(2, 3, height_ratios=[0.60, 1.40], hspace=0.46, wspace=0.36)

    # ── Panel a: Minimalist Horizontal Architecture Flow
    ax_a = fig.add_subplot(gs[0, :])
    ax_a.set_xlim(0, 100)
    ax_a.set_ylim(0, 26)
    ax_a.axis("off")

    ax_a.text(0.0, 24.8, "a", fontsize=11.5, fontweight="bold", color="#0F172A", va="top")
    ax_a.text(
        1.8, 24.8,
        "TagAlign v2.1.2 — Three Architectural Sources of the Negative Pangenome Tax",
        fontsize=9.8, fontweight="bold", color="#0F172A", va="top"
    )

    stages = [
        (0.5,  22.8, "1. Graphless Index Construction",
         "Orientation canonicalization (−45.3% runs)\nExact PFP + 95.2× BWT RLE compression\n20.0 GiB peak build RAM (unfiltered HPRC v1.1)",
         "#0F766E"),
        (26.1, 22.8, "2. 16-Byte Move-TAG + 25-Shard Router",
         "TAGIDX05: 4 rows/cache line, 0.005 s mmap\n16-way software-prefetched leapfrog seeding\n19-mer router + 25th GRCh38 decoy sink",
         "#0369A1"),
        (51.7, 22.8, "3. Closest-Haplotype Two-Piece Gotoh",
         "512-bit hap_mask votes closest HPRC path\nZero-alloc convex affine DP (+2/−8, O:12/52)\nAvoids graph traversal & reference bias",
         "#7C3AED"),
        (77.3, 22.2, "4. Linear Surjection & TR Polish",
         "Exact GRCh38 CIGAR + MD:Z + ph:Z/hn:i\n64 bp tandem-repeat & 2 kb SV polishing\nNative -y methylation (MM/ML) pass-through",
         "#0F766E"),
    ]

    for idx_s, (x, w, head, body, accent) in enumerate(stages):
        bg = patches.Rectangle((x, 1.5), w, 17.5, facecolor="#F8FAFC", edgecolor="#E2E8F0", lw=0.7, zorder=1)
        top_bar = patches.Rectangle((x, 17.7), w, 1.3, facecolor=accent, edgecolor="none", zorder=2)
        ax_a.add_patch(bg)
        ax_a.add_patch(top_bar)
        ax_a.text(x + 0.9, 15.8, head, fontsize=7.9, fontweight="bold", color="#0F172A", va="top", zorder=3)
        ax_a.text(x + 0.9, 12.2, body, fontsize=7.0, color="#334155", va="top", linespacing=1.42, zorder=3)
        if idx_s < len(stages) - 1:
            ax_a.annotate(
                "", xy=(x + w + 2.5, 10.5), xytext=(x + w + 0.3, 10.5),
                arrowprops=dict(arrowstyle="-|>,head_width=0.28,head_length=0.45", color="#64748B", lw=1.2)
            )

    # ── Panel b: Full 24-Chr 30x HG002 HiFi Wall Time (32 vCPUs)
    ax_b = fig.add_subplot(gs[1, 0])
    clean_ax(ax_b, "x")
    tools = ["vg giraffe\nv1.68.0 (d9)", "minimap2\nv2.31 (linear)", "TagAlign\nv2.1.2 (25-shard)"]
    y = np.arange(len(tools))
    align_min = np.array([134.53, 128.67, 62.68])
    sort_min = np.array([10.27, 12.56, 14.43])
    cols = [C_VG, C_MM2, C_TA]
    cols_light = [C_VG_LIGHT, C_MM2_LIGHT, C_TA_LIGHT]

    ax_b.barh(y, align_min, height=0.50, color=cols, edgecolor="none", zorder=3, label="Pure alignment")
    ax_b.barh(y, sort_min, left=align_min, height=0.50, color=cols_light, edgecolor=cols, lw=0.7, zorder=3, label="BAM sort + index")

    for i, (a, s) in enumerate(zip(align_min, sort_min)):
        tot = a + s
        ax_b.text(a / 2, i, f"{a:.1f}m", ha="center", va="center", color="white", fontweight="bold", fontsize=8.0, zorder=4)
        ax_b.text(tot + 3.0, i, f"{tot:.1f}m e2e", ha="left", va="center", color="#0F172A", fontweight="bold" if i == 2 else "normal", fontsize=7.6)

    ax_b.text(
        80.0, 2 - 0.36,
        "2.05× vs minimap2  |  2.15× vs vg",
        ha="left", va="top", fontsize=7.2, fontweight="bold", color=C_TA
    )
    ax_b.set_yticks(y)
    ax_b.set_yticklabels(tools, fontsize=7.8)
    ax_b.set_xlim(0, 198)
    ax_b.set_ylim(-0.55, 2.75)
    ax_b.set_xlabel("Wall-clock time (minutes, 32 vCPUs)")
    panel_label(ax_b, "b", "Full 30× WGS Wall Time (7.01M reads)")
    ax_b.legend(frameon=False, loc="upper right", ncol=2, fontsize=7.0, bbox_to_anchor=(1.0, 1.01))

    # ── Panel c: Total Compute (CPU-hours) & Cloud Cost
    ax_c = fig.add_subplot(gs[1, 1])
    clean_ax(ax_c, "y")
    x = np.arange(3)
    cpu_hrs = [61.55, 49.39, 14.99]
    costs = ["$5.07", "$4.94", "$2.70"]
    ax_c.bar(x, cpu_hrs, width=0.52, color=cols, zorder=3)
    for i, (v, cost) in enumerate(zip(cpu_hrs, costs)):
        ax_c.text(i, v + 1.5, f"{v:.2f} h", ha="center", va="bottom", fontweight="bold", fontsize=8.3, color=cols[i])
        ax_c.text(i, v / 2, f"VM cost\n{cost}", ha="center", va="center", color="white", fontsize=7.2, fontweight="bold")

    ax_c.annotate(
        "3.29× less CPU vs mm2\n4.11× less CPU vs vg",
        xy=(2.0, 20.5), xytext=(2.0, 39.5),
        ha="center", va="bottom", fontsize=7.3, fontweight="bold", color=C_TA,
        arrowprops=dict(arrowstyle="-|>,head_width=0.25,head_length=0.45", color=C_TA, lw=1.1)
    )
    ax_c.set_xticks(x)
    ax_c.set_xticklabels(["vg giraffe\nv1.68.0", "minimap2\nv2.31", "TagAlign\nv2.1.2"], fontsize=8.0)
    ax_c.set_ylim(0, 72)
    ax_c.set_ylabel("Total CPU work (CPU-hours)")
    panel_label(ax_c, "c", "Total Compute Work & VM Cost")

    # ── Panel d: Index Construction Peak RAM (including vg OOM!)
    ax_d = fig.add_subplot(gs[1, 2])
    clean_ax(ax_d, "x")
    idx_labels = [
        "vg v1.68 (-W)\n(OOM-killed)",
        "vg v1.79 full\n(unfiltered)",
        "vg v1.68 d9\n(unweighted)",
        "TagAlign WGS\n(88 haps, full)",
        "TagAlign R2\nchr21 (464 haps)",
        "minimap2\n(1 hap linear)",
    ]
    idx_ram = [249.8, 150.2, 58.7, 20.0, 12.8, 11.7]
    idx_cols = ["#DC2626", C_VG, "#DB2777", C_TA, C_TA_MID, C_MM2]
    yi = np.arange(len(idx_labels))

    for i, (val, c) in enumerate(zip(idx_ram, idx_cols)):
        hatch = "///" if i == 0 else None
        alpha = 0.85 if i == 0 else 0.95
        ax_d.barh(yi[i], val, height=0.56, color=c, alpha=alpha, hatch=hatch, edgecolor="white" if i == 0 else "none", zorder=3)
        suffix = " GiB (OOM)" if i == 0 else (" GiB (SIGSEGV)" if i == 1 else " GiB")
        ax_d.text(val + 4.5, yi[i], f"{val:.1f}{suffix}", va="center", ha="left",
                  fontsize=7.1, fontweight="bold" if i in (0, 3) else "normal",
                  color="#B91C1C" if i == 0 else ("#0F766E" if i in (3, 4) else "#334155"))

    ax_d.axvline(251.0, color="#DC2626", ls="--", lw=0.9, alpha=0.65, zorder=2)
    ax_d.text(246, 5.1, "251 GiB\nVM limit", ha="right", va="center", fontsize=6.7, color="#B91C1C")
    ax_d.set_yticks(yi)
    ax_d.set_yticklabels(idx_labels, fontsize=7.2)
    ax_d.invert_yaxis()
    ax_d.set_xlim(0, 370)
    ax_d.set_xlabel("Peak index construction RAM (GiB)")
    panel_label(ax_d, "d", "Index Build Memory & Stability")

    plt.subplots_adjust(left=0.105, right=0.985, top=0.94, bottom=0.08)
    save_fig(fig, "fig1_wgs_hero", out_dirs)


# =============================================================================
# FIGURE 2: Full-WGS Stratified Small-Variant Accuracy + Pareto Frontier
# =============================================================================
def make_fig2(out_dirs):
    fig = plt.figure(figsize=(13.2, 5.9), dpi=300, facecolor="white")
    gs = fig.add_gridspec(1, 3, width_ratios=[1.10, 1.10, 1.12], wspace=0.34)

    strata = [
        "All regions (*)",
        "Easy (84% genome)",
        "All difficult",
        "Tandem repeats",
        "LowMap + SegDups",
        "Segmental dups",
    ]
    y = np.arange(len(strata))

    snp_ta  = [99.653, 99.980, 98.201, 99.472, 95.977, 91.662]
    snp_mm2 = [99.927, 99.992, 99.636, 99.851, 99.320, 98.585]
    snp_vg  = [99.777, 99.984, 98.853, 99.008, 97.717, 95.221]

    ind_ta  = [99.015, 99.912, 98.627, 99.319, 95.544, 93.116]
    ind_mm2 = [99.157, 99.930, 98.823, 99.406, 99.043, 98.651]
    ind_vg  = [96.672, 99.210, 95.590, 94.886, 96.069, 94.333]

    # ── Panel a: SNP F1 Cleveland Dumbbell Plot
    ax_a = fig.add_subplot(gs[0, 0])
    clean_ax(ax_a, "x")
    for i in range(len(strata)):
        lo = min(snp_ta[i], snp_mm2[i], snp_vg[i])
        hi = max(snp_ta[i], snp_mm2[i], snp_vg[i])
        ax_a.plot([lo, hi], [i, i], color="#CBD5E1", lw=2.2, zorder=2)
    h_vg  = ax_a.scatter(snp_vg, y, s=52, color=C_VG, marker="s", zorder=3, label="vg giraffe v1.68.0")
    h_mm2 = ax_a.scatter(snp_mm2, y, s=56, color=C_MM2, marker="D", zorder=4, label="minimap2 v2.31")
    h_ta  = ax_a.scatter(snp_ta, y, s=70, color=C_TA, marker="o", edgecolor="white", lw=0.7, zorder=5, label="TagAlign v2.1.2")

    ax_a.text(snp_ta[0] - 0.15, 0 + 0.25, "99.65%", ha="right", va="top", fontsize=7.0, fontweight="bold", color=C_TA)
    ax_a.text(snp_ta[3] - 0.15, 3 - 0.22, "99.47% (+0.46% vs vg)", ha="right", va="bottom", fontsize=6.9, fontweight="bold", color=C_TA)
    ax_a.text(snp_ta[5], 5 + 0.26, "91.66%", ha="center", va="top", fontsize=7.0, fontweight="bold", color=C_TA)
    ax_a.text(snp_vg[5], 5 - 0.24, "95.22%", ha="center", va="bottom", fontsize=6.8, color=C_VG)
    ax_a.text(snp_mm2[5], 5 - 0.24, "98.59%", ha="center", va="bottom", fontsize=6.8, color=C_MM2)

    ax_a.set_yticks(y)
    ax_a.set_yticklabels(strata, fontsize=8.0)
    ax_a.set_ylim(5.68, -0.62)
    ax_a.set_xlim(90.2, 100.6)
    ax_a.set_xlabel("SNP F1 score (%)")
    panel_label(ax_a, "a", "Full-WGS SNP F1 (GIAB v3.5)")

    # ── Panel b: Indel F1 Cleveland Dumbbell Plot
    ax_b = fig.add_subplot(gs[0, 1])
    clean_ax(ax_b, "x")
    for i in range(len(strata)):
        lo = min(ind_ta[i], ind_mm2[i], ind_vg[i])
        hi = max(ind_ta[i], ind_mm2[i], ind_vg[i])
        ax_b.plot([lo, hi], [i, i], color="#CBD5E1", lw=2.2, zorder=2)
    ax_b.scatter(ind_vg, y, s=52, color=C_VG, marker="s", zorder=3)
    ax_b.scatter(ind_mm2, y, s=56, color=C_MM2, marker="D", zorder=4)
    ax_b.scatter(ind_ta, y, s=70, color=C_TA, marker="o", edgecolor="white", lw=0.7, zorder=5)

    ax_b.text(ind_ta[0] - 0.15, 0 + 0.25, "99.02% (+2.34% vs vg)", ha="right", va="top", fontsize=6.9, fontweight="bold", color=C_TA)
    ax_b.text(ind_vg[0], 0 - 0.24, "96.67%", ha="center", va="bottom", fontsize=6.8, color=C_VG)
    ax_b.text(ind_ta[3] - 0.15, 3 + 0.25, "99.32% (+4.43% vs vg)", ha="right", va="top", fontsize=6.9, fontweight="bold", color=C_TA)
    ax_b.text(ind_vg[3], 3 - 0.24, "94.89%", ha="center", va="bottom", fontsize=6.8, color=C_VG)
    ax_b.text(ind_ta[5], 5 + 0.26, "93.12%", ha="center", va="top", fontsize=7.0, fontweight="bold", color=C_TA)
    ax_b.text(ind_mm2[5], 5 - 0.24, "98.65%", ha="center", va="bottom", fontsize=6.8, color=C_MM2)

    ax_b.set_yticks(y)
    ax_b.set_yticklabels([])
    ax_b.set_ylim(5.68, -0.62)
    ax_b.set_xlim(91.8, 100.6)
    ax_b.set_xlabel("Indel F1 score (%)")
    panel_label(ax_b, "b", "Full-WGS Indel F1 (GIAB v3.5)")

    # ── Panel c: Speed vs Accuracy Pareto Frontier (zero label overlap!)
    ax_c = fig.add_subplot(gs[0, 2])
    clean_ax(ax_c, "both")

    traj_x = [56.85, 107.13, 87.50, 62.68]
    traj_y = [98.601, 98.997, 99.018, 99.015]
    ax_c.plot(traj_x, traj_y, color="#99F6E4", lw=1.6, ls="--", zorder=2)

    pts = [
        ("vg giraffe v1.68", 134.53, 96.672, C_VG, "s", 62),
        ("minimap2 v2.31",   128.67, 99.157, C_MM2, "D", 64),
        ("TagAlign v2.0.0",   56.85, 98.601, "#64748B", "o", 48),
        ("TagAlign v2.1.0",  107.13, 98.997, "#94A3B8", "o", 44),
        ("TagAlign v2.1.1",   87.50, 99.018, "#0D9488", "o", 48),
        ("TagAlign v2.1.2",   62.68, 99.015, C_TA, "*", 185),
    ]
    for label, tx, ty, col, mk, sz in pts:
        ax_c.scatter([tx], [ty], s=sz, color=col, marker=mk,
                     edgecolor="white" if mk in ("*", "o") else "none", lw=0.7, zorder=4)

    # Clean, collision-free annotations with subtle leader lines where helpful
    ax_c.annotate("TagAlign v2.1.2\n(62.7m, 99.02%)", (62.68, 99.015), xytext=(64, 99.38),
                  ha="center", va="center", fontsize=7.6, fontweight="bold", color=C_TA,
                  arrowprops=dict(arrowstyle="-", color=C_TA, lw=0.8, alpha=0.7))
    ax_c.annotate("minimap2 v2.31\n(128.7m, 99.16%)", (128.67, 99.157), xytext=(126, 99.45),
                  ha="center", va="center", fontsize=7.2, fontweight="bold", color=C_MM2)
    ax_c.annotate("v2.1.1", (87.50, 99.018), xytext=(87.5, 98.76), ha="center", va="top",
                  fontsize=6.9, color="#0D9488", arrowprops=dict(arrowstyle="-", color="#0D9488", lw=0.6))
    ax_c.annotate("v2.1.0", (107.13, 98.997), xytext=(111.5, 98.74), ha="center", va="top",
                  fontsize=6.9, color="#64748B", arrowprops=dict(arrowstyle="-", color="#94A3B8", lw=0.6))
    ax_c.annotate("v2.0.0\n(56.9m)", (56.85, 98.601), xytext=(56.85, 98.26), ha="center", va="top",
                  fontsize=6.9, color="#475569")
    ax_c.annotate("vg giraffe v1.68\n(134.5m, 96.67%)", (134.53, 96.672), xytext=(126, 96.98),
                  ha="right", va="center", fontsize=7.2, fontweight="bold", color=C_VG)

    ax_c.annotate(
        "Faster & more accurate",
        xy=(46, 99.22), xytext=(72, 97.60),
        ha="center", va="center", fontsize=7.0, style="italic", color=C_TA,
        arrowprops=dict(arrowstyle="-|>,head_width=0.25,head_length=0.45", color=C_TA, lw=1.0, alpha=0.65)
    )
    ax_c.set_xlim(42, 146)
    ax_c.set_ylim(96.35, 99.65)
    ax_c.set_xlabel("Pure WGS alignment time (min, 32 vCPUs)")
    ax_c.set_ylabel("Genome-wide Indel F1 (%)")
    panel_label(ax_c, "c", "Speed vs. Accuracy Pareto Frontier")

    fig.legend(
        handles=[h_ta, h_mm2, h_vg],
        loc="lower center", ncol=3, frameon=False, fontsize=8.0, bbox_to_anchor=(0.38, 0.01)
    )
    plt.subplots_adjust(left=0.125, right=0.985, top=0.89, bottom=0.16)
    save_fig(fig, "fig2_wgs_smallvar", out_dirs)


# =============================================================================
# FIGURE 3: Structural Variants (CMRG + v5.0q) & Symmetric 3-Way Complementarity
# =============================================================================
def make_fig3(out_dirs):
    fig = plt.figure(figsize=(13.2, 5.5), dpi=300, facecolor="white")
    gs = fig.add_gridspec(1, 3, width_ratios=[1.0, 1.0, 1.25], wspace=0.33)

    metrics = ["F1", "Precision", "Recall"]
    x = np.arange(len(metrics))
    w = 0.25

    # ── Panel a: NIST CMRG Dark Clinical Genes (216 SVs, 273 genes)
    ax_a = fig.add_subplot(gs[0, 0])
    clean_ax(ax_a, "y")
    cmrg_ta  = [93.53, 97.01, 90.28]
    cmrg_mm2 = [91.94, 94.17, 89.81]
    cmrg_vg  = [84.86, 84.09, 85.65]

    b1 = ax_a.bar(x - w, cmrg_ta, w, color=C_TA, label="TagAlign v2.1.2", zorder=3)
    b2 = ax_a.bar(x,     cmrg_mm2, w, color=C_MM2, label="minimap2 v2.31", zorder=3)
    b3 = ax_a.bar(x + w, cmrg_vg, w, color=C_VG, label="vg giraffe v1.68.0", zorder=3)

    for bars, col in [(b1, C_TA), (b2, C_MM2), (b3, C_VG)]:
        for bar in bars:
            h = bar.get_height()
            ax_a.text(bar.get_x() + bar.get_width()/2, h + 0.55, f"{h:.1f}%",
                      ha="center", va="bottom", fontsize=6.6, fontweight="bold" if col == C_TA else "normal", color=col)

    ax_a.text(0.5, 0.96, "FP calls: TagAlign 6  |  minimap2 12  |  vg 35",
              transform=ax_a.transAxes, ha="center", va="top", fontsize=7.0, color="#334155")
    ax_a.set_xticks(x)
    ax_a.set_xticklabels(metrics, fontsize=8.2)
    ax_a.set_ylim(75, 104.5)
    ax_a.set_ylabel("Score (%)")
    panel_label(ax_a, "a", "CMRG Dark Clinical Genes (216 SVs)")

    # ── Panel b: Whole-Genome NIST GIAB v5.0q SVs (28,123 SVs)
    ax_b = fig.add_subplot(gs[0, 1])
    clean_ax(ax_b, "y")
    v5_ta  = [83.78, 91.39, 77.34]
    v5_mm2 = [85.33, 93.22, 78.68]
    v5_vg  = [76.49, 80.30, 73.02]

    b1b = ax_b.bar(x - w, v5_ta, w, color=C_TA, zorder=3)
    b2b = ax_b.bar(x,     v5_mm2, w, color=C_MM2, zorder=3)
    b3b = ax_b.bar(x + w, v5_vg, w, color=C_VG, zorder=3)

    for bars, col in [(b1b, C_TA), (b2b, C_MM2), (b3b, C_VG)]:
        for bar in bars:
            h = bar.get_height()
            ax_b.text(bar.get_x() + bar.get_width()/2, h + 0.65, f"{h:.1f}%",
                      ha="center", va="bottom", fontsize=6.6, fontweight="bold" if col == C_TA else "normal", color=col)

    ax_b.text(0.5, 0.96, "FP calls: TagAlign 1,848  |  mm2 1,463  |  vg 4,523",
              transform=ax_b.transAxes, ha="center", va="top", fontsize=7.0, color="#334155")
    ax_b.set_xticks(x)
    ax_b.set_xticklabels(metrics, fontsize=8.2)
    ax_b.set_ylim(65, 102.5)
    ax_b.set_ylabel("Score (%)")
    panel_label(ax_b, "b", "Whole-Genome GIAB v5.0q (28,123 SVs)")

    # ── Panel c: Strictly Symmetric Pairwise Discordance (Zero Cherry-Picking!)
    ax_c = fig.add_subplot(gs[0, 2])
    clean_ax(ax_c, "x")
    rows = [
        ("CMRG SVs\nvs vg giraffe",   -6,     16,     C_VG,  "6",      "16"),
        ("CMRG SVs\nvs minimap2",    -4,     5,      C_MM2, "4",      "5"),
        ("Indels\nvs vg giraffe",    -10737, 21039,  C_VG,  "10,737", "21,039"),
        ("Indels\nvs minimap2",      -818,   274,    C_MM2, "818",    "274"),
        ("SNPs\nvs vg giraffe",      -4041,  2725,   C_VG,  "4,041",  "2,725"),
        ("SNPs\nvs minimap2",        -5318,  1063,   C_MM2, "5,318",  "1,063"),
    ]
    yr = np.arange(len(rows))
    for i, (lab, neg_v, pos_v, c_comp, neg_s, pos_s) in enumerate(rows):
        lv = -np.log10(abs(neg_v) + 1)
        rv = np.log10(pos_v + 1)
        ax_c.barh(i, lv, height=0.56, color=c_comp, alpha=0.88, zorder=3)
        ax_c.barh(i, rv, height=0.56, color=C_TA, alpha=0.95, zorder=3)
        ax_c.text(lv - 0.14, i, neg_s, ha="right", va="center", fontsize=7.1, color=c_comp, fontweight="bold")
        ax_c.text(rv + 0.14, i, pos_s, ha="left", va="center", fontsize=7.1, color=C_TA, fontweight="bold")

    ax_c.axvline(0, color="#334155", lw=0.9, zorder=4)
    ax_c.set_yticks(yr)
    ax_c.set_yticklabels([r[0] for r in rows], fontsize=7.5)
    ax_c.set_xlim(-5.6, 5.9)
    ax_c.set_xticks([-4, -2, 0, 2, 4])
    ax_c.set_xticklabels(["10⁴", "10²", "0", "10²", "10⁴"])
    ax_c.set_xlabel("← minimap2 / vg giraffe-only TPs  |  TagAlign-only TPs →", fontsize=7.9)
    panel_label(ax_c, "c", "Symmetric Pairwise Discordance (Log Scale)")

    fig.legend(
        handles=[b1, b2, b3],
        loc="lower center", ncol=3, frameon=False, fontsize=8.0, bbox_to_anchor=(0.35, 0.01)
    )
    plt.subplots_adjust(left=0.055, right=0.985, top=0.89, bottom=0.17)
    save_fig(fig, "fig3_wgs_sv_and_symmetry", out_dirs)


# =============================================================================
# FIGURE 4: Generalization (MHC LOO, ONT R10.4.1, HG005 HiFi, HPRC R2 Scaling)
# =============================================================================
def make_fig4(out_dirs):
    fig = plt.figure(figsize=(13.0, 6.6), dpi=300, facecolor="white")
    gs = fig.add_gridspec(2, 2, hspace=0.50, wspace=0.28)

    # ── Panel a: MHC/HLA Leave-One-Out (6,669 reads)
    ax_a = fig.add_subplot(gs[0, 0])
    clean_ax(ax_a, "y")
    x = np.arange(3)
    acc = [99.10, 97.90, 97.36]
    err = [0.52, 1.43, 1.88]
    cols = [C_TA, C_VG, C_MM2]

    ax_a.bar(x, err, width=0.46, color=cols, zorder=3)
    for i, (e, a) in enumerate(zip(err, acc)):
        ax_a.text(i, e + 0.06, f"{e:.2f}% err\n({a:.2f}% acc)", ha="center", va="bottom",
                  fontsize=7.2, fontweight="bold" if i == 0 else "normal", color=cols[i])
    ax_a.annotate("3.6× fewer MAPQ 60\nmis-mappings vs mm2", xy=(0.0, 0.92), xytext=(0.12, 1.72),
                  ha="center", va="bottom", fontsize=7.2, fontweight="bold", color=C_TA,
                  arrowprops=dict(arrowstyle="-|>,head_width=0.25,head_length=0.45", color=C_TA, lw=1.1))
    ax_a.set_xticks(x)
    ax_a.set_xticklabels(["TagAlign\n(Move-TAG)", "vg giraffe\n(GBZ)", "minimap2\n(linear)"], fontsize=8.0)
    ax_a.set_ylim(0, 2.55)
    ax_a.set_ylabel("MAPQ 60 mis-mapping rate (%)")
    panel_label(ax_a, "a", "MHC / HLA Leave-One-Out (6,669 reads)")

    # ── Panel b: ONT R10.4.1 SUP Generalization (HG002 chr20, 30x)
    ax_b = fig.add_subplot(gs[0, 1])
    clean_ax(ax_b, "y")
    cats = ["SegDups\nSNP F1", "AllDifficult\nSNP F1", "chr20 SV\nTruvari F1"]
    xb = np.arange(len(cats))
    wb = 0.30
    ont_ta = [80.81, 89.01, 80.79]
    ont_mm2 = [65.35, 77.93, 78.61]
    b1 = ax_b.bar(xb - wb/2, ont_ta, wb, color=C_TA, label="TagAlign -x ont (55.6 s, 9.8× faster)", zorder=3)
    b2 = ax_b.bar(xb + wb/2, ont_mm2, wb, color=C_MM2, label="minimap2 -x lr:hq (544.4 s)", zorder=3)
    for bars, col in [(b1, C_TA), (b2, C_MM2)]:
        for bar in bars:
            h = bar.get_height()
            ax_b.text(bar.get_x() + bar.get_width()/2, h + 0.9, f"{h:.1f}%",
                      ha="center", va="bottom", fontsize=7.2, fontweight="bold" if col == C_TA else "normal", color=col)
    ax_b.text(0, 86.8, "+15.5%", ha="center", fontsize=7.2, fontweight="bold", color=C_TA)
    ax_b.text(1, 94.8, "+11.1%", ha="center", fontsize=7.2, fontweight="bold", color=C_TA)
    ax_b.set_xticks(xb)
    ax_b.set_xticklabels(cats, fontsize=7.9)
    ax_b.set_ylim(55, 111)
    ax_b.set_ylabel("F1 score (%)")
    panel_label(ax_b, "b", "Cross-Platform ONT R10.4.1 SUP (HG002 chr20)")
    ax_b.legend(frameon=False, loc="upper right", fontsize=7.0)

    # ── Panel c: Second Ancestry HG005 HiFi (chr20, 30x)
    ax_c = fig.add_subplot(gs[1, 0])
    clean_ax(ax_c, "y")
    cats_c = ["AllTandemRepeats\nIndel F1", "AllDifficult\nSNP F1"]
    xc = np.arange(len(cats_c))
    hg5_ta = [100.00, 80.08]
    hg5_mm2 = [92.15, 75.37]
    b1 = ax_c.bar(xc - wb/2, hg5_ta, wb, color=C_TA, label="TagAlign (32.6 s; 11.6× vs mm2, 31.3× vs vg)", zorder=3)
    b2 = ax_c.bar(xc + wb/2, hg5_mm2, wb, color=C_MM2, label="minimap2 (377.4 s)", zorder=3)
    for bars, col in [(b1, C_TA), (b2, C_MM2)]:
        for bar in bars:
            h = bar.get_height()
            ax_c.text(bar.get_x() + bar.get_width()/2, h + 0.9, f"{h:.1f}%",
                      ha="center", va="bottom", fontsize=7.4, fontweight="bold" if col == C_TA else "normal", color=col)
    ax_c.set_xticks(xc)
    ax_c.set_xticklabels(cats_c, fontsize=8.0)
    ax_c.set_ylim(65, 117)
    ax_c.set_ylabel("F1 score (%)")
    panel_label(ax_c, "c", "Independent Ancestry Generalization (HG005 HiFi)")
    ax_c.legend(frameon=False, loc="upper right", fontsize=7.0)

    # ── Panel d: HPRC Release 2 (464 Haplotypes) Sublinear Scaling on chr21
    ax_d = fig.add_subplot(gs[1, 1])
    clean_ax(ax_d, "both")
    x_h = np.array([88, 464])
    disk_actual = np.array([1.55, 6.00])
    disk_linear = np.array([1.55, 1.55 * 5.2727])

    ax_d.plot(x_h, disk_linear, color=C_MUTED, ls="--", lw=1.6, marker="o", ms=5, label="Linear O(H) scaling (5.27× → 8.17 GiB)")
    ax_d.plot(x_h, disk_actual, color=C_TA, lw=2.4, marker="o", ms=7.5, markeredgecolor="white", markeredgewidth=0.8, label="TagAlign Move-TAG (3.86× → 6.00 GiB)")
    ax_d.fill_between(x_h, disk_actual, disk_linear, color=C_TA_LIGHT, alpha=0.35)

    ax_d.annotate("HPRC v1.1\n88 haps: 1.55 GiB", (88, 1.55), xytext=(110, 3.85),
                  ha="left", va="center", fontsize=7.2, color="#334155",
                  arrowprops=dict(arrowstyle="-", color="#64748B", lw=0.7))
    ax_d.annotate(
        "HPRC Release 2 (464 haps, 5.27×)\n6.00 GiB disk (3.86× sublinear)\n12.8 GiB peak RAM  |  25.5 min build",
        (464, 5.82), xytext=(455, 2.15), ha="right", va="center",
        fontsize=7.2, fontweight="bold", color=C_TA,
        arrowprops=dict(arrowstyle="-|>,head_width=0.25,head_length=0.45", color=C_TA, lw=1.0)
    )
    ax_d.set_xlim(50, 505)
    ax_d.set_ylim(0, 9.6)
    ax_d.set_xlabel("Indexed haplotypes on chr21 (HPRC v1.1 → Release 2 v2.1)")
    ax_d.set_ylabel("TagAlign index size on disk (GiB)")
    panel_label(ax_d, "d", "Sublinear Scaling to 464 Haplotypes (HPRC R2)")
    ax_d.legend(frameon=False, loc="upper left", fontsize=7.0)

    plt.subplots_adjust(left=0.065, right=0.98, top=0.92, bottom=0.09)
    save_fig(fig, "fig4_generalization_ont_r2", out_dirs)


# =============================================================================
# FIGURE 5 (Redesigned Figure 6): Sequence Tube Map + IGV Read Pileups
# =============================================================================
def draw_tube_ribbon(ax, x0, x1, y_top_0, y_bot_0, y_top_m, y_bot_m, color, alpha=0.85, n_lines=0, line_col="white", zorder=2):
    xm1 = x0 + (x1 - x0) * 0.20
    xm2 = x0 + (x1 - x0) * 0.31
    xm3 = x0 + (x1 - x0) * 0.69
    xm4 = x0 + (x1 - x0) * 0.80

    def cubic(t, p0, p1, p2, p3):
        u = 1.0 - t
        return (u**3)*p0 + 3*(u**2)*t*p1 + 3*u*(t**2)*p2 + (t**3)*p3

    t = np.linspace(0, 1, 45)
    x_l = cubic(t, x0, xm1, xm1, xm2)
    x_c = np.linspace(xm2, xm3, 30)
    x_r = cubic(t, xm3, xm4, xm4, x1)
    xs = np.concatenate([x_l, x_c, x_r])

    yt = np.concatenate([
        cubic(t, y_top_0, y_top_0, y_top_m, y_top_m),
        np.full_like(x_c, y_top_m),
        cubic(t, y_top_m, y_top_m, y_top_0, y_top_0),
    ])
    yb = np.concatenate([
        cubic(t, y_bot_0, y_bot_0, y_bot_m, y_bot_m),
        np.full_like(x_c, y_bot_m),
        cubic(t, y_bot_m, y_bot_m, y_bot_0, y_bot_0),
    ])

    ax.fill_between(xs, yb, yt, color=color, alpha=alpha, linewidth=0, zorder=zorder)
    ax.plot(xs, yt, color=color, lw=0.7, alpha=min(1.0, alpha + 0.12), zorder=zorder + 0.2)
    ax.plot(xs, yb, color=color, lw=0.7, alpha=min(1.0, alpha + 0.12), zorder=zorder + 0.2)

    if n_lines > 0:
        for frac in np.linspace(0.14, 0.86, n_lines):
            ym = yb + frac * (yt - yb)
            ax.plot(xs, ym, color=line_col, lw=0.45, alpha=0.45, zorder=zorder + 0.3)

    return xs, (yb + yt) * 0.5


def make_fig5_bubble(out_dirs):
    with open("benchmarks/bubble_locus/chr20_25544091.json") as f:
        data = json.load(f)

    gfa = data["gfa_bubble"]
    pos = gfa["pos"]

    fig = plt.figure(figsize=(13.2, 8.4), dpi=300, facecolor="white")
    gs = fig.add_gridspec(2, 3, height_ratios=[1.02, 1.52], hspace=0.28, wspace=0.12)

    # ── Panel a: True Sequence Tube Map (Zero PowerPoint Boxes!)
    ax_a = fig.add_subplot(gs[0, :])
    ax_a.set_xlim(0, 100)
    ax_a.set_ylim(0, 38)
    ax_a.axis("off")

    ax_a.text(0.0, 37.0, "a", fontsize=11.5, fontweight="bold", color="#0F172A", va="top")
    ax_a.text(
        1.8, 37.0,
        "Sequence Tube Map of HPRC Pangenome Bubble at chr20:25,544,091 (+8,374 bp Insertion; 49 Spanning Haplotypes)",
        fontsize=9.8, fontweight="bold", color="#0F172A", va="top"
    )

    # Coordinate scale axis across bottom of panel a
    ax_a.plot([3.0, 97.0], [2.4, 2.4], color="#CBD5E1", lw=0.9, zorder=1)
    for tx, lbl in [(3.0, "25,543.2 kb"), (17.0, "25,543.9 kb"), (50.0, "chr20:25,544,091 (breakpoint)"), (83.0, "25,544.6 kb"), (97.0, "25,545.1 kb")]:
        ax_a.plot([tx, tx], [1.9, 2.9], color="#64748B", lw=0.9, zorder=2)
        ax_a.text(tx, 0.3, lbl, ha="center", va="bottom", fontsize=7.0,
                  fontweight="bold" if "breakpoint" in lbl else "normal",
                  color="#0F766E" if "breakpoint" in lbl else "#64748B")

    # Left & right flanking conserved bundles (all 49 haplotypes merged)
    for x0, x1, n_lbl in [(3.0, 17.0, "Left flank\nNode 41460598\n(49/49 haps)"), (83.0, 97.0, "Right flank\nNode 41460654\n(49/49 haps)")]:
        ax_a.add_patch(patches.Rectangle((x0, 16.5), x1 - x0, 5.8, facecolor="#94A3B8", edgecolor="none", alpha=0.88, zorder=2))
        ax_a.add_patch(patches.Rectangle((x0, 14.7), x1 - x0, 1.8, facecolor=C_TA, edgecolor="none", alpha=0.92, zorder=2))
        for yf in np.linspace(17.2, 21.6, 7):
            ax_a.plot([x0, x1], [yf, yf], color="white", lw=0.45, alpha=0.45, zorder=2.5)
        for yf in np.linspace(15.1, 16.1, 2):
            ax_a.plot([x0, x1], [yf, yf], color="#CCFBF1", lw=0.45, alpha=0.65, zorder=2.5)
        ax_a.text((x0 + x1)/2, 23.4, n_lbl, ha="center", va="bottom", fontsize=7.1, color="#334155", linespacing=1.25)

    # Upper tube: GRCh38 linear reference backbone (43/49 haplotypes)
    draw_tube_ribbon(
        ax_a, 17.0, 83.0,
        y_top_0=22.3, y_bot_0=16.5,
        y_top_m=30.6, y_bot_m=24.8,
        color="#94A3B8", alpha=0.82, n_lines=8, line_col="white", zorder=2
    )
    ax_a.text(
        50.0, 31.3,
        f"GRCh38 Linear Reference Backbone   |   43 / 49 HPRC haplotypes (+0 bp, {gfa['ref_n_nodes']} nodes)",
        ha="center", va="bottom", fontsize=7.7, fontweight="bold", color="#334155"
    )

    # Lower tube: ALT +8,374 bp insertion bubble (6/49 haplotypes)
    xs_alt, ym_alt = draw_tube_ribbon(
        ax_a, 17.0, 83.0,
        y_top_0=16.5, y_bot_0=14.7,
        y_top_m=12.0, y_bot_m=7.8,
        color=C_TA, alpha=0.90, n_lines=5, line_col="#CCFBF1", zorder=3
    )
    ax_a.text(
        50.0, 6.9,
        "ALT Structural Insertion Bubble (+8,374 bp, 36 nodes)   |   6 / 49 haplotypes (HG00741#2, HG02486#2, HG02818#1, …)",
        ha="center", va="top", fontsize=7.6, fontweight="bold", color="#0F766E"
    )

    # Coral HG002 HiFi read ribbon smoothly traversing the ALT tube + Move-TAG anchor ticks
    ax_a.plot([3.0, 17.0], [15.6, 15.6], color=C_CORAL, lw=2.3, zorder=5)
    ax_a.plot(xs_alt, ym_alt, color=C_CORAL, lw=2.3, zorder=5)
    ax_a.plot([83.0, 97.0], [15.6, 15.6], color=C_CORAL, lw=2.3, zorder=5)

    anchor_idx = np.linspace(26, len(xs_alt) - 27, 17, dtype=int)
    for ai in anchor_idx:
        ax_a.plot([xs_alt[ai], xs_alt[ai]], [ym_alt[ai] - 0.9, ym_alt[ai] + 0.9], color="white", lw=1.1, zorder=6)

    # Clean vertical projection guide in generous open central white space (zero overlap!)
    ax_a.annotate(
        "", xy=(50.0, 24.4), xytext=(50.0, 12.3),
        arrowprops=dict(arrowstyle="-|>,head_width=0.3,head_length=0.5", color=C_TA, lw=1.35, ls="--"),
        zorder=5
    )
    ax_a.text(
        51.1, 18.4,
        "Exact graph-guided linear surjection\n512-bit hap_mask → HG00741#2\nEmits 8373I @ chr20:25,544,091 (0 clips)",
        ha="left", va="center", fontsize=7.1, fontweight="bold", color="#0F766E", linespacing=1.32
    )
    ax_a.text(
        48.9, 18.4,
        "HG002 HiFi read (m64012…/47384)\nMove-TAG anchors (white ticks)\nspan entire 8.4 kb insertion",
        ha="right", va="center", fontsize=7.1, color=C_CORAL, fontweight="bold", linespacing=1.32
    )

    # ── Panels b, c, d: Crisp IGV-Style Read Pileups
    panels = [
        ("tagalign",   "b", "TagAlign (88-hap Move-TAG)", C_TA),
        ("minimap2",   "c", "minimap2 (Linear GRCh38)",   C_MM2),
        ("vg_giraffe", "d", "vg giraffe (88-hap GBZ)",    C_VG),
    ]
    win_l = pos - 10500
    win_r = pos + 10500

    for col, (key, letter, title, accent) in enumerate(panels):
        ax = fig.add_subplot(gs[1, col])
        ax.set_facecolor("#FAFAFA")
        clean_ax(ax, "x")
        al = data["aligners"][key]
        reads = al["pileup"]["reads"]
        summ = al["pileup"]["summary"]
        sn = al["sniffles2"]

        y_max = max(len(reads), 38) + 5.2
        # Stop breakpoint dotted guide cleanly at header divider so it never crosses text!
        ax.plot([0.0, 0.0], [-1.2, y_max * 0.865], color="#64748B", ls=":", lw=1.0, alpha=0.85, zorder=1)

        n_reads = len(reads)
        for row_i, r in enumerate(reads):
            y = n_reads - 1 - row_i
            xs_kb = (max(r["start"], win_l) - pos) / 1000.0
            xe_kb = (min(r["end"], win_r) - pos) / 1000.0

            cls = r["cls"]
            if cls == "full_ins_span":
                col_bar, alpha = C_TA, 0.96
            elif cls == "partial_ins_span":
                col_bar, alpha = C_MM2, 0.92
            elif cls in ("breakpoint_clipped", "supplementary_split"):
                col_bar, alpha = C_CORAL, 0.78
            else:
                col_bar, alpha = "#CBD5E1", 0.85

            ax.plot([xs_kb, xe_kb], [y, y], color=col_bar, lw=2.8, solid_capstyle="butt", alpha=alpha, zorder=2)

            if r["max_ins_bp"] >= 1000:
                ix_kb = (r["max_ins_pos"] - pos) / 1000.0
                mc = "#0F172A" if r["max_ins_bp"] >= 5000 else "#92400E"
                ax.scatter([ix_kb], [y], s=24, marker="D", color=mc, edgecolor="white", linewidth=0.5, zorder=4)

            if cls == "breakpoint_clipped":
                if r["lclip"] >= 1000 and abs(r["start"] - pos) <= 2000:
                    ax.scatter([xs_kb], [y], s=11, marker="<", color="#9F1239", zorder=4)
                if r["rclip"] >= 1000 and abs(r["end"] - pos) <= 2000:
                    ax.scatter([xe_kb], [y], s=11, marker=">", color="#9F1239", zorder=4)

        ax.set_xlim(-10.5, 10.5)
        ax.set_ylim(-1.2, y_max)
        ax.set_xlabel("Position relative to chr20:25,544,091 (kb)")
        if col == 0:
            ax.set_ylabel("HG002 HiFi reads (sorted by allele / status)")
        else:
            ax.set_yticklabels([])

        panel_label(ax, letter, title, y=1.03)

        if sn["called"] and sn["precision_flag"] == "PRECISE":
            stat_l1 = f"Sniffles2: PRECISE +{sn['svlen']:,} bp (GIAB TP)"
            stat_l2 = f"σ_pos = {sn['stdev_pos']:.1f} bp  |  σ_len = {sn['stdev_len']:.1f} bp  |  Full ≥5 kb spans: {summ['full_ins_span_ge5kb']}"
            scol = C_TA
        elif sn["called"]:
            stat_l1 = f"Sniffles2: IMPRECISE +{sn['svlen']:,} bp"
            stat_l2 = f"σ_pos = {sn['stdev_pos']:.1f} bp  |  σ_len = {sn['stdev_len']:.1f} bp  |  Full spans: 0 (Partial: {summ['partial_ins_span_1to5kb']}, Splits: {summ['supplementary_splits']})"
            scol = "#B45309"
        else:
            stat_l1 = "Sniffles2: MISSED (GIAB False Negative)"
            stat_l2 = f"Full spans: 0  |  Clips ≥1 kb: {summ['breakpoint_clipped_ge1kb']}  |  Ref reads: {summ['ref_allele_reads']}"
            scol = C_CORAL

        ax.text(0.02, 0.978, stat_l1, transform=ax.transAxes, ha="left", va="top",
                fontsize=7.6, fontweight="bold", color=scol, zorder=6)
        ax.text(0.02, 0.925, stat_l2, transform=ax.transAxes, ha="left", va="top",
                fontsize=6.5, color="#475569", zorder=6)
        ax.plot([0.02, 0.98], [0.875, 0.875], transform=ax.transAxes, color="#E2E8F0", lw=0.8, zorder=5)

    legend_handles = [
        patches.Patch(color=C_TA, label="Full ≥5 kb INS-spanning read (0 bp clip)"),
        plt.Line2D([0], [0], marker="D", color="w", markerfacecolor="#0F172A", markersize=5.8, label="Exact 8.37 kb INS in CIGAR"),
        patches.Patch(color=C_MM2, label="Truncated / partial INS span (1–5 kb)"),
        patches.Patch(color=C_CORAL, label="Breakpoint soft-clipped (≥1 kb) / split"),
        patches.Patch(color="#CBD5E1", label="Reference haplotype allele (0/1 het)"),
    ]
    fig.legend(handles=legend_handles, loc="lower center", ncol=5, frameon=False, fontsize=7.6, bbox_to_anchor=(0.5, 0.008))
    plt.subplots_adjust(bottom=0.09, top=0.96, left=0.055, right=0.985)
    save_fig(fig, "fig5_bubble_resolution", out_dirs)
    for d in out_dirs:
        shutil.copyfile(os.path.join(d, "fig5_bubble_resolution.png"), os.path.join(d, "fig6_bubble_resolution.png"))
        shutil.copyfile(os.path.join(d, "fig5_bubble_resolution.svg"), os.path.join(d, "fig6_bubble_resolution.svg"))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--artifact-fig-dir", default="", help="Optional artifact figures directory to mirror PNG/SVGs")
    args = ap.parse_args()
    out_dirs = ["docs/figures"]
    if args.artifact_fig_dir:
        out_dirs.append(args.artifact_fig_dir)
    make_fig1(out_dirs)
    make_fig2(out_dirs)
    make_fig3(out_dirs)
    make_fig4(out_dirs)
    make_fig5_bubble(out_dirs)


if __name__ == "__main__":
    main()
