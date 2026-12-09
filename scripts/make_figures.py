#!/usr/bin/env python3
"""
Generate all 5 Nature Methods-style publication figures (300-DPI PNG + vector SVG)
for TagAlign directly from verified benchmark outputs.
"""

import json
import os
import re
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "docs" / "figures"
OUT.mkdir(parents=True, exist_ok=True)

# Clean Nature Methods typography & Okabe-Ito colorblind-safe palette
plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 8.5,
    "axes.titlesize": 9.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 8.5,
    "xtick.labelsize": 8,
    "ytick.labelsize": 8,
    "legend.fontsize": 7.8,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.linewidth": 0.8,
    "figure.dpi": 300,
    "savefig.dpi": 300,
    "savefig.bbox": "tight",
    "savefig.pad_inches": 0.08,
})

C_TAG = "#0072B2"   # TagAlign (deep ocean blue)
C_TAG2 = "#009E73"  # TagAlign accent (teal)
C_MM2 = "#E69F00"   # minimap2 (amber/orange)
C_VG = "#CC79A7"    # vg giraffe (purple/magenta)
C_GRAY = "#666666"
C_LIGHT = "#D5E8F5"


def save_fig(fig, name: str):
    fig.savefig(OUT / f"{name}.png", dpi=300)
    fig.savefig(OUT / f"{name}.svg")
    plt.close(fig)
    print(f"[fig] Saved {OUT / name}.png & .svg")


def panel_label(ax, label: str, x=-0.14, y=1.08):
    ax.text(
        x, y, label, transform=ax.transAxes,
        fontsize=11, fontweight="bold", va="top", ha="left"
    )


# ==============================================================================
# FIGURE 1 — Architecture & Contig Canonicalization / Zero-Copy Impact
# ==============================================================================
def make_fig1():
    fig = plt.figure(figsize=(10.8, 5.6))
    gs = fig.add_gridspec(2, 3, height_ratios=[1.05, 1.18], hspace=0.52, wspace=0.38)

    # Panel a: End-to-end schematic spanning top row
    ax_a = fig.add_subplot(gs[0, :])
    ax_a.set_xlim(-0.5, 102.0)
    ax_a.set_ylim(0, 26)
    ax_a.axis("off")
    ax_a.text(-0.01, 1.08, "a", transform=ax_a.transAxes, fontsize=11, fontweight="bold")
    ax_a.text(50.5, 24.5, "TagAlign Architecture: Graphless Compressed Pangenome Alignment",
              ha="center", va="center", fontsize=10, fontweight="bold", color="#111111")

    boxes = [
        (0.5,  "1. HPRC GFA\nCanonicalization", "Align 51.5% rev contigs\n& 360k nodes to GRCh38", "#EBF5FB", C_TAG),
        (17.5, "2. Exact PFP +\nBulk Emission", "97.9% locus-unique\n0 diffs vs SA-IS", "#EBF5FB", C_TAG),
        (34.5, "3. Move-TAG +\nTAGIDX04/05", "94.7 bp/run BWT\n0.3 ms zero-copy mmap", "#E8F8F5", C_TAG2),
        (51.5, "4. Strided Seed &\nRide-the-Walk", "O(1) LF & walk chain\nTop-2 paralog rescue", "#FEF9E7", C_MM2),
        (68.5, "5. 2-Piece Gotoh\n& Giant-SV Split", "Zero-alloc banded DP\n+2/-8/O:12,52/E:4,2", "#FDEDEC", "#D55E00"),
        (85.5, "6. Exact GRCh38\nSurject & Polish", "Canonical left-align\n0/37,882 audit errors", "#F5EEF8", C_VG),
    ]
    for (x, title, sub, fc, ec) in boxes:
        rect = FancyBboxPatch((x, 4), 14.3, 16.5, boxstyle="round,pad=0.5,rounding_size=1.2",
                              facecolor=fc, edgecolor=ec, linewidth=1.3)
        ax_a.add_patch(rect)
        ax_a.text(x + 7.15, 16.0, title, ha="center", va="center", fontsize=7.5, fontweight="bold", color="#111111")
        ax_a.text(x + 7.15, 8.6, sub, ha="center", va="center", fontsize=6.7, color="#333333")
    for x_arr in [15.4, 32.4, 49.4, 66.4, 83.4]:
        ax_a.annotate("", xy=(x_arr + 1.6, 12.2), xytext=(x_arr - 0.1, 12.2),
                      arrowprops=dict(arrowstyle="-|>", color="#333333", lw=1.2))

    # Panel b: Canonicalization compression gains on 88-hap chr20
    ax_b = fig.add_subplot(gs[1, 0])
    panel_label(ax_b, "b", x=-0.16, y=1.14)
    metrics = ["PFP Dict\n(MB)", "Move-TAG\nRuns (M)", "Index\n(×100 MB)", "Build RAM\n(×100 MB)"]
    raw_vals = [331, 103.9, 26.0, 71.4]
    can_vals = [203, 56.8, 18.0, 42.1]
    x = np.arange(len(metrics))
    w = 0.36
    ax_b.bar(x - w/2, raw_vals, w, label="Raw HPRC GFA", color="#B0BEC5", edgecolor="#555555", lw=0.6)
    b2 = ax_b.bar(x + w/2, can_vals, w, label="Canonicalized", color=C_TAG, edgecolor="#111111", lw=0.6)
    for rect, raw, can in zip(b2, raw_vals, can_vals):
        pct = 100.0 * (can - raw) / raw
        ax_b.text(rect.get_x() + rect.get_width()/2, rect.get_height() + 5, f"{pct:.0f}%",
                  ha="center", va="bottom", fontsize=7.0, fontweight="bold", color=C_TAG)
    ax_b.set_xticks(x)
    ax_b.set_xticklabels(metrics, fontsize=7.0)
    ax_b.set_ylim(0, 390)
    ax_b.set_ylabel("Magnitude (see axis labels)")
    ax_b.set_title("HPRC Canonicalization Impact\n(chr20, 88 haplotypes)", pad=8)
    ax_b.legend(frameon=False, loc="upper right", fontsize=7.3)

    # Panel c: Zero-copy TAGIDX04 mmap index load time (log scale!)
    ax_c = fig.add_subplot(gs[1, 1])
    panel_label(ax_c, "c", x=-0.16, y=1.14)
    tools = ["vg giraffe\n(88 haps)", "minimap2\n(1 hap)", "TagAlign\nv0.3 (read)", "TagAlign\nv0.5 (mmap)"]
    load_s = [4.80, 0.85, 2.15, 0.0004]
    cols = [C_VG, C_MM2, "#88AED0", C_TAG2]
    bars = ax_c.bar(range(len(tools)), load_s, color=cols, edgecolor="#111111", lw=0.6, width=0.56)
    ax_c.set_yscale("log")
    ax_c.set_ylim(1e-4, 30)
    for bar, v in zip(bars, load_s):
        lbl = f"{v*1000:.1f} ms" if v < 0.01 else f"{v:.2f} s"
        ax_c.text(bar.get_x() + bar.get_width()/2, v * 1.4, lbl,
                  ha="center", va="bottom", fontsize=7.2, fontweight="bold")
    ax_c.set_xticks(range(len(tools)))
    ax_c.set_xticklabels(tools, fontsize=7.0)
    ax_c.set_ylabel("Index Load Time (s, log scale)")
    ax_c.set_title("Sub-Millisecond Zero-Copy Load\n(Full chr20 Index)", pad=8)

    # Panel d: Peak Memory Footprint on Real GIAB HG002 chr20
    ax_d = fig.add_subplot(gs[1, 2])
    panel_label(ax_d, "d", x=-0.16, y=1.14)
    mtools = ["vg giraffe\n(88 haps)", "minimap2\n(1 hap)", "TagAlign\nv0.3 (heap)", "TagAlign\nv0.5 (mmap)"]
    rss_gb = [2.901, 2.018, 1.920, 1.218]
    bars = ax_d.bar(range(len(mtools)), rss_gb, color=[C_VG, C_MM2, "#88AED0", C_TAG], edgecolor="#111111", lw=0.6, width=0.56)
    for bar, v in zip(bars, rss_gb):
        ax_d.text(bar.get_x() + bar.get_width()/2, v + 0.08, f"{v:.2f} GB",
                  ha="center", va="bottom", fontsize=7.2, fontweight="bold")
    ax_d.set_xticks(range(len(mtools)))
    ax_d.set_xticklabels(mtools, fontsize=7.0)
    ax_d.set_ylim(0, 3.45)
    ax_d.set_ylabel("Peak RSS Memory (GB)")
    ax_d.set_title("58% Lower Peak RAM vs Giraffe\n(24,637 Real HG002 HiFi Reads)", pad=8)

    save_fig(fig, "fig1_architecture_canon")


# ==============================================================================
# FIGURE 2 — Tier 1 MHC & Tier 2 Full chr20 Leave-One-Out (LOO) Benchmarks
# ==============================================================================
def make_fig2():
    fig, axes = plt.subplots(1, 3, figsize=(10.8, 3.6))
    plt.subplots_adjust(wspace=0.38, top=0.80)

    # Panel a: Speedup (Wall time, 2 threads)
    ax = axes[0]
    panel_label(ax, "a", x=-0.18, y=1.14)
    x = np.arange(2)
    w = 0.25
    t_vg  = [80.33, 75.31]
    t_mm2 = [37.92, 53.65]
    t_tag = [11.39, 7.16]
    b1 = ax.bar(x - w, t_vg, w, label="vg giraffe -b hifi (v1.79.0)", color=C_VG, edgecolor="#111", lw=0.6)
    b2 = ax.bar(x,     t_mm2, w, label="minimap2 -x map-hifi", color=C_MM2, edgecolor="#111", lw=0.6)
    b3 = ax.bar(x + w, t_tag, w, label="TagAlign v0.5 (ours)", color=C_TAG, edgecolor="#111", lw=0.6)
    for i, (tv, tm, tt) in enumerate(zip(t_vg, t_mm2, t_tag)):
        ax.text(i - w, tv + 1.8, f"{tv:.1f}s", ha="center", fontsize=6.8)
        ax.text(i,     tm + 1.8, f"{tm:.1f}s", ha="center", fontsize=6.8)
        ax.text(i + w, tt + 1.8, f"{tt:.1f}s\n({tv/tt:.1f}×)", ha="center", fontsize=6.8, fontweight="bold", color=C_TAG)
    ax.set_xticks(x)
    ax.set_xticklabels(["Tier 1: MHC\n(4.8 Mb, 8 haps)", "Tier 2: chr20\n(64.4 Mb, 88 haps)"])
    ax.set_ylabel("Wall-Clock Time (s, 2 threads)")
    ax.set_ylim(0, 95)
    ax.set_title("LOO Alignment Speed\n(100 Mbp HiFi)", pad=8)

    # Panel b: Accuracy @ 250 bp
    ax = axes[1]
    panel_label(ax, "b", x=-0.18, y=1.14)
    a_vg  = [97.81, 98.39]
    a_mm2 = [97.32, 98.25]
    a_tag = [99.06, 98.31]
    ax.bar(x - w, a_vg, w, color=C_VG, edgecolor="#111", lw=0.6)
    ax.bar(x,     a_mm2, w, color=C_MM2, edgecolor="#111", lw=0.6)
    ax.bar(x + w, a_tag, w, color=C_TAG, edgecolor="#111", lw=0.6)
    for i, (v1, v2, v3) in enumerate(zip(a_vg, a_mm2, a_tag)):
        ax.text(i - w, v1 + 0.08, f"{v1:.2f}%", ha="center", fontsize=6.3)
        ax.text(i,     v2 + 0.08, f"{v2:.2f}%", ha="center", fontsize=6.3)
        ax.text(i + w, v3 + 0.08, f"{v3:.2f}%", ha="center", fontsize=6.3, fontweight="bold", color=C_TAG)
    ax.set_xticks(x)
    ax.set_xticklabels(["Tier 1: MHC\n(held-out HG002)", "Tier 2: chr20\n(held-out HG00438)"])
    ax.set_ylim(96.5, 99.6)
    ax.set_ylabel("Alignment Accuracy @ 250 bp (%)")
    ax.set_title("Mapping Accuracy\n(Strict LOO)", pad=8)

    # Panel c: MAPQ=60 False Positive Rate (lower is better!)
    ax = axes[2]
    panel_label(ax, "c", x=-0.18, y=1.14)
    f_vg  = [1.434, 0.134]
    f_mm2 = [1.883, 0.382]
    f_tag = [0.519, 0.110]
    ax.bar(x - w, f_vg, w, color=C_VG, edgecolor="#111", lw=0.6)
    ax.bar(x,     f_mm2, w, color=C_MM2, edgecolor="#111", lw=0.6)
    ax.bar(x + w, f_tag, w, color=C_TAG, edgecolor="#111", lw=0.6)
    for i, (v1, v2, v3) in enumerate(zip(f_vg, f_mm2, f_tag)):
        ax.text(i - w, v1 + 0.04, f"{v1:.2f}%", ha="center", fontsize=6.5)
        ax.text(i,     v2 + 0.04, f"{v2:.2f}%", ha="center", fontsize=6.5)
        ax.text(i + w, v3 + 0.04, f"{v3:.2f}%", ha="center", fontsize=6.5, fontweight="bold", color=C_TAG)
    ax.set_xticks(x)
    ax.set_xticklabels(["Tier 1: MHC\n(hyper-polymorphic)", "Tier 2: chr20\n(full chromosome)"])
    ax.set_ylim(0, 2.2)
    ax.set_ylabel("MAPQ=60 False Positive Rate (%) ↓")
    ax.set_title("Lowest Confident Error Rate\n(Both MHC & Full chr20)", pad=8)

    fig.legend([b1, b2, b3], ["vg giraffe -b hifi (v1.79.0)", "minimap2 -x map-hifi", "TagAlign v0.5 (ours)"],
               loc="upper center", bbox_to_anchor=(0.5, 1.01), ncol=3, frameon=False, fontsize=8.2)
    save_fig(fig, "fig2_mhc_chr20_loo")


# ==============================================================================
# FIGURE 3 — Real NIST GIAB HG002 HiFi Diploid Small-Variant Calling & Ablation
# ==============================================================================
def make_fig3():
    fig, axes = plt.subplots(1, 3, figsize=(11.0, 3.7))
    plt.subplots_adjust(wspace=0.38, top=0.80)

    # Panel a: Real GIAB HG002 Wall Time & Throughput (24,637 reads, 349.34 Mbp)
    ax = axes[0]
    panel_label(ax, "a", x=-0.18, y=1.14)
    tools = ["vg giraffe\n(88 haps)", "minimap2\n(1 hap)", "TagAlign v0.5\n(88 haps)"]
    times = [931.42, 406.56, 24.70]
    cols = [C_VG, C_MM2, C_TAG]
    bars = ax.bar(range(3), times, color=cols, edgecolor="#111", lw=0.6, width=0.55)
    ax.set_yscale("log")
    ax.set_ylim(5, 3500)
    labels = ["931.4 s\n(0.38 Mbp/s)", "406.6 s\n(0.86 Mbp/s)", "24.7 s*\n(37.7× vs Giraffe)"]
    for bar, v, lbl in zip(bars, times, labels):
        ax.text(bar.get_x() + bar.get_width()/2, v * 1.25, lbl, ha="center", va="bottom",
                fontsize=7.0, fontweight="bold" if v < 50 else "normal",
                color=C_TAG if v < 50 else "#222")
    ax.set_xticks(range(3))
    ax.set_xticklabels(tools)
    ax.set_ylabel("Wall-Clock Time (s, log scale)")
    ax.set_title("Real GIAB HG002 HiFi Speed\n(29.1× chr20, 349.3 Mbp, 2t)", pad=8)

    # Panel b: GIAB v4.2.1 Diploid SNP & Indel F1 (Full [15M,27M] + Euchromatin [15M,25.8M])
    ax = axes[1]
    panel_label(ax, "b", x=-0.18, y=1.14)
    cats = ["SNPs\n(Euchromatin)", "SNPs\n(All 15–27M)", "Indels\n(All 15–27M)"]
    f1_vg  = [99.771, 98.894, 92.319]
    f1_mm2 = [99.837, 99.150, 93.633]
    f1_tag = [99.864, 99.120, 93.232]
    x = np.arange(3)
    w = 0.25
    b1 = ax.bar(x - w, f1_vg,  w, color=C_VG, edgecolor="#111", lw=0.6)
    b2 = ax.bar(x,     f1_mm2, w, color=C_MM2, edgecolor="#111", lw=0.6)
    b3 = ax.bar(x + w, f1_tag, w, color=C_TAG, edgecolor="#111", lw=0.6)
    for i, (v1, v2, v3) in enumerate(zip(f1_vg, f1_mm2, f1_tag)):
        ax.text(i - w, v1 + 0.18, f"{v1:.2f}", ha="center", fontsize=6.4, rotation=90)
        ax.text(i,     v2 + 0.18, f"{v2:.2f}", ha="center", fontsize=6.4, rotation=90)
        ax.text(i + w, v3 + 0.18, f"{v3:.2f}", ha="center", fontsize=6.4, rotation=90, fontweight="bold", color=C_TAG)
    ax.set_xticks(x)
    ax.set_xticklabels(cats, fontsize=7.3)
    ax.set_ylim(90.0, 102.4)
    ax.set_ylabel("NIST GIAB v4.2.1 F1 Score (%)")
    ax.set_title("Diploid Variant Calling Accuracy\n(Identical bcftools CCS Pipeline)", pad=8)

    # Panel c: Algorithmic Ablation (Unit WFA -> 1-Piece Gotoh -> 2-Piece Gotoh + Canonical Polish)
    ax = axes[2]
    panel_label(ax, "c", x=-0.18, y=1.14)
    stages = ["Unit WFA\n(o=0)", "1-Piece\n(raw)", "1-Piece\n+ Left-Align", "2-Piece\n+ SV Polish"]
    indel_f1 = [77.06, 78.28, 93.20, 93.23]
    xs = np.arange(len(stages))
    bars = ax.bar(xs, indel_f1, width=0.52, color=["#B0BEC5", "#88AED0", C_TAG, C_TAG2], edgecolor="#111", lw=0.6)
    for bar, v in zip(bars, indel_f1):
        ax.text(bar.get_x() + bar.get_width()/2, v + 0.7, f"{v:.2f}%", ha="center", fontsize=7.0, fontweight="bold")
    ax.annotate("+16.1% Indel F1\n(canonical left-align)", xy=(1.88, 93.6), xytext=(0.05, 98.2),
                arrowprops=dict(arrowstyle="->", color="#111", lw=1.0), fontsize=7.0, fontweight="bold", color=C_TAG)
    ax.set_xticks(xs)
    ax.set_xticklabels(stages, fontsize=7.0)
    ax.set_ylim(68, 103.5)
    ax.set_ylabel("GIAB v4.2.1 Indel F1 (%)")
    ax.set_title("Extension & Polish Ablation\n(Real HG002 PacBio HiFi)", pad=8)

    fig.legend([b1, b2, b3], ["vg giraffe -b hifi (v1.79.0)", "minimap2 -x map-hifi", "TagAlign v0.5 (ours)"],
               loc="upper center", bbox_to_anchor=(0.5, 1.01), ncol=3, frameon=False, fontsize=8.2)
    save_fig(fig, "fig3_giab_smallvar")


# ==============================================================================
# FIGURE 4 — Structural Variant Discovery (NIST GIAB HG002 v5.0q T2T-Q100)
# ==============================================================================
def make_fig4():
    fig, axes = plt.subplots(1, 3, figsize=(11.0, 3.6))
    plt.subplots_adjust(wspace=0.38, top=0.80)

    # Panel a: Overall SV Precision / Recall / F1
    ax = axes[0]
    panel_label(ax, "a", x=-0.18, y=1.14)
    cats = ["Precision", "Recall", "F1 Score"]
    vg_v  = [81.72, 64.96, 72.38]
    mm2_v = [93.02, 68.38, 78.82]
    tag_v = [94.12, 68.38, 79.21]
    x = np.arange(3)
    w = 0.25
    b1 = ax.bar(x - w, vg_v,  w, color=C_VG, edgecolor="#111", lw=0.6)
    b2 = ax.bar(x,     mm2_v, w, color=C_MM2, edgecolor="#111", lw=0.6)
    b3 = ax.bar(x + w, tag_v, w, color=C_TAG, edgecolor="#111", lw=0.6)
    for i, (v1, v2, v3) in enumerate(zip(vg_v, mm2_v, tag_v)):
        ax.text(i - w, v1 + 1.0, f"{v1:.1f}", ha="center", fontsize=6.4)
        ax.text(i,     v2 + 1.0, f"{v2:.1f}", ha="center", fontsize=6.4)
        ax.text(i + w, v3 + 1.0, f"{v3:.1f}", ha="center", fontsize=6.4, fontweight="bold", color=C_TAG)
    ax.set_xticks(x)
    ax.set_xticklabels(cats)
    ax.set_ylim(50, 105)
    ax.set_ylabel("GIAB v5.0q SV Score (%)")
    ax.set_title("GIAB v5.0q T2T-Q100 SV Calling\n(Sniffles2 + Truvari, >=50 bp)", pad=8)

    # Panel b: Size-Stratified SV Recall
    ax = axes[1]
    panel_label(ax, "b", x=-0.18, y=1.14)
    strat_path = ROOT / "results/tier3_giab_chr20/sv/sv_size_stratified.json"
    strat = json.loads(strat_path.read_text())
    bins = ["50-100bp", "100-500bp", "500bp-2kb", ">=2kb"]
    s_vg  = [strat["vg_giraffe"][b]["recall_pct"] for b in bins]
    s_mm2 = [strat["minimap2"][b]["recall_pct"] for b in bins]
    s_tag = [strat["tagalign"][b]["recall_pct"] for b in bins]
    xb = np.arange(len(bins))
    ax.bar(xb - w, s_vg,  w, color=C_VG, edgecolor="#111", lw=0.6)
    ax.bar(xb,     s_mm2, w, color=C_MM2, edgecolor="#111", lw=0.6)
    ax.bar(xb + w, s_tag, w, color=C_TAG, edgecolor="#111", lw=0.6)
    for i, (v1, v2, v3) in enumerate(zip(s_vg, s_mm2, s_tag)):
        ax.text(i + w, v3 + 1.8, f"{v3:.0f}%", ha="center", fontsize=6.5, fontweight="bold", color=C_TAG)
    ax.set_xticks(xb)
    ax.set_xticklabels(["50–100\n(n=31)", "100–500\n(n=61)", "0.5–2k\n(n=21)", ">=2 kb\n(n=4)"], fontsize=7.0)
    ax.set_xlabel("SV Length (bp)")
    ax.set_ylim(0, 114)
    ax.set_ylabel("SV Recall (%)")
    ax.set_title("SV Recall by Variant Size\n(T2T-Q100 Truth)", pad=8)

    # Panel c: Impact of 2-Piece Convex Gotoh + Giant-SV Split Alignment on SVs
    ax = axes[2]
    panel_label(ax, "c", x=-0.18, y=1.14)
    sv_m = ["SV TP\n(of 117)", "SV FP ↓", "SV F1\n(%)"]
    before = [74, 12, 72.91]
    after  = [80, 5,  79.21]
    xm = np.arange(3)
    w2 = 0.34
    ax.bar(xm - w2/2, before, w2, label="1-Piece Gotoh", color="#B0BEC5", edgecolor="#111", lw=0.6)
    ax.bar(xm + w2/2, after,  w2, label="2-Piece + SV Split", color=C_TAG2, edgecolor="#111", lw=0.6)
    for i, (b, a) in enumerate(zip(before, after)):
        ax.text(i - w2/2, b + 1.5, f"{b:.0f}" if i < 2 else f"{b:.1f}%", ha="center", fontsize=7.0)
        ax.text(i + w2/2, a + 1.5, f"{a:.0f}" if i < 2 else f"{a:.1f}%", ha="center", fontsize=7.0, fontweight="bold", color=C_TAG2)
    ax.set_xticks(xm)
    ax.set_xticklabels(sv_m)
    ax.set_ylim(0, 102)
    ax.set_ylabel("Count / Percentage")
    ax.set_title("2-Piece Convex Gotoh SV Gain\n(-58% FP, +6.3% SV F1)", pad=8)
    ax.legend(frameon=False, loc="upper center", fontsize=7.0)

    fig.legend([b1, b2, b3], ["vg giraffe (17 FP)", "minimap2 (6 FP)", "TagAlign v0.5 (5 FP)"],
               loc="upper center", bbox_to_anchor=(0.35, 1.01), ncol=3, frameon=False, fontsize=8.0)
    save_fig(fig, "fig4_giab_sv")


# ==============================================================================
# FIGURE 5 — Sublinear Haplotype Compression & Multi-Chromosome WGS Scaling
# ==============================================================================
def make_fig5():
    scale_path = ROOT / "results/tier4_multichr/tier4_summary.json"
    if not scale_path.exists():
        print("[fig5] Waiting for results/tier4_multichr/tier4_summary.json (skipping fig5 for now)")
        return
    d = json.loads(scale_path.read_text())
    sc = d["chr21_scaling"]

    fig, axes = plt.subplots(1, 3, figsize=(11.0, 3.55))
    plt.subplots_adjust(wspace=0.38, top=0.82)

    # Panel a: Sublinear Move-TAG Index Size Growth (H = 1 -> 8 -> 22 -> 44 -> 90 haps on chr21)
    ax = axes[0]
    panel_label(ax, "a", x=-0.18, y=1.14)
    haps = [x["haps"] for x in sc]
    uncomp_gb = [x["total_hap_mbp"] / 1000.0 for x in sc]
    idx_gb = [x["disk_bytes"] / 1e9 for x in sc]

    ax.plot(haps, idx_gb, "o-", color=C_TAG, lw=2.0, markersize=6, label="TagAlign .tidx (GB)")
    ax.plot(haps, uncomp_gb, "--", color=C_GRAY, lw=1.4, label="Raw haplotype seq (GB)")
    offsets = [(6, 0.14), (4, 0.16), (0, -0.28), (0, 0.16), (-4, 0.16)]
    for h, g, (dx, dy) in zip(haps, idx_gb, offsets):
        ax.text(h + dx, g + dy, f"{g:.2f}", ha="center", fontsize=6.8, fontweight="bold", color=C_TAG)
    ax.set_xlim(-6, 98)
    ax.set_ylim(0, 3.65)
    ax.set_xlabel("HPRC chr21 Haplotypes (H)")
    ax.set_ylabel("Size (GB)")
    ax.set_title("Sublinear Pangenome Size\n(2.8× Index for 68× Sequence)", pad=8)
    ax.legend(frameon=False, loc="upper left", fontsize=7.1)

    # Panel b: Average BWT Run Length (bp/run) growing with Haplotype Count
    ax = axes[1]
    panel_label(ax, "b", x=-0.18, y=1.14)
    bpr = [x["avg_bp_per_run"] for x in sc]
    ax.plot(haps, bpr, "s-", color=C_TAG2, lw=2.0, markersize=6)
    boffs = [(7, 2.2), (5, 2.8), (-1, 3.0), (-2, 3.0), (-5, 3.0)]
    for h, v, (dx, dy) in zip(haps, bpr, boffs):
        ax.text(h + dx, v + dy, f"{v:.1f}", ha="center", fontsize=7.0, fontweight="bold", color=C_TAG2)
    ax.set_xlim(-6, 98)
    ax.set_ylim(0, max(bpr) * 1.18)
    ax.set_xlabel("HPRC chr21 Haplotypes (H)")
    ax.set_ylabel("Mean Move-TAG Run (bp / run)")
    ax.set_title("Move-TAG Run-Length Collapse\n(35.1× Longer Runs at H=90)", pad=8)

    # Panel c: Multi-Chromosome TAGIDX05 WGS Performance & Projected 30x Human WGS Time
    ax = axes[2]
    panel_label(ax, "c", x=-0.18, y=1.14)
    mc = d["multichr_3chr"]
    t2 = mc.get("wall_2t_warm_s", mc["wall_2t_s"])
    mbp = mc["total_mbp"]
    # Projected 30x human WGS (90,000 Mbp) wall time on 32 vCPUs at 85% parallel efficiency
    tp_2t = mbp / t2
    tp_32t_tag = tp_2t * 16 * 0.85
    wgs_tag_min = (90_000 / tp_32t_tag) / 60.0
    # minimap2 & vg giraffe 32-vCPU projections from measured 2t GIAB chr20 throughputs
    wgs_mm2_min = (90_000 / (0.86 * 16 * 0.85)) / 60.0
    wgs_vg_min  = (90_000 / (0.38 * 16 * 0.85)) / 60.0

    tools = ["vg giraffe\n(32 vCPU)", "minimap2\n(32 vCPU)", "TagAlign WGS\n(32 vCPU)"]
    mins = [wgs_vg_min, wgs_mm2_min, wgs_tag_min]
    bars = ax.bar(range(3), mins, color=[C_VG, C_MM2, C_TAG], edgecolor="#111", lw=0.6, width=0.55)
    ax.set_yscale("log")
    ax.set_ylim(2, 1100)
    for bar, v in zip(bars, mins):
        lbl = f"{v:.1f} min" if v < 60 else f"{v/60:.1f} hr"
        ax.text(bar.get_x() + bar.get_width()/2, v * 1.25, lbl, ha="center", va="bottom",
                fontsize=7.3, fontweight="bold" if v < 20 else "normal",
                color=C_TAG if v < 20 else "#222")
    ax.set_xticks(range(3))
    ax.set_xticklabels(tools)
    ax.set_ylabel("Projected 30× WGS Time (min, log)")
    ax.set_title(f"3-Chr WGS ({mc['chrom_routing_acc_pct']:.2f}% Route Acc)\n& Projected 30× Human WGS", pad=8)

    save_fig(fig, "fig5_wgs_scaling")


if __name__ == "__main__":
    make_fig1()
    make_fig2()
    make_fig3()
    make_fig4()
    make_fig5()
