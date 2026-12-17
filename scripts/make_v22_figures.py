#!/usr/bin/env python3
"""
Generate all 7 publication figures (4 Main + 3 Supplemental) for the
TagAlign Technical White Paper directly from:
  - benchmarks/v2.2.0_results_manifest.json
  - benchmarks/bubble_locus/chr20_25544091_subgraph.json
  - benchmarks/bubble_locus/chr20_25544091_igv_tracks.json

Design principles:
  - Zero truncated bar charts (zero-based counts, dot/lollipop deltas, or log-error axes)
  - Plain, explicit labels with sample ID, data type, and reference scope on every figure
  - Unified counting units (molecules vs records explicitly distinguished)
  - Okabe-Ito colorblind-safe palette
  - Auto-populates Figure 2 bottom row (3-way chr20 SNP & SV accuracy vs haplotype count)
    whenever benchmarks/chr20_3way_accuracy is present in the manifest
"""

import json
import pathlib
import shutil
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
from matplotlib.gridspec import GridSpec

ROOT = pathlib.Path(__file__).resolve().parent.parent
MANIFEST = json.loads((ROOT / "benchmarks" / "v2.2.0_results_manifest.json").read_text())
SUBGRAPH = json.loads((ROOT / "benchmarks" / "bubble_locus" / "chr20_25544091_subgraph.json").read_text())
IGV_TRACKS = json.loads((ROOT / "benchmarks" / "bubble_locus" / "chr20_25544091_igv_tracks.json").read_text())

OUT_DIR = ROOT / "docs" / "figures"
ART_FIG_DIR = pathlib.Path(
    "/home/antigravity/.gemini/jetski/brain/v1/default/jetski_remote_agents_3p_devbox/"
    "c62e25de-2a6a-43e3-bcf0-2a1293ce1b8c/figures"
)
OUT_DIR.mkdir(parents=True, exist_ok=True)
ART_FIG_DIR.mkdir(parents=True, exist_ok=True)

# Okabe-Ito colorblind-safe palette
C_TA = "#0072B2"        # TagAlign (deep blue)
C_TA_LT = "#56B4E9"     # Light sky blue
C_MM = "#E69F00"        # minimap2 (warm amber)
C_VGS = "#CC79A7"       # vg sampled (plum)
C_VGS_LT = "#E8B7D4"    # vg sampled prep (light plum)
C_VGD = "#D55E00"       # vg direct (vermilion)
C_GREEN = "#009E73"     # spanning insertion / donor walk
C_DARK = "#1F2328"      # dark slate
C_GRAY = "#57606A"      # muted gray
C_BG = "#F6F8FA"        # card fill
C_RED = "#C93B2B"       # clipped / FP highlight
C_BORDER = "#D0D7DE"    # soft border

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9.2,
    "axes.titlesize": 10.2,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.2,
    "axes.labelweight": "bold",
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "legend.fontsize": 8.2,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.edgecolor": "#444C56",
    "axes.linewidth": 0.9,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
    "savefig.dpi": 300,
})


def save_fig(fig, stem: str):
    for ext in ("png", "svg"):
        p = OUT_DIR / f"{stem}.{ext}"
        fig.savefig(p, dpi=300, bbox_inches="tight", facecolor="white")
        shutil.copy2(p, ART_FIG_DIR / f"{stem}.{ext}")
    plt.close(fig)
    print(f"Saved {stem}.png / .svg")


def draw_box(ax, x, y, w, h, title, body, fc="#F6F8FA", ec="#0072B2", title_color="#0072B2", lw=1.3, title_fs=8.5, body_fs=7.6):
    box = FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.012,rounding_size=0.015",
                         facecolor=fc, edgecolor=ec, linewidth=lw, transform=ax.transAxes)
    ax.add_patch(box)
    ax.text(x + w / 2, y + h - 0.14 * h, title, transform=ax.transAxes,
            ha="center", va="top", fontsize=title_fs, fontweight="bold", color=title_color)
    ax.text(x + w / 2, y + h * 0.44, body, transform=ax.transAxes,
            ha="center", va="center", fontsize=body_fs, color=C_DARK, linespacing=1.28)


def draw_arrow(ax, x1, y1, x2, y2, color="#444C56"):
    arr = FancyArrowPatch((x1, y1), (x2, y2), arrowstyle="-|>,head_length=5.5,head_width=3.2",
                          color=color, linewidth=1.35, transform=ax.transAxes)
    ax.add_patch(arr)


# ==============================================================================
# FIGURE 1: Concept Schematic, Workflow Comparison, Index Growth & Real Bubble
# ==============================================================================
def make_fig1_concept_and_index():
    fig = plt.figure(figsize=(13.6, 10.6))
    gs = GridSpec(
        3, 2, figure=fig,
        height_ratios=[1.12, 0.88, 1.15],
        hspace=0.40, wspace=0.28,
        top=0.895, bottom=0.06, left=0.065, right=0.975
    )
    fig.suptitle(
        "TagAlign indexes haplotype walks once in a Move-TAG table, chains through insertions, and projects to GRCh38",
        fontsize=12.0, fontweight="bold", y=0.975, color=C_DARK
    )
    fig.text(
        0.5, 0.935,
        "Method overview (A–B) and measured HPRC data on HG002 (NA24385) 30× PacBio HiFi (C: chr20 1→458 haps; D: chr20:25,544,091 bubble)",
        ha="center", fontsize=9.0, color=C_GRAY
    )

    # --- Panel A: Conceptual Method Schematic (full top width) ---
    axA = fig.add_subplot(gs[0, :])
    axA.axis("off")
    axA.set_title("A. Sampled Move-TAG haplotype-walk alignment architecture", loc="left", pad=6)

    # 4 stages left-to-right with clean inner margins so rounded edges never clip
    draw_box(
        axA, 0.015, 0.08, 0.212, 0.82,
        "1. Pangenome Walks (GFA)",
        "GRCh38 backbone + H donor walks\n(e.g. +8.3 kb alternate bubble)\n\nBuilt ONCE offline via PFP;\ndisjoint contigs separated by\nfragment-boundary sentinels",
        fc="#EEF6FB", ec=C_TA, title_color=C_TA
    )
    draw_arrow(axA, 0.233, 0.49, 0.261, 0.49, C_TA)

    draw_box(
        axA, 0.265, 0.08, 0.218, 0.82,
        "2. Run-Length Move-TAG (.tidx)",
        "BWT runs compress identical\nhaplotype bases (95–327 bp/run)\n\nNode-local tag every d = 16 bp;\n1 LF step = (d_i, ω_i + o)\nin O(1) array transition",
        fc="#EEF6FB", ec=C_TA, title_color=C_TA
    )
    draw_arrow(axA, 0.489, 0.49, 0.517, 0.49, C_TA)

    draw_box(
        axA, 0.521, 0.08, 0.224, 0.82,
        "3. Native-Walk Chaining & Gotoh",
        "Anchors chain in donor-walk coords\n(+4 same-hap bonus; 64 lookback)\n→ ZERO gap across +8.3 kb INS\n\nVote top-6 haplotypes; extend via\nbanded 2-piece convex Gotoh DP",
        fc="#EAF7F2", ec=C_GREEN, title_color=C_GREEN
    )
    draw_arrow(axA, 0.751, 0.49, 0.779, 0.49, C_GREEN)

    draw_box(
        axA, 0.783, 0.08, 0.202, 0.82,
        "4. Linear GRCh38 Projection",
        "Project winning donor CIGAR &\ncoordinates onto GRCh38\n(0 ≤ start < end ≤ ref_len)\n\nStandard SAM/BAM + MD:Z:\n→ Stock DeepVariant & Sniffles2",
        fc="#FFF8EB", ec=C_MM, title_color="#9A6700"
    )

    # --- Panel B: 3-Row Workflow Comparison Strip (full middle width) ---
    axB = fig.add_subplot(gs[1, :])
    axB.axis("off")
    axB.set_title("B. Per-sample workflow comparison: one-time offline index vs. repeated work for every new genome", loc="left", pad=12)

    rows = [
        ("minimap2 v2.31\n(1-hap GRCh38)", "#FFF4DB", C_MM,
         "Build .mmi once (0.9 min)",
         [("0 s prep", "#E2E8F0", C_GRAY, 0.13),
          ("Linear alignment: 2h 09m WGS  |  186.0 s chr20", "#FCE3A8", C_DARK, 0.45)]),
        ("vg giraffe v1.79.0\n(458-hap sampled)", "#FBEFF6", C_VGS,
         "Build .hapl once offline",
         [("KMC + vg haplotypes + vg autoindex: 48.5 min, 146 GiB WGS (10.1m chr20)", "#F2CCE0", "#7A2053", 0.39),
          ("Sampled align (260 s chr20)", "#E0A6C8", C_DARK, 0.19)]),
        ("TagAlign v2.2\n(90 WGS / 458 chr20)", "#EAF4FB", C_TA,
         "Build .tidx once (121m WGS / 43m chr20)",
         [("0 s prep · 89 ms mmap", "#D4ECE3", "#00664B", 0.18),
          ("Direct multi-hap align: 57m 53s WGS (3.34× less CPU)  |  26.3 s chr20", "#BFE0F5", C_DARK, 0.40)]),
    ]
    y_positions = [0.60, 0.31, 0.02]
    axB.text(0.09, 0.93, "Workflow", transform=axB.transAxes, fontsize=8.3, fontweight="bold", color=C_GRAY, ha="center")
    axB.text(0.285, 0.93, "One-Time Offline Reference Build", transform=axB.transAxes, fontsize=8.3, fontweight="bold", color=C_GRAY, ha="center")
    axB.text(0.690, 0.93, "Repeated Per-Sample Work (Every New Sequenced Genome)", transform=axB.transAxes, fontsize=8.3, fontweight="bold", color=C_DARK, ha="center")
    axB.plot([0.392, 0.392], [0.01, 0.90], color="#8C959F", linestyle="--", linewidth=1.0, transform=axB.transAxes)

    for (lbl, lfc, lec, off_txt, steps), y0 in zip(rows, y_positions):
        h = 0.24
        p0 = FancyBboxPatch((0.012, y0), 0.152, h, boxstyle="round,pad=0.005,rounding_size=0.01",
                            facecolor=lfc, edgecolor=lec, linewidth=1.1, transform=axB.transAxes)
        axB.add_patch(p0)
        axB.text(0.088, y0 + h / 2, lbl, transform=axB.transAxes, ha="center", va="center",
                 fontsize=7.8, fontweight="bold", color=C_DARK)
        p1 = FancyBboxPatch((0.178, y0), 0.200, h, boxstyle="round,pad=0.005,rounding_size=0.01",
                            facecolor="#F3F4F6", edgecolor="#9CA3AF", linewidth=0.9, transform=axB.transAxes)
        axB.add_patch(p1)
        axB.text(0.278, y0 + h / 2, off_txt, transform=axB.transAxes, ha="center", va="center",
                 fontsize=7.5, color=C_GRAY)
        cur_x = 0.404
        for idx_s, (stxt, sfc, stc, sw) in enumerate(steps):
            ps = FancyBboxPatch((cur_x, y0), sw - 0.01, h, boxstyle="round,pad=0.005,rounding_size=0.01",
                                facecolor=sfc, edgecolor=lec if idx_s == len(steps) - 1 else "#9CA3AF",
                                linewidth=1.0, transform=axB.transAxes)
            axB.add_patch(ps)
            axB.text(cur_x + (sw - 0.01) / 2, y0 + h / 2, stxt, transform=axB.transAxes,
                     ha="center", va="center", fontsize=7.4, fontweight="bold" if idx_s == len(steps) - 1 else "normal", color=stc)
            if idx_s < len(steps) - 1:
                draw_arrow(axB, cur_x + sw - 0.008, y0 + h / 2, cur_x + sw + 0.004, y0 + h / 2, "#6E7781")
            cur_x += sw + 0.005

    # --- Panel C: Move-TAG Rows (2.06x) vs Uncompressed Walk Tables across 1 -> 90 -> 458 haps (chr20) ---
    axC = fig.add_subplot(gs[2, 0])
    dec = MANIFEST["scaling_sweep_chr20"]["chr20_tagalign_index_decomposition"]
    labels_c = ["1 hap\n(GRCh38;\n64 Mbp)", "90 haps\n(HPRC v1.1;\n5.50 Gbp)", "458 haps\n(HPRC v2.1-eval;\n28.08 Gbp)"]
    keys_c = ["h1", "h90", "h458"]
    mt_vals = [dec[k]["move_tag_gib"] for k in keys_c]
    wk_vals = [dec[k]["walk_and_aux_gib"] for k in keys_c]
    avg_runs = [dec[k]["avg_run_len_bp"] for k in keys_c]
    xc = np.arange(3)
    w = 0.50
    axC.bar(xc, mt_vals, width=w, color=C_TA, edgecolor="white", label="Move-TAG search rows (2.06× across 436× sequence)")
    axC.bar(xc, wk_vals, width=w, bottom=mt_vals, color="#B6D7EC", edgecolor=C_TA, linewidth=0.8, hatch="///",
            label="Uncompressed walk tables & graph aux (84% at 458 haps)")
    axC.set_xticks(xc)
    axC.set_xticklabels(labels_c, fontsize=8.3)
    axC.set_ylabel("chr20 binary index size (GiB)")
    axC.set_ylim(0, 10.6)
    axC.grid(axis="y", linestyle="--", alpha=0.35)
    axC.set_title("C. Move-TAG rows scale sublinearly (2.06×);\nuncompressed walk tables dominate 458-hap size", loc="left", pad=8)
    for i, (mt, wk, rl) in enumerate(zip(mt_vals, wk_vals, avg_runs)):
        tot = mt + wk
        axC.text(i, tot + 0.20, f"{tot:.2f} GiB\n(rows: {mt:.2f} GiB\nrun: {rl:.0f} bp)",
                 ha="center", va="bottom", fontsize=7.7, fontweight="bold", color=C_DARK)
    axC.legend(loc="upper left", frameon=True, facecolor="white", framealpha=0.95, edgecolor=C_BORDER, fontsize=7.6)

    # --- Panel D: Real HPRC v1.1 Bubble Walk Lengths (chr20:25,544,091, 89 haplotypes) ---
    axD = fig.add_subplot(gs[2, 1])
    node_lens = SUBGRAPH["node_lens"]
    walk_lens_kb = []
    ref_len_kb = 1.91
    for wk in SUBGRAPH["walks"]:
        bp = sum(node_lens.get(step[1], 0) for step in wk["steps"])
        kb = bp / 1000.0
        walk_lens_kb.append((kb, wk["hap"]))
        if wk["hap"] == "GRCh38#0":
            ref_len_kb = kb
    walk_lens_kb.sort(key=lambda x: x[0])
    xs = np.arange(1, len(walk_lens_kb) + 1)
    ys = [x[0] for x in walk_lens_kb]
    cols_d = [C_MM if x[1] == "GRCh38#0" else (C_GREEN if x[0] > 8.0 else C_TA_LT) for x in walk_lens_kb]
    axD.bar(xs, ys, width=0.88, color=cols_d, edgecolor="none")
    axD.axhline(ref_len_kb, color=C_MM, linestyle="--", linewidth=1.1)
    axD.set_xlabel("89 HPRC v1.1 haplotypes across chr20:25,544,091 bubble (sorted by length)")
    axD.set_ylabel("Haplotype walk length (kb)")
    axD.set_ylim(0, 12.6)
    axD.set_xlim(0, len(walk_lens_kb) + 2)
    axD.grid(axis="y", linestyle="--", alpha=0.35)
    axD.set_title("D. Real 89-haplotype bubble walk lengths\n(chr20:25,544,091; 57 variation-graph nodes)", loc="left", pad=8)
    axD.annotate(
        "11 donor walks carry +8.3 kb INS\n(e.g. HG00741#2: 10.29 kb,\nselected by 17/34 HG002 HiFi reads)",
        xy=(84, 10.29), xytext=(24, 9.2),
        fontsize=7.9, fontweight="bold", color="#00664B",
        bbox=dict(boxstyle="round,pad=0.32", facecolor="#EAF7F2", edgecolor=C_GREEN),
        arrowprops=dict(arrowstyle="->", color=C_GREEN, lw=1.2)
    )
    axD.annotate(
        f"GRCh38 linear ref ({ref_len_kb:.2f} kb;\nmissing +8.3 kb sequence)",
        xy=(10, ref_len_kb), xytext=(12, 4.4),
        fontsize=7.9, fontweight="bold", color="#9A6700",
        bbox=dict(boxstyle="round,pad=0.28", facecolor="#FFF8EB", edgecolor=C_MM),
        arrowprops=dict(arrowstyle="->", color=C_MM, lw=1.1)
    )

    save_fig(fig, "fig1_method_schematic_and_scaling")


# ==============================================================================
# FIGURE 2: chr20 Haplotype Scaling (1 -> 90 -> 458) — Time, Replicates, RAM,
#           and Auto-Populated 3-Way Accuracy Row (when chr20_3way_accuracy exists)
# ==============================================================================
def make_fig2_haplotype_scaling():
    sc = MANIFEST["scaling_sweep_chr20"]
    aln = sc["alignments"]
    e2e = sc["derived_end_to_end_per_sample_s"]
    dec = sc["chr20_tagalign_index_decomposition"]
    acc3 = MANIFEST.get("chr20_3way_accuracy")
    has_acc = acc3 is not None and bool(acc3.get("small_variants"))

    if has_acc:
        fig = plt.figure(figsize=(14.0, 9.6))
        gs = GridSpec(2, 6, figure=fig, height_ratios=[1.05, 1.0], hspace=0.40, wspace=0.55,
                      top=0.865, bottom=0.075, left=0.06, right=0.975)
        axA = fig.add_subplot(gs[0, 0:2])
        axB = fig.add_subplot(gs[0, 2:4])
        axC = fig.add_subplot(gs[0, 4:6])
        axD1 = fig.add_subplot(gs[1, 0:3])
        axD2 = fig.add_subplot(gs[1, 3:6])
        sup_y, sub_y = 0.968, 0.925
    else:
        fig = plt.figure(figsize=(14.0, 5.1))
        gs = GridSpec(1, 3, figure=fig, wspace=0.28, top=0.79, bottom=0.14, left=0.06, right=0.975)
        axA = fig.add_subplot(gs[0, 0])
        axB = fig.add_subplot(gs[0, 1])
        axC = fig.add_subplot(gs[0, 2])
        sup_y, sub_y = 0.965, 0.895

    fig.suptitle(
        "On chr20, TagAlign runtime rises only 1.23× from 1 to 458 haplotypes while eliminating per-sample graph indexing",
        fontsize=11.8, fontweight="bold", y=sup_y, color=C_DARK
    )
    fig.text(
        0.5, sub_y,
        "Measured on HG002 (NA24385) 30× PacBio HiFi chr20 (155,600 reads, 2.20 Gbp, 32 vCPUs, 3 warm-cache replicates; HG002 excluded from all pangenomes)",
        ha="center", fontsize=8.9, color=C_GRAY
    )

    # Shared categorical x positions for 1, 90, 458 haplotypes
    x_pos = np.array([0, 1, 2])
    x_lbls = ["1 hap\n(GRCh38)", "90 haps\n(HPRC v1.1)", "458 haps\n(HPRC v2.1-eval)"]

    # --- Panel A: Log-scale per-sample wall time vs haplotype count ---
    ta_t = [aln["tagalign_h1"]["median_wall_s"], aln["tagalign_h90"]["median_wall_s"], aln["tagalign_h458"]["median_wall_s"]]
    vgs_aln = [aln["vg_sampled_h90"]["median_wall_s"], aln["vg_sampled_h458"]["median_wall_s"]]
    vgs_tot = [e2e["vg_sampled_h90_total"], e2e["vg_sampled_h458_total"]]
    vgd_t = [aln["vg_direct_h90"]["median_wall_s"], aln["vg_direct_h458"]["median_wall_s"]]
    mm_t = aln["minimap2_h1"]["median_wall_s"]

    axA.plot(x_pos, ta_t, "-o", color=C_TA, lw=2.4, ms=7, zorder=5, label="TagAlign v2.2 (0 s prep)")
    axA.plot([0], [mm_t], "s", color=C_MM, ms=8.5, zorder=5, label="minimap2 v2.31 (1-hap linear)")
    axA.plot([1, 2], vgs_aln, "-^", color=C_VGS, lw=2.0, ms=7, label="vg v1.79.0 sampled (align only)")
    axA.plot([1, 2], vgs_tot, "--^", color=C_VGS, lw=1.6, ms=6.5, alpha=0.85, label="vg sampled (align + 1× prep est.)")
    axA.plot([1, 2], vgd_t, "-D", color=C_VGD, lw=2.0, ms=6.5, label="vg v1.79.0 direct (full graph)")
    # Vertical connector showing prep jump on vg sampled
    for xi, ya, yt in zip([1, 2], vgs_aln, vgs_tot):
        axA.plot([xi, xi], [ya, yt], ":", color=C_VGS, lw=1.3, alpha=0.8)

    axA.set_yscale("log")
    axA.set_xticks(x_pos)
    axA.set_xticklabels(x_lbls)
    axA.set_xlim(-0.44, 2.76)
    axA.set_ylim(12, 3600)
    axA.set_ylabel("Per-sample wall time on chr20 (s, log scale)")
    axA.grid(True, which="major", linestyle="--", alpha=0.35)
    axA.set_title("A. Per-sample chr20 wall time vs. panel size", loc="left", pad=8)

    # Direct callouts (completely clear of legend in upper left!)
    axA.text(0.0, mm_t * 0.68, f"186.0 s\n(8.7× slower)", fontsize=7.5, fontweight="bold", color="#9A6700", ha="center", va="top")
    axA.text(2.07, ta_t[2], f"26.3 s", fontsize=8.0, fontweight="bold", color=C_TA, va="center")
    axA.text(2.07, vgs_aln[1], f"260 s (9.9×)", fontsize=7.5, fontweight="bold", color=C_VGS, va="center")
    axA.text(2.07, vgd_t[1] * 0.90, f"640 s (24.4×)", fontsize=7.5, fontweight="bold", color=C_VGD, va="top")
    axA.text(2.07, vgs_tot[1] * 1.15, f"869 s est.\n(33.1× w/ prep)", fontsize=7.4, fontweight="bold", color="#7A2053", va="bottom")
    axA.legend(loc="upper left", frameon=True, facecolor="white", framealpha=0.96, edgecolor=C_BORDER, fontsize=7.0)

    # --- Panel B: Zoomed TagAlign Scaling with All 9 Replicate Points ---
    reps_h1 = [r["wall_s"] for r in aln["tagalign_h1"]["replicates"]]
    reps_h90 = [r["wall_s"] for r in aln["tagalign_h90"]["replicates"]]
    reps_h458 = [r["wall_s"] for r in aln["tagalign_h458"]["replicates"]]
    all_reps = [reps_h1, reps_h90, reps_h458]
    jit = [-0.07, 0.0, 0.07]

    axB.plot(x_pos, ta_t, "-", color=C_TA, lw=2.2, zorder=3, label="Median wall time (3 warm reps)")
    for i, rlist in enumerate(all_reps):
        for j, rv in enumerate(rlist):
            axB.scatter(i + jit[j], rv, color=C_TA_LT, edgecolor=C_TA, s=46, linewidth=1.1, zorder=5,
                        label="Individual replicate" if (i == 0 and j == 0) else None)
        axB.scatter(i, ta_t[i], color=C_TA, s=60, marker="D", zorder=6)

    axB.set_xticks(x_pos)
    axB.set_xticklabels(x_lbls)
    axB.set_xlim(-0.52, 2.55)
    axB.set_ylim(18.5, 31.2)
    axB.set_ylabel("TagAlign chr20 wall time (s, linear scale)")
    axB.grid(axis="y", linestyle="--", alpha=0.35)
    axB.set_title("B. Zoomed TagAlign scaling (all 9 replicates)", loc="left", pad=8)

    seed_s = [42.2, 50.1, 54.1]
    offsets_b = [(0.0, 1.05), (-0.06, 1.25), (-0.05, 0.95)]
    for i, (tmed, ss) in enumerate(zip(ta_t, seed_s)):
        delta = "" if i == 0 else (" (+11% vs h1)" if i == 1 else " (+11% vs h90,\n+23% vs h1)")
        dx, dy = offsets_b[i]
        axB.text(i + dx, tmed + dy, f"{tmed:.2f} s{delta}\nseed: {ss:.1f} worker-s",
                 ha="center", va="bottom", fontsize=7.4, fontweight="bold", color=C_DARK)
    axB.legend(loc="lower right", frameon=True, facecolor="white", edgecolor=C_BORDER, fontsize=7.4)

    # --- Panel C: Speed vs Peak Alignment RAM & Index Size Trade-Off ---
    ta_rss = [aln["tagalign_h1"]["peak_rss_gib"], aln["tagalign_h90"]["peak_rss_gib"], aln["tagalign_h458"]["peak_rss_gib"]]
    ta_idx = [dec["h1"]["total_tidx_gib"], dec["h90"]["total_tidx_gib"], dec["h458"]["total_tidx_gib"]]
    vgs_rss = [aln["vg_sampled_h90"]["peak_rss_gib"], aln["vg_sampled_h458"]["peak_rss_gib"]]
    vgd_rss = [aln["vg_direct_h90"]["peak_rss_gib"], aln["vg_direct_h458"]["peak_rss_gib"]]
    mm_rss = aln["minimap2_h1"]["peak_rss_gib"]

    axC.plot(x_pos, ta_rss, "-o", color=C_TA, lw=2.3, ms=7, label="TagAlign peak RAM (RSS)")
    axC.plot(x_pos, ta_idx, ":s", color=C_TA_LT, lw=1.8, ms=5.5, label="TagAlign .tidx on disk")
    axC.plot([0], [mm_rss], "s", color=C_MM, ms=8, label="minimap2 peak RAM (1-hap)")
    axC.plot([1, 2], vgs_rss, "-^", color=C_VGS, lw=2.0, ms=7, label="vg sampled peak RAM")
    axC.plot([1, 2], vgd_rss, "-D", color=C_VGD, lw=2.0, ms=6.5, label="vg direct peak RAM")

    axC.set_xticks(x_pos)
    axC.set_xticklabels(x_lbls)
    axC.set_xlim(-0.30, 2.82)
    axC.set_ylim(0, 66)
    axC.set_ylabel("Memory / index size on chr20 (GiB)")
    axC.grid(axis="y", linestyle="--", alpha=0.35)
    axC.set_title("C. Speed vs. memory trade-off on chr20", loc="left", pad=8)

    axC.text(2.07, ta_rss[2], f"8.31 GiB\n(3.39× vs h90)", fontsize=7.4, fontweight="bold", color=C_TA, va="center")
    axC.text(2.07, vgs_rss[1], f"30.5 GiB\n(3.7×)", fontsize=7.4, fontweight="bold", color=C_VGS, va="center")
    axC.text(2.07, vgd_rss[1], f"54.9 GiB\n(6.6×)", fontsize=7.4, fontweight="bold", color=C_VGD, va="center")
    axC.text(0.08, mm_rss + 1.4, f"15.5 GiB", fontsize=7.4, fontweight="bold", color="#9A6700")
    axC.legend(loc="upper left", frameon=True, facecolor="white", framealpha=0.95, edgecolor=C_BORDER, fontsize=7.0)

    # --- Panel D (auto-rendered when chr20 3-way accuracy exists!) ---
    if has_acc:
        sv = acc3["small_variants"]
        sv50 = acc3.get("structural_variants_v50q", {})

        def get_f1(lbl, key):
            return sv.get(lbl, {}).get(key, {}).get("f1")

        # D1: Easy SNP & All SNP F1 across 1 / 90 / 458
        ta_easy = [get_f1(f"tagalign_{h}_dv18", "SNP:Easy_NotInDifficult") for h in ("h1", "h90", "h458")]
        ta_all = [get_f1(f"tagalign_{h}_dv18", "SNP:*") for h in ("h1", "h90", "h458")]
        mm_easy = get_f1("minimap2_h1_dv18", "SNP:Easy_NotInDifficult")
        mm_all = get_f1("minimap2_h1_dv18", "SNP:*")
        vgs_all_18 = [get_f1(f"vg_sampled_{h}_dv18", "SNP:*") for h in ("h90", "h458")]
        vgs_all_19 = [get_f1(f"vg_sampled_{h}_dv19giraffe", "SNP:*") for h in ("h90", "h458")]
        vgd_all_18 = [get_f1(f"vg_direct_{h}_dv18", "SNP:*") for h in ("h90", "h458")]

        if all(v is not None for v in ta_all):
            axD1.plot(x_pos, ta_all, "-o", color=C_TA, lw=2.2, ms=7, label="TagAlign (All SNP, DV 1.8)")
            axD1.plot(x_pos, ta_easy, "--o", color=C_TA_LT, lw=1.6, ms=5.5, label="TagAlign (Easy SNP, DV 1.8)")
        if mm_all is not None:
            axD1.scatter([0], [mm_all], color=C_MM, marker="s", s=65, zorder=6, label="minimap2 (All SNP, DV 1.8)")
        if all(v is not None for v in vgs_all_19):
            axD1.plot([1, 2], vgs_all_19, "-^", color=C_VGS, lw=2.2, ms=7, label="vg sampled (All SNP, Giraffe DV 1.9)")
        if all(v is not None for v in vgs_all_18):
            axD1.plot([1, 2], vgs_all_18, ":^", color=C_VGS, lw=1.5, ms=5.5, alpha=0.8, label="vg sampled (All SNP, stock DV 1.8)")
        if all(v is not None for v in vgd_all_18):
            axD1.plot([1, 2], vgd_all_18, "-D", color=C_VGD, lw=1.8, ms=6, label="vg direct (All SNP, stock DV 1.8)")
        axD1.set_xticks(x_pos)
        axD1.set_xticklabels(x_lbls)
        axD1.set_xlim(-0.3, 2.35)
        axD1.set_ylabel("chr20 GIAB v4.2.1 SNP F1 (%)")
        axD1.grid(axis="y", linestyle="--", alpha=0.35)
        axD1.set_title("D1. Three-way chr20 SNP accuracy vs. haplotype count", loc="left", pad=8)
        axD1.legend(loc="lower left", frameon=True, facecolor="white", edgecolor=C_BORDER, fontsize=7.2)

        # D2: chr20 GIAB v5.0q SV F1 across 1 / 90 / 458
        def get_sv_f1(cfg):
            v = sv50.get(cfg, {}).get("f1")
            return round(v * 100.0, 2) if v is not None else None

        ta_sv = [get_sv_f1(f"tagalign_{h}") for h in ("h1", "h90", "h458")]
        mm_sv = get_sv_f1("minimap2_h1")
        vgs_sv = [get_sv_f1(f"vg_sampled_{h}") for h in ("h90", "h458")]
        vgd_sv = [get_sv_f1(f"vg_direct_{h}") for h in ("h90", "h458")]

        if all(v is not None for v in ta_sv):
            axD2.plot(x_pos, ta_sv, "-o", color=C_TA, lw=2.3, ms=7, label="TagAlign (Sniffles2)")
            for i, val in enumerate(ta_sv):
                axD2.text(i, val + 0.4, f"{val:.2f}%", ha="center", fontsize=7.8, fontweight="bold", color=C_TA)
        if mm_sv is not None:
            axD2.scatter([0], [mm_sv], color=C_MM, marker="s", s=70, zorder=6, label="minimap2 (1-hap)")
            axD2.text(0.08, mm_sv - 0.6, f"{mm_sv:.2f}%", fontsize=7.8, fontweight="bold", color="#9A6700")
        if all(v is not None for v in vgs_sv):
            axD2.plot([1, 2], vgs_sv, "-^", color=C_VGS, lw=2.1, ms=7, label="vg sampled (Sniffles2)")
        if all(v is not None for v in vgd_sv):
            axD2.plot([1, 2], vgd_sv, "-D", color=C_VGD, lw=2.0, ms=6.5, label="vg direct (Sniffles2)")
        axD2.set_xticks(x_pos)
        axD2.set_xticklabels(x_lbls)
        axD2.set_xlim(-0.3, 2.35)
        axD2.set_ylabel("chr20 GIAB v5.0q SV F1 (%)")
        axD2.grid(axis="y", linestyle="--", alpha=0.35)
        axD2.set_title("D2. Three-way chr20 structural variant F1 vs. haplotype count", loc="left", pad=8)
        axD2.legend(loc="lower right", frameon=True, facecolor="white", edgecolor=C_BORDER, fontsize=7.4)

    save_fig(fig, "fig2_haplotype_scaling_1_90_458")


# ==============================================================================
# FIGURE 3: Whole-Genome Timeline, All-Class ΔF1, CMRG Counts & SegDup Trade-Off
# ==============================================================================
def make_fig3_wgs_throughput_sv_segdup():
    fig = plt.figure(figsize=(13.8, 9.2))
    gs = GridSpec(2, 2, figure=fig, hspace=0.40, wspace=0.28, top=0.86, bottom=0.075, left=0.085, right=0.975)
    fig.suptitle(
        "Whole-genome 90-haplotype alignment uses 3.34× fewer CPU-hours than minimap2, with clear accuracy trade-offs",
        fontsize=11.9, fontweight="bold", y=0.972, color=C_DARK
    )
    fig.text(
        0.5, 0.928,
        "Measured on HG002 (NA24385) 30× PacBio HiFi WGS (7,006,815 reads; 99.43 Gbp) on GCP n2-highmem-32 (32 vCPUs): 90-hap HPRC v1.1 TagAlign vs. 1-hap GRCh38 minimap2",
        ha="center", fontsize=8.9, color=C_GRAY
    )

    ta = MANIFEST["wgs_workflows"]["tagalign_v22"]
    mm = MANIFEST["wgs_workflows"]["minimap2_v231"]
    vg_prep_m = MANIFEST["wgs_index_builds"]["vg179_hprc_v21_eval_per_sample"]["total_per_sample_prep_min"]
    sv_cmrg = MANIFEST["sv_benchmarks"]["cmrg_v1_00"]
    sv_wgs = MANIFEST["sv_benchmarks"]["giab_v5_0q_wgs"]
    sm = MANIFEST["small_variants"]
    out_sd = MANIFEST["outside_segdups_snp"]

    # --- Panel A: Per-Sample WGS Timeline (Reads Arrive -> Sorted+Indexed BAM) ---
    axA = fig.add_subplot(gs[0, 0])
    ta_aln_m = ta["aligner_process"]["elapsed_min"]
    ta_sort_m = ta["e2e_sorted_indexed_bam_min"] - ta_aln_m
    mm_aln_m = mm["aligner_process"]["elapsed_min"]
    mm_sort_m = mm["e2e_sorted_indexed_bam_min"] - mm_aln_m

    y_tl = np.array([0, 1, 2])
    lbl_tl = [
        "TagAlign v2.2\n(90-hap HPRC v1.1)",
        "minimap2 v2.31\n(1-hap GRCh38)",
        "vg v1.79.0 sampled\n(458-hap v2.1-eval)",
    ]
    # TagAlign bar
    axA.barh(0, ta_aln_m, height=0.52, color=C_TA, edgecolor="white", label="Read alignment")
    axA.barh(0, ta_sort_m, left=ta_aln_m, height=0.52, color=C_TA_LT, edgecolor="white", label="BAM sort + index")
    # minimap2 bar
    axA.barh(1, mm_aln_m, height=0.52, color=C_MM, edgecolor="white")
    axA.barh(1, mm_sort_m, left=mm_aln_m, height=0.52, color="#F7CF72", edgecolor="white")
    # vg prep-only bar
    axA.barh(2, vg_prep_m, height=0.52, color=C_VGS_LT, edgecolor=C_VGS, hatch="///", linewidth=1.0,
             label="Per-sample prep (KMC + sample + autoindex)")

    axA.set_yticks(y_tl)
    axA.set_yticklabels(lbl_tl, fontsize=8.4)
    axA.invert_yaxis()
    axA.set_xlabel("Per-sample wall time on 32 vCPUs (minutes)")
    axA.set_xlim(0, 198)
    axA.set_ylim(2.65, -0.58)
    axA.grid(axis="x", linestyle="--", alpha=0.35)
    axA.set_title("A. Per-sample WGS timeline: reads arrive → sorted BAM", loc="left", pad=22)

    axA.text(ta_aln_m + ta_sort_m + 3.0, 0,
             f"57.9m align + 12.3m sort = 70.2m\n(15.08 CPU-hr · 82.7 GiB RSS)",
             va="center", fontsize=7.7, fontweight="bold", color=C_TA)
    axA.text(mm_aln_m + mm_sort_m + 3.0, 1,
             f"128.7m + 12.6m\n= 141.2m\n(50.31 CPU-hr)",
             va="center", fontsize=7.7, fontweight="bold", color="#9A6700")
    axA.text(vg_prep_m + 3.0, 2,
             f"48.5m prep (146.1 GiB) before read #1\n[WGS alignment aborted; see Note S2]",
             va="center", fontsize=7.6, fontweight="bold", color="#7A2053")
    axA.legend(loc="lower left", bbox_to_anchor=(0.0, 1.01), ncol=3, frameon=False, fontsize=7.1, handlelength=1.4, columnspacing=0.9)

    # --- Panel B: ΔF1 Dot / Lollipop Plot Across ALL Variant Classes (Including SegDups!) ---
    axB = fig.add_subplot(gs[0, 1])
    classes = [
        ("CMRG SVs (n=216)", sv_cmrg["tagalign_v22"]["f1_pct"] - sv_cmrg["minimap2_v231"]["f1_pct"],
         f"+2.57 pp (94.5% vs 91.9%)"),
        ("Easy SNPs (2.75M)", sm["SNP"]["Easy_NotInDifficult"]["tagalign_v22"]["f1"] - sm["SNP"]["Easy_NotInDifficult"]["minimap2_v231"]["f1"],
         "−0.004 pp (99.988%)"),
        ("Easy INDELs (158k)", sm["INDEL"]["Easy_NotInDifficult"]["tagalign_v22"]["f1"] - sm["INDEL"]["Easy_NotInDifficult"]["minimap2_v231"]["f1"],
         "−0.006 pp (99.924%)"),
        ("Tandem-Repeat INDELs", sm["INDEL"]["AllTandemRepeats"]["tagalign_v22"]["f1"] - sm["INDEL"]["AllTandemRepeats"]["minimap2_v231"]["f1"],
         "−0.066 pp (99.34%)"),
        ("All INDELs (*)", sm["INDEL"]["*"]["tagalign_v22"]["f1"] - sm["INDEL"]["*"]["minimap2_v231"]["f1"],
         "−0.134 pp (99.02%)"),
        ("All SNPs (*)", sm["SNP"]["*"]["tagalign_v22"]["f1"] - sm["SNP"]["*"]["minimap2_v231"]["f1"],
         "−0.268 pp (99.66%)"),
        ("WGS SVs v5.0q (28.1k)", sv_wgs["tagalign_v22"]["f1_pct"] - sv_wgs["minimap2_v231"]["f1_pct"],
         "−1.44 pp (83.9% vs 85.3%)"),
        ("SegDup INDELs (10.8k)", sm["INDEL"]["SegDups"]["tagalign_v22"]["f1"] - sm["INDEL"]["SegDups"]["minimap2_v231"]["f1"],
         "−5.61 pp (93.0% vs 98.7%)"),
        ("SegDup SNPs (121k)", sm["SNP"]["SegDups"]["tagalign_v22"]["f1"] - sm["SNP"]["SegDups"]["minimap2_v231"]["f1"],
         "−6.83 pp (91.8% vs 98.6%)"),
    ]
    yb = np.arange(len(classes))
    deltas = [c[1] for c in classes]
    cols_b = [C_GREEN if d > 0.1 else (C_TA if d > -0.3 else C_RED) for d in deltas]

    axB.axvline(0.0, color=C_DARK, linewidth=1.0, linestyle="-")
    axB.hlines(yb, 0, deltas, color=cols_b, linewidth=2.2, alpha=0.85)
    axB.scatter(deltas, yb, color=cols_b, s=56, zorder=5, edgecolor="white", linewidth=0.7)
    axB.set_yticks(yb)
    axB.set_yticklabels([c[0] for c in classes], fontsize=8.3)
    axB.invert_yaxis()
    axB.set_xlim(-8.2, 8.8)
    axB.set_xlabel("ΔF1 = TagAlign (90-hap) minus minimap2 (1-hap) (percentage points)")
    axB.grid(axis="x", linestyle="--", alpha=0.35)
    axB.set_title("B. Whole-genome ΔF1 across every variant class (incl. SegDups)", loc="left", pad=8)

    for i, (_, d, note) in enumerate(classes):
        if d >= 0:
            axB.text(d + 0.28, i, note, va="center", ha="left", fontsize=7.6, fontweight="bold", color="#00664B")
        else:
            axB.text(0.28, i, note, va="center", ha="left",
                     fontsize=7.6, fontweight="bold" if d < -2.0 else "normal",
                     color=C_RED if d < -2.0 else C_DARK)

    # --- Panel C: NIST CMRG v1.00 SV Counts (Zero-Based, Non-Truncated + GT Concordance) ---
    axC = fig.add_subplot(gs[1, 0])
    cats_c = ["True Positives\n(of 216 truth)", "GT-Concordant\nTrue Positives", "False Positives\n(lower better)", "False Negatives\n(lower better)"]
    ta_c = [sv_cmrg["tagalign_v22"]["tp_base"], sv_cmrg["tagalign_v22"]["tp_comp_tp_gt"],
            sv_cmrg["tagalign_v22"]["fp"], sv_cmrg["tagalign_v22"]["fn"]]
    mm_c = [sv_cmrg["minimap2_v231"]["tp_base"], sv_cmrg["minimap2_v231"]["tp_comp_tp_gt"],
            sv_cmrg["minimap2_v231"]["fp"], sv_cmrg["minimap2_v231"]["fn"]]
    xc = np.arange(len(cats_c))
    w = 0.36
    b1 = axC.bar(xc - w / 2, ta_c, width=w, color=C_TA, edgecolor="white", label="TagAlign v2.2 (90-hap HPRC v1.1)")
    b2 = axC.bar(xc + w / 2, mm_c, width=w, color=C_MM, edgecolor="white", label="minimap2 v2.31 (1-hap GRCh38)")
    axC.set_xticks(xc)
    axC.set_xticklabels(cats_c, fontsize=8.2)
    axC.set_ylabel("CMRG v1.00 SV call count (zero-based)")
    axC.set_ylim(0, 245)
    axC.grid(axis="y", linestyle="--", alpha=0.35)
    axC.set_title("C. NIST CMRG v1.00 SV counts (n = 216; early signal)", loc="left", pad=8)
    for bars in (b1, b2):
        for bar in bars:
            h = bar.get_height()
            axC.text(bar.get_x() + bar.get_width() / 2, h + 3.5, f"{int(h)}",
                     ha="center", va="bottom", fontsize=8.2, fontweight="bold", color=C_DARK)
    axC.text(
        0.98, 0.72,
        "F1: 94.51% vs 91.94% (+2.57 pp)\n"
        "GT concordant: 91.41% vs 92.27%\n"
        "Discordant non-LMF1 TPs: 5 vs 1 INS\n"
        "(exact sign test p = 0.22; DELs tied)",
        transform=axC.transAxes, ha="right", va="top", fontsize=7.6,
        bbox=dict(boxstyle="round,pad=0.35", facecolor=C_BG, edgecolor=C_BORDER)
    )
    axC.legend(loc="upper right", frameon=True, facecolor="white", edgecolor=C_BORDER, fontsize=7.6)

    # --- Panel D: Promoted SegDup SNP FP Concentration & Direct Comparator ---
    axD = fig.add_subplot(gs[1, 1])
    cats_d = ["Inside GRCh38\nSegDups (121k SNPs)", "All Non-SegDup\nRegions (3.24M SNPs)", "Easy / Unique\nRegions (2.75M SNPs)"]
    ta_fp_d = [sm["SNP"]["SegDups"]["tagalign_v22"]["fp"], out_sd["tagalign_fp"], sm["SNP"]["Easy_NotInDifficult"]["tagalign_v22"]["fp"]]
    mm_fp_d = [sm["SNP"]["SegDups"]["minimap2_v231"]["fp"], out_sd["minimap2_fp"], sm["SNP"]["Easy_NotInDifficult"]["minimap2_v231"]["fp"]]
    xd = np.arange(len(cats_d))
    b1d = axD.bar(xd - w / 2, ta_fp_d, width=w, color=C_RED, edgecolor="white", label="TagAlign v2.2 SNP FPs")
    b2d = axD.bar(xd + w / 2, mm_fp_d, width=w, color=C_MM, edgecolor="white", label="minimap2 v2.31 SNP FPs")
    axD.set_yscale("log")
    axD.set_xticks(xd)
    axD.set_xticklabels(cats_d, fontsize=8.3)
    axD.set_ylabel("False-positive SNP count (log scale)")
    axD.set_ylim(50, 55000)
    axD.grid(axis="y", linestyle="--", alpha=0.35)
    axD.set_title("D. 96.2% of TagAlign SNP FPs fall in SegDups;\noutside SegDups TagAlign has fewer SNP FPs", loc="left", pad=8)
    for bars in (b1d, b2d):
        for bar in bars:
            h = bar.get_height()
            axD.text(bar.get_x() + bar.get_width() / 2, h * 1.15, f"{int(h):,}",
                     ha="center", va="bottom", fontsize=8.0, fontweight="bold", color=C_DARK)
    axD.text(
        0.98, 0.72,
        "Inside SegDups:\n  TagAlign: 97.04% Rec / 87.02% Prec\n  minimap2: 98.46% Rec / 98.71% Prec\nOutside SegDups:\n  SNP FPs: 699 (TA) vs 735 (mm2)\n  SNP FNs: 1,125 (TA) vs 741 (mm2)",
        transform=axD.transAxes, ha="right", va="top", fontsize=7.5,
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#FFF5F5", edgecolor="#F3B8B2")
    )
    axD.legend(loc="upper right", frameon=True, facecolor="white", edgecolor=C_BORDER, fontsize=7.6)

    save_fig(fig, "fig3_wgs_throughput_sv_segdup")


# ==============================================================================
# FIGURE 4: Log-Scale Small-Variant Errors, 1-vs-90 Control & Matched-Row IGV Pileup
# ==============================================================================
def make_fig4_errors_control_and_pileup():
    fig = plt.figure(figsize=(14.0, 10.6))
    gs = GridSpec(
        3, 2, figure=fig,
        height_ratios=[1.05, 0.44, 1.38],
        hspace=0.38, wspace=0.25,
        top=0.895, bottom=0.055, left=0.065, right=0.975
    )
    fig.suptitle(
        "Small-variant errors concentrate in segmental duplications, while haplotype walks span an 8.3 kb insertion",
        fontsize=11.9, fontweight="bold", y=0.974, color=C_DARK
    )
    fig.text(
        0.5, 0.935,
        "HG002 (NA24385) 30× PacBio HiFi: GIAB v4.2.1 error counts (A), controlled 1-hap vs 90-hap chr20 ablation (B), and matched-row IGV pileup at chr20:25,544,091 (C1–C2)",
        ha="center", fontsize=8.9, color=C_GRAY
    )

    sm = MANIFEST["small_variants"]
    ctrl = MANIFEST["chr20_hap_control"]

    # --- Panel A: Log-Scale Total Errors (FP + FN) Per GIAB Stratum Including SegDups ---
    axA = fig.add_subplot(gs[0, 0])
    strata = [
        ("Easy\n(unique)", "Easy_NotInDifficult"),
        ("Tandem\nrepeats", "AllTandemRepeats"),
        ("Homo-\npolymers", "Homopolymers_ge7bp"),
        ("All\nbenchmark", "*"),
        ("SegDups", "SegDups"),
    ]
    xa = np.arange(len(strata))
    ta_snp_err = [sm["SNP"][k]["tagalign_v22"]["fp"] + sm["SNP"][k]["tagalign_v22"]["fn"] for _, k in strata]
    mm_snp_err = [sm["SNP"][k]["minimap2_v231"]["fp"] + sm["SNP"][k]["minimap2_v231"]["fn"] for _, k in strata]
    ta_ind_err = [sm["INDEL"][k]["tagalign_v22"]["fp"] + sm["INDEL"][k]["tagalign_v22"]["fn"] for _, k in strata]
    mm_ind_err = [sm["INDEL"][k]["minimap2_v231"]["fp"] + sm["INDEL"][k]["minimap2_v231"]["fn"] for _, k in strata]

    w = 0.20
    axA.bar(xa - 1.5 * w, ta_snp_err, width=w, color=C_TA, edgecolor="white", label="TagAlign SNP (FP+FN)")
    axA.bar(xa - 0.5 * w, mm_snp_err, width=w, color=C_MM, edgecolor="white", label="minimap2 SNP (FP+FN)")
    axA.bar(xa + 0.5 * w, ta_ind_err, width=w, color=C_TA_LT, edgecolor="white", label="TagAlign INDEL (FP+FN)")
    axA.bar(xa + 1.5 * w, mm_ind_err, width=w, color="#F7CF72", edgecolor="white", label="minimap2 INDEL (FP+FN)")
    axA.set_yscale("log")
    axA.set_xticks(xa)
    axA.set_xticklabels([s[0] for s in strata], fontsize=8.3)
    axA.set_ylim(100, 75000)
    axA.set_ylabel("Total errors (FP + FN, log scale)")
    axA.grid(axis="y", linestyle="--", alpha=0.35)
    axA.set_title("A. WGS small-variant errors (FP + FN) by stratum", loc="left", pad=8)
    # Key value annotations
    axA.text(0 - 1.5 * w, ta_snp_err[0] * 1.18, f"{ta_snp_err[0]}", ha="center", fontsize=7.0, fontweight="bold", color=C_TA)
    axA.text(0 - 0.5 * w, mm_snp_err[0] * 1.18, f"{mm_snp_err[0]}", ha="center", fontsize=7.0, fontweight="bold", color="#9A6700")
    axA.text(4 - 1.5 * w, ta_snp_err[4] * 1.18, f"{ta_snp_err[4]:,}", ha="center", fontsize=7.3, fontweight="bold", color=C_RED)
    axA.text(4 - 0.38 * w, mm_snp_err[4] * 1.24, f"{mm_snp_err[4]:,}", ha="left", fontsize=7.3, fontweight="bold", color="#9A6700")
    axA.legend(loc="upper left", ncol=2, frameon=True, facecolor="white", edgecolor=C_BORDER, fontsize=7.0)

    # --- Panel B: Promoted Same-Binary 1-hap vs 90-hap chr20 Controlled Ablation ---
    axB = fig.add_subplot(gs[0, 1])
    # Exact numbers from chr20_hap_control (30 molecules at 25.54 Mb; 117 chr20 truth SVs)
    b1_g = ctrl["grch38_only"]
    b90_g = ctrl["hprc90"]
    # Load Truvari JSONs directly for exact GT concordance and FP/TP
    tr_g1 = json.loads((ROOT / "benchmarks" / "chr20_hap_control" / "truvari_grch38_only.json").read_text())
    tr_g90 = json.loads((ROOT / "benchmarks" / "chr20_hap_control" / "truvari_hprc90.json").read_text())

    cats_b = [
        "Span ≥5 kb INS\n(of 30 mols)",
        "Clipped ≥1 kb\n(of 30 mols)",
        "chr20 SV TP\n(of 117 truth)",
        "chr20 SV FP\n(lower better)",
        "chr20 SV F1\n(%)",
        "SV GT Conc.\n(%)",
    ]
    v1 = [4, 13, tr_g1["TP-base"], tr_g1["FP"], round(tr_g1["f1"] * 100, 2), round(tr_g1["gt_concordance"] * 100, 2)]
    v90 = [6, 11, tr_g90["TP-base"], tr_g90["FP"], round(tr_g90["f1"] * 100, 2), round(tr_g90["gt_concordance"] * 100, 2)]
    xb = np.arange(len(cats_b))
    wb = 0.36
    bars1 = axB.bar(xb - wb / 2, v1, width=wb, color=C_TA_LT, edgecolor="white", label="TagAlign on 1-hap GRCh38 only")
    bars90 = axB.bar(xb + wb / 2, v90, width=wb, color=C_TA, edgecolor="white", label="TagAlign on 90-hap HPRC v1.1")
    axB.set_xticks(xb)
    axB.set_xticklabels(cats_b, fontsize=7.8)
    axB.set_ylim(0, 102)
    axB.set_ylabel("Molecule / SV count or Percentage")
    axB.grid(axis="y", linestyle="--", alpha=0.35)
    axB.set_title("B. Same-binary chr20 ablation: 1 hap vs. 90 haps (24,637 reads)", loc="left", pad=8)
    for i in range(len(cats_b)):
        fmt1 = f"{v1[i]:.1f}" if i >= 4 else f"{int(v1[i])}"
        fmt90 = f"{v90[i]:.1f}" if i >= 4 else f"{int(v90[i])}"
        axB.text(xb[i] - wb / 2, v1[i] + 1.5, fmt1, ha="center", va="bottom", fontsize=7.5, color=C_GRAY, fontweight="bold")
        axB.text(xb[i] + wb / 2, v90[i] + 1.5, fmt90, ha="center", va="bottom", fontsize=7.5, color=C_TA, fontweight="bold")
    axB.legend(loc="upper left", frameon=True, facecolor="white", edgecolor=C_BORDER, fontsize=7.5)

    # --- Panels C1 & C2: Matched-Row Real IGV Pileup (34 identical molecules in identical row order!) ---
    win_s = IGV_TRACKS["window_start"]
    win_e = IGV_TRACKS["window_end"]
    bp_pos = IGV_TRACKS["breakpoint_pos"]
    ta_recs = IGV_TRACKS["tracks"]["tagalign"]
    mm_recs = IGV_TRACKS["tracks"]["minimap2"]

    ta_by_mol = {}
    for r in ta_recs:
        ta_by_mol.setdefault(r["qname"], []).append(r)
    mm_by_mol = {}
    for r in mm_recs:
        mm_by_mol.setdefault(r["qname"], []).append(r)

    # Sort all 34 molecules in ONE shared canonical order:
    #   1) TagAlign spanning >=5 kb INS molecules (with .../66650256/ccs first!)
    #   2) Molecules clipped >=1 kb in TagAlign
    #   3) Remaining molecules sorted by TagAlign ref_start
    all_qnames = list(IGV_TRACKS["matched_qnames"])
    def mol_sort_key(qn):
        recs = ta_by_mol[qn]
        r0 = recs[0]
        is_target = (0 if "66650256" in qn else 1)
        has_5k = any(any(l >= 5000 for _, l in r["insertions"]) for r in recs)
        has_clip = any(max(r["lclip"], r["rclip"]) >= 1000 for r in recs)
        grp = 0 if has_5k else (1 if has_clip else 2)
        return (grp, is_target, r0["ref_start"])
    ordered_mols = sorted(all_qnames, key=mol_sort_key)

    bins = np.linspace(win_s, win_e, 401)
    bin_c = 0.5 * (bins[:-1] + bins[1:]) / 1e6

    def compute_depth(recs):
        cov = np.zeros(len(bins) - 1, dtype=int)
        for r in recs:
            s_idx = np.searchsorted(bins, max(r["ref_start"], win_s), side="right") - 1
            e_idx = np.searchsorted(bins, min(r["ref_end"], win_e), side="left")
            s_idx = max(0, min(len(cov), s_idx))
            e_idx = max(0, min(len(cov), e_idx))
            cov[s_idx:e_idx] += 1
        return cov

    panels = [
        (0, "C1. TagAlign (90-hap HPRC v1.1): 6 spanning ≥5 kb INS · 11 clipped mols · 0 split",
         ta_by_mol, ta_recs, C_TA,
         "Sniffles2: +8,373 bp PRECISE (1/1)\nTruth net: +8,375 bp (2 bp diff)\n17/34 mols follow HG00741#2 (+8.3 kb)"),
        (1, "C2. minimap2 (1-hap GRCh38): 0 spanning ≥5 kb INS (2 ≥1 kb) · 15 clipped mols · 4 split",
         mm_by_mol, mm_recs, C_MM,
         "Sniffles2: +8,553 bp IMPRECISE (1/1)\nTruth net: +8,375 bp (+178 bp diff)\n4 mols shatter into split supplementaries"),
    ]

    for col_idx, title_txt, by_mol, flat_recs, cov_col, call_box in panels:
        ax_cov = fig.add_subplot(gs[1, col_idx])
        ax_pil = fig.add_subplot(gs[2, col_idx], sharex=ax_cov)

        cov = compute_depth(flat_recs)
        ax_cov.fill_between(bin_c, 0, cov, color=cov_col, alpha=0.28)
        ax_cov.plot(bin_c, cov, color=cov_col, lw=1.25)
        ax_cov.axvline(bp_pos / 1e6, color=C_RED, ls="--", lw=1.0)
        ax_cov.set_ylabel("Depth")
        ax_cov.set_ylim(0, 32)
        ax_cov.set_title(title_txt, loc="left", pad=6, fontsize=9.3)
        ax_cov.grid(axis="y", ls="--", alpha=0.3)
        plt.setp(ax_cov.get_xticklabels(), visible=False)

        ax_pil.axvline(bp_pos / 1e6, color=C_RED, ls="--", lw=1.0, zorder=1)
        for row_i, qn in enumerate(ordered_mols):
            y = row_i + 1
            recs = by_mol[qn]
            is_666 = "66650256" in qn
            if is_666:
                ax_pil.axhspan(y - 0.48, y + 0.48, color="#FFF3CD", alpha=0.85, zorder=0)

            # Sort pieces by ref_start so we can connect split supplementary pieces on the SAME row
            recs_sorted = sorted(recs, key=lambda r: r["ref_start"])
            if len(recs_sorted) > 1:
                # Draw thin dashed connector linking split pieces of the same molecule
                x_left = min(max(r["ref_end"], win_s), win_e) / 1e6
                x_right = max(min(r["ref_start"], win_e), win_s) / 1e6
                for k_r in range(len(recs_sorted) - 1):
                    xa_c = min(max(recs_sorted[k_r]["ref_end"], win_s), win_e) / 1e6
                    xb_c = min(max(recs_sorted[k_r + 1]["ref_start"], win_s), win_e) / 1e6
                    ax_pil.plot([xa_c, xb_c], [y, y], color="#8B4513", ls=":", lw=1.1, zorder=2)

            for r in recs_sorted:
                xs_mb = max(r["ref_start"], win_s) / 1e6
                xe_mb = min(r["ref_end"], win_e) / 1e6
                has_5k = any(l >= 5000 for _, l in r["insertions"])
                has_1k = any(l >= 1000 for _, l in r["insertions"])
                has_clip = max(r["lclip"], r["rclip"]) >= 1000
                if r["is_supp"]:
                    col_r = "#8B4513"
                elif has_5k:
                    col_r = C_GREEN
                elif has_1k:
                    col_r = "#2BA88F"
                elif has_clip:
                    col_r = "#E07A70"
                else:
                    col_r = "#9FB3C8"
                ax_pil.hlines(y, xs_mb, xe_mb, color=col_r, lw=3.2 if is_666 else 2.5, zorder=3)
                # Mark large insertions (>=1 kb) as green triangles
                for ins_pos, ins_len in r["insertions"]:
                    if ins_len >= 1000 and win_s <= ins_pos <= win_e:
                        ax_pil.scatter([ins_pos / 1e6], [y], marker="v", s=26 if ins_len >= 5000 else 16,
                                       color="#00664B" if ins_len >= 5000 else C_GREEN, zorder=5)
                # Mark >=1 kb soft-clips as red end ticks
                if r["lclip"] >= 1000 and win_s <= r["ref_start"] <= win_e:
                    ax_pil.plot([xs_mb, xs_mb], [y - 0.35, y + 0.35], color=C_RED, lw=1.6, zorder=4)
                if r["rclip"] >= 1000 and win_s <= r["ref_end"] <= win_e:
                    ax_pil.plot([xe_mb, xe_mb], [y - 0.35, y + 0.35], color=C_RED, lw=1.6, zorder=4)

        # Callout for identical molecule .../66650256/ccs (Row 1!) placed in open right-side white space
        if col_idx == 0:
            ax_pil.annotate(
                "Same molecule .../66650256/ccs:\n0 bp clip · single +8,329 bp INS",
                xy=(bp_pos / 1e6 + 0.0002, 1.0), xytext=(25.5460, 9.2),
                fontsize=7.4, fontweight="bold", color="#00664B",
                bbox=dict(boxstyle="round,pad=0.26", facecolor="#EAF7F2", edgecolor=C_GREEN),
                arrowprops=dict(arrowstyle="->", color=C_GREEN, lw=1.15, connectionstyle="arc3,rad=-0.12")
            )
        else:
            ax_pil.annotate(
                "Same molecule .../66650256/ccs:\n9,200 bp right clip + split supp.",
                xy=(bp_pos / 1e6 + 0.0002, 1.0), xytext=(25.5460, 9.2),
                fontsize=7.4, fontweight="bold", color=C_RED,
                bbox=dict(boxstyle="round,pad=0.26", facecolor="#FFF5F5", edgecolor=C_RED),
                arrowprops=dict(arrowstyle="->", color=C_RED, lw=1.15, connectionstyle="arc3,rad=-0.12")
            )

        ax_pil.text(
            0.015, 0.04, call_box,
            transform=ax_pil.transAxes, ha="left", va="bottom", fontsize=7.3,
            bbox=dict(boxstyle="round,pad=0.30", facecolor="white", alpha=0.94, edgecolor=C_BORDER)
        )
        ax_pil.set_xlim(win_s / 1e6, win_e / 1e6)
        ax_pil.set_ylim(35.3, 0.0)
        ax_pil.set_ylabel("Matched HG002 molecule (identical row order 1–34)")
        ax_pil.set_xlabel("GRCh38 chr20 coordinate (Mb) — dashed red line: +8.3 kb insertion bubble at 25,544,091 bp")
        if col_idx == 1:
            handles = [
                mpatches.Patch(color=C_GREEN, label="Spanning ≥5 kb INS (▼)"),
                mpatches.Patch(color="#E07A70", label="Breakpoint-clipped ≥1 kb (|)"),
                mpatches.Patch(color="#8B4513", label="Split supplementary piece (same row)"),
                mpatches.Patch(color="#9FB3C8", label="Reference-allele molecule"),
            ]
            ax_pil.legend(handles=handles, loc="lower right", frameon=True, facecolor="white",
                          framealpha=0.95, edgecolor=C_BORDER, fontsize=7.1)

    save_fig(fig, "fig4_errors_control_and_pileup")


# ==============================================================================
# SUPPLEMENTAL FIGURE S1: 25-Shard WGS Build Profile & Compression
# ==============================================================================
def make_figS1_wgs_25shards():
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.8, 4.6))
    fig.subplots_adjust(top=0.79, bottom=0.17, left=0.06, right=0.94, wspace=0.28)
    b = MANIFEST["wgs_index_builds"]["tagalign_v22_25shards"]
    shards = b["shards"]
    names = [s["chrom"].replace("chrUn_decoys", "decoys") for s in shards]
    sizes = [s["size_gib"] for s in shards]
    walls = [s["build_wall_sec"] / 60.0 for s in shards]
    rss = [s["build_peak_rss_gib"] for s in shards]
    x = np.arange(len(names))

    fig.suptitle(
        "All 25 HPRC v1.1 whole-genome shards build in 120.7 min wall time (≤20.7 GiB/shard; ≤103.7 GiB 6-concurrent bound)",
        fontsize=11.3, fontweight="bold", y=0.96, color=C_DARK
    )
    fig.text(
        0.5, 0.89,
        f"Measured on GCP n2-highmem-32 (6 concurrent shards): 7.45 total CPU-hours | 253.87 Gbp compressed into 2.67B rows (95.01 bp weighted avg run) | 85.46 GiB shards + 2.00 GiB router",
        ha="center", fontsize=8.6, color=C_GRAY
    )

    ax1.bar(x, sizes, color=[C_MM if n == "decoys" else C_TA for n in names], width=0.75, edgecolor="white")
    ax1.set_xticks(x)
    ax1.set_xticklabels(names, rotation=55, ha="right", fontsize=7.5)
    ax1.set_ylabel("Binary .tidx shard size (GiB)")
    ax1.set_ylim(0, 7.6)
    ax1.grid(axis="y", ls="--", alpha=0.35)
    ax1.set_title("A. Per-chromosome binary index size (total 85.46 GiB)", loc="left", pad=8)

    ax2.bar(x, walls, color=C_TA_LT, width=0.72, edgecolor="white", label="Build wall time (min)")
    ax2.set_xticks(x)
    ax2.set_xticklabels(names, rotation=55, ha="right", fontsize=7.5)
    ax2.set_ylabel("Single-shard build wall time (min)")
    ax2.set_ylim(0, 44)
    ax2.grid(axis="y", ls="--", alpha=0.35)
    ax2.set_title("B. Single-shard build time & peak RAM (max 20.66 GiB on chr1)", loc="left", pad=8)
    ax2r = ax2.twinx()
    ax2r.spines["top"].set_visible(False)
    ax2r.plot(x, rss, "-o", color=C_VGD, lw=1.6, ms=3.5, label="Single-shard peak RSS (GiB)")
    ax2r.set_ylabel("Peak single-shard RSS (GiB)", color=C_VGD)
    ax2r.set_ylim(0, 24)
    ax2r.tick_params(axis="y", labelcolor=C_VGD)

    h1, l1 = ax2.get_legend_handles_labels()
    h2, l2 = ax2r.get_legend_handles_labels()
    ax2.legend(h1 + h2, l1 + l2, loc="upper right", frameon=True, facecolor="white", edgecolor=C_BORDER, fontsize=7.6)

    save_fig(fig, "figS1_wgs_25shards")


# ==============================================================================
# SUPPLEMENTAL FIGURE S2: 6-Bin INDEL ΔF1 + 100% Symmetric Discordant TP/FP Burden
# ==============================================================================
def make_figS2_indel_bins_and_symmetric_discordance():
    fig = plt.figure(figsize=(13.8, 5.2))
    gs = GridSpec(1, 3, figure=fig, width_ratios=[1.25, 1.0, 1.0], wspace=0.34, top=0.79, bottom=0.14, left=0.06, right=0.975)
    fig.suptitle(
        "INDEL accuracy is balanced across insertion and deletion lengths, while two-sided error counts isolate SNP FPs",
        fontsize=11.4, fontweight="bold", y=0.96, color=C_DARK
    )
    fig.text(
        0.5, 0.89,
        "HG002 (NA24385) 30× PacBio HiFi WGS (DeepVariant 1.8.0 + hap.py v0.3.12): 90-hap TagAlign vs. 1-hap minimap2",
        ha="center", fontsize=8.8, color=C_GRAY
    )

    bins_data = MANIFEST["indel_size_bins"]
    resc = MANIFEST["rescued_variants_and_genes"]

    # --- Panel A: ΔF1 across all 6 INDEL bins (Easy, TandemRepeats, All *) ---
    axA = fig.add_subplot(gs[0, 0])
    bin_keys = ["I1_5", "I6_15", "I16_PLUS", "D1_5", "D6_15", "D16_PLUS"]
    bin_lbls = ["INS\n1–5", "INS\n6–15", "INS\n16+", "DEL\n1–5", "DEL\n6–15", "DEL\n16+"]
    xa = np.arange(len(bin_keys))
    d_easy = [bins_data["Easy_NotInDifficult"][b]["tagalign_v22"]["f1"] - bins_data["Easy_NotInDifficult"][b]["minimap2_v231"]["f1"] for b in bin_keys]
    d_tr = [bins_data["AllTandemRepeats"][b]["tagalign_v22"]["f1"] - bins_data["AllTandemRepeats"][b]["minimap2_v231"]["f1"] for b in bin_keys]
    d_all = [bins_data["*"][b]["tagalign_v22"]["f1"] - bins_data["*"][b]["minimap2_v231"]["f1"] for b in bin_keys]
    w = 0.26
    axA.axhline(0, color=C_DARK, lw=0.9)
    axA.bar(xa - w, d_easy, width=w, color=C_TA_LT, edgecolor="white", label="Easy / unique")
    axA.bar(xa, d_tr, width=w, color=C_TA, edgecolor="white", label="Tandem repeats")
    axA.bar(xa + w, d_all, width=w, color=C_RED, edgecolor="white", alpha=0.85, label="All benchmark (*)")
    axA.set_xticks(xa)
    axA.set_xticklabels(bin_lbls, fontsize=8.0)
    axA.set_ylim(-0.42, 0.08)
    axA.set_ylabel("ΔF1 = TagAlign − minimap2 (pp)")
    axA.grid(axis="y", ls="--", alpha=0.35)
    axA.set_title("A. INDEL ΔF1 across all 6 size bins", loc="left", pad=8)
    axA.legend(loc="lower left", frameon=True, facecolor="white", edgecolor=C_BORDER, fontsize=7.4)

    # --- Panel B1: Symmetric Two-Sided SNP Discordance (Both Directions!) ---
    axB1 = fig.add_subplot(gs[0, 1])
    sv = resc["small_variants_venn"]["SNP"]
    fp_elim = resc["false_positives_eliminated_by_tagalign"]["SNP"]
    fp_add = resc["false_positives_added_by_tagalign"]["SNP"]
    cats_s = ["TagAlign-only\ntrue SNPs", "minimap2-only\ntrue SNPs", "TagAlign-only\nSNP FPs", "minimap2-only\nSNP FPs"]
    vals_s = [sv["tagalign_only_tp"], sv["minimap2_only_tp"], fp_add, fp_elim]
    cols_s = [C_TA, C_MM, C_RED, C_GREEN]
    ys = np.arange(4)
    bars_s = axB1.barh(ys, vals_s, color=cols_s, height=0.58, edgecolor="white")
    axB1.set_yticks(ys)
    axB1.set_yticklabels(cats_s, fontsize=8.0)
    axB1.invert_yaxis()
    axB1.set_xlim(0, 21500)
    axB1.set_xlabel("Discordant SNP count (3.36M shared TPs)")
    axB1.grid(axis="x", ls="--", alpha=0.35)
    axB1.set_title("B1. Two-sided SNP discordance\n(net +15,960 FPs; 96% in SegDups)", loc="left", pad=8)
    for b in bars_s:
        axB1.text(b.get_width() + 280, b.get_y() + b.get_height() / 2, f"{int(b.get_width()):,}",
                  va="center", fontsize=8.0, fontweight="bold", color=C_DARK)

    # --- Panel B2: Symmetric Two-Sided INDEL Discordance (Separate Axis!) ---
    axB2 = fig.add_subplot(gs[0, 2])
    iv = resc["small_variants_venn"]["INDEL"]
    ifp_elim = resc["false_positives_eliminated_by_tagalign"]["INDEL"]
    ifp_add = resc["false_positives_added_by_tagalign"]["INDEL"]
    cats_i = ["TagAlign-only\ntrue INDELs", "minimap2-only\ntrue INDELs", "TagAlign-only\nINDEL FPs", "minimap2-only\nINDEL FPs"]
    vals_i = [iv["tagalign_only_tp"], iv["minimap2_only_tp"], ifp_add, ifp_elim]
    cols_i = [C_TA, C_MM, C_RED, C_GREEN]
    bars_i = axB2.barh(ys, vals_i, color=cols_i, height=0.58, edgecolor="white")
    axB2.set_yticks(ys)
    axB2.set_yticklabels(cats_i, fontsize=8.0)
    axB2.invert_yaxis()
    axB2.set_xlim(0, 1720)
    axB2.set_xlabel("Discordant INDEL count (520k shared TPs)")
    axB2.grid(axis="x", ls="--", alpha=0.35)
    axB2.set_title("B2. Two-sided INDEL discordance\n(net +1,100 FPs; mainly SegDups)", loc="left", pad=8)
    for b in bars_i:
        axB2.text(b.get_width() + 25, b.get_y() + b.get_height() / 2, f"{int(b.get_width()):,}",
                  va="center", fontsize=8.0, fontweight="bold", color=C_DARK)

    save_fig(fig, "figS2_indel_bins_and_symmetric_discordance")


# ==============================================================================
# SUPPLEMENTAL FIGURE S3: Held-Out MHC Simulated Read Placement & MAPQ 60 Errors
# ==============================================================================
def make_figS3_mhc_loo_simulation():
    mhc_b = json.loads((ROOT / "benchmarks" / "tier1_mhc" / "baselines.json").read_text())["tools"]
    mhc_ta = json.loads((ROOT / "benchmarks" / "tier1_mhc" / "tagalign_accuracy.json").read_text())

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.4, 4.4))
    fig.subplots_adjust(top=0.78, bottom=0.15, left=0.07, right=0.97, wspace=0.28)
    fig.suptitle(
        "On held-out MHC haplotypes, TagAlign cuts placement errors (>50 bp) and MAPQ 60 mis-mappings 3.6× vs. minimap2",
        fontsize=11.2, fontweight="bold", y=0.96, color=C_DARK
    )
    fig.text(
        0.5, 0.885,
        "Simulated PacBio HiFi reads from held-out HPRC MHC haplotypes (n = 6,669 reads; 99.94 Mbp; error defined as >50 bp or >250 bp from true origin)",
        ha="center", fontsize=8.6, color=C_GRAY
    )

    tools = ["TagAlign\n(pangenome)", "vg giraffe\n(pangenome)", "minimap2\n(linear GRCh38)"]
    cols = [C_TA, C_VGS, C_MM]
    err50 = [100.0 - mhc_ta["acc_50bp_pct"], 100.0 - mhc_b["vg_giraffe_hifi"]["accuracy"]["acc_50bp_pct"],
             100.0 - mhc_b["minimap2_linear"]["accuracy"]["acc_50bp_pct"]]
    err250 = [100.0 - mhc_ta["acc_250bp_pct"], 100.0 - mhc_b["vg_giraffe_hifi"]["accuracy"]["acc_250bp_pct"],
              100.0 - mhc_b["minimap2_linear"]["accuracy"]["acc_250bp_pct"]]

    x = np.arange(3)
    w = 0.35
    b1 = ax1.bar(x - w / 2, err50, width=w, color=cols, edgecolor="white", label="Mis-placed >50 bp from origin")
    b2 = ax1.bar(x + w / 2, err250, width=w, color=cols, alpha=0.52, edgecolor=cols, linewidth=1.0, hatch="///",
                 label="Mis-placed >250 bp from origin")
    ax1.set_xticks(x)
    ax1.set_xticklabels(tools)
    ax1.set_ylim(0, 4.4)
    ax1.set_ylabel("Placement error rate (% of 6,669 reads)")
    ax1.grid(axis="y", ls="--", alpha=0.35)
    ax1.set_title("A. Overall placement error rate (lower is better)", loc="left", pad=8)
    for bar in b1:
        ax1.text(bar.get_x() + bar.get_width() / 2, bar.get_height() + 0.08, f"{bar.get_height():.2f}%",
                 ha="center", fontsize=8.0, fontweight="bold", color=C_DARK)
    for bar in b2:
        ax1.text(bar.get_x() + bar.get_width() / 2, bar.get_height() + 0.08, f"{bar.get_height():.2f}%",
                 ha="center", fontsize=7.6, color=C_GRAY)
    ax1.legend(loc="upper left", frameon=True, facecolor="white", edgecolor=C_BORDER, fontsize=7.6)

    # Panel B: MAPQ 60 mis-mapping rate with exact underlying counts!
    mq_rates = [
        mhc_ta["mapq60_fp_pct"],
        mhc_b["vg_giraffe_hifi"]["accuracy"]["mapq60_fp_pct"],
        mhc_b["minimap2_linear"]["accuracy"]["mapq60_fp_pct"],
    ]
    mq_counts = [
        f"{mhc_ta['mapq60_wrong']}/{mhc_ta['mapq60_reads']:,}",
        f"{mhc_b['vg_giraffe_hifi']['accuracy']['mapq60_wrong']}/{mhc_b['vg_giraffe_hifi']['accuracy']['mapq60_reads']:,}",
        f"{mhc_b['minimap2_linear']['accuracy']['mapq60_wrong']}/{mhc_b['minimap2_linear']['accuracy']['mapq60_reads']:,}",
    ]
    bm = ax2.bar(x, mq_rates, width=0.52, color=cols, edgecolor="white")
    ax2.set_xticks(x)
    ax2.set_xticklabels(tools)
    ax2.set_ylim(0, 2.55)
    ax2.set_ylabel("MAPQ 60 error rate (% wrong >50 bp)")
    ax2.grid(axis="y", ls="--", alpha=0.35)
    ax2.set_title("B. High-confidence (MAPQ 60) placement errors", loc="left", pad=8)
    for bar, cnt in zip(bm, mq_counts):
        ax2.text(bar.get_x() + bar.get_width() / 2, bar.get_height() + 0.06,
                 f"{bar.get_height():.2f}%\n({cnt})",
                 ha="center", va="bottom", fontsize=8.0, fontweight="bold", color=C_DARK)

    save_fig(fig, "figS3_mhc_loo_simulation")


def main():
    make_fig1_concept_and_index()
    make_fig2_haplotype_scaling()
    make_fig3_wgs_throughput_sv_segdup()
    make_fig4_errors_control_and_pileup()
    make_figS1_wgs_25shards()
    make_figS2_indel_bins_and_symmetric_discordance()
    make_figS3_mhc_loo_simulation()
    print("All 7 figures generated successfully.")


if __name__ == "__main__":
    main()
