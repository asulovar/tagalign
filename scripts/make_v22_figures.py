#!/usr/bin/env python3
"""
Generate all 8 publication figures (4 Main + 4 Supplemental) for the
TagAlign v2.2.0-beta Technical White Paper directly from:
  - benchmarks/v2.2.0_results_manifest.json
  - benchmarks/bubble_locus/chr20_25544091_subgraph.json
  - benchmarks/bubble_locus/chr20_25544091_igv_tracks.json

Design principles:
  - Plain, non-opaque labels readable in 2-3 seconds
  - Explicit sample ID, data type, and reference scope on every figure
  - Colorblind-safe Okabe-Ito palette
  - Real measured data only (zero synthetic or AI-generated curves/tracks)
  - 300 DPI PNG + vector SVG outputs mirrored to docs/figures/ and artifacts dir
"""

import json
import pathlib
import shutil
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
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
C_TA = "#0072B2"       # TagAlign v2.2 (deep ocean blue)
C_TA_LT = "#56B4E9"    # Light sky blue
C_MM = "#E69F00"       # minimap2 v2.31 (warm amber)
C_VGS = "#CC79A7"      # vg v1.79.0 sampled (plum/magenta)
C_VGS_PREP = "#E6B8D0" # vg per-sample prep (light plum)
C_VGD = "#D55E00"      # vg v1.79.0 direct (vermilion)
C_GREEN = "#009E73"    # positive / clean insertion / highlight
C_DARK = "#22272E"     # dark slate
C_GRAY = "#6E7781"     # muted gray
C_BG = "#F6F8FA"       # light card background
C_RED = "#C93B2B"      # clipped / FP highlight

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.5,
    "axes.labelweight": "bold",
    "xtick.labelsize": 8.8,
    "ytick.labelsize": 8.8,
    "legend.fontsize": 8.5,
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


# ==============================================================================
# FIGURE 1: Step-by-Step Pipeline Walkthrough on Real HG002 30x PacBio HiFi Data
# ==============================================================================
def make_fig1_pipeline_real_data():
    fig = plt.figure(figsize=(13.6, 9.6))
    gs = GridSpec(2, 2, figure=fig, hspace=0.42, wspace=0.28, top=0.835, bottom=0.07, left=0.07, right=0.97)
    fig.suptitle(
        "TagAlign v2.2 maps long reads directly onto compressed pangenome haplotype walks in four stages",
        fontsize=12.5, fontweight="bold", y=0.972, color=C_DARK
    )
    fig.text(
        0.5, 0.928,
        "Measured on HG002 (NA24385) 30× PacBio HiFi WGS (7,006,815 reads; 99.43 Gbp) and real HPRC v1.1 bubble chr20:25,544,091 (89 haplotypes)",
        ha="center", fontsize=9.2, color=C_GRAY
    )

    ta = MANIFEST["wgs_workflows"]["tagalign_v22"]
    ra = ta["read_accounting"]
    sc = ta["stage_cpu_sec"]
    sb = ta["index_section_bytes_gib"]

    # --- Panel A: Stage 1 — Chromosome Routing & Read Accounting (real 7.01M reads) ---
    axA = fig.add_subplot(gs[0, 0])
    cats = [
        "Primary mapped\n(chr1–22, X, Y)",
        "Multi-chr\ndisambiguated",
        "Decoy shard\nabsorbed",
        "No seed/ext\nhit (unmapped)",
    ]
    vals_m = [
        ra["primary_mapped"] / 1e6,
        ra["multi_chr_disambiguated"] / 1e6,
        ra["decoy_absorbed"] / 1e6,
        ra["unmapped_no_hit"] / 1e6,
    ]
    colors_a = [C_TA, C_TA_LT, C_MM, C_GRAY]
    y_pos = np.arange(len(cats))
    bars = axA.barh(y_pos, vals_m, color=colors_a, height=0.58, edgecolor="white", linewidth=0.8)
    axA.set_yticks(y_pos)
    axA.set_yticklabels(cats)
    axA.invert_yaxis()
    axA.set_xlabel("HG002 30× PacBio HiFi reads (millions)")
    axA.set_xlim(0, 8.6)
    axA.set_title("A. Stage 1: Chromosome routing & decoy filtering\n(25 memory-mapped shards loaded in 89 ms)", loc="left", pad=8)
    axA.grid(axis="x", linestyle="--", alpha=0.35)
    labels_a = [
        f"6.834M (97.54%)",
        f"0.455M (6.49% checked ≥2 chrs)",
        f"0.132M (1.88%)",
        f"0.041M (0.58%)",
    ]
    for b, lbl in zip(bars, labels_a):
        axA.text(b.get_width() + 0.12, b.get_y() + b.get_height()/2, lbl, va="center", fontsize=8.5, fontweight="bold", color=C_DARK)
    axA.text(
        0.98, 0.08,
        "100% read accounting: 6,834,448 + 131,843 + 40,524 = 7,006,815\n50,499-read SAM audit: 0 defects across all 10 checks",
        transform=axA.transAxes, ha="right", va="bottom", fontsize=7.8,
        bbox=dict(boxstyle="round,pad=0.35", facecolor=C_BG, edgecolor="#D0D7DE")
    )

    # --- Panel B: Stage 2-3 — Real HPRC v1.1 Bubble Walk Lengths (89 haplotypes) ---
    axB = fig.add_subplot(gs[0, 1])
    node_lens = SUBGRAPH["node_lens"]
    walk_lens_kb = []
    ref_len_kb = None
    hg00741_len_kb = None
    for w in SUBGRAPH["walks"]:
        bp = sum(node_lens.get(step[1], 0) for step in w["steps"])
        kb = bp / 1000.0
        walk_lens_kb.append((kb, w["hap"]))
        if w["hap"] == "GRCh38#0":
            ref_len_kb = kb
        if w["hap"] == "HG00741#2":
            hg00741_len_kb = kb
    walk_lens_kb.sort(key=lambda x: x[0])
    xs = np.arange(1, len(walk_lens_kb) + 1)
    ys = [x[0] for x in walk_lens_kb]
    cols_b = [C_MM if x[1] == "GRCh38#0" else (C_GREEN if x[0] > 8.0 else C_TA_LT) for x in walk_lens_kb]
    axB.bar(xs, ys, width=0.88, color=cols_b, edgecolor="none")
    axB.axhline(ref_len_kb, color=C_MM, linestyle="--", linewidth=1.1, alpha=0.9)
    axB.set_xlabel("89 HPRC v1.1 haplotypes across chr20:25,544,091 bubble (sorted by walk length)")
    axB.set_ylabel("Haplotype walk length (kb)")
    axB.set_xlim(0, 91)
    axB.set_ylim(0, 12.6)
    axB.set_title("B. Stages 2–3: Exact-match anchoring & walk chaining\n(Real 89-haplotype HPRC v1.1 bubble; 57 GFA nodes)", loc="left", pad=8)
    axB.grid(axis="y", linestyle="--", alpha=0.35)
    n_long = sum(1 for x in walk_lens_kb if x[0] > 8.0)
    axB.annotate(
        f"GRCh38#0 linear ref\n({ref_len_kb:.2f} kb; missing +8.3 kb)",
        xy=(10, ref_len_kb), xytext=(6, 6.2),
        arrowprops=dict(arrowstyle="->", color=C_MM, lw=1.2),
        fontsize=8.2, fontweight="bold", color="#9A6700",
        bbox=dict(boxstyle="round,pad=0.25", facecolor="#FFF8E1", edgecolor=C_MM, lw=0.8)
    )
    axB.annotate(
        f"{n_long} alternate haplotypes\n(e.g. HG00741#2: {hg00741_len_kb:.2f} kb)\nchosen by 17/34 HG002 reads",
        xy=(85, hg00741_len_kb), xytext=(38, 9.6),
        arrowprops=dict(arrowstyle="->", color=C_GREEN, lw=1.2),
        fontsize=8.2, fontweight="bold", color="#00664B",
        bbox=dict(boxstyle="round,pad=0.25", facecolor="#E6F7F2", edgecolor=C_GREEN, lw=0.8)
    )

    # --- Panel C: Stage 4 — Real Matched HG002 Read Alignment Outcome at Bubble ---
    axC = fig.add_subplot(gs[1, 0])
    # Compute exact read outcomes on the 34 matched molecules
    ta_tr = IGV_TRACKS["tracks"]["tagalign"]
    mm_tr = IGV_TRACKS["tracks"]["minimap2"]
    ta_ins = sum(1 for r in ta_tr if any(ins[1] >= 1000 for ins in r["insertions"]))
    mm_ins = sum(1 for r in mm_tr if any(ins[1] >= 1000 for ins in r["insertions"]))
    ta_clip = sum(1 for r in ta_tr if r["lclip"] >= 1000 or r["rclip"] >= 1000)
    mm_clip = sum(1 for r in mm_tr if r["lclip"] >= 1000 or r["rclip"] >= 1000)
    ta_supp = sum(1 for r in ta_tr if r["is_supp"])
    mm_supp = sum(1 for r in mm_tr if r["is_supp"])
    # Also compute TagAlign single-CIGAR vs fragmented insertions
    metrics_c = [
        "Clean spanning\n≥1 kb insertion",
        "Soft-clipped ≥1 kb\nat breakpoint",
        "Split supplementary\nfragments",
    ]
    x_c = np.arange(len(metrics_c))
    w = 0.34
    b1 = axC.bar(x_c - w/2, [ta_ins, ta_clip, ta_supp], w, label="TagAlign v2.2 (90-hap HPRC v1.1)", color=C_TA, edgecolor="white")
    b2 = axC.bar(x_c + w/2, [mm_ins, mm_clip, mm_supp], w, label="minimap2 v2.31 (1-hap GRCh38)", color=C_MM, edgecolor="white")
    axC.set_xticks(x_c)
    axC.set_xticklabels(metrics_c)
    axC.set_ylabel("Alignment records (34 matched HG002 reads)")
    axC.set_ylim(0, 23.5)
    axC.set_title("C. Stage 4: Base-level extension & GRCh38 projection\n(Matched HG002 HiFi reads at chr20:25,544,091)", loc="left", pad=8)
    axC.grid(axis="y", linestyle="--", alpha=0.35)
    axC.legend(frameon=True, facecolor="white", edgecolor="#D0D7DE", loc="upper right")
    for bars_g in (b1, b2):
        for b in bars_g:
            v = int(b.get_height())
            axC.text(b.get_x() + b.get_width()/2, v + 0.45, str(v), ha="center", va="bottom", fontsize=9, fontweight="bold", color=C_DARK)
    axC.annotate("3× more spanning\ninsertion reads", xy=(0 - w/2, ta_ins + 1.4), xytext=(0.05, 13.5),
                 ha="center", fontsize=8.2, fontweight="bold", color=C_GREEN,
                 arrowprops=dict(arrowstyle="->", color=C_GREEN, lw=1.1))

    # --- Panel D: Measured WGS Compute Time & Binary Index Footprint ---
    axD = fig.add_subplot(gs[1, 1])
    # Top bar: CPU share (15.08 CPU-hours across stages); Bottom bar: 85.46 GiB binary index layout
    stage_tot = sc["total_stage_sum"]
    cpu_pcts = [
        ("Routing", sc["route"] / stage_tot * 100, C_MM),
        ("Exact-match anchoring", sc["seed"] / stage_tot * 100, C_TA_LT),
        ("Chaining", sc["chain"] / stage_tot * 100, C_GREEN),
        ("Base-level extension", sc["extend"] / stage_tot * 100, C_TA),
    ]
    idx_tot = sb["total_shards"] + sb["router"]
    idx_parts = [
        ("Move-TAG runs (39.8 GiB)", sb["rows"] / idx_tot * 100, C_TA),
        ("Walks & offsets (32.8 GiB)", (sb["hap_walks"] + sb["hap_offsets"]) / idx_tot * 100, C_TA_LT),
        ("Nodes & seqs (9.6 GiB)", (sb["nodes"] + sb["node_seqs"]) / idx_tot * 100, C_GREEN),
        ("K-mer/ckpts + router (5.2 GiB)", (sb["kmer_tbl"] + sb["char_ckpts"] + sb["hap_ckpts"] + sb["router"]) / idx_tot * 100, C_MM),
    ]

    # Plot two clean horizontal 100% stacked bars with direct annotations
    left = 0.0
    for name, pct, col in cpu_pcts:
        axD.barh(0.75, pct, left=left, height=0.38, color=col, edgecolor="white", linewidth=1.0)
        if pct >= 12:
            axD.text(left + pct/2, 0.75, f"{name}\n{pct:.1f}%", ha="center", va="center", color="white", fontsize=8.3, fontweight="bold")
        left += pct
    axD.text(0, 1.03, "Whole-genome CPU share (15.08 CPU-hours total; 11.6% routing + anchoring + chaining)", fontsize=8.4, fontweight="bold", color=C_DARK)
    axD.text(5.8, 0.48, "Route 4.2% · Anchor 6.4% · Chain 0.9%", fontsize=7.9, color=C_DARK, fontweight="bold")

    left = 0.0
    for name, pct, col in idx_parts:
        axD.barh(-0.20, pct, left=left, height=0.38, color=col, edgecolor="white", linewidth=1.0)
        if pct >= 18:
            axD.text(left + pct/2, -0.20, f"{name.split(' (')[0]}\n{pct:.1f}%", ha="center", va="center", color="white", fontsize=8.0, fontweight="bold")
        left += pct
    axD.text(0, 0.08, f"Whole-genome memory-mapped index layout ({idx_tot:.2f} GiB across 25 shards + router)", fontsize=8.4, fontweight="bold", color=C_DARK)
    axD.text(87, -0.49, "Nodes/seqs 11.0% · Aux/router 6.0%", ha="right", fontsize=7.9, color=C_DARK, fontweight="bold")

    axD.set_xlim(0, 100)
    axD.set_ylim(-0.62, 1.25)
    axD.set_yticks([])
    axD.set_xlabel("Share of total (%)")
    axD.set_title("D. Whole-genome CPU & memory-mapped index anatomy\n(30× HG002 HiFi; 90-haplotype HPRC v1.1 index)", loc="left", pad=8)

    save_fig(fig, "fig1_pipeline_real_data")


# ==============================================================================
# FIGURE 2: 1 -> 90 -> 458 Haplotype Scaling Sweep (TagAlign vs vg v1.79.0 vs minimap2)
# ==============================================================================
def make_fig2_haplotype_scaling():
    fig = plt.figure(figsize=(14.0, 5.4))
    gs = GridSpec(1, 3, figure=fig, wspace=0.30, width_ratios=[1.25, 1.05, 1.0], top=0.80, bottom=0.17, left=0.06, right=0.98)
    fig.suptitle(
        "TagAlign v2.2 maintains near-constant end-to-end per-sample speed from 1 to 458 haplotypes",
        fontsize=12.5, fontweight="bold", y=0.96, color=C_DARK
    )
    fig.text(
        0.5, 0.895,
        "HG002 (NA24385) 30× PacBio HiFi chr20 (155,600 reads; 32 vCPUs; 3 warm-cache replicates; HG002 excluded from all pangenomes) + WGS prep timing",
        ha="center", fontsize=9.1, color=C_GRAY
    )

    sc = MANIFEST["scaling_sweep_chr20"]
    e2e = sc["derived_end_to_end_per_sample_s"]
    b = sc["builds"]
    a = sc["alignments"]
    vg_wgs = MANIFEST["wgs_index_builds"]["vg179_hprc_v21_eval_per_sample"]

    # --- Panel A: End-to-End Per-Sample Wall Time (1, 90, 458 haplotypes) ---
    axA = fig.add_subplot(gs[0, 0])
    labels = [
        "1 hap\n(GRCh38 linear)\nTagAlign v2.2",
        "1 hap\n(GRCh38 linear)\nminimap2 v2.31",
        "90 haps\n(HPRC v1.1)\nTagAlign v2.2",
        "90 haps\n(HPRC v1.1)\nvg v1.79 sampled",
        "90 haps\n(HPRC v1.1)\nvg v1.79 direct",
        "458 haps\n(HPRC v2.1-eval)\nTagAlign v2.2",
        "458 haps\n(HPRC v2.1-eval)\nvg v1.79 sampled",
        "458 haps\n(HPRC v2.1-eval)\nvg v1.79 direct",
    ]
    align_vals = [
        e2e["tagalign_h1"], e2e["minimap2_h1"],
        e2e["tagalign_h90"], e2e["vg_sampled_h90_align"], e2e["vg_direct_h90"],
        e2e["tagalign_h458"], e2e["vg_sampled_h458_align"], e2e["vg_direct_h458"],
    ]
    prep_vals = [
        0, 0,
        0, e2e["vg_sampled_h90_prep"], 0,
        0, e2e["vg_sampled_h458_prep"], 0,
    ]
    cols_aln = [C_TA, C_MM, C_TA, C_VGS, C_VGD, C_TA, C_VGS, C_VGD]
    y = np.arange(len(labels))
    axA.barh(y, align_vals, height=0.62, color=cols_aln, edgecolor="white")
    axA.barh(y, prep_vals, left=align_vals, height=0.62, color=C_VGS_PREP, edgecolor="white", hatch="//", label="vg per-sample prep (KMC + sampling + re-index)")
    # Horizontal separators between reference scopes
    axA.axhline(1.5, color="#D0D7DE", linestyle="--", lw=0.9)
    axA.axhline(4.5, color="#D0D7DE", linestyle="--", lw=0.9)

    axA.set_yticks(y)
    axA.set_yticklabels(labels, fontsize=7.9)
    axA.invert_yaxis()
    axA.set_xlabel("End-to-end per-sample wall time on chr20 (seconds, 32 vCPUs)")
    axA.set_xlim(0, 1220)
    axA.set_title("A. End-to-end per-sample runtime\n(Explicitly grouped by reference scope)", loc="left", pad=8)
    axA.grid(axis="x", linestyle="--", alpha=0.35)

    annots = [
        f"{align_vals[0]:.1f}s (8.7× faster)",
        f"{align_vals[1]:.1f}s",
        f"{align_vals[2]:.1f}s (0s prep)",
        f"{align_vals[3]+prep_vals[3]:.0f}s ({align_vals[3]:.0f}s aln + {prep_vals[3]:.0f}s prep)",
        f"{align_vals[4]:.0f}s (16.1× slower)",
        f"{align_vals[5]:.1f}s (1.11× vs 90h)",
        f"{align_vals[6]+prep_vals[6]:.0f}s (33.1× slower!)",
        f"{align_vals[7]:.0f}s (24.4× slower)",
    ]
    for yi, av, pv, txt in zip(y, align_vals, prep_vals, annots):
        tot = av + pv
        fw = "bold" if "TagAlign" in labels[yi] or "33.1×" in txt else "normal"
        col = C_TA if "TagAlign" in labels[yi] else C_DARK
        axA.text(tot + 14, yi, txt, va="center", fontsize=7.5, fontweight=fw, color=col)
    axA.legend(loc="upper right", fontsize=7.3, frameon=True, facecolor="white", edgecolor="#D0D7DE")

    # --- Panel B: One-Time Offline Build vs. Per-Sample Prep Time ---
    axB = fig.add_subplot(gs[0, 1])
    cats_b = [
        "chr20\n458h\nTagAlign",
        "chr20\n458h\nvg samp.",
        "chr20\n458h\nvg direct",
        "WGS\n90h\nTagAlign",
        "WGS\n458h\nvg samp.*",
    ]
    offline_min = [
        b["tagalign_h458"]["wall_s"] / 60.0,
        b["vg_sampling_idx_h458"]["wall_s"] / 60.0,
        b["vg_direct_h458"]["wall_s"] / 60.0,
        MANIFEST["wgs_index_builds"]["tagalign_v22_25shards"]["total_wall_min"],
        0.0,  # prebuilt HPRC .gbz/.hapl downloaded
    ]
    persamp_min = [
        0.0,
        e2e["vg_sampled_h458_prep"] / 60.0,
        0.0,
        0.0,
        vg_wgs["total_per_sample_prep_min"],
    ]
    xb = np.arange(len(cats_b))
    w = 0.36
    b_off = axB.bar(xb - w/2, offline_min, w, color=C_TA, label="One-time offline index build")
    b_ps = axB.bar(xb + w/2, persamp_min, w, color=C_VGD, label="Repeated per-sample prep (before read #1)")
    axB.set_xticks(xb)
    axB.set_xticklabels(cats_b, fontsize=7.8)
    axB.set_ylabel("Wall time (minutes, 32 vCPUs)")
    axB.set_ylim(0, 162)
    axB.set_title("B. One-time index build vs.\nrepeated per-sample preparation", loc="left", pad=8)
    axB.grid(axis="y", linestyle="--", alpha=0.35)
    axB.legend(loc="upper left", fontsize=7.4, frameon=True, facecolor="white", edgecolor="#D0D7DE")

    for bi, v in zip(b_off, offline_min):
        if v > 0:
            axB.text(bi.get_x() + bi.get_width()/2, v + 2.5, f"{v:.1f}m", ha="center", va="bottom", fontsize=7.6, fontweight="bold", color=C_TA)
        else:
            axB.text(bi.get_x() + bi.get_width()/2, 2.5, "Prebuilt", ha="center", va="bottom", fontsize=6.9, color=C_GRAY, rotation=90)
    for bi, v in zip(b_ps, persamp_min):
        lbl = "0m" if v == 0 else f"{v:.1f}m"
        col = C_GREEN if v == 0 else C_VGD
        axB.text(bi.get_x() + bi.get_width()/2, v + 2.5, lbl, ha="center", va="bottom", fontsize=7.6, fontweight="bold", color=col)
    axB.annotate(
        "*WGS vg prep:\n146.1 GiB RAM",
        xy=(4 + w/2, 57), xytext=(4.05, 92),
        ha="center", va="bottom", fontsize=7.4, color=C_VGD, fontweight="bold",
        arrowprops=dict(arrowstyle="->", color=C_VGD, lw=1.0),
        bbox=dict(boxstyle="round,pad=0.25", facecolor="#FFF5F0", edgecolor=C_VGD, lw=0.7)
    )

    # --- Panel C: TagAlign Stage Scaling & Peak Alignment RAM (chr20) ---
    axC = fig.add_subplot(gs[0, 2])
    haps_lbl = ["1 hap\n(GRCh38)", "90 haps\n(HPRC v1.1)", "458 haps\n(HPRC v2.1)"]
    x_h = np.arange(3)
    # Median stage CPU from replicates
    def med_stage(key, field):
        vals = sorted(r[field] for r in a[key]["replicates"])
        return vals[len(vals)//2]
    seed_s = [med_stage("tagalign_h1", "seed_cpu_s"), med_stage("tagalign_h90", "seed_cpu_s"), med_stage("tagalign_h458", "seed_cpu_s")]
    chain_s = [med_stage("tagalign_h1", "chain_cpu_s"), med_stage("tagalign_h90", "chain_cpu_s"), med_stage("tagalign_h458", "chain_cpu_s")]
    ext_s = [med_stage("tagalign_h1", "extend_cpu_s"), med_stage("tagalign_h90", "extend_cpu_s"), med_stage("tagalign_h458", "extend_cpu_s")]

    axC.bar(x_h, seed_s, width=0.52, color=C_TA_LT, label="Exact-match anchoring (seed)")
    axC.bar(x_h, chain_s, bottom=seed_s, width=0.52, color=C_GREEN, label="Collinear chaining")
    axC.bar(x_h, ext_s, bottom=np.array(seed_s)+np.array(chain_s), width=0.52, color=C_TA, label="Base-level extension")
    axC.set_xticks(x_h)
    axC.set_xticklabels(haps_lbl, fontsize=8.3)
    axC.set_ylabel("TagAlign total CPU time across 32 threads (s)")
    axC.set_ylim(0, 1020)
    axC.set_title("C. Why TagAlign stays flat:\nanchoring rises only 1.28× across 458× haps", loc="left", pad=8)
    axC.grid(axis="y", linestyle="--", alpha=0.35)
    for i in range(3):
        tot = seed_s[i] + chain_s[i] + ext_s[i]
        axC.text(i, tot + 18, f"{tot:.0f}s CPU\n(anchor {seed_s[i]:.0f}s)", ha="center", va="bottom", fontsize=7.6, fontweight="bold", color=C_DARK)
    axC.legend(loc="upper left", fontsize=7.4, frameon=True, facecolor="white", edgecolor="#D0D7DE")
    axC.text(
        0.5, -0.25,
        "Peak chr20 alignment RAM at 458 haps: TagAlign 8.3 GiB vs. vg sampled 30.5 GiB (3.7×) vs. vg direct 54.9 GiB (6.6×)",
        transform=axC.transAxes, ha="center", va="top", fontsize=7.5, fontweight="bold", color=C_DARK
    )

    save_fig(fig, "fig2_haplotype_scaling_1_90_458")


# ==============================================================================
# FIGURE 3: Full 30x WGS Speed & Cloud Cost vs. Accuracy + Clinical Dark-Gene SVs
# ==============================================================================
def make_fig3_wgs_speed_cost_sv():
    fig = plt.figure(figsize=(14.6, 5.7))
    gs = GridSpec(1, 3, figure=fig, wspace=0.40, width_ratios=[1.25, 0.95, 1.18], top=0.79, bottom=0.17, left=0.06, right=0.98)
    fig.suptitle(
        "TagAlign v2.2 cuts 30× WGS alignment compute & cost >3× while improving clinical dark-gene SV accuracy",
        fontsize=12.5, fontweight="bold", y=0.96, color=C_DARK
    )
    fig.text(
        0.5, 0.895,
        "HG002 (NA24385) 30× PacBio HiFi WGS (7,006,815 reads; 99.43 Gbp) on GCP n2-highmem-32 (USD 2.08/hr): 90-hap HPRC v1.1 TagAlign v2.2 vs. 1-hap GRCh38 minimap2 v2.31",
        ha="center", fontsize=8.8, color=C_GRAY
    )

    ta = MANIFEST["wgs_workflows"]["tagalign_v22"]
    mm = MANIFEST["wgs_workflows"]["minimap2_v231"]
    sm = MANIFEST["small_variants"]
    sv = MANIFEST["sv_benchmarks"]

    # --- Panel A: Speed & Cost vs. Accuracy across 5 variant classes ---
    axA = fig.add_subplot(gs[0, 0])
    ta_cpu = ta["aligner_process"]["total_cpu_hrs"]
    mm_cpu = mm["aligner_process"]["total_cpu_hrs"]
    classes = [
        ("Easy SNPs\n(unique)", sm["SNP"]["Easy_NotInDifficult"]["tagalign_v22"]["f1"], sm["SNP"]["Easy_NotInDifficult"]["minimap2_v231"]["f1"], "o", C_TA),
        ("Easy INDELs\n(unique)", sm["INDEL"]["Easy_NotInDifficult"]["tagalign_v22"]["f1"], sm["INDEL"]["Easy_NotInDifficult"]["minimap2_v231"]["f1"], "s", C_TA_LT),
        ("Tandem-repeat\nINDELs", sm["INDEL"]["AllTandemRepeats"]["tagalign_v22"]["f1"], sm["INDEL"]["AllTandemRepeats"]["minimap2_v231"]["f1"], "^", C_VGS),
        ("CMRG dark-gene\nSVs (n=216)", sv["cmrg_v1_00"]["tagalign_v22"]["f1_pct"], sv["cmrg_v1_00"]["minimap2_v231"]["f1_pct"], "D", C_GREEN),
        ("GIAB v5.0q\nWGS SVs (n=28k)", sv["giab_v5_0q_wgs"]["tagalign_v22"]["f1_pct"], sv["giab_v5_0q_wgs"]["minimap2_v231"]["f1_pct"], "v", C_GRAY),
    ]
    axA.axvspan(8, 22, color="#EAF6FF", alpha=0.55, zorder=0)
    axA.axvspan(43, 57, color="#FFF8E7", alpha=0.55, zorder=0)
    for lbl, y_ta, y_mm, mk, col in classes:
        axA.plot([mm_cpu, ta_cpu], [y_mm, y_ta], color=col, linestyle="-", linewidth=1.8, alpha=0.85, zorder=2)
        axA.scatter([ta_cpu], [y_ta], marker=mk, s=75, color=col, edgecolor=C_DARK, linewidth=0.9, zorder=4)
        axA.scatter([mm_cpu], [y_mm], marker=mk, s=65, facecolor="white", edgecolor=col, linewidth=1.6, zorder=4)
        delta = y_ta - y_mm
        if "Easy SNPs" in lbl:
            axA.text(ta_cpu - 1.2, 100.75, f"Easy SNPs: {y_ta:.2f}% ({delta:+.3f} pp · parity)", ha="left", va="bottom", fontsize=7.5, fontweight="bold", color=col)
        elif "Easy INDELs" in lbl:
            axA.text(ta_cpu + 3.0, 99.10, f"Easy INDELs: {y_ta:.2f}% ({delta:+.3f} pp · parity)", ha="left", va="center", fontsize=7.4, color="#005F99", fontweight="bold")
        elif "Tandem" in lbl:
            axA.text(ta_cpu + 3.0, 97.45, f"Tandem-repeat INDELs: {y_ta:.2f}% ({delta:+.2f} pp)", ha="left", va="center", fontsize=7.4, color="#8E3B6B", fontweight="bold")
        elif "CMRG" in lbl:
            axA.annotate(
                f"CMRG Dark-Gene SVs\n{y_ta:.2f}% vs. {y_mm:.2f}% ({delta:+.2f} pp)",
                xy=(ta_cpu, y_ta), xytext=(ta_cpu + 7.5, 90.8),
                arrowprops=dict(arrowstyle="->", color=C_GREEN, lw=1.3),
                fontsize=7.9, fontweight="bold", color="#00664B",
                bbox=dict(boxstyle="round,pad=0.25", facecolor="#E6F7F2", edgecolor=C_GREEN, lw=0.9)
            )
        else:
            axA.text(ta_cpu + 3.0, 86.25, f"WGS SVs (v5.0q): {y_ta:.2f}% ({delta:+.2f} pp)", ha="left", va="center", fontsize=7.5, color=C_GRAY, fontweight="bold")

    axA.set_xlim(8, 57)
    axA.set_ylim(80.5, 102.8)
    axA.set_xticks([15.08, 50.31])
    axA.set_xticklabels([
        "TagAlign v2.2 (90 haps)\n15.08 CPU-hr\n~USD 1.41–2.01 / genome",
        "minimap2 v2.31 (1 hap)\n50.31 CPU-hr\n~USD 4.46 / genome"
    ], fontsize=7.9, fontweight="bold")
    axA.set_ylabel("Variant Calling F1 Accuracy (%)")
    axA.set_title("A. Speed & cloud cost vs. accuracy\n(Filled = TagAlign v2.2 · Open = minimap2)", loc="left", pad=8)
    axA.grid(axis="y", linestyle="--", alpha=0.35)
    axA.annotate(
        "", xy=(17, 81.9), xytext=(48, 81.9),
        arrowprops=dict(arrowstyle="->", color=C_TA, lw=1.8)
    )
    axA.text(32.5, 82.25, "3.34× less CPU (55%–68% lower cost)", ha="center", va="bottom", fontsize=7.8, fontweight="bold", color=C_TA)

    # --- Panel B: CMRG v1.00 Clinical Dark-Gene SVs (n=216) ---
    axB = fig.add_subplot(gs[0, 1])
    cm_ta = sv["cmrg_v1_00"]["tagalign_v22"]
    cm_mm = sv["cmrg_v1_00"]["minimap2_v231"]
    m_lbls = ["F1 Score", "Precision", "Recall"]
    ta_v = [cm_ta["f1_pct"], cm_ta["precision_pct"], cm_ta["recall_pct"]]
    mm_v = [cm_mm["f1_pct"], cm_mm["precision_pct"], cm_mm["recall_pct"]]
    xb = np.arange(3)
    w = 0.35
    b1 = axB.bar(xb - w/2, ta_v, w, color=C_TA, label="TagAlign v2.2 (90 haps)")
    b2 = axB.bar(xb + w/2, mm_v, w, color=C_MM, label="minimap2 v2.31 (1 hap)")
    axB.set_xticks(xb)
    axB.set_xticklabels(m_lbls, fontweight="bold")
    axB.set_ylim(84, 104.2)
    axB.set_ylabel("NIST CMRG v1.00 SV Score (%)")
    axB.set_title("B. Clinical dark-gene SVs (n = 216)\n(Sniffles2 v2.8.1 + Truvari v5.5.0)", loc="left", pad=8)
    axB.grid(axis="y", linestyle="--", alpha=0.35)
    for bars_g in (b1, b2):
        for b in bars_g:
            v = b.get_height()
            axB.text(b.get_x() + b.get_width()/2, v + 0.35, f"{v:.2f}%", ha="center", va="bottom", fontsize=7.6, fontweight="bold", color=C_DARK)
    axB.legend(loc="lower left", fontsize=7.7, frameon=True, facecolor="white", edgecolor="#D0D7DE")
    axB.text(
        0.5, 0.96,
        f"TagAlign: 198 TP · 5 FP · 18 FN\nminimap2: 194 TP · 12 FP · 22 FN\n→ +2.57 pp F1 & >2× fewer FPs",
        transform=axB.transAxes, ha="center", va="top", fontsize=7.7, fontweight="bold", color="#00664B",
        bbox=dict(boxstyle="round,pad=0.3", facecolor="#E6F7F2", edgecolor=C_GREEN, lw=0.8)
    )

    # --- Panel C: Uniquely Rescued Clinical Dark-Gene SVs (Balanced) ---
    axC = fig.add_subplot(gs[0, 2])
    sv_items = [
        ("ABR (chr17, +2,104 bp)", 2104, C_TA, "TagAlign-only"),
        ("SLC6A3 (chr5, +1,331 bp)", 1331, C_TA, "TagAlign-only"),
        ("EEF1A2 (chr20, +1,321 bp)", 1321, C_TA, "TagAlign-only"),
        ("GTF2IRD2 (chr7, +1,205 bp)", 1205, C_TA, "TagAlign-only"),
        ("ABR (chr17, +61 bp)", 61, C_TA, "TagAlign-only"),
        ("HNF1A (chr12, +126 bp)", 126, C_MM, "minimap2-only"),
    ]
    yc = np.arange(len(sv_items))
    lens = [x[1] for x in sv_items]
    cols_c = [x[2] for x in sv_items]
    bars_c = axC.barh(yc, lens, height=0.56, color=cols_c, edgecolor="white")
    axC.set_yticks(yc)
    axC.set_yticklabels([x[0] for x in sv_items], fontsize=8.0)
    axC.invert_yaxis()
    axC.axhline(4.5, color="#D0D7DE", linestyle="--", lw=0.9)
    axC.set_xlabel("Inserted sequence length (bp)")
    axC.set_xlim(0, 3150)
    axC.set_title("C. Uniquely resolved CMRG dark-gene SVs\n(5 TagAlign-only vs. 1 minimap2-only; DELs tied)", loc="left", pad=8)
    axC.grid(axis="x", linestyle="--", alpha=0.35)
    for b, item in zip(bars_c, sv_items):
        axC.text(b.get_width() + 50, b.get_y() + b.get_height()/2, f"+{item[1]:,} bp ({item[3]})",
                 va="center", fontsize=7.5, fontweight="bold", color=C_TA if item[2] == C_TA else "#9A6700")
    axC.text(
        0.99, 0.24,
        "Compound-het LMF1 (+2,285 / +2,289 bp):\n1 allele called per aligner;\nCMRG deletions 100% tied.",
        transform=axC.transAxes, ha="right", va="center", fontsize=7.2, color=C_GRAY,
        bbox=dict(boxstyle="round,pad=0.28", facecolor=C_BG, edgecolor="#D0D7DE")
    )

    save_fig(fig, "fig3_wgs_speed_cost_sv")


# ==============================================================================
# FIGURE 4: Stratified Small Variants, INS vs. DEL Length Bins, & Real IGV Bubble
# ==============================================================================
def make_fig4_small_variants_and_bubble():
    fig = plt.figure(figsize=(14.0, 10.2))
    gs = GridSpec(2, 2, figure=fig, height_ratios=[0.95, 1.28], hspace=0.44, wspace=0.28, top=0.845, bottom=0.06, left=0.07, right=0.97)
    fig.suptitle(
        "TagAlign v2.2 matches linear alignment on unique & tandem-repeat INDELs (INS & DEL) and resolves real insertion bubbles",
        fontsize=12.2, fontweight="bold", y=0.972, color=C_DARK
    )
    fig.text(
        0.5, 0.928,
        "HG002 (NA24385) 30× PacBio HiFi: GIAB v4.2.1 + v3.5 DeepVariant 1.8.0 (Panels A–B) and real chr20:25,544,091 read pileup (Panel C)",
        ha="center", fontsize=9.1, color=C_GRAY
    )

    sm = MANIFEST["small_variants"]
    bins = MANIFEST["indel_size_bins"]

    # --- Panel A: GIAB v4.2.1 Stratified SNP & INDEL F1 ---
    axA = fig.add_subplot(gs[0, 0])
    strata = [
        ("Easy\n(unique)", "Easy_NotInDifficult"),
        ("All\nbenchmark", "*"),
        ("Tandem\nrepeats", "AllTandemRepeats"),
        ("Homo-\npolymers", "Homopolymers_ge7bp"),
        ("All\ndifficult", "AllDifficult"),
    ]
    xa = np.arange(len(strata))
    w = 0.20
    snp_ta = [sm["SNP"][k]["tagalign_v22"]["f1"] for _, k in strata]
    snp_mm = [sm["SNP"][k]["minimap2_v231"]["f1"] for _, k in strata]
    ind_ta = [sm["INDEL"][k]["tagalign_v22"]["f1"] for _, k in strata]
    ind_mm = [sm["INDEL"][k]["minimap2_v231"]["f1"] for _, k in strata]

    axA.bar(xa - 1.5*w, snp_ta, w, color=C_TA, label="TagAlign v2.2 SNP")
    axA.bar(xa - 0.5*w, snp_mm, w, color=C_TA_LT, edgecolor=C_TA, hatch="///", label="minimap2 v2.31 SNP")
    axA.bar(xa + 0.5*w, ind_ta, w, color=C_GREEN, label="TagAlign v2.2 INDEL")
    axA.bar(xa + 1.5*w, ind_mm, w, color="#A8E6CF", edgecolor=C_GREEN, hatch="///", label="minimap2 v2.31 INDEL")
    axA.set_xticks(xa)
    axA.set_xticklabels([s[0] for s in strata], fontsize=8.4)
    axA.set_ylim(97.5, 100.60)
    axA.set_ylabel("GIAB v4.2.1 F1 Accuracy (%)")
    axA.set_title("A. Stratified WGS small-variant accuracy\n(Parity in unique regions & tandem repeats; SegDups in Fig. S3)", loc="left", pad=8)
    axA.grid(axis="y", linestyle="--", alpha=0.35)
    axA.legend(ncol=2, loc="lower left", fontsize=7.6, frameon=True, facecolor="white", edgecolor="#D0D7DE")
    axA.text(0, 100.06, "99.99% SNP\n99.92% INDEL", ha="center", va="bottom", fontsize=7.2, fontweight="bold", color=C_TA)
    axA.text(2, 99.98, "TR INDEL:\n−0.07 pp", ha="center", va="bottom", fontsize=7.2, fontweight="bold", color="#00664B")

    # --- Panel B: INS vs DEL by Length Bin (Easy & Tandem Repeats) ---
    axB = fig.add_subplot(gs[0, 1])
    b_keys = ["I1_5", "I6_15", "I16_PLUS", "D1_5", "D6_15", "D16_PLUS"]
    b_lbls = ["INS\n1–5 bp", "INS\n6–15 bp", "INS\n16+ bp", "DEL\n1–5 bp", "DEL\n6–15 bp", "DEL\n16+ bp"]
    xb = np.arange(len(b_keys))
    d_easy = [bins["Easy_NotInDifficult"][k]["tagalign_v22"]["f1"] - bins["Easy_NotInDifficult"][k]["minimap2_v231"]["f1"] for k in b_keys]
    d_tr = [bins["AllTandemRepeats"][k]["tagalign_v22"]["f1"] - bins["AllTandemRepeats"][k]["minimap2_v231"]["f1"] for k in b_keys]
    w2 = 0.34
    be = axB.bar(xb - w2/2, d_easy, w2, color=C_TA, label="Easy / unique regions (99.7%–99.95% F1)")
    bt = axB.bar(xb + w2/2, d_tr, w2, color=C_GREEN, label="All tandem repeats (99.2%–99.5% F1)")
    axB.axhline(0, color=C_DARK, linewidth=1.0)
    axB.axvline(2.5, color="#D0D7DE", linestyle="--", linewidth=1.0)
    axB.set_xticks(xb)
    axB.set_xticklabels(b_lbls, fontsize=8.3, fontweight="bold")
    axB.set_ylim(-0.24, 0.08)
    axB.set_ylabel("ΔF1: TagAlign v2.2 − minimap2 (pp)")
    axB.set_title("B. Balanced insertion vs. deletion accuracy by size bin\n(Near-exact parity across all 6 INS and DEL bins)", loc="left", pad=8)
    axB.grid(axis="y", linestyle="--", alpha=0.35)
    axB.legend(loc="lower left", fontsize=7.6, frameon=True, facecolor="white", edgecolor="#D0D7DE")
    for bars_g, vals in ((be, d_easy), (bt, d_tr)):
        for b, v in zip(bars_g, vals):
            yt = v + 0.006 if v >= 0 else v - 0.008
            va = "bottom" if v >= 0 else "top"
            axB.text(b.get_x() + b.get_width()/2, yt, f"{v:+.2f}", ha="center", va=va, fontsize=7.1, fontweight="bold", color=C_DARK)

    # --- Panel C (spanning full bottom row): Real IGV Read Pileup & Coverage Depth ---
    gs_bot = gs[1, :].subgridspec(2, 2, height_ratios=[0.32, 1.0], hspace=0.06, wspace=0.18)
    w_start = IGV_TRACKS["window_start"]
    w_end = IGV_TRACKS["window_end"]
    bp_pos = IGV_TRACKS["breakpoint_pos"]

    def draw_igv_panel(ax_cov, ax_reads, track_key, title_txt, col_main):
        reads = IGV_TRACKS["tracks"][track_key]
        xs_bp = np.linspace(w_start, w_end, 200)
        cov = np.zeros_like(xs_bp)
        for r in reads:
            mask = (xs_bp >= r["ref_start"]) & (xs_bp <= r["ref_end"])
            cov[mask] += 1
        ax_cov.fill_between(xs_bp / 1e6, 0, cov, color=col_main, alpha=0.30)
        ax_cov.plot(xs_bp / 1e6, cov, color=col_main, linewidth=1.2)
        ax_cov.axvline(bp_pos / 1e6, color=C_RED, linestyle="--", linewidth=0.9, alpha=0.8)
        ax_cov.set_xlim(w_start / 1e6, w_end / 1e6)
        ax_cov.set_ylim(0, max(35, cov.max() + 4))
        ax_cov.set_ylabel("Depth", fontsize=8.3)
        ax_cov.set_xticks([])
        ax_cov.set_title(title_txt, loc="left", fontsize=9.3, fontweight="bold", pad=6)
        ax_cov.grid(axis="y", linestyle="--", alpha=0.3)

        def sort_key(r):
            has_ins = any(i[1] >= 1000 for i in r["insertions"])
            has_clip = (r["lclip"] >= 1000 or r["rclip"] >= 1000)
            return (0 if has_ins else (1 if (not has_clip and not r["is_supp"]) else (2 if not r["is_supp"] else 3)), r["ref_start"])
        s_reads = sorted(reads, key=sort_key)

        for idx, r in enumerate(s_reads):
            rs = max(w_start, r["ref_start"]) / 1e6
            re_ = min(w_end, r["ref_end"]) / 1e6
            has_big_ins = any(i[1] >= 1000 for i in r["insertions"])
            has_big_clip = (r["lclip"] >= 1000 or r["rclip"] >= 1000)
            if r["is_supp"]:
                bar_col = "#B5651D"
            elif has_big_ins:
                bar_col = C_GREEN
            elif has_big_clip:
                bar_col = "#D98A82"
            else:
                bar_col = "#A9C4D9" if track_key == "tagalign" else "#F2CFA0"
            ax_reads.plot([rs, re_], [idx, idx], color=bar_col, linewidth=3.0, solid_capstyle="butt")
            for ipos, ilen in r["insertions"]:
                if ilen >= 500 and w_start <= ipos <= w_end:
                    ax_reads.scatter([ipos / 1e6], [idx], marker="v", s=24, color="#00664B", zorder=5)
            if r["lclip"] >= 1000 and w_start <= r["ref_start"] <= w_end:
                ax_reads.scatter([r["ref_start"] / 1e6], [idx], marker="|", s=45, color=C_RED, linewidths=1.8, zorder=5)
            if r["rclip"] >= 1000 and w_start <= r["ref_end"] <= w_end:
                ax_reads.scatter([r["ref_end"] / 1e6], [idx], marker="|", s=45, color=C_RED, linewidths=1.8, zorder=5)

        ax_reads.axvline(bp_pos / 1e6, color=C_RED, linestyle="--", linewidth=0.9, alpha=0.8)
        ax_reads.set_xlim(w_start / 1e6, w_end / 1e6)
        ax_reads.set_ylim(-1.2, len(s_reads) + 0.5)
        ax_reads.invert_yaxis()
        ax_reads.set_xlabel("GRCh38 chr20 coordinate (Mb) — dashed line: +8.3 kb insertion bubble at 25,544,091 bp", fontsize=8.4)
        ax_reads.set_ylabel("Matched HG002 reads", fontsize=8.3)

    ax_cov_ta = fig.add_subplot(gs_bot[0, 0])
    ax_rd_ta = fig.add_subplot(gs_bot[1, 0])
    draw_igv_panel(
        ax_cov_ta, ax_rd_ta, "tagalign",
        "C1. TagAlign v2.2 (90-hap HPRC v1.1)\n6 clean spanning ≥1 kb INS reads · 11 clipped · 0 split",
        C_TA
    )
    ax_rd_ta.text(
        0.02, 0.05,
        "17/34 reads follow HG00741#2 (+8.3 kb walk)\nClean single CIGAR INS (+8,329 bp, 0 bp clip)",
        transform=ax_rd_ta.transAxes, fontsize=7.6, fontweight="bold", color="#00664B",
        bbox=dict(boxstyle="round,pad=0.25", facecolor="#E6F7F2", edgecolor=C_GREEN, lw=0.8)
    )

    ax_cov_mm = fig.add_subplot(gs_bot[0, 1])
    ax_rd_mm = fig.add_subplot(gs_bot[1, 1])
    draw_igv_panel(
        ax_cov_mm, ax_rd_mm, "minimap2",
        "C2. minimap2 v2.31 (1-hap GRCh38)\n2 spanning INS reads · 19 clipped ≥1 kb · 4 split",
        C_MM
    )
    legend_handles = [
        mpatches.Patch(color=C_GREEN, label="Spanning ≥1 kb INS (▼)"),
        mpatches.Patch(color="#D98A82", label="Clipped ≥1 kb (|)"),
        mpatches.Patch(color="#B5651D", label="Split supplementary"),
    ]
    ax_rd_mm.legend(handles=legend_handles, loc="lower left", fontsize=7.4, frameon=True, facecolor="white", edgecolor="#D0D7DE")

    save_fig(fig, "fig4_small_variants_and_bubble")


# ==============================================================================
# SUPPLEMENTAL FIGURE S1: 25-Shard WGS Index Build Time, RAM, and Disk Size
# ==============================================================================
def make_figS1_wgs_25shards():
    shards = MANIFEST["wgs_index_builds"]["tagalign_v22_25shards"]["shards"]
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.5, 4.8))
    fig.subplots_adjust(wspace=0.26, top=0.82, bottom=0.18, left=0.06, right=0.98)
    fig.suptitle(
        "Supplemental Figure S1: All 25 HPRC v1.1 WGS shards build in 120.7 min wall time with ≤20.7 GiB peak per-shard RAM",
        fontsize=11.5, fontweight="bold", y=0.96, color=C_DARK
    )
    fig.text(
        0.5, 0.895,
        "Measured on GCP n2-highmem-32 (6 shards built concurrently; 7.45 total CPU-hours; ~$4.18 one-time offline build; 85.46 GiB total shards + 2.00 GiB router)",
        ha="center", fontsize=8.8, color=C_GRAY
    )
    names = [s["chrom"].replace("chrUn_decoys", "decoys") for s in shards]
    x = np.arange(len(names))
    sizes = [s["size_gib"] for s in shards]
    build_m = [s["build_wall_sec"] / 60.0 for s in shards]
    rss = [s["build_peak_rss_gib"] for s in shards]

    ax1.bar(x, sizes, color=C_TA, width=0.72)
    ax1.set_xticks(x)
    ax1.set_xticklabels(names, rotation=60, ha="right", fontsize=7.6)
    ax1.set_ylabel("Binary index size (GiB)")
    ax1.set_title("A. Per-chromosome binary index size (total 85.46 GiB)", loc="left")
    ax1.grid(axis="y", linestyle="--", alpha=0.35)

    ax2.bar(x, build_m, color=C_TA_LT, width=0.72, label="Build wall time (min)")
    ax2_r = ax2.twinx()
    ax2_r.plot(x, rss, color=C_VGD, marker="o", markersize=4.5, linewidth=1.6, label="Peak build RAM (GiB)")
    ax2_r.spines["top"].set_visible(False)
    ax2.set_xticks(x)
    ax2.set_xticklabels(names, rotation=60, ha="right", fontsize=7.6)
    ax2.set_ylabel("Single-shard build time (min)", color=C_TA)
    ax2_r.set_ylabel("Peak build RAM (GiB)", color=C_VGD)
    ax2.set_title("B. Single-shard build time & peak RAM (max 20.66 GiB on chr1)", loc="left")
    ax2.grid(axis="y", linestyle="--", alpha=0.35)
    h1, l1 = ax2.get_legend_handles_labels()
    h2, l2 = ax2_r.get_legend_handles_labels()
    ax2.legend(h1 + h2, l1 + l2, loc="upper right", fontsize=8.0, frameon=True, facecolor="white")

    save_fig(fig, "figS1_wgs_25shards")


# ==============================================================================
# SUPPLEMENTAL FIGURE S2: All-Benchmark INS/DEL Size Bins & Locus-Level Concordance
# ==============================================================================
def make_figS2_indel_all_bins_and_venn():
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.5, 4.9))
    fig.subplots_adjust(wspace=0.28, top=0.81, bottom=0.16, left=0.07, right=0.98)
    fig.suptitle(
        "Supplemental Figure S2: Genome-wide INDEL size bins (all regions) and locus-level variant concordance",
        fontsize=11.5, fontweight="bold", y=0.96, color=C_DARK
    )
    fig.text(
        0.5, 0.895,
        "HG002 (NA24385) 30× PacBio HiFi WGS (DeepVariant 1.8.0 + hap.py v0.3.12): TagAlign v2.2 (90-hap) vs. minimap2 v2.31 (1-hap GRCh38)",
        ha="center", fontsize=8.8, color=C_GRAY
    )

    bins = MANIFEST["indel_size_bins"]
    b_keys = ["I1_5", "I6_15", "I16_PLUS", "D1_5", "D6_15", "D16_PLUS"]
    b_lbls = ["INS 1–5", "INS 6–15", "INS 16+", "DEL 1–5", "DEL 6–15", "DEL 16+"]
    x = np.arange(len(b_keys))
    w = 0.34
    ta_all = [bins["*"][k]["tagalign_v22"]["f1"] for k in b_keys]
    mm_all = [bins["*"][k]["minimap2_v231"]["f1"] for k in b_keys]
    b1 = ax1.bar(x - w/2, ta_all, w, color=C_TA, label="TagAlign v2.2 (all benchmark *)")
    b2 = ax1.bar(x + w/2, mm_all, w, color=C_MM, label="minimap2 v2.31 (all benchmark *)")
    ax1.set_xticks(x)
    ax1.set_xticklabels(b_lbls, fontweight="bold")
    ax1.set_ylim(98.4, 99.85)
    ax1.set_ylabel("GIAB v4.2.1 INDEL F1 (%)")
    ax1.set_title("A. All-benchmark (*) INDEL F1 across all 6 INS & DEL bins", loc="left")
    ax1.grid(axis="y", linestyle="--", alpha=0.35)
    ax1.legend(loc="lower right", fontsize=8.0, frameon=True, facecolor="white")
    for bg in (b1, b2):
        for bar in bg:
            v = bar.get_height()
            ax1.text(bar.get_x() + bar.get_width()/2, v + 0.025, f"{v:.2f}", ha="center", va="bottom", fontsize=7.2, fontweight="bold")

    # Panel B: Locus-level discordant TP & eliminated FP counts
    res = MANIFEST["rescued_variants_and_genes"]
    sv_venn = res["small_variants_venn"]
    fp_elim = res["false_positives_eliminated_by_tagalign"]
    cats = [
        "TagAlign-only\ntrue SNPs",
        "minimap2-only\ntrue SNPs",
        "minimap2 SNP FPs\neliminated by TA",
        "TagAlign-only\ntrue INDELs",
        "minimap2-only\ntrue INDELs",
        "minimap2 INDEL FPs\neliminated by TA",
    ]
    vals = [
        sv_venn["SNP"]["tagalign_only_tp"],
        sv_venn["SNP"]["minimap2_only_tp"],
        fp_elim["SNP"],
        sv_venn["INDEL"]["tagalign_only_tp"],
        sv_venn["INDEL"]["minimap2_only_tp"],
        fp_elim["INDEL"],
    ]
    cols = [C_TA, C_MM, C_GREEN, C_TA, C_MM, C_GREEN]
    y = np.arange(len(cats))
    bars = ax2.barh(y, vals, height=0.58, color=cols)
    ax2.set_yticks(y)
    ax2.set_yticklabels(cats, fontsize=8.3)
    ax2.invert_yaxis()
    ax2.axhline(2.5, color="#D0D7DE", linestyle="--", lw=0.9)
    ax2.set_xlabel("Discordant variant count (shared TPs: 3.36M SNPs, 520k INDELs)")
    ax2.set_xlim(0, 4100)
    ax2.set_title("B. Balanced locus-level discordant TPs & eliminated FPs", loc="left")
    ax2.grid(axis="x", linestyle="--", alpha=0.35)
    for b, v in zip(bars, vals):
        ax2.text(v + 60, b.get_y() + b.get_height()/2, f"{v:,}", va="center", fontsize=8.4, fontweight="bold", color=C_DARK)
    ax2.text(0.98, 0.05, "Includes 8 unique TagAlign coding SNPs\n(PDPK1, SPAG11A, FCGBP, DEFB4A, RGPD5,\nFAM86B1, NBPF4) & 4 CMRG INDELs",
             transform=ax2.transAxes, ha="right", va="bottom", fontsize=7.4, color=C_DARK,
             bbox=dict(boxstyle="round,pad=0.25", facecolor=C_BG, edgecolor="#D0D7DE"))

    save_fig(fig, "figS2_indel_all_bins_and_venn")


# ==============================================================================
# SUPPLEMENTAL FIGURE S3: SegDup SNP Error Anatomy (Recall vs Precision)
# ==============================================================================
def make_figS3_segdup_anatomy():
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.2, 4.8))
    fig.subplots_adjust(wspace=0.28, top=0.81, bottom=0.16, left=0.07, right=0.98)
    fig.suptitle(
        "Supplemental Figure S3: TagAlign v2.2's SNP F1 gap is isolated to false positives inside segmental duplications",
        fontsize=11.5, fontweight="bold", y=0.96, color=C_DARK
    )
    fig.text(
        0.5, 0.895,
        "HG002 (NA24385) 30× PacBio HiFi WGS (GIAB v4.2.1 + v3.5): 96.2% of all TagAlign SNP FPs (17,559 / 18,258) occur inside GRCh38 SegDups",
        ha="center", fontsize=8.8, color=C_GRAY
    )

    sm = MANIFEST["small_variants"]["SNP"]
    strata = [
        ("Easy (unique)", "Easy_NotInDifficult"),
        ("Homopolymers", "Homopolymers_ge7bp"),
        ("Tandem repeats", "AllTandemRepeats"),
        ("All difficult", "AllDifficult"),
        ("LowMap+SegDup", "LowMapAndSegDups"),
        ("SegDups", "SegDups"),
    ]
    x = np.arange(len(strata))
    w = 0.25
    ta_rec = [sm[k]["tagalign_v22"]["recall"] for _, k in strata]
    ta_prec = [sm[k]["tagalign_v22"]["precision"] for _, k in strata]
    mm_f1 = [sm[k]["minimap2_v231"]["f1"] for _, k in strata]

    ax1.bar(x - w, ta_rec, w, color=C_TA_LT, label="TagAlign v2.2 Recall")
    ax1.bar(x, ta_prec, w, color=C_RED, label="TagAlign v2.2 Precision")
    ax1.bar(x + w, mm_f1, w, color=C_MM, label="minimap2 v2.31 F1")
    ax1.set_xticks(x)
    ax1.set_xticklabels([s[0] for s in strata], rotation=18, ha="right", fontsize=8.3)
    ax1.set_ylim(82, 101.5)
    ax1.set_ylabel("SNP Accuracy (%)")
    ax1.set_title("A. Recall stays high (97.0%) in SegDups; precision (87.0%) drives F1 gap", loc="left")
    ax1.grid(axis="y", linestyle="--", alpha=0.35)
    ax1.legend(loc="lower left", fontsize=8.0, frameon=True, facecolor="white")

    # Panel B: Where the 18,258 TagAlign SNP FPs live
    tot_fp = sm["*"]["tagalign_v22"]["fp"]
    sd_fp = sm["SegDups"]["tagalign_v22"]["fp"]
    easy_fp = sm["Easy_NotInDifficult"]["tagalign_v22"]["fp"]
    other_diff_fp = tot_fp - sd_fp - easy_fp
    cats_b = ["Inside GRCh38\nSegDups", "Other difficult\n(non-SegDup)", "Easy / unique\nregions"]
    vals_b = [sd_fp, other_diff_fp, easy_fp]
    cols_b = [C_RED, C_MM, C_GREEN]
    yb = np.arange(len(cats_b))
    bars = ax2.barh(yb, vals_b, height=0.52, color=cols_b)
    ax2.set_yticks(yb)
    ax2.set_yticklabels(cats_b, fontsize=8.6, fontweight="bold")
    ax2.invert_yaxis()
    ax2.set_xlim(0, 22500)
    ax2.set_xlabel("TagAlign v2.2 SNP false-positive calls (total = 18,258)")
    ax2.set_title("B. Genomic concentration of TagAlign v2.2 SNP false positives", loc="left")
    ax2.grid(axis="x", linestyle="--", alpha=0.35)
    for b, v in zip(bars, vals_b):
        ax2.text(v + 300, b.get_y() + b.get_height()/2, f"{v:,} ({v/tot_fp*100:.1f}%)", va="center", fontsize=8.5, fontweight="bold", color=C_DARK)

    save_fig(fig, "figS3_segdup_anatomy")


# ==============================================================================
# SUPPLEMENTAL FIGURE S4: Pilot chr20 Generalization Probes & 1-hap vs 90-hap Control
# ==============================================================================
def make_figS4_pilot_generalization():
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.2, 5.0))
    fig.subplots_adjust(wspace=0.28, top=0.76, bottom=0.16, left=0.07, right=0.98)
    fig.suptitle(
        "Supplemental Figure S4: Pilot chr20 cross-platform probes (ONT R10.4.1, HG005, MHC) and 1-hap vs. 90-hap control",
        fontsize=11.3, fontweight="bold", y=0.96, color=C_DARK
    )
    fig.text(
        0.5, 0.895,
        "Preliminary regional probes motivating Wave 2 full-WGS ONT & HG005 validation (explicitly scoped as regional chr20 / MHC tests, not WGS)",
        ha="center", fontsize=8.7, color=C_GRAY
    )

    gp = MANIFEST["supplemental_pilot_probes"]
    ont = gp["hg002_ont_r104_chr20_window"]
    mhc = gp["mhc_loo_simulated"]

    # Panel A: Pilot ONT chr20 window + MHC LOO simulated HiFi
    cats = [
        "ONT chr20\nSNP F1\n(n=2,408)",
        "ONT chr20\nINDEL F1\n(n=319)",
        "MHC LOO sim.\nAcc ≤50 bp\n(n=6,669)",
        "MHC LOO sim.\nMAPQ60 precision\n(100−FP%)",
    ]
    ta_v = [
        ont["tagalign"]["SNP"]["*"]["f1"],
        ont["tagalign"]["INDEL"]["*"]["f1"],
        mhc["tagalign"]["acc_50bp_pct"],
        100.0 - mhc["tagalign"]["mapq60_fp_pct"],
    ]
    mm_v = [
        ont["minimap2"]["SNP"]["*"]["f1"],
        ont["minimap2"]["INDEL"]["*"]["f1"],
        mhc["minimap2_linear"]["acc_50bp_pct"],
        100.0 - mhc["minimap2_linear"]["mapq60_fp_pct"],
    ]
    x = np.arange(len(cats))
    w = 0.34
    b1 = ax1.bar(x - w/2, ta_v, w, color=C_TA, label="TagAlign (pangenome)")
    b2 = ax1.bar(x + w/2, mm_v, w, color=C_MM, label="minimap2 (linear GRCh38)")
    ax1.set_xticks(x)
    ax1.set_xticklabels(cats, fontsize=8.1)
    ax1.set_ylim(75, 103.5)
    ax1.set_ylabel("Accuracy / F1 (%)")
    ax1.set_title("A. Pilot regional ONT R10.4.1 & held-out MHC accuracy", loc="left")
    ax1.grid(axis="y", linestyle="--", alpha=0.35)
    ax1.legend(loc="lower left", fontsize=8.0, frameon=True, facecolor="white")
    for bg in (b1, b2):
        for b in bg:
            v = b.get_height()
            ax1.text(b.get_x() + b.get_width()/2, v + 0.4, f"{v:.1f}%", ha="center", va="bottom", fontsize=7.6, fontweight="bold")

    # Panel B: Same-binary chr20 GRCh38-only (1 hap) vs HPRC v1.1 (90 haps) controlled ablation
    ctrl = MANIFEST["chr20_hap_control"]
    c1 = ctrl["grch38_only"]
    c90 = ctrl["hprc90"]
    m_lbls = [
        "Spanning ≥5 kb INS\nat chr20:25.54 Mb",
        "Clipped ≥1 kb\nat breakpoint",
        "chr20 SV TP\n(Truvari, n=117)",
        "chr20 SV Recall\n(%)",
    ]
    v1 = [
        c1["bubble_25544091"]["unclipped_ge5kb_ins_molecules"],
        c1["bubble_25544091"]["breakpoint_clipped_ge1kb_molecules"],
        c1["truvari_chr20_sv"]["tp_base"],
        c1["truvari_chr20_sv"]["recall"],
    ]
    v90 = [
        c90["bubble_25544091"]["unclipped_ge5kb_ins_molecules"],
        c90["bubble_25544091"]["breakpoint_clipped_ge1kb_molecules"],
        c90["truvari_chr20_sv"]["tp_base"],
        c90["truvari_chr20_sv"]["recall"],
    ]
    x2 = np.arange(len(m_lbls))
    b1 = ax2.bar(x2 - w/2, v1, w, color=C_GRAY, label="TagAlign v2.2 on 1-hap GRCh38 only")
    b2 = ax2.bar(x2 + w/2, v90, w, color=C_TA, label="TagAlign v2.2 on 90-hap HPRC v1.1")
    ax2.set_xticks(x2)
    ax2.set_xticklabels(m_lbls, fontsize=8.0)
    ax2.set_ylim(0, 96)
    ax2.set_ylabel("Count or Percentage")
    ax2.set_title("B. Same-aligner ablation: adding 89 HPRC haplotypes\nincreases spanning ≥5 kb INS molecules +50% (4 → 6)", loc="left")
    ax2.grid(axis="y", linestyle="--", alpha=0.35)
    ax2.legend(loc="upper left", fontsize=7.8, frameon=True, facecolor="white")
    for bg in (b1, b2):
        for b in bg:
            v = b.get_height()
            fmt = f"{v:.1f}" if isinstance(v, float) and not v.is_integer() else f"{int(v)}"
            ax2.text(b.get_x() + b.get_width()/2, v + 1.5, fmt, ha="center", va="bottom", fontsize=8.0, fontweight="bold")

    save_fig(fig, "figS4_pilot_generalization")


if __name__ == "__main__":
    make_fig1_pipeline_real_data()
    make_fig2_haplotype_scaling()
    make_fig3_wgs_speed_cost_sv()
    make_fig4_small_variants_and_bubble()
    make_figS1_wgs_25shards()
    make_figS2_indel_all_bins_and_venn()
    make_figS3_segdup_anatomy()
    make_figS4_pilot_generalization()
    print("All 8 TagAlign v2.2.0-beta figures generated successfully!")
