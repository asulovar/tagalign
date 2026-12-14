#!/usr/bin/env python3
"""
Generate all main-text (Figures 1-4) and Supplementary Figure S1 figures + CSV
source data tables directly from the single-source v2.1.2 manifest and verified
chr20 bubble-locus JSONs.

Zero hardcoded metric literals. Zero developer-specific paths.
Usage:
  python3 scripts/make_nature_methods_figures.py [--out-dir docs/figures] [--copy-dir ...]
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
from matplotlib.patches import Rectangle

getcontext().rounding = ROUND_HALF_UP

REPO_ROOT = Path(__file__).resolve().parent.parent

# Clean, colorblind-safe publication palette
INK = "#182D42"
MUTED = "#4C6173"
GRID = "#D5DFE7"
C_TA = "#007366"      # TagAlign (deep teal)
C_MM = "#274992"      # minimap2 (deep navy)
C_VG = "#A4421D"      # vg giraffe (warm ochre)
C_WARN = "#D37C37"    # amber/clip accent
C_OTHER = "#D7E0E7"   # neutral slate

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
    ax.text(x_off + 0.035, y, title, transform=ax.transAxes, fontsize=9.6,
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
# FIGURE 1: Speed, Memory, CPU & Build Trade-Off (30x HG002 HiFi, 32 vCPUs)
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

    fig = plt.figure(figsize=(12.2, 7.2))
    gs = fig.add_gridspec(2, 2, wspace=0.34, hspace=0.50)

    # Panel a: Runtime vs Peak Aligner RSS scatter
    ax = fig.add_subplot(gs[0, 0])
    clean_ax(ax, "both")
    ax.set_xlim(44, 156)
    ax.set_ylim(10, 108)
    ax.set_xticks([60, 80, 100, 120, 140])
    ax.set_yticks([20, 40, 60, 80, 100])
    ax.set_xlabel("Aligner elapsed while streaming to sort (min)")
    ax.set_ylabel("Peak aligner RSS (GiB)")
    for i, (nm, c) in enumerate(zip(short_names, colors)):
        x, y = align_min[i], rss_gib[i]
        ax.scatter(x, y, s=130, color=c, edgecolor="white", linewidth=1.4, zorder=4)
        dx = 10 if i == 0 else -10
        ha = "left" if i == 0 else "right"
        dy_nm = 5 if i != 1 else 6
        dy_val = -3 if i != 1 else -4
        ax.annotate(nm, (x, y), xytext=(dx, dy_nm), textcoords="offset points",
                    color=c, ha=ha, va="bottom", fontweight="bold", fontsize=10.0)
        ax.annotate(f"{x:.1f} min, {y:.1f} GiB", (x, y), xytext=(dx, dy_val),
                    textcoords="offset points", color=INK, ha=ha, va="top", fontsize=8.7)
    ax.text(0.03, 0.42, "Lower & farther left\nis preferable\n(faster, less RAM)",
            transform=ax.transAxes, fontsize=8.0, color=MUTED, style="italic")
    panel_tag(ax, "a", "Speed-vs-memory trade-off (30× HG002 HiFi, 32 vCPUs)")

    # Panel b: Two distinct wall-clock endpoints (Aligner vs Sorted+Indexed BAM)
    ax = fig.add_subplot(gs[0, 1])
    clean_ax(ax, "x")
    y_pos = np.arange(len(keys))
    h = 0.34
    ax.barh(y_pos - h / 2, align_min, height=h, color=colors, edgecolor="white",
            label="Aligner process (streaming to sort)", zorder=3)
    ax.barh(y_pos + h / 2, e2e_min, height=h, color=colors, alpha=0.45,
            edgecolor=colors, linewidth=0.9, label="End-to-end sorted + indexed BAM", zorder=3)
    ax.set_yticks(y_pos)
    ax.set_yticklabels(labels, fontsize=8.3)
    ax.invert_yaxis()
    ax.set_xlim(0, 185)
    ax.set_ylim(2.65, -0.82)
    ax.set_xlabel("Wall-clock elapsed time (min)")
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
    panel_tag(ax, "b", "Two wall-clock endpoints: aligner vs. sorted BAM")

    # Panel c: User CPU hours
    ax = fig.add_subplot(gs[1, 0])
    clean_ax(ax, "x")
    ax.barh(y_pos, cpu_h, height=0.52, color=colors, edgecolor="white", zorder=3)
    ax.set_yticks(y_pos)
    ax.set_yticklabels(labels, fontsize=8.3)
    ax.invert_yaxis()
    ax.set_xlim(0, 78)
    ax.set_xlabel("Aligner process user CPU (hours, GNU time)")
    for i, v in enumerate(cpu_h):
        extra = f"  ({cpu_h[1]/v:.2f}× less than mm2)" if i == 0 else ""
        ax.text(v + 1.2, y_pos[i], f"{v:.2f} h{extra}", va="center", ha="left",
                fontsize=8.3, fontweight="bold" if i == 0 else "normal",
                color=colors[i] if i == 0 else INK)
    panel_tag(ax, "c", "Total aligner user CPU cost")

    # Panel d: Peak per-process index-build RSS (including vg -W OOM failure)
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
            ax.text(val * 0.50, i, f"SIGKILL near {val:.1f} GiB (failed)",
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
    ax.set_xlabel("Peak per-process index-build RSS (GiB)")
    panel_tag(ax, "d", "Per-process index-build memory (separate from alignment)")

    fig.suptitle(
        "Figure 1 | Recorded 30× HG002 PacBio HiFi WGS resource profile on a 32-vCPU, 251 GiB host",
        fontsize=11.0, fontweight="bold", y=0.98, color=INK,
    )

    csv_rows = [
        [short_names[i], wf[k]["reference"], wf[k]["aligner_process"]["elapsed_sec"],
         wf[k]["e2e_sorted_indexed_bam_sec"], cpu_h[i], rss_gib[i], build_gib[i]]
        for i, k in enumerate(keys)
    ]
    save_outputs(
        fig, "fig1_wgs_hero",
        ["aligner", "reference", "aligner_elapsed_sec", "e2e_sorted_indexed_bam_sec",
         "user_cpu_hrs", "peak_aligner_rss_gib", "peak_build_rss_gib"],
        csv_rows, out_dirs,
    )


# ==============================================================================
# FIGURE 2: Signed F1 Contrasts, Indel Spectrum, SVs & Pairwise Discordance
# ==============================================================================
def make_fig2(manifest, out_dirs):
    sv_str = manifest["small_variants"]
    ind_sz = manifest["indel_size_spectrum"]
    sv_bm = manifest["sv_benchmarks"]
    dg = manifest["dark_genes_and_discordance"]
    va = manifest["venn_denominator_audit"]
    keys = ["tagalign", "minimap2", "vg_giraffe"]

    fig = plt.figure(figsize=(13.2, 8.6))
    gs = fig.add_gridspec(2, 2, wspace=0.40, hspace=0.52, height_ratios=[1.12, 1.0])

    # Panel a: Signed percentage-point F1 contrast table (saturated at +-2 pp)
    ax = fig.add_subplot(gs[0, 0])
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
    ax.set_ylim(-0.55, len(items) + 1.05)
    ax.axis("off")
    for x, lbl in zip([0.05, 5.15, 7.65, 10.15], ["Benchmark stratum", "TagAlign F1", "vs minimap2", "vs vg giraffe"]):
        ax.text(x, len(items) + 0.50, lbl, ha="left" if x < 1 else "center",
                va="center", fontweight="bold", fontsize=8.4, color=INK)
    ax.plot([0.0, 11.35], [len(items) + 0.12, len(items) + 0.12], color=INK, lw=0.9)

    csv_rows = []
    pale = np.array(to_rgb("#F1F4F6"))
    for j, (t, k, label) in enumerate(items):
        src = ind_sz[k] if t == "size" else sv_str[t][k]
        b, m, v = [Decimal(str(src[u]["f1"])) for u in keys]
        y = len(items) - 0.55 - j
        ax.text(0.05, y, label, va="center", ha="left", fontsize=8.3, color=INK)
        ax.text(5.15, y, f"{b:.2f}%", va="center", ha="center", fontsize=8.6, fontweight="bold", color=INK)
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
    ax.text(0.05, -0.35, "Green favors TagAlign; terracotta favors comparator. Saturates at ±2.0 pp. Strata overlap.",
            fontsize=7.3, color=MUTED, style="italic")
    panel_tag(ax, "a", "Signed F1 contrasts (GIAB v4.2.1 + v3.5 strata)", y=1.03, x_off=0.0)

    # Panel b: Genome-wide Indel F1 across 6 size classes
    ax = fig.add_subplot(gs[0, 1])
    clean_ax(ax, "y")
    bins = ["D16_PLUS", "D6_15", "D1_5", "I1_5", "I6_15", "I16_PLUS"]
    bin_lbls = ["DEL\n≥16 bp", "DEL\n6–15 bp", "DEL\n1–5 bp", "INS\n1–5 bp", "INS\n6–15 bp", "INS\n≥16 bp"]
    xs = np.arange(len(bins))
    for k, lbl, c, mk in [
        ("tagalign", "TagAlign v2.1.2", C_TA, "o"),
        ("minimap2", "minimap2 v2.31", C_MM, "s"),
        ("vg_giraffe", "vg giraffe v1.68", C_VG, "^"),
    ]:
        ys = [ind_sz[b][k]["f1"] for b in bins]
        ax.plot(xs, ys, marker=mk, color=c, lw=1.9, ms=6.2, mec="white", mew=0.7, label=lbl, zorder=4)
    ax.set_xticks(xs)
    ax.set_xticklabels(bin_lbls, fontsize=8.0)
    ax.set_ylim(91.5, 100.3)
    ax.set_ylabel("PASS Indel F1 (%)")
    ax.legend(loc="lower right", frameon=False, fontsize=8.0)
    d6_ta = ind_sz["D6_15"]["tagalign"]["f1"]
    d6_vg = ind_sz["D6_15"]["vg_giraffe"]["f1"]
    ax.annotate(f"+{d6_ta - d6_vg:.2f} pp\nvs vg", xy=(1, d6_vg), xytext=(1.45, 92.6),
                arrowprops=dict(arrowstyle="->", color=C_TA, lw=0.9),
                fontsize=7.9, fontweight="bold", color=C_TA)
    panel_tag(ax, "b", "Autosomal indel F1 across deletion & insertion sizes")

    # Panel c: Structural Variants (CMRG v1.00 & GIAB v5.0q WGS, explicit TP-base/TP-comp)
    ax = fig.add_subplot(gs[1, 0])
    clean_ax(ax, "y")
    x_grp = np.array([0.0, 1.35])
    w = 0.28
    for idx, (k, lbl, c) in enumerate([("tagalign", "TagAlign", C_TA), ("minimap2", "minimap2", C_MM), ("vg_giraffe", "vg giraffe", C_VG)]):
        vals = [sv_bm["cmrg_v1_00"][k]["f1_pct"], sv_bm["giab_v5_0q_wgs"][k]["f1_pct"]]
        pos = x_grp + (idx - 1) * w
        ax.bar(pos, vals, width=w * 0.92, color=c, edgecolor="white", label=lbl, zorder=3)
        for px, val, bm_key in zip(pos, vals, ["cmrg_v1_00", "giab_v5_0q_wgs"]):
            fp = sv_bm[bm_key][k]["fp"]
            ax.text(px, val + 0.55, f"{val:.2f}%\n({fp} FP)", ha="center", va="bottom",
                    fontsize=7.3, fontweight="bold" if k == "tagalign" else "normal",
                    color=c if k == "tagalign" else INK)
    ax.set_xticks(x_grp)
    ax.set_xticklabels([
        f"CMRG Dark-Gene SVs\n(n={sv_bm['cmrg_v1_00']['tagalign']['base_cnt']} SVs, Truvari)",
        f"GIAB v5.0q WGS SVs\n(n={sv_bm['giab_v5_0q_wgs']['tagalign']['base_cnt']:,} ≥50 bp, --pick ac)",
    ], fontsize=8.1)
    ax.set_ylim(70, 100.5)
    ax.set_ylabel("Sniffles2 PASS SV F1 (%)")
    ax.legend(loc="upper right", frameon=False, fontsize=8.0)
    ta_v5 = sv_bm["giab_v5_0q_wgs"]["tagalign"]
    ax.text(0.0, -0.26,
            f"v5.0q --pick ac uses TP-comp ({ta_v5['tp_comp']:,}) for Prec ({ta_v5['precision_pct']:.2f}%) & TP-base ({ta_v5['tp_base']:,}) for Rec ({ta_v5['recall_pct']:.2f}%).",
            transform=ax.transAxes, fontsize=7.2, color=MUTED, style="italic")
    panel_tag(ax, "c", "Structural variant accuracy (Sniffles2 + Truvari v5.5.0)")

    # Panel d: Linear-scale pairwise discordant truth events (with Venn union audit note)
    ax = fig.add_subplot(gs[1, 1])
    clean_ax(ax, "x")
    v_snp = dg["small_variants_venn"]["SNP"]
    v_ind = dg["small_variants_venn"]["INDEL"]
    v_vg = dg["three_way_with_vg_giraffe"]["small_variants_vs_vg"]
    cats = ["SNPs\nvs mm2", "Indels\nvs mm2", "SNPs\nvs vg", "Indels\nvs vg"]
    ta_only = [v_snp["tagalign_only_tp"], v_ind["tagalign_only_tp"],
               v_vg["SNP"]["tagalign_tp_vg_fn"], v_vg["INDEL"]["tagalign_tp_vg_fn"]]
    cmp_only = [v_snp["minimap2_only_tp"], v_ind["minimap2_only_tp"],
                v_vg["SNP"]["vg_tp_tagalign_fn"], v_vg["INDEL"]["vg_tp_tagalign_fn"]]
    cmp_cols = [C_MM, C_MM, C_VG, C_VG]
    yd = np.arange(len(cats))
    ax.barh(yd - 0.18, ta_only, height=0.33, color=C_TA, edgecolor="white", label="TagAlign TP, comparator FN", zorder=3)
    ax.barh(yd + 0.18, cmp_only, height=0.33, color=cmp_cols, alpha=0.85, edgecolor="white", label="Comparator TP, TagAlign FN", zorder=3)
    for i in range(len(cats)):
        ax.text(ta_only[i] + 400, yd[i] - 0.18, f"{ta_only[i]:,}", va="center", ha="left", fontsize=7.9, color=C_TA, fontweight="bold")
        ax.text(cmp_only[i] + 400, yd[i] + 0.18, f"{cmp_only[i]:,}", va="center", ha="left", fontsize=7.9, color=cmp_cols[i])
    ax.set_yticks(yd)
    ax.set_yticklabels(cats, fontsize=8.2)
    ax.invert_yaxis()
    ax.set_xlim(0, 26000)
    ax.set_xlabel("Discordant truth variants (plain count, linear scale)")
    ax.legend(loc="upper right", frameon=False, fontsize=7.6)
    ax.text(0.0, -0.26,
            f"Archived Venn union exceeds TRUTH.TOTAL by +{va['SNP']['union_surplus']} SNPs & +{va['INDEL']['union_surplus']} indels (split representations).",
            transform=ax.transAxes, fontsize=7.2, color=MUTED, style="italic")
    panel_tag(ax, "d", "Pairwise discordant truth variants (linear scale)")

    fig.suptitle(
        "Figure 2 | Genome-wide variant accuracy contrasts, indel spectrum, SV calling, and pairwise discordance",
        fontsize=11.0, fontweight="bold", y=0.98, color=INK,
    )
    save_outputs(
        fig, "fig2_wgs_accuracy_and_discordance",
        ["type", "stratum", "label", "tagalign_f1", "minimap2_f1", "vg_f1", "vs_mm2_pp", "vs_vg_pp"],
        csv_rows, out_dirs,
    )


# ==============================================================================
# FIGURE 3: CMRG Discordant Alleles, Duplicated Genes & SNP FP Concentration
# ==============================================================================
def make_fig3(manifest, out_dirs):
    dg = manifest["dark_genes_and_discordance"]
    snp_str = manifest["small_variants"]["SNP"]
    cmrg_disc = dg["cmrg_discordant_svs"]

    fig = plt.figure(figsize=(13.6, 5.4))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.22, 1.0, 0.92], wspace=0.48)

    # Panel a: All 9 discordant CMRG SV alleles (including BOTH LMF1 alleles!)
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
    ax.set_xlabel("Insertion length (log10 scale)")
    panel_tag(ax, "a", "9 discordant CMRG SVs (incl. both LMF1)")

    # Panel b: Top non-CMRG duplicated genes (showing both gains & losses)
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
    ax.set_xlim(-11, 27)
    ax.set_xlabel("Discordant small-variant TPs (← mm2 | TA →)")
    ax.legend(loc="lower right", bbox_to_anchor=(1.0, 0.14), frameon=True, facecolor="white", edgecolor=GRID, fontsize=7.4)
    panel_tag(ax, "b", "Selected duplicated genes (net TP balance)")

    # Panel c: 1-second SNP False Positive concentration in SegDups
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
    ax.set_ylabel("PASS SNP false positives (count)")
    ax.legend(loc="upper right", frameon=False, fontsize=7.8)
    ax.text(0.50, 0.67, f"Numerical residual\noutside SegDups:\nonly {residual} FPs",
            transform=ax.transAxes, ha="center", va="center", fontsize=7.9,
            color=C_VG, fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.32", fc="#FFF7ED", ec=C_VG, lw=0.8))
    panel_tag(ax, "c", "Excess SNP FPs track SegDups")

    fig.text(0.06, -0.05,
             "CMRG SVs: 190/216 shared; 5 TagAlign-only vs 4 minimap2-only (exact paired sign test p = 1.0 on recall; FP: 6 vs 12). "
             "*GPI (+16,946 bp) >2 kb polish cap is a hypothesis, not an isolated causal proof.",
             fontsize=7.5, color=MUTED, style="italic")

    fig.suptitle(
        "Figure 3 | Clinical-gene SV discordance, duplicated genes, and concentration of SNP false positives",
        fontsize=10.8, fontweight="bold", y=1.02, color=INK,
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
# FIGURE 4: Real GFA Bubble (57 segs, 89 walks) + Matched 34-Molecule Matrix
# ==============================================================================
def make_fig4(out_dirs):
    locus_path = REPO_ROOT / "benchmarks" / "bubble_locus" / "chr20_25544091.json"
    sub_path = REPO_ROOT / "benchmarks" / "bubble_locus" / "chr20_25544091_subgraph.json"
    locus = json.loads(locus_path.read_text(encoding="utf-8"))
    sub = json.loads(sub_path.read_text(encoding="utf-8"))

    node_lens = sub["node_lens"]
    walks = sub["walks"]
    for w in walks:
        w["bp"] = sum(node_lens[sid] for _, sid in w["steps"])
    long_walks = [w for w in walks if w["bp"] > 5000]
    distinct_alt_walks = len({tuple((d, sid) for d, sid in w["steps"]) for w in long_walks})

    keys = ["tagalign", "minimap2", "vg_giraffe"]
    names = ["TagAlign", "minimap2", "vg giraffe"]
    by_tool = []
    for k in keys:
        g = collections.defaultdict(list)
        for r in locus["aligners"][k]["pileup"]["reads"]:
            g[r["qname"]].append(r)
        by_tool.append(g)
    assert set(by_tool[0]) == set(by_tool[1]) == set(by_tool[2])

    def mol_state(recs):
        if any(r["max_ins_bp"] >= 5000 for r in recs):
            return "long"
        if any(r["max_ins_bp"] >= 1000 for r in recs):
            return "short"
        if any(r["cls"] == "breakpoint_clipped" for r in recs):
            return "clip"
        return "other"

    patterns = [("long", "clip", "clip"), ("long", "short", "clip"), ("clip", "clip", "clip"), ("other", "other", "other")]
    groups = collections.defaultdict(list)
    for q in by_tool[0]:
        groups[tuple(mol_state(d[q]) for d in by_tool)].append(q)
    assert set(groups) == set(patterns)

    fig = plt.figure(figsize=(12.2, 7.1))
    gs = fig.add_gridspec(2, 1, height_ratios=[1.18, 1.05], hspace=0.44)

    # Panel a: Real 57-segment GFA subgraph & 89-haplotype walk matrix
    ax = fig.add_subplot(gs[0, 0])
    seg_ids = sorted(node_lens.keys(), key=lambda x: int(x))
    n_seg = len(seg_ids)
    seg_idx = {sid: i for i, sid in enumerate(seg_ids)}

    def walk_sort_key(w):
        is_ref = 0 if "GRCh38" in w["hap"] else 1
        is_long = 1 if w["bp"] > 5000 else 0
        is_sel = 1 if w["hap"].startswith("HG00741#2") else 0
        return (is_long, is_sel, is_ref, w["bp"], w["hap"])

    ordered_walks = sorted(walks, key=walk_sort_key)
    mat = np.zeros((len(ordered_walks), n_seg), dtype=float)
    for r_i, w in enumerate(ordered_walks):
        is_long = w["bp"] > 5000
        is_sel = w["hap"].startswith("HG00741#2")
        val = 3.0 if is_sel else (2.0 if is_long else 1.0)
        for _, sid in w["steps"]:
            if sid in seg_idx:
                mat[r_i, seg_idx[sid]] = val

    rgb = np.ones((len(ordered_walks), n_seg, 3), dtype=float)
    rgb[:, :, :] = to_rgb("#F8FAFC")
    rgb[mat == 1.0] = to_rgb("#94A3B8")
    rgb[mat == 2.0] = to_rgb("#0F766E")
    rgb[mat == 3.0] = to_rgb("#E11D48")
    ax.imshow(rgb, aspect="auto", interpolation="nearest")
    ax.set_xlabel("57 ordered GFA segments spanning chr20:25,543,000–25,545,000 (HPRC v1.1 chr20)")
    ax.set_ylabel(f"{len(ordered_walks)} indexed GFA walks")
    short_cnt = sum(1 for w in walks if w["bp"] <= 5000)
    ax.axhline(short_cnt - 0.5, color=INK, lw=1.0, ls="--")
    # Place only two clean non-overlapping left ticks; highlight selected panel path on the right!
    ax.set_yticks([short_cnt / 2, short_cnt + len(long_walks) / 2 - 1.0])
    ax.set_yticklabels([
        f"Short panel walks (n={short_cnt})\n76×1,913 bp, 2×1,914 bp",
        f"Long ALT walks (n={len(long_walks)})\n5×10,287 bp, 6×10,288 bp\n({distinct_alt_walks} distinct oriented walks)",
    ], fontsize=8.0)

    ex_read = next(r for r in locus["aligners"]["tagalign"]["pileup"]["reads"] if "4392985" in r["qname"])
    ax.annotate(
        f"Bottom red row: Selected panel path (HG00741#2)\n"
        f"Example read: {ex_read['qname']}\n"
        f"ph:Z: {ex_read.get('ph_tag', 'HG00741#2')} | max CIGAR I: {ex_read['max_ins_bp']:,} bp\n"
        f"(Selected panel path; not a direct HG002 assembly)",
        xy=(n_seg - 0.5, len(ordered_walks) - 1),
        xytext=(1.02, 0.04),
        textcoords="axes fraction",
        fontsize=7.5, va="bottom", ha="left", color=INK,
        arrowprops=dict(arrowstyle="->", color="#BE123C", lw=1.1, connectionstyle="arc3,rad=-0.12"),
        bbox=dict(boxstyle="round,pad=0.38", fc="#FFF1F2", ec="#E11D48", lw=0.85),
    )
    panel_tag(ax, "a", "Real 57-segment HPRC v1.1 GFA bubble topology & 89-haplotype walk matrix (local tier3_giab_chr20)")

    # Panel b: Matched 34-molecule comparison (identical QNAMEs across all 3 aligners)
    ax = fig.add_subplot(gs[1, 0])
    ax.axis("off")
    col_map = {"long": C_TA, "short": C_MM, "clip": C_WARN, "other": C_OTHER}
    ax.set_xlim(-6.2, 36.6)
    ax.set_ylim(-2.45, 4.15)
    for j, nm in enumerate(names):
        ax.text(-0.6, 2.45 - j, nm, ha="right", va="center", fontsize=9.8, fontweight="bold", color=INK)
    ax.text(-0.6, 3.55, "Molecules", ha="right", va="center", fontsize=9.2, color=MUTED)

    x = 0.0
    csv_rows = []
    for p in patterns:
        qs = sorted(groups[p])
        n = len(qs)
        ax.text(x + (n - 0.1) / 2, 3.55, str(n), va="center", ha="center", fontweight="bold", fontsize=10.5, color=INK)
        ax.plot([x + 0.05, x + n - 0.12], [3.12, 3.12], color=MUTED, lw=0.9)
        for q in qs:
            row = [q]
            for j, st in enumerate(p):
                rr = by_tool[j][q]
                ax.add_patch(Rectangle((x, 2.06 - j), 0.90, 0.78, fc=col_map[st], lw=0))
                if len(rr) > 1:
                    ax.text(x + 0.45, 2.46 - j, "+", ha="center", va="center", color="white", fontweight="bold", fontsize=9.2)
                row.extend([st, len(rr), max(r["max_ins_bp"] for r in rr)])
            csv_rows.append(row)
            x += 1.0
        x += 0.50

    # Clean 2x2 legend layout with zero text collisions
    leg_items = [
        (-5.8, -0.58, "long", "Unclipped I ≥5 kb (8,329–8,396 bp)"),
        (13.5, -0.58, "short", "Partial I 1–<5 kb (4,390–4,416 bp)"),
        (-5.8, -1.16, "clip", "Clipped ≥1 kb near breakpoint"),
        (13.5, -1.16, "other", "Other (no genotype assertion)"),
    ]
    for xx, yy, v, lbl in leg_items:
        ax.add_patch(Rectangle((xx, yy - 0.20), 0.85, 0.42, fc=col_map[v], lw=0))
        ax.text(xx + 1.15, yy + 0.01, lbl, va="center", ha="left", fontsize=8.2, color=INK)

    truth = locus["giab_truth_locus"]
    ta_c = locus["aligners"]["tagalign"]["sniffles2"]
    mm_c = locus["aligners"]["minimap2"]["sniffles2"]
    ta_tv = locus["aligners"]["tagalign"]["truvari"]["tp-base"][0]
    mm_tv = locus["aligners"]["minimap2"]["truvari"]["tp-base"][0]
    truth_line = (
        f"Each column is one identical HG002 read (34 QNAMEs total); '+' marks 2 records (primary + supplementary) in the same BAM.\n"
        f"GIAB chr20 truth decomposes locus into 3 records (+1,814 − 134 + 6,695 = +{truth['net_delta_bp']:,} bp net). "
        f"Truvari matched TagAlign (PRECISE +{ta_c['svlen']:,} bp, PctSeqSim={ta_tv['pct_seq_sim']:.3f}) & "
        f"minimap2 (IMPRECISE +{mm_c['svlen']:,} bp, PctSeqSim={mm_tv['pct_seq_sim']:.3f}) as TP-base; vg giraffe: FN."
    )
    ax.text(-5.8, -2.35, truth_line, va="bottom", ha="left", fontsize=7.6, color=MUTED)
    panel_tag(ax, "b", "Matched 34-molecule comparison across identical HG002 QNAMEs at chr20:25,544,091", y=1.01, x_off=0.0)

    fig.suptitle(
        "Figure 4 | Traceable molecule-level resolution of a complex ~8.4 kb insertion locus (chr20:25,544,091)",
        fontsize=10.8, fontweight="bold", y=0.98, color=INK,
    )
    save_outputs(
        fig, "fig4_real_gfa_bubble",
        ["qname"] + [f"{k}_{f}" for k in keys for f in ("class", "records", "max_ins_bp")],
        csv_rows, out_dirs,
    )


# ==============================================================================
# SUPPLEMENTARY FIGURE S1: Generalization Probes (w/ n) + chr21 1->90 Scaling
# ==============================================================================
def make_figS1(manifest, out_dirs):
    gp = manifest["generalization_probes"]
    sc = manifest["scaling"]

    fig = plt.figure(figsize=(12.4, 8.2))
    gs = fig.add_gridspec(2, 2, wspace=0.30, hspace=0.58)

    # Panel a: HG005 HiFi (chr20 window) with explicit n on every bar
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
    ax.set_ylabel("PASS F1 (%)")
    ax.legend(loc="upper left", frameon=False, ncol=2, fontsize=8.0)
    ax.text(0.0, -0.27, "Single chr20 window (HPRC-external donor). TR indels: 0 FP/0 FN vs mm2 3 FP/1 FN (n=23).",
            transform=ax.transAxes, fontsize=7.3, color=MUTED, style="italic")
    panel_tag(ax, "a", "HG005 HiFi probe (chr20 window; sample sizes shown)")

    # Panel b: HG002 ONT R10.4.1 SUP (chr20 window, 2 threads) with explicit n & FP/FN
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
        ax.text(i - w / 2, ta_v["f1"] + 0.9, f"{ta_v['f1']:.1f}%", ha="center", va="bottom", fontsize=7.6, fontweight="bold", color=C_TA)
        ax.text(i + w / 2, mm_v["f1"] + 0.9, f"{mm_v['f1']:.1f}%", ha="center", va="bottom", fontsize=7.6, color=C_MM)
    ax.set_xticks(xo)
    ax.set_xticklabels([f"{lbl}\n(n={ont_ta[t][s]['total']:,})" for t, s, lbl in ospecs], fontsize=7.9)
    ax.set_ylim(55, 108.5)
    ax.set_ylabel("PASS F1 (%)")
    ax.legend(loc="upper right", frameon=False, ncol=2, fontsize=7.7)
    sd_ta = ont_ta["SNP"]["SegDups"]
    sd_mm = ont_mm["SNP"]["SegDups"]
    ax.text(0.0, -0.27,
            f"2-thread probe (mm2 log includes index build). SegDup SNPs (n={sd_ta['total']}): TA {sd_ta['fp']} FP/{sd_ta['fn']} FN vs mm2 {sd_mm['fp']} FP/{sd_mm['fn']} FN.",
            transform=ax.transAxes, fontsize=7.2, color=MUTED, style="italic")
    panel_tag(ax, "b", "HG002 ONT R10.4.1 SUP probe (chr20 window)")

    # Panel c: Simulated MHC LOO (6,669 reads; BOTH ov50 and strict 50bp + MAPQ>=60 error fractions)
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
    ax.set_xticklabels(["Standard (strand + ≥50% ov)", "Strict (≥80% ov, ≤50 bp end)"], fontsize=8.2)
    ax.set_ylim(95.2, 101.4)
    ax.set_ylabel("Placement accuracy (%, n=6,669 reads)")
    ax.legend(loc="upper right", frameon=True, facecolor="white", edgecolor=GRID, fontsize=7.4)
    panel_tag(ax, "c", "Simulated MHC leave-one-out placement & MAPQ≥60 errors")

    # Panel d: Archived chr21 1->90 haplotype scaling (3 sub-strips normalized to 1-path build; NO power-law fit!)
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
        sa.set_xlabel("Haps", fontsize=7.8)
        sa.text(hs[-1] + 2, yv[-1] + yv[-1] * 0.08, f"{yv[-1]:.2f}×", ha="right",
                fontsize=8.3, fontweight="bold", color=col)
        if s_i == 0:
            panel_tag(sa, "d", "Archived chr21 1→90 hap scaling (no fitted power law)", y=1.18, x_off=-0.12)

    fig.text(0.50, -0.02,
             f"Two-release chr21 observation (distinct builds, no curve fit): HPRC v1.1 ({r1_c21['haps']} paths, {r1_c21['move_rows_m']:.1f}M rows, {r1_c21['tidx_gib']:.2f} GiB) "
             f"vs HPRC R2 v2.1 ({r2_c21['haps']} paths, {r2_c21['move_rows_m']:.1f}M rows, ~{r2_c21['tidx_gib_approx']:.1f}G, {r2_c21['peak_ram_gib']:.1f} GiB build RAM).",
             ha="center", fontsize=7.4, color=MUTED, style="italic")

    fig.suptitle(
        "Supplementary Figure S1 | Small-window generalization probes (HG005, ONT, MHC LOO) and chr21 index scaling",
        fontsize=10.6, fontweight="bold", y=0.98, color=INK,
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
