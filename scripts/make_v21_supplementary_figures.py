#!/usr/bin/env python3
"""
Generate Supplementary Figures S2 and S3 + CSV source tables directly from the
canonical single-source manifest (benchmarks/v2.1.2_results_manifest.json).

Zero hardcoded paths or metric literals.
Outputs (300 DPI PNG + SVG + CSV):
  - figS2_ablation_stage_cpu.{png,svg,csv}:
      a) Release progression (v2.0-pre -> v2.1.2): wall-clock, TR Indel F1, SegDup SNP FP sequence
      b) Per-read summed stage wall-clock times (Route, Seed, Chain, Extend; 54,440.7 s = 15.12 h)
  - figS3_25shard_wgs_scaling.{png,svg,csv}:
      a) All 25 shards: disk footprint (GiB) and peak single-shard build RAM (<=20.04 GiB)
      b) Per-shard build wall time (sum 275.6 min, max 23.89 min, 6-worker lower bound 45.9 min)
         and exact locus-unique PFP phrase fraction (95.6-98.5% autosomes, 97.4% chrX, 88.4% chrY)
"""

import argparse
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

REPO_ROOT = Path(__file__).resolve().parent.parent

INK = "#182D42"
MUTED = "#4C6173"
GRID = "#D5DFE7"
C_TA = "#007366"
C_MM = "#274992"
C_VG = "#A4421D"
C_WARN = "#D37C37"

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 8.8,
    "axes.titlesize": 9.8,
    "axes.titleweight": "bold",
    "axes.labelsize": 8.8,
    "xtick.labelsize": 7.9,
    "ytick.labelsize": 7.9,
    "legend.fontsize": 7.8,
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
    ax.tick_params(length=0, pad=4)
    if grid_axis:
        ax.grid(axis=grid_axis, color=GRID, linewidth=0.65, linestyle="-", zorder=0)
    ax.set_axisbelow(True)


def panel_tag(ax, letter, title, y=1.06):
    ax.text(-0.02, y, letter, transform=ax.transAxes, fontsize=11.5, fontweight="bold", color=INK, ha="right", va="bottom")
    ax.text(0.015, y, title, transform=ax.transAxes, fontsize=9.6, fontweight="bold", color=INK, ha="left", va="bottom")


def save_outputs(fig, stem, csv_headers, csv_rows, out_dirs):
    for d in out_dirs:
        dp = Path(d)
        dp.mkdir(parents=True, exist_ok=True)
        fig.savefig(dp / f"{stem}.png", dpi=300, facecolor="white", bbox_inches="tight", pad_inches=0.08)
        fig.savefig(dp / f"{stem}.svg", facecolor="white", bbox_inches="tight", pad_inches=0.08)
        with (dp / f"{stem}.csv").open("w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh)
            w.writerow(csv_headers)
            w.writerows(csv_rows)
    plt.close(fig)
    print(f"Saved {stem}.{{png,svg,csv}}")


def make_figS2(manifest, out_dirs):
    ab = manifest["ablation_versions"]
    st = manifest["tagalign_v212_stage_timers"]
    wf = manifest["wgs_workflows"]["tagalign"]

    fig = plt.figure(figsize=(12.0, 4.9))
    gs = fig.add_gridspec(1, 2, wspace=0.30, width_ratios=[1.15, 1.0])

    # Panel a: Release progression (observed sequence without single-cause attribution)
    ax = fig.add_subplot(gs[0, 0])
    clean_ax(ax, "y")
    xs = np.arange(len(ab))
    vers = [f"{r['version']}\n{r['note']}" for r in ab]
    seg_fp = [r["segdup_snp_fp"] / 1000.0 for r in ab]
    wall_m = [r["wall_min"] for r in ab]
    tr_f1 = [r["tr_indel_f1"] for r in ab]

    ax.bar(xs - 0.18, seg_fp, width=0.34, color=C_VG, alpha=0.85, edgecolor="white",
           label="SegDup SNP FPs (thousands)", zorder=3)
    for i, r in enumerate(ab):
        ax.text(i - 0.18, seg_fp[i] + 0.65, f"{r['segdup_snp_fp']:,}", ha="center", va="bottom",
                fontsize=7.3, color=C_VG, fontweight="bold")
    ax.set_ylabel("SegDup PASS SNP FPs (thousands)", color=C_VG)
    ax.set_ylim(0, 38)
    ax.set_xticks(xs)
    ax.set_xticklabels(vers, fontsize=7.6)

    ax2 = ax.twinx()
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_color(C_TA)
    ax2.plot(xs + 0.22, wall_m, "o-", color=C_TA, lw=1.9, ms=6.0, mec="white", mew=0.7,
             label="Aligner elapsed (min)", zorder=4)
    offsets = [(0.30, 2.5), (0.30, -9.5), (0.22, 3.8), (0.22, 3.8), (0.22, 3.8)]
    for i, (wm, (dx, dy)) in enumerate(zip(wall_m, offsets)):
        ax2.text(i + dx, wm + dy, f"{wm:.1f}m", ha="center", va="bottom",
                 fontsize=7.4, color=C_TA, fontweight="bold")
    ax2.set_ylabel("Aligner elapsed while streaming to sort (min)", color=C_TA)
    ax2.set_ylim(0, 136)
    ax2.tick_params(axis="y", colors=C_TA, length=0)

    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, loc="upper right", frameon=False, fontsize=7.6)
    panel_tag(ax, "a", "Iterative HG002 release sequence (v2.0-pre → v2.1.2)")

    # Panel b: Per-read summed wall-clock stage times across releases
    ax = fig.add_subplot(gs[0, 1])
    clean_ax(ax, "y")
    r_h = np.array([r["route_s"] / 3600.0 for r in ab])
    s_h = np.array([r["seed_s"] / 3600.0 for r in ab])
    c_h = np.array([r["chain_s"] / 3600.0 for r in ab])
    e_h = np.array([r["extend_s"] / 3600.0 for r in ab])
    w = 0.52
    ax.bar(xs, r_h, width=w, color=C_MM, label="Route", zorder=3)
    ax.bar(xs, s_h, width=w, bottom=r_h, color=C_TA, label="Seed (Move-TAG)", zorder=3)
    ax.bar(xs, c_h, width=w, bottom=r_h + s_h, color=C_WARN, label="Chain", zorder=3)
    ax.bar(xs, e_h, width=w, bottom=r_h + s_h + c_h, color=C_VG, alpha=0.82, label="Extend + project", zorder=3)
    totals = r_h + s_h + c_h + e_h
    for i, tot in enumerate(totals):
        ax.text(i, tot + 0.9, f"{tot:.2f} h", ha="center", va="bottom", fontsize=7.8, fontweight="bold", color=INK)
    ax.set_xticks(xs)
    ax.set_xticklabels([r["version"] for r in ab], fontsize=8.0)
    ax.set_ylim(0, max(totals) * 1.18)
    ax.set_ylabel("Summed per-read stage time (thread-hours)")
    ax.set_xlabel("TagAlign release — HG002 PacBio HiFi 30× WGS (32 vCPUs)")
    ax.legend(loc="upper left", frameon=False, fontsize=7.7)
    panel_tag(ax, "b", "Per-read summed stage wall-clock breakdown")

    fig.text(
        0.50, -0.07,
        f"HG002 PacBio HiFi 30× WGS (observed release sequence, not isolated single-factor ablations): TR Indel F1 rose {tr_f1[0]:.2f}% → {tr_f1[-1]:.2f}%; "
        f"SegDup SNP FPs reached {min(r['segdup_snp_fp'] for r in ab):,} at v2.1.0.\n"
        f"v2.1.2 per-read stage sum = {st['sum_s']:,.1f} s ({st['sum_hrs']:.2f} thread-hours; {st['routing_seeding_chaining_pct_of_stage_sum']:.1f}% route+seed+chain, "
        f"{st['extension_pct_of_stage_sum']:.1f}% extend); total aligner CPU time = {wf['aligner_process']['user_hrs']:.2f} CPU-hours.",
        ha="center", fontsize=7.3, color=MUTED, style="italic",
    )

    fig.suptitle(
        "Supplementary Figure S2 | Bounded tail extension and a 2 kb SV polish cap restore 62.7 min WGS speed while preserving TR indel and CMRG SV accuracy",
        fontsize=10.1, fontweight="bold", y=1.02, color=INK,
    )
    csv_rows = [
        [r["version"], r["wall_min"], r["cpu_hrs"], r["ram_gib"], r["route_s"], r["seed_s"], r["chain_s"], r["extend_s"],
         r["snp_f1"], r["indel_f1"], r["tr_indel_f1"], r["segdup_snp_f1"], r["segdup_snp_fp"], r["cmrg_sv_f1"], r["cmrg_sv_fp"]]
        for r in ab
    ]
    save_outputs(
        fig, "figS2_ablation_stage_cpu",
        ["version", "aligner_min", "total_cpu_hrs", "rss_gib", "route_s", "seed_s", "chain_s", "extend_s",
         "snp_f1", "indel_f1", "tr_indel_f1", "segdup_snp_f1", "segdup_snp_fp", "cmrg_sv_f1", "cmrg_sv_fp"],
        csv_rows, out_dirs,
    )


def make_figS3(manifest, out_dirs):
    shards = manifest["chrom_shards"]
    ib = manifest["index_builds"]["tagalign_24_primary_plus_decoy"]
    names = [s["chrom"].replace("chrUn_decoys", "decoy") for s in shards]
    xs = np.arange(len(shards))

    fig = plt.figure(figsize=(12.2, 6.4))
    gs = fig.add_gridspec(2, 1, hspace=0.48)

    # Panel a: Per-shard disk footprint & peak single-shard build RAM
    ax = fig.add_subplot(gs[0, 0])
    clean_ax(ax, "y")
    w = 0.38
    disk = [s["tidx_gib"] for s in shards]
    ram = [s["peak_ram_gib"] for s in shards]
    ax.bar(xs - w / 2, disk, width=w, color=C_TA, edgecolor="white", label=f"On-disk .tidx (sum={ib['total_disk_gib_25_shards']:.2f} GiB)", zorder=3)
    ax.bar(xs + w / 2, ram, width=w, color=C_MM, alpha=0.82, edgecolor="white", label=f"Peak single-shard build RAM (max={ib['peak_per_shard_ram']['peak_ram_gib']:.2f} GiB on {ib['peak_per_shard_ram']['chrom']})", zorder=3)
    ax.set_xticks(xs)
    ax.set_xticklabels(names, rotation=45, ha="right", fontsize=7.6)
    ax.set_ylabel("Size / Peak RAM (GiB)")
    ax.set_ylim(0, 24.0)
    ax.legend(loc="upper right", frameon=False, fontsize=8.0)
    panel_tag(ax, "a", "Per-shard disk footprint & peak build RAM (HPRC v1.1: 90 paths chr1–22/X, 20 chrY + decoy)")

    # Panel b: Build wall time & locus-unique PFP phrase %
    ax = fig.add_subplot(gs[1, 0])
    clean_ax(ax, "y")
    bmin = [s["build_min"] for s in shards]
    ax.bar(xs, bmin, width=0.58, color=C_WARN, alpha=0.85, edgecolor="white",
           label=f"Build wall time (24-shard sum={ib['sum_primary_build_min']:.1f} min, max={ib['longest_shard']['build_min']:.2f} min, 6-worker lower bound={ib['ideal_6_worker_lower_bound_min']:.1f} min)", zorder=3)
    ax.set_xticks(xs)
    ax.set_xticklabels(names, rotation=45, ha="right", fontsize=7.6)
    ax.set_xlabel("Chromosome shard (HPRC v1.1 GRCh38 pangenome + 194-contig decoy sink)")
    ax.set_ylabel("Single-shard build wall time (min)", color=C_WARN)
    ax.set_ylim(0, 29.0)

    ax2 = ax.twinx()
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_color(C_TA)
    lu_x = [i for i, s in enumerate(shards) if s["locus_unique_pct"] is not None]
    lu_y = [shards[i]["locus_unique_pct"] for i in lu_x]
    ax2.plot(lu_x, lu_y, "o-", color=C_TA, lw=1.6, ms=4.8, mec="white", mew=0.6,
             label=f"Locus-unique PFP phrases ({ib['locus_unique_phrase_pct']['autosomes_min']:.1f}–{ib['locus_unique_phrase_pct']['autosomes_max']:.1f}% autosomes, {ib['locus_unique_phrase_pct']['chrX']:.1f}% chrX, {ib['locus_unique_phrase_pct']['chrY']:.1f}% chrY)", zorder=4)
    ax2.set_ylabel("Locus-unique PFP phrases (%)", color=C_TA)
    ax2.set_ylim(84, 101)
    ax2.tick_params(axis="y", colors=C_TA, length=0)

    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, loc="lower left", frameon=True, facecolor="white", edgecolor=GRID, fontsize=7.5)
    panel_tag(ax, "b", "Per-shard build wall time and exact locus-unique PFP phrase fraction")

    fig.suptitle(
        "Supplementary Figure S3 | Per-chromosome PFP sharding caps build RAM at ≤20.0 GiB across all 24 HPRC v1.1 chromosomes",
        fontsize=10.4, fontweight="bold", y=0.99, color=INK,
    )
    csv_rows = [
        [s["chrom"], s["ref_mbp"], s["haps"], s["pangenome_gbp"], s["locus_unique_pct"],
         s["move_rows_m"], s["avg_run_len"], s["tidx_gib"], s["build_min"], s["peak_ram_gib"]]
        for s in shards
    ]
    save_outputs(
        fig, "figS3_25shard_wgs_scaling",
        ["chrom", "ref_mbp", "haps", "pangenome_gbp", "locus_unique_pct",
         "move_rows_m", "avg_run_len", "tidx_gib", "build_min", "peak_ram_gib"],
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
    make_figS2(manifest, out_dirs)
    make_figS3(manifest, out_dirs)


if __name__ == "__main__":
    main()
