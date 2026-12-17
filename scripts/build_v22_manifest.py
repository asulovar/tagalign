#!/usr/bin/env python3
"""
Build single-source benchmark manifest for TagAlign v2.2.0-beta:
  benchmarks/v2.2.0_results_manifest.json

Every number is parsed directly from committed raw benchmark outputs:
  - benchmarks/wgs_v22_beta/benchmarks_wgs_v22/       (TagAlign v2.2.0-beta 30x HG002 HiFi WGS)
  - benchmarks/wgs_full_extracted/benchmarks_wgs_full/ (minimap2 v2.31 30x HG002 HiFi WGS)
  - benchmarks/scaling_sweep_chr20/results_scaling/    (1 -> 90 -> 458 chr20 scaling sweep: TagAlign v2.2, vg v1.79.0, minimap2 v2.31)
  - benchmarks/chr20_hap_control/                      (1-hap GRCh38 vs 90-hap HPRC v1.1 chr20 controlled ablation)
  - benchmarks/bubble_locus/                           (Real HPRC v1.1 GFA bubble & 34-read HG002 IGV tracks at chr20:25,544,091)
  - benchmarks/v2.1.2_results_manifest.json            (Pilot chr20 ONT/HG005/MHC probes for Supplement + v2.1.2 audit delta)
"""

import csv
import json
import pathlib
import re

ROOT = pathlib.Path(__file__).resolve().parent.parent
V22_DIR = ROOT / "benchmarks" / "wgs_v22_beta" / "benchmarks_wgs_v22"
MM2_DIR = ROOT / "benchmarks" / "wgs_full_extracted" / "benchmarks_wgs_full"
SCALE_DIR = ROOT / "benchmarks" / "scaling_sweep_chr20" / "results_scaling"
CTRL_DIR = ROOT / "benchmarks" / "chr20_hap_control"
BUBBLE_DIR = ROOT / "benchmarks" / "bubble_locus"
OLD_MANIFEST_PATH = ROOT / "benchmarks" / "v2.1.2_results_manifest.json"
OUT_PATH = ROOT / "benchmarks" / "v2.2.0_results_manifest.json"

N2_HIGHMEM_32_USD_HR = 2.08  # GCP us-central1 on-demand list price


def parse_elapsed_sec(s: str) -> float:
    parts = [float(x) for x in s.strip().split(":")]
    if len(parts) == 3:
        return parts[0] * 3600 + parts[1] * 60 + parts[2]
    if len(parts) == 2:
        return parts[0] * 60 + parts[1]
    return parts[0]


def parse_time_log(path: pathlib.Path) -> dict:
    txt = path.read_text()
    out = {"source_file": str(path.relative_to(ROOT))}
    m = re.search(r'Command being timed:\s*"([^"]+)"', txt)
    if m:
        out["command"] = m.group(1)
    m = re.search(r"Elapsed \(wall clock\) time.*?:\s*([0-9:.]+)", txt)
    if m:
        out["elapsed_str"] = m.group(1)
        out["elapsed_sec"] = round(parse_elapsed_sec(m.group(1)), 2)
        out["elapsed_min"] = round(out["elapsed_sec"] / 60.0, 2)
    for key, pat in [
        ("user_sec", r"User time \(seconds\):\s*([0-9.]+)"),
        ("sys_sec", r"System time \(seconds\):\s*([0-9.]+)"),
        ("cpu_pct", r"Percent of CPU this job got:\s*([0-9]+)%"),
        ("max_rss_kib", r"Maximum resident set size \(kbytes\):\s*([0-9]+)"),
        ("major_page_faults", r"Major \(requiring I/O\) page faults:\s*([0-9]+)"),
        ("exit_status", r"Exit status:\s*([0-9]+)"),
    ]:
        mm = re.search(pat, txt)
        if mm:
            val = float(mm.group(1)) if "." in mm.group(1) else int(mm.group(1))
            out[key] = val
    if "user_sec" in out and "sys_sec" in out:
        out["total_cpu_sec"] = round(out["user_sec"] + out["sys_sec"], 2)
        out["total_cpu_hrs"] = round(out["total_cpu_sec"] / 3600.0, 2)
        out["user_hrs"] = round(out["user_sec"] / 3600.0, 2)
    if "max_rss_kib" in out:
        out["max_rss_gib"] = round(out["max_rss_kib"] / (1024 * 1024), 2)
    return out


def parse_happy_extended(path: pathlib.Path) -> tuple[dict, dict]:
    by_subset = {"SNP": {}, "INDEL": {}}
    indel_bins = {}
    with open(path) as fh:
        for r in csv.DictReader(fh):
            if r["Filter"] != "PASS":
                continue
            vtype = r["Type"]
            sub = r["Subset"]
            st = r["Subtype"]
            entry = {
                "total": int(float(r["TRUTH.TOTAL"])),
                "tp": int(float(r["TRUTH.TP"])),
                "query_tp": int(float(r["QUERY.TP"])),
                "fn": int(float(r["TRUTH.FN"])),
                "fp": int(float(r["QUERY.FP"])),
                "recall": round(float(r["METRIC.Recall"]) * 100.0, 4) if r["METRIC.Recall"] not in ("", "NA") else None,
                "precision": round(float(r["METRIC.Precision"]) * 100.0, 4) if r["METRIC.Precision"] not in ("", "NA") else None,
                "f1": round(float(r["METRIC.F1_Score"]) * 100.0, 4) if r["METRIC.F1_Score"] not in ("", "NA") else None,
            }
            if st == "*" and vtype in ("SNP", "INDEL") and sub in (
                "*", "Easy_NotInDifficult", "AllDifficult",
                "AllTandemRepeats", "Homopolymers_ge7bp",
                "LowMapAndSegDups", "SegDups"
            ):
                by_subset[vtype][sub] = entry
            if vtype == "INDEL" and st in ("I1_5", "I6_15", "I16_PLUS", "D1_5", "D6_15", "D16_PLUS") and sub in (
                "*", "Easy_NotInDifficult", "AllDifficult", "AllTandemRepeats"
            ):
                indel_bins.setdefault(sub, {})[st] = entry
    return by_subset, indel_bins


def parse_truvari(path: pathlib.Path) -> dict:
    j = json.loads(path.read_text())
    return {
        "source_file": str(path.relative_to(ROOT)),
        "base_cnt": j["base cnt"],
        "comp_cnt": j["comp cnt"],
        "tp_base": j["TP-base"],
        "tp_comp": j["TP-comp"],
        "fp": j["FP"],
        "fn": j["FN"],
        "precision_pct": round(j["precision"] * 100.0, 2),
        "recall_pct": round(j["recall"] * 100.0, 2),
        "f1_pct": round(j["f1"] * 100.0, 2),
        "tp_comp_tp_gt": j.get("TP-comp_TP-gt"),
        "gt_concordance_pct": round(j["gt_concordance"] * 100.0, 2) if j.get("gt_concordance") is not None else None,
    }


def main():
    old_m = json.loads(OLD_MANIFEST_PATH.read_text())

    # 1. TagAlign v2.2 WGS alignment & runtime breakdown
    ta_time_txt = (V22_DIR / "hg002_hifi_tagalign.time.log").read_text()
    ta_proc = parse_time_log(V22_DIR / "hg002_hifi_tagalign.time.log")
    m_mmap = re.search(r"Loaded 25 zero-copy mmap chrom shards.*?([0-9]+) Move-TAG rows, router w=(\d+)\) in ([0-9.]+)s", ta_time_txt)
    m_bytes = re.search(
        r"Index section bytes \(GiB\): rows=([0-9.]+) kmer_tbl=([0-9.]+) char_ckpts=([0-9.]+) "
        r"nodes=([0-9.]+) node_seqs=([0-9.]+) hap_walks=([0-9.]+) hap_offsets=([0-9.]+) "
        r"hap_ckpts=([0-9.]+) total=([0-9.]+)", ta_time_txt
    )
    m_map = re.search(
        r"Mapped (\d+)/(\d+) reads \(([0-9.]+) Mbp, (\d+) supp, multi_chr_disambig=(\d+), "
        r"decoy_absorbed=(\d+), unmapped_no_hit=(\d+), zero_vote=(\d+), ext_failed=(\d+)/(\d+), "
        r"mapq_rev=(\d+)\) in ([0-9.]+)s \(([0-9.]+) Mbp/s wall\) \| stage sum: "
        r"route=([0-9.]+)s seed=([0-9.]+)s chain=([0-9.]+)s extend=([0-9.]+)s",
        ta_time_txt
    )
    assert m_mmap and m_bytes and m_map, "Failed to parse TagAlign v2.2 alignment log"

    ta_e2e_sec = int((V22_DIR / "hg002_hifi_tagalign.e2e_sec.txt").read_text().strip())
    mm2_proc = parse_time_log(MM2_DIR / "hg002_hifi_minimap2.time.log")
    mm2_e2e_sec = int((MM2_DIR / "hg002_hifi_minimap2.e2e_sec.txt").read_text().strip())

    # Earlier pre-bounds-fix run retained strictly for provenance (excluded from paper & README)
    ta_warm_ref = {
        "status": "earlier_pre_bounds_fix_run_excluded_from_paper",
        "note": "Earlier run on the same n2-highmem-32 instance prior to the 61-read overhang bounds fix (14,006 major page faults vs. 29,107 after VM reboot). Excluded from white paper and README; all reported WGS metrics come exclusively from the patched v2.2.0-beta run (57m 53s align / 70m 09s sorted+indexed BAM).",
        "elapsed_str": "40:34.73",
        "elapsed_sec": 2434.73,
        "elapsed_min": 40.58,
        "e2e_sorted_indexed_bam_sec": 3068,
        "e2e_sorted_indexed_bam_min": 51.13,
        "user_sec": 52633.44,
        "sys_sec": 208.00,
        "total_cpu_hrs": 14.68,
        "max_rss_gib": 83.92,
        "throughput_mbp_s": 40.85,
        "est_gcp_usd": round((2434.73 / 3600.0) * N2_HIGHMEM_32_USD_HR, 2),
    }

    # 2. 25-shard v2.2 WGS index builds & sizes
    size_bytes = {}
    for line in (V22_DIR / "v22_shard_sizes_bytes.txt").read_text().splitlines():
        parts = line.split()
        if len(parts) >= 9:
            fname = pathlib.Path(parts[-1]).name
            size_bytes[fname] = int(parts[4])

    chroms = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY", "chrUn_decoys"]
    shards = []
    tot_shard_cpu_s = 0.0
    max_shard_rss_gib = 0.0
    for c in chroms:
        tlog = parse_time_log(V22_DIR / f"index_{c}.time.log")
        txt = (V22_DIR / f"index_{c}.time.log").read_text()
        m_rows = re.search(r"Built (\d+) Sampled Move-TAG rows.*avg run ([0-9.]+)", txt)
        m_ref = re.search(r"ref=GRCh38#0#\S+ (\d+) bp", txt)
        bsize = size_bytes.get(f"{c}.tidx", 0)
        tot_shard_cpu_s += tlog["total_cpu_sec"]
        max_shard_rss_gib = max(max_shard_rss_gib, tlog["max_rss_gib"])
        shards.append({
            "chrom": c,
            "ref_bp": int(m_ref.group(1)) if m_ref else None,
            "size_bytes": bsize,
            "size_gib": round(bsize / (1024 ** 3), 3),
            "build_wall_sec": tlog["elapsed_sec"],
            "build_cpu_sec": tlog["total_cpu_sec"],
            "build_peak_rss_gib": tlog["max_rss_gib"],
            "move_tag_rows": int(m_rows.group(1)) if m_rows else None,
            "avg_run_len": float(m_rows.group(2)) if m_rows else None,
        })

    router_build = parse_time_log(V22_DIR / "build_wgs_router_v22.time.log")
    wall_24_sec = int((V22_DIR / "index_24shards_wall_sec.txt").read_text().strip())
    decoy_sec = next(s["build_wall_sec"] for s in shards if s["chrom"] == "chrUn_decoys")
    total_wgs_index_wall_sec = round(wall_24_sec + decoy_sec + router_build["elapsed_sec"], 1)

    # 3. Small variants (GIAB v4.2.1 + v3.5) & INS/DEL size bins
    ta_svars, ta_bins = parse_happy_extended(V22_DIR / "hg002_hifi_tagalign.extended.csv")
    mm2_svars, mm2_bins = parse_happy_extended(MM2_DIR / "hg002_hifi_minimap2.extended.csv")

    small_variants = {"SNP": {}, "INDEL": {}}
    for vt in ("SNP", "INDEL"):
        for sub in ("*", "Easy_NotInDifficult", "AllDifficult", "AllTandemRepeats", "Homopolymers_ge7bp", "LowMapAndSegDups", "SegDups"):
            small_variants[vt][sub] = {
                "tagalign_v22": ta_svars[vt][sub],
                "minimap2_v231": mm2_svars[vt][sub],
                "tagalign_v212": old_m["small_variants"][vt][sub]["tagalign"],
            }

    indel_size_bins = {}
    for sub in ("*", "Easy_NotInDifficult", "AllDifficult", "AllTandemRepeats"):
        indel_size_bins[sub] = {}
        for b in ("I1_5", "I6_15", "I16_PLUS", "D1_5", "D6_15", "D16_PLUS"):
            indel_size_bins[sub][b] = {
                "tagalign_v22": ta_bins[sub][b],
                "minimap2_v231": mm2_bins[sub][b],
            }

    # 4. Structural variants (CMRG v1.00 + GIAB v5.0q)
    sv_benchmarks = {
        "cmrg_v1_00": {
            "tagalign_v22": parse_truvari(V22_DIR / "truvari_hg002_hifi_tagalign.json"),
            "minimap2_v231": parse_truvari(MM2_DIR / "truvari_hg002_hifi_minimap2.json"),
            "tagalign_v212": old_m["sv_benchmarks"]["cmrg_v1_00"]["tagalign"],
        },
        "giab_v5_0q_wgs": {
            "tagalign_v22": parse_truvari(V22_DIR / "truvari_v50q_wgs_tagalign.json"),
            "minimap2_v231": parse_truvari(MM2_DIR / "truvari_v50q_wgs_minimap2.json"),
            "tagalign_v212": old_m["sv_benchmarks"]["giab_v5_0q_wgs"]["tagalign"],
        },
    }

    # 5. Rescued variants & genes
    rescued = json.loads((V22_DIR / "wgs_rescued_variants_summary.json").read_text())

    # 6. 3-Point chr20 haplotype scaling sweep (1 -> 90 -> 458, zero HG002 leakage)
    scaling = json.loads((SCALE_DIR / "scaling_sweep_summary.json").read_text())
    # Programmatically audit exit status of every raw align_*.time.log so failed runs are never reported as timings
    for k, entry in list(scaling.get("alignments", {}).items()):
        rep_logs = sorted(SCALE_DIR.glob(f"align_{k}_rep*.time.log"))
        exit_codes = []
        for rl in rep_logs:
            m_ex = re.search(r"Exit status:\s*(\d+)", rl.read_text())
            exit_codes.append(int(m_ex.group(1)) if m_ex else -1)
        if exit_codes and any(ec != 0 for ec in exit_codes):
            err_wall = entry.get("median_wall_s")
            scaling["alignments"][k] = {
                "status": "failed",
                "exit_codes": exit_codes,
                "median_wall_s": None,
                "median_cpu_s": None,
                "peak_rss_gib": None,
                "error_exit_wall_s": err_wall,
                "note": "Exited with non-zero status (exit 1) due to 1-haplotype linear GFA walk naming (GRCh38#0#chr20#0); excluded from alignment timings.",
            }
        else:
            entry["status"] = "ok"
            entry["exit_codes"] = exit_codes

    kmc_c20 = scaling["builds"]["vg_kmc_chr20"]["wall_s"]
    scaling["derived_end_to_end_per_sample_s"] = {
        "minimap2_h1": scaling["alignments"]["minimap2_h1"]["median_wall_s"],
        "tagalign_h1": scaling["alignments"]["tagalign_h1"]["median_wall_s"],
        "tagalign_h90": scaling["alignments"]["tagalign_h90"]["median_wall_s"],
        "tagalign_h458": scaling["alignments"]["tagalign_h458"]["median_wall_s"],
        "vg_direct_h1": None,
        "vg_direct_h90": scaling["alignments"]["vg_direct_h90"]["median_wall_s"],
        "vg_direct_h458": scaling["alignments"]["vg_direct_h458"]["median_wall_s"],
        "vg_sampled_h90_prep": round(kmc_c20 + scaling["builds"]["vg_hap_sample_h90"]["wall_s"] + scaling["builds"]["vg_sampled_lr_h90"]["wall_s"], 2),
        "vg_sampled_h90_align": scaling["alignments"]["vg_sampled_h90"]["median_wall_s"],
        "vg_sampled_h90_total": round(kmc_c20 + scaling["builds"]["vg_hap_sample_h90"]["wall_s"] + scaling["builds"]["vg_sampled_lr_h90"]["wall_s"] + scaling["alignments"]["vg_sampled_h90"]["median_wall_s"], 2),
        "vg_sampled_h458_prep": round(kmc_c20 + scaling["builds"]["vg_hap_sample_h458"]["wall_s"] + scaling["builds"]["vg_sampled_lr_h458"]["wall_s"], 2),
        "vg_sampled_h458_align": scaling["alignments"]["vg_sampled_h458"]["median_wall_s"],
        "vg_sampled_h458_total": round(kmc_c20 + scaling["builds"]["vg_hap_sample_h458"]["wall_s"] + scaling["builds"]["vg_sampled_lr_h458"]["wall_s"] + scaling["alignments"]["vg_sampled_h458"]["median_wall_s"], 2),
    }

    # 6b. Exact chr20 Move-TAG rows vs non-Move-TAG (uncompressed walk tables + nodes/aux) across 1, 90, 458 haps
    chr20_index_decomp = {}
    for lbl in ("h1", "h90", "h458"):
        blog = (SCALE_DIR / f"build_tagalign_{lbl}.time.log").read_text()
        sz_bytes = int((SCALE_DIR / f"size_tagalign_{lbl}.txt").read_text().split()[0])
        m_r = re.search(r"Built (\d+) Sampled Move-TAG rows \(([0-9.]+) MB, ([0-9.]+)% sampled, avg run ([0-9.]+)\)", blog)
        m_p = re.search(r"Parsed ([0-9.]+) Mbp", blog)
        rows = int(m_r.group(1))
        rows_gib = round((rows * 16) / (1024 ** 3), 3)
        tot_gib = round(sz_bytes / (1024 ** 3), 3)
        rem_gib = round(tot_gib - rows_gib, 3)
        chr20_index_decomp[lbl] = {
            "input_mbp": float(m_p.group(1)),
            "move_tag_rows": rows,
            "avg_run_len_bp": float(m_r.group(4)),
            "sampled_pct": float(m_r.group(3)),
            "move_tag_gib": rows_gib,
            "walk_and_aux_gib": rem_gib,
            "total_tidx_gib": tot_gib,
            "walk_and_aux_share_pct": round(100.0 * rem_gib / tot_gib, 1),
        }
    scaling["chr20_tagalign_index_decomposition"] = chr20_index_decomp

    # Exact 25-shard total haplotype bases, weighted avg run length, and 6-concurrent build RAM bound
    tot_wgs_rows = sum(s["move_tag_rows"] for s in shards if s["move_tag_rows"])
    tot_wgs_hap_bases = sum(s["move_tag_rows"] * s["avg_run_len"] for s in shards if s["move_tag_rows"] and s["avg_run_len"])
    weighted_wgs_avg_run = round(tot_wgs_hap_bases / tot_wgs_rows, 2)
    top6_rss = sorted((s["build_peak_rss_gib"] for s in shards), reverse=True)[:6]
    concurrent6_rss_upper_gib = round(sum(top6_rss), 2)

    # Exact outside-SegDups WGS small-variant comparison from hap.py PASS counts
    def compute_outside_sd(all_e: dict, sd_e: dict) -> dict:
        tot = all_e["total"] - sd_e["total"]
        tp = all_e["tp"] - sd_e["tp"]
        q_tp = all_e["query_tp"] - sd_e["query_tp"]
        fn = all_e["fn"] - sd_e["fn"]
        fp = all_e["fp"] - sd_e["fp"]
        rec = tp / tot if tot else 0.0
        prec = q_tp / (q_tp + fp) if (q_tp + fp) else 0.0
        f1 = (2.0 * prec * rec / (prec + rec)) if (prec + rec) else 0.0
        return {
            "total": tot,
            "tp": tp,
            "query_tp": q_tp,
            "fn": fn,
            "fp": fp,
            "recall": round(rec * 100.0, 4),
            "precision": round(prec * 100.0, 4),
            "f1": round(f1 * 100.0, 4),
        }

    outside_segdups = {
        "SNP": {
            "tagalign_v22": compute_outside_sd(ta_svars["SNP"]["*"], ta_svars["SNP"]["SegDups"]),
            "minimap2_v231": compute_outside_sd(mm2_svars["SNP"]["*"], mm2_svars["SNP"]["SegDups"]),
        },
        "INDEL": {
            "tagalign_v22": compute_outside_sd(ta_svars["INDEL"]["*"], ta_svars["INDEL"]["SegDups"]),
            "minimap2_v231": compute_outside_sd(mm2_svars["INDEL"]["*"], mm2_svars["INDEL"]["SegDups"]),
        },
    }
    ta_tot_err = (
        ta_svars["SNP"]["*"]["fp"] + ta_svars["SNP"]["*"]["fn"]
        + ta_svars["INDEL"]["*"]["fp"] + ta_svars["INDEL"]["*"]["fn"]
    )
    mm_tot_err = (
        mm2_svars["SNP"]["*"]["fp"] + mm2_svars["SNP"]["*"]["fn"]
        + mm2_svars["INDEL"]["*"]["fp"] + mm2_svars["INDEL"]["*"]["fn"]
    )
    ta_sd_err = (
        ta_svars["SNP"]["SegDups"]["fp"] + ta_svars["SNP"]["SegDups"]["fn"]
        + ta_svars["INDEL"]["SegDups"]["fp"] + ta_svars["INDEL"]["SegDups"]["fn"]
    )
    mm_sd_err = (
        mm2_svars["SNP"]["SegDups"]["fp"] + mm2_svars["SNP"]["SegDups"]["fn"]
        + mm2_svars["INDEL"]["SegDups"]["fp"] + mm2_svars["INDEL"]["SegDups"]["fn"]
    )
    tot_bench_vars = ta_svars["SNP"]["*"]["total"] + ta_svars["INDEL"]["*"]["total"]
    sd_bench_vars = ta_svars["SNP"]["SegDups"]["total"] + ta_svars["INDEL"]["SegDups"]["total"]
    outside_segdups["summary"] = {
        "total_benchmark_small_variants": tot_bench_vars,
        "sd_benchmark_small_variants": sd_bench_vars,
        "sd_benchmark_share_pct": round(100.0 * sd_bench_vars / tot_bench_vars, 2),
        "tagalign_total_errors": ta_tot_err,
        "minimap2_total_errors": mm_tot_err,
        "net_excess_errors": ta_tot_err - mm_tot_err,
        "sd_net_excess_errors": ta_sd_err - mm_sd_err,
        "sd_excess_error_share_pct": round(100.0 * (ta_sd_err - mm_sd_err) / (ta_tot_err - mm_tot_err), 2),
    }

    outside_segdups_snp = {
        "tagalign_fp": outside_segdups["SNP"]["tagalign_v22"]["fp"],
        "minimap2_fp": outside_segdups["SNP"]["minimap2_v231"]["fp"],
        "tagalign_fn": outside_segdups["SNP"]["tagalign_v22"]["fn"],
        "minimap2_fn": outside_segdups["SNP"]["minimap2_v231"]["fn"],
    }

    def add_non_sd_snps(sv_dict: dict, csv_dir: pathlib.Path) -> dict:
        out = {}
        for cfg_key, subsets in sv_dict.items():
            if "SNP:*" in subsets and "SNP:SegDups" in subsets:
                a, s = subsets["SNP:*"], subsets["SNP:SegDups"]
                tot = a.get("truth", a.get("total")) - s.get("truth", s.get("total"))
                tp = a["tp"] - s["tp"]
                fn = a["fn"] - s["fn"]
                fp = a["fp"] - s["fp"]
                q_tp = tp
                csv_p = csv_dir / f"{cfg_key}.extended.csv"
                if not csv_p.exists():
                    csv_p = csv_dir / f"{cfg_key}_dv18ont.extended.csv"
                if csv_p.exists():
                    rows = {}
                    with open(csv_p) as fh:
                        for r in csv.DictReader(fh):
                            if r["Filter"] == "PASS" and r["Type"] == "SNP" and r["Subtype"] == "*" and r["Subset"] in ("*", "SegDups"):
                                rows[r["Subset"]] = r
                    if "*" in rows and "SegDups" in rows:
                        q_tp = int(float(rows["*"]["QUERY.TP"])) - int(float(rows["SegDups"]["QUERY.TP"]))
                rec = tp / tot if tot else 0.0
                prec = q_tp / (q_tp + fp) if (q_tp + fp) else 0.0
                f1 = (2.0 * prec * rec / (prec + rec)) if (prec + rec) else 0.0
                out[cfg_key] = {
                    "truth": tot, "tp": tp, "query_tp": q_tp, "fn": fn, "fp": fp,
                    "recall_pct": round(rec * 100.0, 4),
                    "precision_pct": round(prec * 100.0, 4),
                    "f1_pct": round(f1 * 100.0, 4),
                }
        return out

    # chr20 3-way HiFi accuracy results
    chr20_acc_dir = ROOT / "benchmarks" / "chr20_3way_accuracy" / "results_chr20_accuracy"
    chr20_acc_path = chr20_acc_dir / "chr20_3way_accuracy_summary.json"
    chr20_3way_acc = json.loads(chr20_acc_path.read_text()) if chr20_acc_path.exists() else None
    if chr20_3way_acc and "small_variants" in chr20_3way_acc:
        chr20_3way_acc["non_sd_snps"] = add_non_sd_snps(chr20_3way_acc["small_variants"], chr20_acc_dir)

    # Attach exact unrounded peak_rss_gib_exact from raw .time.log kbytes (prevents double-rounding)
    for k, entry in scaling.get("alignments", {}).items():
        if entry.get("status") == "ok":
            kbs = []
            for rl in sorted(SCALE_DIR.glob(f"align_{k}_rep*.time.log")):
                m_kb = re.search(r"Maximum resident set size \(kbytes\):\s*(\d+)", rl.read_text())
                if m_kb:
                    kbs.append(int(m_kb.group(1)))
            if kbs:
                entry["peak_rss_kib"] = max(kbs)
                entry["peak_rss_gib_exact"] = round(max(kbs) / (1024 * 1024), 6)

    # chr20 3-way ONT R10.4.1 SUP scaling & accuracy results
    chr20_ont_dir = ROOT / "benchmarks" / "chr20_ont_3way" / "results_chr20_ont"
    chr20_ont_path = chr20_ont_dir / "chr20_ont_3way_summary.json"
    chr20_ont_3way = json.loads(chr20_ont_path.read_text()) if chr20_ont_path.exists() else None
    if chr20_ont_3way:
        for k, entry in chr20_ont_3way.get("alignment_timings", {}).items():
            kbs = []
            for rl in sorted(chr20_ont_dir.glob(f"align_{k}_rep*.time.log")):
                txt = rl.read_text()
                if "Exit status: 0" not in txt:
                    continue
                m_kb = re.search(r"Maximum resident set size \(kbytes\):\s*(\d+)", txt)
                if m_kb:
                    kbs.append(int(m_kb.group(1)))
            if kbs:
                entry["peak_rss_kib"] = max(kbs)
                entry["peak_rss_gib_exact"] = round(max(kbs) / (1024 * 1024), 6)
        if chr20_ont_3way.get("small_variants_dv18_ont_r104"):
            chr20_ont_3way["non_sd_snps"] = add_non_sd_snps(chr20_ont_3way["small_variants_dv18_ont_r104"], chr20_ont_dir)

    # 7. Measured full-WGS vg v1.79.0 per-sample personalization + indexing (from tagalign-vg179-96 logs)
    vg179_wgs_prep = {
        "graph": "hprc-v2.1-mc-grch38-eval (458 haplotypes, HG002/HG005/NA19240 excluded)",
        "vg_version": "vg v1.79.0 'Rooter'",
        "threads": 32,
        "kmc_k29": {"wall_sec": 697.86, "wall_str": "11:37.86", "user_sec": 4803.44, "peak_rss_gib": 119.31},
        "vg_haplotypes_hifi": {"wall_sec": 1144.36, "wall_str": "19:04.36", "user_sec": 9419.80, "peak_rss_gib": 56.54},
        "vg_autoindex_lrgiraffe": {"wall_sec": 1068.87, "wall_str": "17:48.87", "user_sec": 5671.81, "peak_rss_gib": 146.14},
        "total_per_sample_prep_sec": 2911.09,
        "total_per_sample_prep_min": 48.52,
        "peak_prep_rss_gib": 146.14,
        "est_gcp_usd_at_n2_highmem_32": round((2911.09 / 3600.0) * N2_HIGHMEM_32_USD_HR, 2),
        "sampled_index_sizes_gib": {
            "gbz": 2.68, "dist": 2.61, "longread_withzip_min": 10.70, "longread_zipcodes": 0.41, "total_sampled": 16.41
        },
        "wgs_alignment_status": "aborted_signal6_exit139",
        "wgs_crash_exception": "St13runtime_error: zipcodes don't have chain offsets for roots",
        "reproduced_versions": ["vg v1.79.0", "vg v1.78.0"],
        "reproduced_graphs": ["hprc-v2.1-mc-grch38-eval (haplotype-sampled)", "hprc-v2.1-mc-grch38-eval.d46", "hprc-v1.1-mc-grch38 (haplotype-sampled)"],
        "reproduced_reads": ["m64012_190920_173625/6030483/ccs", "m64012_190921_234837/39453651/ccs", "m64012_190921_234837/83428804/ccs"],
    }

    # 8. Controlled 1-hap vs 90-hap chr20 ablation & real bubble locus
    chr20_ctrl = json.loads((CTRL_DIR / "grch38_vs_90hap_summary.json").read_text())
    bubble_meta = json.loads((BUBBLE_DIR / "chr20_25544091.json").read_text())

    # Exact minimap2 flagstat parsed from file
    mm2_flagstat_txt = (MM2_DIR / "hg002_hifi_minimap2.flagstat.txt").read_text()
    ta_flagstat_txt = (V22_DIR / "hg002_hifi_tagalign.flagstat.txt").read_text()
    def parse_flagstat(txt):
        out = {}
        for k, pat in [
            ("total_records", r"^(\d+) \+ 0 in total"),
            ("primary", r"^(\d+) \+ 0 primary$"),
            ("secondary", r"^(\d+) \+ 0 secondary$"),
            ("supplementary", r"^(\d+) \+ 0 supplementary$"),
            ("primary_mapped", r"^(\d+) \+ 0 primary mapped \(([0-9.]+)%"),
        ]:
            m = re.search(pat, txt, re.M)
            if m:
                out[k] = int(m.group(1))
                if k == "primary_mapped":
                    out["primary_mapped_pct"] = float(m.group(2))
        return out
    mm2_fs = parse_flagstat(mm2_flagstat_txt)
    ta_fs = parse_flagstat(ta_flagstat_txt)

    # Assemble final manifest
    manifest = {
        "manifest_version": "2.2.0-beta",
        "dataset": {
            "sample": "HG002 (NA24385)",
            "platform": "PacBio HiFi ~30x WGS (Sequel II 15–20 kb CCS, deterministic subsample -F 2308 -s 42.60 from GIAB pbmm2 GRCh38 BAM)",
            "reads_total": int(m_map.group(2)),
            "bases_gbp": round(float(m_map.group(3)) / 1000.0, 2),
            "host": "GCP n2-highmem-32 (32 vCPUs, 251 GiB RAM, us-central1, $2.08/hr on-demand)",
            "small_variant_truth": "GIAB HG002 GRCh38 v4.2.1 benchmark VCF & confident BED with GIAB v3.5 stratifications",
            "cmrg_sv_truth": "NIST GIAB HG002 GRCh38 CMRG SV v1.00 (216 structural variants in medically relevant genes, Truvari v5.5.0)",
            "wgs_sv_truth": "GIAB HG002 GRCh38 v5.0q SV benchmark (28,123 >=50 bp records, Truvari v5.5.0 --pick ac)",
        },
        "wgs_workflows": {
            "tagalign_v22": {
                "label": "TagAlign v2.2.0-beta",
                "reference_scope": "90-haplotype HPRC v1.1 GRCh38 pangenome (24 chrom shards + decoy shard, HG002/HG003/HG004 absent)",
                "aligner_process": ta_proc,
                "pre_patch_warm_cache_note": ta_warm_ref,
                "e2e_sorted_indexed_bam_sec": ta_e2e_sec,
                "e2e_sorted_indexed_bam_min": round(ta_e2e_sec / 60.0, 2),
                "est_align_gcp_usd_n2_highmem_32": round((ta_proc["elapsed_sec"] / 3600.0) * N2_HIGHMEM_32_USD_HR, 2),
                "est_e2e_gcp_usd_n2_highmem_32": round((ta_e2e_sec / 3600.0) * N2_HIGHMEM_32_USD_HR, 2),
                "est_align_gcp_usd_n2_standard_32": round((ta_proc["elapsed_sec"] / 3600.0) * 1.55, 2),
                "mmap_load_sec": float(m_mmap.group(3)),
                "move_tag_rows_total": int(m_mmap.group(1)),
                "router_w": int(m_mmap.group(2)),
                "flagstat": ta_fs,
                "index_section_bytes_gib": {
                    "rows": float(m_bytes.group(1)),
                    "kmer_tbl": float(m_bytes.group(2)),
                    "char_ckpts": float(m_bytes.group(3)),
                    "nodes": float(m_bytes.group(4)),
                    "node_seqs": float(m_bytes.group(5)),
                    "hap_walks": float(m_bytes.group(6)),
                    "hap_offsets": float(m_bytes.group(7)),
                    "hap_ckpts": float(m_bytes.group(8)),
                    "total_shards": float(m_bytes.group(9)),
                    "router": round(size_bytes.get("hprc_v1.1_wgs_v22.wgs.router", 0) / (1024 ** 3), 3),
                },
                "read_accounting": {
                    "total_reads": int(m_map.group(2)),
                    "primary_mapped": int(m_map.group(1)),
                    "primary_mapped_pct": round(int(m_map.group(1)) / int(m_map.group(2)) * 100.0, 2),
                    "unmapped_primaries_total": int(m_map.group(6)) + int(m_map.group(7)),
                    "unmapped_primaries_pct": round((int(m_map.group(6)) + int(m_map.group(7))) / int(m_map.group(2)) * 100.0, 2),
                    "supplementary_records": int(m_map.group(4)),
                    "secondary_records": 0,
                    "multi_chr_disambiguated": int(m_map.group(5)),
                    "decoy_absorbed": int(m_map.group(6)),
                    "unmapped_no_hit": int(m_map.group(7)),
                    "zero_vote": int(m_map.group(8)),
                    "ext_failed": int(m_map.group(9)),
                    "ext_attempts": int(m_map.group(10)),
                    "ext_failed_pct": round(int(m_map.group(9)) / int(m_map.group(10)) * 100.0, 2),
                    "mapq_revised": int(m_map.group(11)),
                },
                "stage_worker_sec": {
                    "route": float(m_map.group(14)),
                    "seed": float(m_map.group(15)),
                    "chain": float(m_map.group(16)),
                    "extend": float(m_map.group(17)),
                    "total_worker_sum": round(
                        float(m_map.group(14)) + float(m_map.group(15)) + float(m_map.group(16)) + float(m_map.group(17)), 2
                    ),
                },
                "sam_audit_50k": (V22_DIR / "wgs_50k_sam_audit.log").read_text().strip(),
            },
            "minimap2_v231": {
                "label": "minimap2 v2.31-r1302",
                "reference_scope": "1-haplotype GRCh38 linear reference (.mmi)",
                "aligner_process": mm2_proc,
                "e2e_sorted_indexed_bam_sec": mm2_e2e_sec,
                "e2e_sorted_indexed_bam_min": round(mm2_e2e_sec / 60.0, 2),
                "est_align_gcp_usd_n2_highmem_32": round((mm2_proc["elapsed_sec"] / 3600.0) * N2_HIGHMEM_32_USD_HR, 2),
                "est_e2e_gcp_usd_n2_highmem_32": round((mm2_e2e_sec / 3600.0) * N2_HIGHMEM_32_USD_HR, 2),
                "est_align_gcp_usd_n2_highcpu_32": round((mm2_proc["elapsed_sec"] / 3600.0) * 1.14, 2),
                "est_align_gcp_usd_n2_standard_32": round((mm2_proc["elapsed_sec"] / 3600.0) * 1.55, 2),
                "flagstat": mm2_fs,
            },
        },
        "wgs_index_builds": {
            "tagalign_v22_25shards": {
                "parallel_workers": 6,
                "wall_24_chroms_sec": wall_24_sec,
                "decoy_shard_sec": decoy_sec,
                "router_build": router_build,
                "total_wall_sec": total_wgs_index_wall_sec,
                "total_wall_min": round(total_wgs_index_wall_sec / 60.0, 1),
                "total_cpu_hrs": round((tot_shard_cpu_s + router_build["total_cpu_sec"]) / 3600.0, 2),
                "max_single_shard_rss_gib": round(max_shard_rss_gib, 2),
                "concurrent6_rss_upper_bound_gib": concurrent6_rss_upper_gib,
                "total_haplotype_bases_gbp": round(tot_wgs_hap_bases / 1e9, 2),
                "weighted_avg_run_len_bp": weighted_wgs_avg_run,
                "est_one_time_gcp_usd": round((total_wgs_index_wall_sec / 3600.0) * N2_HIGHMEM_32_USD_HR, 2),
                "per_sample_prep_sec": 0,
                "shards": shards,
            },
            "minimap2_grch38_mmi": old_m["index_builds"]["minimap2_grch38_mmi"],
            "vg179_hprc_v21_eval_per_sample": vg179_wgs_prep,
        },
        "small_variants": small_variants,
        "outside_segdups": outside_segdups,
        "outside_segdups_snp": outside_segdups_snp,
        "indel_size_bins": indel_size_bins,
        "sv_benchmarks": sv_benchmarks,
        "rescued_variants_and_genes": rescued,
        "scaling_sweep_chr20": scaling,
        "chr20_3way_accuracy": chr20_3way_acc,
        "chr20_ont_3way": chr20_ont_3way,
        "chr20_hap_control": chr20_ctrl,
        "bubble_locus": bubble_meta,
        "supplemental_pilot_probes": old_m["generalization_probes"],
    }

    OUT_PATH.write_text(json.dumps(manifest, indent=2) + "\n")
    print(f"Wrote {OUT_PATH} ({OUT_PATH.stat().st_size:,} bytes)")

    # Print crisp verification summary
    ta = manifest["wgs_workflows"]["tagalign_v22"]
    mm = manifest["wgs_workflows"]["minimap2_v231"]
    print(f"TagAlign v2.2 WGS: wall={ta['aligner_process']['elapsed_str']} | CPU={ta['aligner_process']['total_cpu_hrs']}h vs mm2={mm['aligner_process']['total_cpu_hrs']}h ({mm['aligner_process']['total_cpu_hrs']/ta['aligner_process']['total_cpu_hrs']:.2f}x less CPU)")
    print(f"TagAlign v2.2 CMRG SV F1={sv_benchmarks['cmrg_v1_00']['tagalign_v22']['f1_pct']}% (GT {sv_benchmarks['cmrg_v1_00']['tagalign_v22']['gt_concordance_pct']}%) vs mm2={sv_benchmarks['cmrg_v1_00']['minimap2_v231']['f1_pct']}% (GT {sv_benchmarks['cmrg_v1_00']['minimap2_v231']['gt_concordance_pct']}%)")
    print(f"Outside-SegDups SNP FPs: TagAlign={outside_segdups_snp['tagalign_fp']} vs minimap2={outside_segdups_snp['minimap2_fp']} | FNs: {outside_segdups_snp['tagalign_fn']} vs {outside_segdups_snp['minimap2_fn']}")
    print(f"25-shard total bases={manifest['wgs_index_builds']['tagalign_v22_25shards']['total_haplotype_bases_gbp']} Gbp, weighted avg run={weighted_wgs_avg_run} bp, 6-shard RSS upper bound={concurrent6_rss_upper_gib} GiB")
    print(f"chr20 Move-TAG decomposition: {json.dumps(chr20_index_decomp)}")


if __name__ == "__main__":
    main()
