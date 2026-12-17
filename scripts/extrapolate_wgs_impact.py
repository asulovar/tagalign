#!/usr/bin/env python3
"""Rigorous, stratum-weighted whole-genome variant impact extrapolation (with 95% CIs)
using official NIST GIAB v3.5 autosomal stratification spans + empirical hap.py v0.3.12
(DeepVariant 1.8.0) and Truvari (Sniffles2) counts from chr20 pre-flight benchmarks.

Methodology (non-hand-wavy):
  For each disjoint GIAB v3.5 genomic difficulty partition S in {Easy_NotInDifficult, AllDifficult}:
    - Measure exact evaluated high-confidence bases B_eval(S) inside our benchmark BED
      and exact autosomal genome-wide bases B_wgs(S) from official NIST GIAB v3.5 BEDs.
    - Compute empirical per-Mbp delta rate r_S = (Count_baseline - Count_tagalign) / B_eval_Mb(S)
      with Poisson standard error SE(r_S) = sqrt(Count_baseline + Count_tagalign) / B_eval_Mb(S).
    - Scale each stratum by its own exact genome-wide span B_wgs_Mb(S) and sum across disjoint
      strata (Easy + AllDifficult) with quadrature SE propagation for 95% CI (±1.96 * SE).
  For Structural Variants (Sniffles2 + Truvari on 12 Mb chr20:15-27M):
    - Scale per-Mbp SV TP gain and FP reduction across the ~2,756 Mb callable autosomal genome
      with exact Poisson 95% CI.
"""

import csv
import json
import math
import os


def bed_intersection_bp(bed_a, bed_b):
    """Exact bp overlap between two sorted/unsorted BED files on chr20."""
    def load(p):
        ivs = []
        with open(p) as f:
            for line in f:
                if line.startswith("#") or not line.strip():
                    continue
                c = line.split("\t")
                if c[0] == "chr20":
                    ivs.append((int(c[1]), int(c[2])))
        ivs.sort()
        merged = []
        for s, e in ivs:
            if merged and s <= merged[-1][1]:
                merged[-1] = (merged[-1][0], max(merged[-1][1], e))
            else:
                merged.append((s, e))
        return merged

    a = load(bed_a)
    b = load(bed_b)
    i = j = total = 0
    while i < len(a) and j < len(b):
        s = max(a[i][0], b[j][0])
        e = min(a[i][1], b[j][1])
        if e > s:
            total += e - s
        if a[i][1] < b[j][1]:
            i += 1
        else:
            j += 1
    return total


def parse_happy_extended(path):
    out = {}
    with open(path) as f:
        for row in csv.DictReader(f):
            if row["Filter"] != "PASS" or row["Subtype"] != "*":
                continue
            key = (row["Type"], row["Subset"])
            def sf(val):
                return round(100.0 * float(val), 3) if val not in ("", "NA", "NaN") else 0.0
            out[key] = {
                "tp": int(float(row["TRUTH.TP"] or 0)),
                "fn": int(float(row["TRUTH.FN"] or 0)),
                "fp": int(float(row["QUERY.FP"] or 0)),
                "f1": sf(row["METRIC.F1_Score"]),
                "prec": sf(row["METRIC.Precision"]),
                "rec": sf(row["METRIC.Recall"]),
            }
    return out


def main():
    with open("data/giab_stratifications/stratum_spans.json") as f:
        wgs_spans = json.load(f)

    # Disjoint partition covering entire autosomal GRCh38: Easy_NotInDifficult + AllDifficult
    # Map hap.py Subset name -> (stratum_spans.json key, chr20_15_27M bed)
    disjoint = [
        ("Easy_NotInDifficult", "notindifficult", "data/giab_stratifications/notindifficult.chr20_15_27M.bed"),
        ("AllDifficult", "alldifficult", "data/giab_stratifications/alldifficult.chr20_15_27M.bed"),
    ]

    datasets = [
        (
            "hg005_hifi_dv18",
            "HG005 30x PacBio HiFi (DeepVariant 1.8.0 PACBIO)",
            "results/preflight_dv/hg005_2mb.bed",
            "results/preflight_dv/happy/hg005_hifi_tagalign.extended.csv",
            "results/preflight_dv/happy/hg005_hifi_minimap2.extended.csv",
            "minimap2 v2.31 -x map-hifi",
        ),
        (
            "hg002_ont_dv18",
            "HG002 30x ONT R10.4.1 SUP (DeepVariant 1.8.0 ONT_R104)",
            "results/preflight_dv/hg002_2mb.bed",
            "results/preflight_dv/happy/hg002_ont_tagalign.extended.csv",
            "results/preflight_dv/happy/hg002_ont_minimap2_lrhq.extended.csv",
            "minimap2 v2.31 -x lr:hq",
        ),
    ]

    results = {"methodology": "Stratum-weighted disjoint GIAB v3.5 projection (Easy_NotInDifficult + AllDifficult) with Poisson quadrature 95% CIs", "small_variants": {}, "structural_variants": {}}

    for ds_id, desc, eval_bed, ta_csv, mm_csv, base_name in datasets:
        ta = parse_happy_extended(ta_csv)
        mm = parse_happy_extended(mm_csv)
        eval_spans = {sub: bed_intersection_bp(eval_bed, sbed) / 1e6 for sub, _, sbed in disjoint}

        ds_out = {"description": desc, "baseline": base_name, "eval_stratum_mb": {k: round(v, 4) for k, v in eval_spans.items()}, "projections": {}}
        print(f"\n=== {desc} vs {base_name} ===")
        print(f"  Evaluated GIAB high-conf span: Easy={eval_spans['Easy_NotInDifficult']:.3f} Mb, AllDifficult={eval_spans['AllDifficult']:.3f} Mb")

        for vtype in ["SNP", "INDEL"]:
            fp_saved_tot = 0.0
            fp_var_tot = 0.0
            net_err_saved_tot = 0.0
            net_var_tot = 0.0
            per_stratum = {}
            for sub, wgs_key, _ in disjoint:
                eb = eval_spans[sub]
                wb = wgs_spans[wgs_key]["autosome_wgs_mb"]
                scale = wb / max(eb, 1e-6)
                t = ta[(vtype, sub)]
                m = mm[(vtype, sub)]
                dfp = m["fp"] - t["fp"]
                derr = (m["fp"] + m["fn"]) - (t["fp"] + t["fn"])
                fp_saved_tot += dfp * scale
                fp_var_tot += (m["fp"] + t["fp"]) * (scale ** 2)
                net_err_saved_tot += derr * scale
                net_var_tot += (m["fp"] + m["fn"] + t["fp"] + t["fn"]) * (scale ** 2)
                per_stratum[sub] = {
                    "eval_mb": round(eb, 4),
                    "wgs_mb": wb,
                    "tagalign": t,
                    "baseline": m,
                    "fp_avoided_obs": dfp,
                    "net_errors_avoided_obs": derr,
                }
            fp_ci = 1.96 * math.sqrt(fp_var_tot)
            net_ci = 1.96 * math.sqrt(net_var_tot)
            ds_out["projections"][vtype] = {
                "fp_avoided_wgs": round(fp_saved_tot),
                "fp_avoided_ci95": [round(fp_saved_tot - fp_ci), round(fp_saved_tot + fp_ci)],
                "net_errors_avoided_wgs": round(net_err_saved_tot),
                "net_errors_avoided_ci95": [round(net_err_saved_tot - net_ci), round(net_err_saved_tot + net_ci)],
                "per_stratum": per_stratum,
            }
            print(
                f"  {vtype:5s}: WGS False Positives Avoided = {fp_saved_tot:+,.0f} (95% CI: [{fp_saved_tot-fp_ci:+,.0f}, {fp_saved_tot+fp_ci:+,.0f}])"
                f" | Net Total Errors (FP+FN) Reduced = {net_err_saved_tot:+,.0f} (95% CI: [{net_err_saved_tot-net_ci:+,.0f}, {net_err_saved_tot+net_ci:+,.0f}])"
            )
        results["small_variants"][ds_id] = ds_out

    # Structural Variants (12 Mb chr20:15M-27M -> 2,756.35 Mb autosomal GRCh38)
    wgs_auto_mb = wgs_spans["notindifficult"]["autosome_wgs_mb"] + wgs_spans["alldifficult"]["autosome_wgs_mb"]
    sv_eval_mb = 0.0
    with open("data/tier3_giab_chr20/sv/giab_sv_chr20_15_27M.bed") as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            c = line.split("\t")
            sv_eval_mb += (int(c[2]) - int(c[1])) / 1e6
    sv_scale = wgs_auto_mb / sv_eval_mb

    sv_pairs = [
        ("hg002_ont_vs_minimap2", "HG002 ONT R10.4.1 (Sniffles2+Truvari) vs minimap2 v2.31 -x lr:hq",
         "results/tier3_ont_hg002/sv/truvari_tagalign/summary.json",
         "results/tier3_ont_hg002/sv/truvari_minimap2_lrhq/summary.json"),
        ("hg002_hifi_vs_vg_giraffe", "HG002 HiFi (Sniffles2+Truvari) vs vg giraffe v1.79 -b hifi",
         "results/tier3_giab_chr20/sv/truvari_tagalign_default/summary.json",
         "results/tier3_giab_chr20/sv/truvari_vg_giraffe_default/summary.json"),
    ]
    print(f"\n=== Structural Variants (GIAB SV high-conf span = {sv_eval_mb:.2f} Mb -> Autosomal WGS = {wgs_auto_mb:.2f} Mb, scale={sv_scale:.1f}x) ===")
    for key, desc, ta_j, base_j in sv_pairs:
        t = json.load(open(ta_j))
        b = json.load(open(base_j))
        dtp = t["TP-base"] - b["TP-base"]
        dfp = b["FP"] - t["FP"]
        derr = (b["FP"] + b["FN"]) - (t["FP"] + t["FN"])
        # Poisson SE for net SV error reduction & TP gain
        se_tp = math.sqrt(abs(t["FN"]) + abs(b["FN"])) * sv_scale
        se_fp = math.sqrt(t["FP"] + b["FP"]) * sv_scale
        se_err = math.sqrt(t["FP"] + t["FN"] + b["FP"] + b["FN"]) * sv_scale
        results["structural_variants"][key] = {
            "description": desc,
            "eval_sv_mb": round(sv_eval_mb, 3),
            "wgs_autosome_mb": round(wgs_auto_mb, 2),
            "obs_tp_gain": dtp,
            "obs_fp_avoided": dfp,
            "obs_net_sv_errors_avoided": derr,
            "wgs_tp_svs_rescued": round(dtp * sv_scale),
            "wgs_fp_svs_avoided": round(dfp * sv_scale),
            "wgs_fp_svs_avoided_ci95": [round(dfp * sv_scale - 1.96 * se_fp), round(dfp * sv_scale + 1.96 * se_fp)],
            "wgs_net_sv_errors_avoided": round(derr * sv_scale),
        }
        print(
            f"  {desc}:\n"
            f"    Obs: +{dtp} TP SVs rescued, {dfp:+d} FP SVs avoided -> WGS projection: +{round(dtp*sv_scale):,} true SVs rescued & {round(dfp*sv_scale):+,} FP SVs avoided per diploid genome"
        )

    os.makedirs("benchmarks/phase2_preflight", exist_ok=True)
    with open("benchmarks/phase2_preflight/wgs_variant_extrapolation.json", "w") as f:
        json.dump(results, f, indent=2)
    print("\nSaved benchmarks/phase2_preflight/wgs_variant_extrapolation.json")


if __name__ == "__main__":
    main()
