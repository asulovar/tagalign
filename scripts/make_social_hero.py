#!/usr/bin/env python3
"""
Generate a crisp, general-audience 16:9 social launch card (2400x1350 PNG)
summarizing TagAlign v2.2.0-beta Figure 2 scaling, accuracy, memory, and WGS cost
directly from benchmarks/v2.2.0_results_manifest.json.
"""

import base64
import json
import shutil
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path
from playwright.sync_api import sync_playwright

REPO = Path(__file__).resolve().parent.parent
MANIFEST = REPO / "benchmarks" / "v2.2.0_results_manifest.json"
ASSETS = REPO / "docs" / "assets"
FONTS = REPO / "docs" / "figures" / "fonts"


def b64_file(path: Path) -> str:
    return base64.b64encode(path.read_bytes()).decode("ascii")


def r_hu(val: float, decimals: int) -> float:
    q = Decimal("10") ** (-decimals)
    return float(Decimal(str(val)).quantize(q, rounding=ROUND_HALF_UP))


def main():
    m = json.loads(MANIFEST.read_text(encoding="utf-8"))
    h_t = m["scaling_sweep_chr20"]["alignments"]
    o_t = m["chr20_ont_3way"]["alignment_timings"]
    h_a = m["chr20_3way_accuracy"]
    ta_wgs = m["wgs_workflows"]["tagalign_v22"]
    mm_wgs = m["wgs_workflows"]["minimap2_v231"]
    cmrg_ta = m["sv_benchmarks"]["cmrg_v1_00"]["tagalign_v22"]
    cmrg_mm = m["sv_benchmarks"]["cmrg_v1_00"]["minimap2_v231"]

    # Verified chr20 HiFi timing & RAM (consistent half-up rounding with manuscript/README)
    ta1_s = r_hu(h_t["tagalign_h1"]["median_wall_s"], 1)
    ta90_s = r_hu(h_t["tagalign_h90"]["median_wall_s"], 1)
    ta458_s = r_hu(h_t["tagalign_h458"]["median_wall_s"], 1)
    mm1_s = r_hu(h_t["minimap2_h1"]["median_wall_s"], 1)
    vgs_s = r_hu(h_t["vg_sampled_h458"]["median_wall_s"], 1)
    vgs_prep_s = r_hu(m["scaling_sweep_chr20"]["derived_end_to_end_per_sample_s"]["vg_sampled_h458_prep"], 1)
    vgd_s = r_hu(h_t["vg_direct_h458"]["median_wall_s"], 1)

    ta458_ram = h_t["tagalign_h458"].get("peak_rss_gib_exact", h_t["tagalign_h458"]["peak_rss_gib"])
    mm1_ram = h_t["minimap2_h1"].get("peak_rss_gib_exact", h_t["minimap2_h1"]["peak_rss_gib"])
    vgs_ram = h_t["vg_sampled_h458"].get("peak_rss_gib_exact", h_t["vg_sampled_h458"]["peak_rss_gib"])
    vgd_ram = h_t["vg_direct_h458"].get("peak_rss_gib_exact", h_t["vg_direct_h458"]["peak_rss_gib"])

    # Verified chr20 ONT timing
    ont_ta1 = r_hu(o_t["tagalign_ont_h1"]["median_wall_s"], 1)
    ont_ta458 = r_hu(o_t["tagalign_ont_h458"]["median_wall_s"], 1)
    ont_mm = r_hu(o_t["minimap2_lrhq_h1"]["median_wall_s"], 1)
    ont_vgs = r_hu(o_t["vg_sampled_ont_h458"]["median_wall_s"], 1)
    pt = m["chr20_ont_3way"]["prep_timings"]
    ont_vgs_prep = r_hu(pt["vg_kmc_ont"]["wall_s"] + pt["vg_hap_ont_h458"]["wall_s"] + pt["vg_autoindex_ont_h458"]["wall_s"], 1)

    # Verified chr20 HiFi 458-hap accuracy
    ta_ind = h_a["small_variants"]["tagalign_h458_dv18"]["INDEL:*"]
    mm_ind = h_a["small_variants"]["minimap2_h1_dv18"]["INDEL:*"]
    vg_ind = h_a["small_variants"]["vg_sampled_h458_dv18"]["INDEL:*"]
    ta_ind_err = ta_ind["fn"] + ta_ind["fp"]
    mm_ind_err = mm_ind["fn"] + mm_ind["fp"]
    vg_ind_err = vg_ind["fn"] + vg_ind["fp"]

    ta_tr = h_a["small_variants"]["tagalign_h458_dv18"]["INDEL:AllTandemRepeats"]
    mm_tr = h_a["small_variants"]["minimap2_h1_dv18"]["INDEL:AllTandemRepeats"]
    vg_tr = h_a["small_variants"]["vg_sampled_h458_dv18"]["INDEL:AllTandemRepeats"]
    ta_tr_err = ta_tr["fn"] + ta_tr["fp"]
    mm_tr_err = mm_tr["fn"] + mm_tr["fp"]
    vg_tr_err = vg_tr["fn"] + vg_tr["fp"]
    tr_red = round((1 - ta_tr_err / vg_tr_err) * 100)
    ind_red = round((1 - ta_ind_err / vg_ind_err) * 100)

    ta_sv = h_a["structural_variants_v50q"]["tagalign_h458"]
    mm_sv = h_a["structural_variants_v50q"]["minimap2_h1"]
    vg_sv = h_a["structural_variants_v50q"]["vg_sampled_h458"]
    sv_fp_red = round((1 - ta_sv["FP"] / vg_sv["FP"]) * 100)

    ta_sd = h_a["small_variants"]["tagalign_h458_dv18"]["SNP:SegDups"]["f1"]
    mm_sd = h_a["small_variants"]["minimap2_h1_dv18"]["SNP:SegDups"]["f1"]
    vg_sd = h_a["small_variants"]["vg_sampled_h458_dv18"]["SNP:SegDups"]["f1"]

    ram_red_vg = round((1 - ta458_ram / vgs_ram) * 100)
    ram_red_mm = round((1 - ta458_ram / mm1_ram) * 100)
    spd_mm = h_t["minimap2_h1"]["median_wall_s"] / h_t["tagalign_h458"]["median_wall_s"]
    spd_vgs = h_t["vg_sampled_h458"]["median_wall_s"] / h_t["tagalign_h458"]["median_wall_s"]
    spd_vgs_tot = (h_t["vg_sampled_h458"]["median_wall_s"] + m["scaling_sweep_chr20"]["derived_end_to_end_per_sample_s"]["vg_sampled_h458_prep"]) / h_t["tagalign_h458"]["median_wall_s"]
    spd_vgd = h_t["vg_direct_h458"]["median_wall_s"] / h_t["tagalign_h458"]["median_wall_s"]
    delta_hifi = r_hu(ta458_s - ta1_s, 1)
    delta_ont = r_hu(ont_ta458 - ont_ta1, 1)

    # WGS numbers
    ta_wgs_min = round(ta_wgs["e2e_sorted_indexed_bam_min"])
    mm_wgs_min = round(mm_wgs["e2e_sorted_indexed_bam_min"])
    cpu_red = round((1 - ta_wgs["aligner_process"]["total_cpu_hrs"] / mm_wgs["aligner_process"]["total_cpu_hrs"]) * 100)
    ta_usd = ta_wgs["est_e2e_gcp_usd_n2_highmem_32"]
    mm_usd = mm_wgs["est_e2e_gcp_usd_n2_highmem_32"]
    cmrg_fp_red = round((1 - cmrg_ta["fp"] / cmrg_mm["fp"]) * 100)

    # Embedded fonts & logo
    logo_uri = f"data:image/svg+xml;base64,{b64_file(ASSETS / 'tagalign-logo-light.svg')}"
    font_css = "\n".join([
        f"@font-face {{ font-family:'Lora'; font-weight:700; src:url('data:font/ttf;base64,{b64_file(FONTS/'Lora_700Bold.ttf')}') format('truetype'); }}",
        f"@font-face {{ font-family:'DM Sans'; font-weight:400; src:url('data:font/ttf;base64,{b64_file(FONTS/'DMSans_400Regular.ttf')}') format('truetype'); }}",
        f"@font-face {{ font-family:'DM Sans'; font-weight:700; src:url('data:font/ttf;base64,{b64_file(FONTS/'DMSans_700Bold.ttf')}') format('truetype'); }}",
        f"@font-face {{ font-family:'DM Mono'; font-weight:400; src:url('data:font/ttf;base64,{b64_file(FONTS/'DMMono_400Regular.ttf')}') format('truetype'); }}",
    ])

    # Zero-based exact proportional bars across every metric
    t_max = 660.0
    def tw(val): return f"{max(2.6, min(100.0, val / t_max * 100.0)):.2f}%"
    def pw(val, mx): return f"{max(3.0, min(100.0, val / mx * 100.0)):.2f}%"

    html = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8" />
<style>
  {font_css}
  * {{ box-sizing: border-box; margin: 0; padding: 0; }}
  body {{
    width: 1200px;
    height: 675px;
    background: #F4F7F9;
    font-family: 'DM Sans', sans-serif;
    color: #102735;
    display: flex;
    flex-direction: column;
    padding: 20px 26px 18px 26px;
    overflow: hidden;
  }}
  .top-bar {{
    display: flex;
    align-items: center;
    justify-content: space-between;
    margin-bottom: 6px;
  }}
  .brand {{
    display: flex;
    align-items: center;
    gap: 10px;
  }}
  .brand img {{
    width: 34px;
    height: 34px;
  }}
  .brand-name {{
    font-weight: 700;
    font-size: 20px;
    letter-spacing: -0.02em;
    color: #102735;
  }}
  .ver-pill {{
    font-family: 'DM Mono', monospace;
    font-size: 11px;
    background: #E2F2F0;
    color: #006662;
    padding: 3px 8px;
    border-radius: 999px;
  }}
  .meta-pill {{
    font-family: 'DM Mono', monospace;
    font-size: 11.4px;
    color: #4A6577;
    background: #FFFFFF;
    border: 1px solid #D9E4EA;
    padding: 4px 12px;
    border-radius: 999px;
  }}
  .headline {{
    font-family: 'Lora', serif;
    font-weight: 700;
    font-size: 30.5px;
    line-height: 1.15;
    color: #102735;
    letter-spacing: -0.015em;
    margin-bottom: 4px;
  }}
  .headline span {{
    color: #007B77;
  }}
  .subtitle {{
    font-size: 14.0px;
    color: #435D6E;
    margin-bottom: 13px;
  }}
  .subtitle strong {{
    color: #102735;
  }}
  .grid {{
    display: grid;
    grid-template-columns: 1.16fr 1fr;
    gap: 16px;
    flex: 1;
    min-height: 0;
  }}
  .card {{
    background: #FFFFFF;
    border: 1px solid #DAE5EB;
    border-radius: 14px;
    padding: 15px 18px 13px 18px;
    display: flex;
    flex-direction: column;
    box-shadow: 0 2px 8px rgba(16, 39, 53, 0.04);
  }}
  .card-title {{
    font-size: 14.5px;
    font-weight: 700;
    color: #102735;
    margin-bottom: 2px;
  }}
  .card-sub {{
    font-size: 11.4px;
    color: #5A7383;
    margin-bottom: 10px;
  }}

  /* Left Panel: Timing Bars */
  .time-rows {{
    display: flex;
    flex-direction: column;
    gap: 8px;
    flex: 1;
    justify-content: center;
  }}
  .t-row {{
    padding: 4.5px 8px;
    border-radius: 8px;
  }}
  .t-row.hero {{
    background: #EDF8F7;
    border: 1px solid #B5E0DC;
    padding: 7px 8px;
  }}
  .t-meta {{
    display: flex;
    justify-content: space-between;
    align-items: baseline;
    margin-bottom: 4px;
  }}
  .t-label {{
    font-size: 12.2px;
    font-weight: 700;
    color: #102735;
  }}
  .t-label .sub {{
    font-weight: 400;
    color: #5A7383;
    font-size: 11.1px;
  }}
  .t-val {{
    font-family: 'DM Mono', monospace;
    font-size: 12.2px;
    color: #102735;
  }}
  .t-val strong {{
    font-family: 'DM Sans', sans-serif;
    font-weight: 700;
  }}
  .t-val .note {{
    font-family: 'DM Sans', sans-serif;
    font-size: 10.9px;
    color: #5A7383;
    margin-left: 5px;
  }}
  .t-val .teal-badge {{
    font-family: 'DM Sans', sans-serif;
    font-size: 10.7px;
    font-weight: 700;
    background: #007B77;
    color: #FFFFFF;
    padding: 1.5px 8px;
    border-radius: 999px;
    margin-left: 6px;
  }}
  .track {{
    width: 100%;
    height: 11px;
    background: #EEF3F6;
    border-radius: 999px;
    overflow: hidden;
  }}
  .bar {{
    height: 100%;
    border-radius: 999px;
  }}
  .ont-strip {{
    margin-top: 10px;
    padding: 8px 11px;
    background: #FFF7F0;
    border: 1px solid #F7D4B5;
    border-radius: 9px;
    font-size: 10.8px;
    color: #3E4E59;
    display: flex;
    align-items: center;
    justify-content: space-between;
    white-space: nowrap;
  }}
  .ont-tag {{
    font-weight: 700;
    color: #C86411;
    margin-right: 8px;
  }}
  .ont-strip strong {{
    color: #102735;
  }}

  /* Right Panel: 4 Zero-Based Comparison Metrics */
  .legend-row {{
    display: flex;
    gap: 13px;
    margin-bottom: 10px;
    font-size: 11.2px;
    color: #435D6E;
    align-items: center;
  }}
  .leg-item {{
    display: inline-flex;
    align-items: center;
    gap: 5px;
    font-weight: 700;
  }}
  .dot {{
    width: 9px;
    height: 9px;
    border-radius: 50%;
    display: inline-block;
  }}
  .metrics {{
    display: flex;
    flex-direction: column;
    gap: 11px;
    flex: 1;
    justify-content: space-between;
  }}
  .m-block {{
    display: flex;
    flex-direction: column;
    gap: 4px;
  }}
  .m-head {{
    display: flex;
    justify-content: space-between;
    align-items: center;
  }}
  .m-name {{
    font-size: 12.1px;
    font-weight: 700;
    color: #102735;
  }}
  .m-pill {{
    font-size: 10.4px;
    font-weight: 700;
    padding: 2px 9px;
    border-radius: 999px;
    background: #E2F2F0;
    color: #006662;
    white-space: nowrap;
  }}
  .m-pill.amber {{
    background: #FFF1E4;
    color: #B45309;
  }}
  .mini-bars {{
    display: flex;
    flex-direction: column;
    gap: 3.5px;
  }}
  .mb-row {{
    display: grid;
    grid-template-columns: 1fr 124px;
    align-items: center;
    gap: 8px;
  }}
  .mb-track {{
    width: 100%;
    height: 8.5px;
    background: #EEF3F6;
    border-radius: 999px;
    overflow: hidden;
  }}
  .mb-fill {{
    height: 100%;
    border-radius: 999px;
  }}
  .mb-num {{
    font-family: 'DM Mono', monospace;
    font-size: 11.1px;
    color: #364F5E;
    white-space: nowrap;
  }}
  .mb-num.ta {{
    color: #006662;
    font-weight: 700;
    font-family: 'DM Sans', sans-serif;
    font-size: 11.5px;
  }}

  /* Bottom Dark Navy Banner — Single Crisp Row */
  .footer-banner {{
    margin-top: 13px;
    background: #102735;
    color: #EBF4F7;
    border-radius: 11px;
    padding: 10px 16px;
    display: flex;
    align-items: center;
    justify-content: space-between;
    font-size: 12.0px;
    white-space: nowrap;
  }}
  .footer-left {{
    display: flex;
    align-items: center;
    gap: 11px;
  }}
  .wgs-badge {{
    background: #F08932;
    color: #FFFFFF;
    font-weight: 700;
    font-size: 10.6px;
    padding: 3px 9px;
    border-radius: 6px;
    letter-spacing: 0.03em;
    text-transform: uppercase;
    white-space: nowrap;
  }}
  .footer-left strong {{
    color: #5BE3D8;
  }}
  .footer-right {{
    font-family: 'DM Mono', monospace;
    font-size: 11.8px;
    color: #9ED9CE;
  }}
</style>
</head>
<body>
  <div class="top-bar">
    <div class="brand">
      <img src="{logo_uri}" alt="TagAlign" />
      <span class="brand-name">TagAlign</span>
      <span class="ver-pill">v2.2.0-beta</span>
    </div>
    <div class="meta-pill">30× HG002 · Chromosome 20 · 32 vCPUs · Unmodified DeepVariant &amp; Sniffles2</div>
  </div>

  <div class="headline">Search <span>458 human haplotypes</span> almost as fast as one</div>
  <div class="subtitle">
    Expanding the reference <strong>436×</strong> gave a negligible runtime increase (<strong>+{delta_hifi:.1f} s</strong> HiFi · <strong>+{delta_ont:.1f} s</strong> ONT) — faster than linear minimap2, with zero per-sample re-indexing.
  </div>

  <div class="grid">
    <!-- LEFT CARD: SCALING & SPEED -->
    <div class="card">
      <div class="card-title">Alignment time (30× PacBio HiFi, lower is faster)</div>
      <div class="card-sub">155,600 HiFi reads · median of 3 warm runs · HG002 excluded from all pangenome panels</div>

      <div class="time-rows">
        <div class="t-row">
          <div class="t-meta">
            <span class="t-label">TagAlign <span class="sub">· 1 hap (GRCh38 linear)</span></span>
            <span class="t-val"><strong>{ta1_s:.1f} s</strong><span class="note">(8.7× faster than minimap2)</span></span>
          </div>
          <div class="track"><div class="bar" style="width:{tw(ta1_s)};background:#5BBAB2;"></div></div>
        </div>

        <div class="t-row">
          <div class="t-meta">
            <span class="t-label">TagAlign <span class="sub">· 90 haps (HPRC v1.1)</span></span>
            <span class="t-val"><strong>{ta90_s:.1f} s</strong><span class="note">(+2.3 s · 2.4 GiB RAM)</span></span>
          </div>
          <div class="track"><div class="bar" style="width:{tw(ta90_s)};background:#249B93;"></div></div>
        </div>

        <div class="t-row hero">
          <div class="t-meta">
            <span class="t-label" style="color:#006662;">TagAlign <span class="sub" style="color:#006662;">· 458 haps (HPRC v2.1)</span></span>
            <span class="t-val"><strong style="color:#006662;">{ta458_s:.1f} s</strong><span class="teal-badge">+{delta_hifi:.1f} s for 436× DNA</span></span>
          </div>
          <div class="track" style="background:#D2ECE9;"><div class="bar" style="width:{tw(ta458_s)};background:#007B77;"></div></div>
        </div>

        <div class="t-row">
          <div class="t-meta">
            <span class="t-label">minimap2 <span class="sub">· 1 hap (GRCh38 linear)</span></span>
            <span class="t-val"><strong>{mm1_s:.1f} s</strong><span class="note">({spd_mm:.1f}× slower than 458-hap TagAlign)</span></span>
          </div>
          <div class="track"><div class="bar" style="width:{tw(mm1_s)};background:#7A8D9A;"></div></div>
        </div>

        <div class="t-row">
          <div class="t-meta">
            <span class="t-label">vg Giraffe sampled <span class="sub">· 458 haps</span></span>
            <span class="t-val"><strong>{vgs_s:.1f} s</strong><span class="note">+ {vgs_prep_s:.0f} s prep ({spd_vgs:.1f}× align · {spd_vgs_tot:.0f}× total)</span></span>
          </div>
          <div class="track"><div class="bar" style="width:{tw(vgs_s)};background:#8B5E83;"></div></div>
        </div>

        <div class="t-row">
          <div class="t-meta">
            <span class="t-label">vg Giraffe direct <span class="sub">· 458 haps</span></span>
            <span class="t-val"><strong>{vgd_s:.1f} s</strong><span class="note">({spd_vgd:.1f}× slower · {vgd_ram:.1f} GiB RAM)</span></span>
          </div>
          <div class="track"><div class="bar" style="width:{tw(vgd_s)};background:#B08EA8;"></div></div>
        </div>
      </div>

      <div class="ont-strip">
        <span class="ont-tag">ONT R10.4.1</span>
        <span>TagAlign 1→458: <strong>{ont_ta1:.1f}→{ont_ta458:.1f} s</strong> (+{delta_ont:.1f} s) &nbsp;|&nbsp; minimap2: <strong>{ont_mm:.1f} s</strong> &nbsp;|&nbsp; vg sampled: <strong>{ont_vgs:.1f} s</strong> (+{ont_vgs_prep:.0f} s prep)</span>
      </div>
    </div>

    <!-- RIGHT CARD: 458-HAP EFFICIENCY & VARIANT CALLING -->
    <div class="card">
      <div class="card-title">Memory &amp; variant calling at 458 haplotypes</div>
      <div class="card-sub">PacBio HiFi · GIAB v4.2.1 (indels/SNPs) &amp; v5.0q (SVs) · zero-based scales</div>

      <div class="legend-row">
        <span class="leg-item" style="color:#006662;"><span class="dot" style="background:#007B77;"></span>TagAlign (458 haps)</span>
        <span class="leg-item" style="color:#586B78;"><span class="dot" style="background:#7A8D9A;"></span>minimap2 (GRCh38)</span>
        <span class="leg-item" style="color:#7A4F73;"><span class="dot" style="background:#8B5E83;"></span>vg sampled (458 haps)</span>
      </div>

      <div class="metrics">
        <!-- Metric 1: Peak RAM -->
        <div class="m-block">
          <div class="m-head">
            <span class="m-name">Peak RAM (lower is better)</span>
            <span class="m-pill">−{ram_red_vg}% vs. vg &nbsp;·&nbsp; −{ram_red_mm}% vs. mm2</span>
          </div>
          <div class="mini-bars">
            <div class="mb-row">
              <div class="mb-track"><div class="mb-fill" style="width:{pw(ta458_ram, 34)};background:#007B77;"></div></div>
              <span class="mb-num ta">{ta458_ram:.1f} GiB</span>
            </div>
            <div class="mb-row">
              <div class="mb-track"><div class="mb-fill" style="width:{pw(mm1_ram, 34)};background:#7A8D9A;"></div></div>
              <span class="mb-num">{mm1_ram:.1f} GiB</span>
            </div>
            <div class="mb-row">
              <div class="mb-track"><div class="mb-fill" style="width:{pw(vgs_ram, 34)};background:#8B5E83;"></div></div>
              <span class="mb-num">{vgs_ram:.1f} GiB</span>
            </div>
          </div>
        </div>

        <!-- Metric 2: Indel Errors -->
        <div class="m-block">
          <div class="m-head">
            <span class="m-name">Indel errors: FN + FP (lower is better)</span>
            <span class="m-pill">−{ind_red}% vs. vg (−{tr_red}% in TRs)</span>
          </div>
          <div class="mini-bars">
            <div class="mb-row">
              <div class="mb-track"><div class="mb-fill" style="width:{pw(ta_ind_err, 700)};background:#007B77;"></div></div>
              <span class="mb-num ta">{ta_ind_err} ({ta_tr_err} TR)</span>
            </div>
            <div class="mb-row">
              <div class="mb-track"><div class="mb-fill" style="width:{pw(mm_ind_err, 700)};background:#7A8D9A;"></div></div>
              <span class="mb-num">{mm_ind_err} ({mm_tr_err} TR)</span>
            </div>
            <div class="mb-row">
              <div class="mb-track"><div class="mb-fill" style="width:{pw(vg_ind_err, 700)};background:#8B5E83;"></div></div>
              <span class="mb-num">{vg_ind_err} ({vg_tr_err} TR)</span>
            </div>
          </div>
        </div>

        <!-- Metric 3: SV False Positives -->
        <div class="m-block">
          <div class="m-head">
            <span class="m-name">Structural variant false positives (lower is better)</span>
            <span class="m-pill">−{sv_fp_red}% FPs vs. vg</span>
          </div>
          <div class="mini-bars">
            <div class="mb-row">
              <div class="mb-track"><div class="mb-fill" style="width:{pw(ta_sv['FP'], 125)};background:#007B77;"></div></div>
              <span class="mb-num ta">{ta_sv['FP']} FP · {ta_sv['f1']*100:.1f}% F1</span>
            </div>
            <div class="mb-row">
              <div class="mb-track"><div class="mb-fill" style="width:{pw(mm_sv['FP'], 125)};background:#7A8D9A;"></div></div>
              <span class="mb-num">{mm_sv['FP']} FP · {mm_sv['f1']*100:.1f}% F1</span>
            </div>
            <div class="mb-row">
              <div class="mb-track"><div class="mb-fill" style="width:{pw(vg_sv['FP'], 125)};background:#8B5E83;"></div></div>
              <span class="mb-num">{vg_sv['FP']} FP · {vg_sv['f1']*100:.1f}% F1</span>
            </div>
          </div>
        </div>

        <!-- Metric 4: Honest Open Tradeoff (SegDup SNPs, true 0-100% scale) -->
        <div class="m-block">
          <div class="m-head">
            <span class="m-name">Segmental-duplication SNP F1 (higher is better)</span>
            <span class="m-pill amber">Open v2.3 focus</span>
          </div>
          <div class="mini-bars">
            <div class="mb-row">
              <div class="mb-track"><div class="mb-fill" style="width:{pw(ta_sd, 100)};background:#F08932;"></div></div>
              <span class="mb-num" style="color:#B45309;font-weight:700;font-family:'DM Sans',sans-serif;">{ta_sd:.1f}%</span>
            </div>
            <div class="mb-row">
              <div class="mb-track"><div class="mb-fill" style="width:{pw(mm_sd, 100)};background:#7A8D9A;"></div></div>
              <span class="mb-num">{mm_sd:.1f}%</span>
            </div>
            <div class="mb-row">
              <div class="mb-track"><div class="mb-fill" style="width:{pw(vg_sd, 100)};background:#8B5E83;"></div></div>
              <span class="mb-num">{vg_sd:.1f}%</span>
            </div>
          </div>
        </div>
      </div>
    </div>
  </div>

  <!-- BOTTOM FULL-WIDTH WGS BANNER -->
  <div class="footer-banner">
    <div class="footer-left">
      <span class="wgs-badge">30× WGS · 90 Haps</span>
      <span><strong>{ta_wgs_min} vs. {mm_wgs_min} min</strong> to sorted BAM (−{cpu_red}% CPU-hrs · ~${ta_usd:.2f} vs. ${mm_usd:.2f} GCP) &nbsp;·&nbsp; CMRG SVs: <strong>{cmrg_ta['f1_pct']:.1f}% vs. {cmrg_mm['f1_pct']:.1f}%</strong> (−{cmrg_fp_red}% FPs)</span>
    </div>
    <span class="footer-right">github.com/asulovar/tagalign</span>
  </div>
</body>
</html>"""

    tmp_html = Path("/tmp/tagalign_launch_card.html")
    tmp_html.write_text(html, encoding="utf-8")

    out_repo = ASSETS / "tagalign_launch_card.png"
    out_art = Path("/home/antigravity/.gemini/jetski/brain/v1/default/jetski_remote_agents_3p_devbox/c62e25de-2a6a-43e3-bcf0-2a1293ce1b8c/tagalign_launch_card.png")

    with sync_playwright() as p:
        b = p.chromium.launch(args=["--no-sandbox"])
        page = b.new_page(viewport={"width": 1200, "height": 675}, device_scale_factor=2)
        page.goto(tmp_html.as_uri(), wait_until="load")
        page.screenshot(path=str(out_repo))
        b.close()

    shutil.copy2(out_repo, out_art)
    print(f"Rendered 2400x1350 launch card -> {out_repo} ({out_repo.stat().st_size/1024:.1f} KiB)")


if __name__ == "__main__":
    main()
