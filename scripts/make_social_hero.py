#!/usr/bin/env python3
"""
Generate a minimalist, zero-ambiguity 16:9 social launch graphic (2400x1350 PNG)
for TagAlign v2.2.0-beta directly from benchmarks/v2.2.0_results_manifest.json.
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

    # Verified chr20 HiFi & ONT timings
    ta_h1 = r_hu(h_t["tagalign_h1"]["median_wall_s"], 1)
    ta_h90 = r_hu(h_t["tagalign_h90"]["median_wall_s"], 1)
    ta_h458 = r_hu(h_t["tagalign_h458"]["median_wall_s"], 1)
    mm_h1 = r_hu(h_t["minimap2_h1"]["median_wall_s"], 1)
    vg_h90 = r_hu(h_t["vg_sampled_h90"]["median_wall_s"], 1)
    vg_h458 = r_hu(h_t["vg_sampled_h458"]["median_wall_s"], 1)
    vg_prep_90 = r_hu(m["scaling_sweep_chr20"]["derived_end_to_end_per_sample_s"]["vg_sampled_h90_prep"], 0)
    vg_prep_458 = r_hu(m["scaling_sweep_chr20"]["derived_end_to_end_per_sample_s"]["vg_sampled_h458_prep"], 0)

    ta_o1 = r_hu(o_t["tagalign_ont_h1"]["median_wall_s"], 1)
    ta_o90 = r_hu(o_t["tagalign_ont_h90"]["median_wall_s"], 1)
    ta_o458 = r_hu(o_t["tagalign_ont_h458"]["median_wall_s"], 1)

    delta_hifi = r_hu(ta_h458 - ta_h1, 1)
    delta_ont = r_hu(ta_o458 - ta_o1, 1)

    # Verified headline comparisons
    spd_vg = h_t["vg_sampled_h458"]["median_wall_s"] / h_t["tagalign_h458"]["median_wall_s"]
    spd_vg_tot = (
        h_t["vg_sampled_h458"]["median_wall_s"]
        + m["scaling_sweep_chr20"]["derived_end_to_end_per_sample_s"]["vg_sampled_h458_prep"]
    ) / h_t["tagalign_h458"]["median_wall_s"]
    ta_ram = h_t["tagalign_h458"].get("peak_rss_gib_exact", h_t["tagalign_h458"]["peak_rss_gib"])
    vg_ram = h_t["vg_sampled_h458"].get("peak_rss_gib_exact", h_t["vg_sampled_h458"]["peak_rss_gib"])
    ram_red = round((1 - ta_ram / vg_ram) * 100)

    ta_ind = h_a["small_variants"]["tagalign_h458_dv18"]["INDEL:*"]
    vg_ind = h_a["small_variants"]["vg_sampled_h458_dv18"]["INDEL:*"]
    ind_red = round((1 - (ta_ind["fn"] + ta_ind["fp"]) / (vg_ind["fn"] + vg_ind["fp"])) * 100)

    ta_tr = h_a["small_variants"]["tagalign_h458_dv18"]["INDEL:AllTandemRepeats"]
    vg_tr = h_a["small_variants"]["vg_sampled_h458_dv18"]["INDEL:AllTandemRepeats"]
    tr_red = round((1 - (ta_tr["fn"] + ta_tr["fp"]) / (vg_tr["fn"] + vg_tr["fp"])) * 100)

    ta_sv = h_a["structural_variants_v50q"]["tagalign_h458"]
    vg_sv = h_a["structural_variants_v50q"]["vg_sampled_h458"]
    sv_fp_red = round((1 - ta_sv["FP"] / vg_sv["FP"]) * 100)

    ta_wgs_min = round(ta_wgs["e2e_sorted_indexed_bam_min"])
    mm_wgs_min = round(mm_wgs["e2e_sorted_indexed_bam_min"])
    cpu_red = round((1 - ta_wgs["aligner_process"]["total_cpu_hrs"] / mm_wgs["aligner_process"]["total_cpu_hrs"]) * 100)
    ta_usd = ta_wgs["est_e2e_gcp_usd_n2_highmem_32"]
    mm_usd = mm_wgs["est_e2e_gcp_usd_n2_highmem_32"]

    # SVG scaling chart geometry (viewBox 0 0 695 385)
    x0, x1 = 58.0, 464.0
    y_top, y_bot = 42.0, 326.0
    y_max = 290.0

    def sx(h: float) -> float:
        return x0 + (h - 1.0) / (458.0 - 1.0) * (x1 - x0)

    def sy(sec: float) -> float:
        return y_bot - (sec / y_max) * (y_bot - y_top)

    x_1, x_90, x_458 = sx(1), sx(90), sx(458)
    y_ta_h1, y_ta_h90, y_ta_h458 = sy(ta_h1), sy(ta_h90), sy(ta_h458)
    y_ta_o1, y_ta_o90, y_ta_o458 = sy(ta_o1), sy(ta_o90), sy(ta_o458)
    y_mm = sy(mm_h1)
    y_vg_90, y_vg_458 = sy(vg_h90), sy(vg_h458)

    grid_lines = []
    for tick in (0, 50, 100, 150, 200, 250):
        yt = sy(tick)
        stroke = "#CBD8E0" if tick == 0 else "#ECF1F4"
        sw = "1.4" if tick == 0 else "1.0"
        grid_lines.append(
            f'<line x1="{x0:.1f}" y1="{yt:.1f}" x2="{x1+12:.1f}" y2="{yt:.1f}" stroke="{stroke}" stroke-width="{sw}"/>'
            f'<text x="{x0-12:.1f}" y="{yt+4:.1f}" text-anchor="end" font-family="DM Mono, monospace" font-size="11.5" fill="#718998">{tick}s</text>'
        )

    chart_svg = f"""<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 695 385" width="100%" height="100%">
      <text x="{x0:.1f}" y="22" font-family="DM Sans, sans-serif" font-weight="700" font-size="12.5" fill="#526875">Chromosome 20 alignment time (lower is faster)</text>
      {''.join(grid_lines)}

      <!-- X-axis ticks & labels -->
      <line x1="{x_1:.1f}" y1="{y_bot:.1f}" x2="{x_1:.1f}" y2="{y_bot+6:.1f}" stroke="#9EB2BF" stroke-width="1.3"/>
      <line x1="{x_90:.1f}" y1="{y_bot:.1f}" x2="{x_90:.1f}" y2="{y_bot+6:.1f}" stroke="#9EB2BF" stroke-width="1.3"/>
      <line x1="{x_458:.1f}" y1="{y_bot:.1f}" x2="{x_458:.1f}" y2="{y_bot+6:.1f}" stroke="#9EB2BF" stroke-width="1.3"/>
      <text x="{x_1:.1f}" y="{y_bot+22:.1f}" text-anchor="middle" font-family="DM Sans, sans-serif" font-weight="700" font-size="12.5" fill="#102735">1</text>
      <text x="{x_90:.1f}" y="{y_bot+22:.1f}" text-anchor="middle" font-family="DM Sans, sans-serif" font-weight="700" font-size="12.5" fill="#102735">90</text>
      <text x="{x_458:.1f}" y="{y_bot+22:.1f}" text-anchor="middle" font-family="DM Sans, sans-serif" font-weight="700" font-size="12.5" fill="#102735">458</text>
      <text x="{(x0+x1)/2:.1f}" y="{y_bot+46:.1f}" text-anchor="middle" font-family="DM Sans, sans-serif" font-size="12" fill="#647D8C">Indexed human haplotypes (chr20, 30× reads, 32 vCPUs)</text>

      <!-- minimap2 GRCh38 single-genome baseline -->
      <line x1="{x0:.1f}" y1="{y_mm:.1f}" x2="{x1+10:.1f}" y2="{y_mm:.1f}" stroke="#879BA8" stroke-width="1.8" stroke-dasharray="6 5"/>
      <circle cx="{x_1:.1f}" cy="{y_mm:.1f}" r="5.5" fill="#FFFFFF" stroke="#647885" stroke-width="2.4"/>
      <text x="{x1+18:.1f}" y="{y_mm-2:.1f}" font-family="DM Sans, sans-serif" font-weight="700" font-size="12.5" fill="#526875">minimap2 · HiFi</text>
      <text x="{x1+18:.1f}" y="{y_mm+14:.1f}" font-family="DM Sans, sans-serif" font-size="11.2" fill="#738A98">{mm_h1:.1f} s (1 hap · GRCh38)</text>

      <!-- vg Giraffe sampled (90 -> 458 haps, alignment only) -->
      <line x1="{x_90:.1f}" y1="{y_vg_90:.1f}" x2="{x_458:.1f}" y2="{y_vg_458:.1f}" stroke="#8B5E83" stroke-width="2.6" stroke-linecap="round"/>
      <circle cx="{x_90:.1f}" cy="{y_vg_90:.1f}" r="5" fill="#FFFFFF" stroke="#8B5E83" stroke-width="2.4"/>
      <circle cx="{x_458:.1f}" cy="{y_vg_458:.1f}" r="5.5" fill="#8B5E83"/>
      <text x="{x1+18:.1f}" y="{y_vg_458-3:.1f}" font-family="DM Sans, sans-serif" font-weight="700" font-size="12.5" fill="#7A4F73">vg Giraffe (sampled)</text>
      <text x="{x1+18:.1f}" y="{y_vg_458+13:.1f}" font-family="DM Sans, sans-serif" font-size="11.1" fill="#8B5E83">{vg_h458:.1f} s align (+{vg_prep_90:.0f}→{vg_prep_458:.0f} s prep)</text>

      <!-- Subtle highlight band under TagAlign flat curves -->
      <rect x="{x0:.1f}" y="{y_ta_o458-14:.1f}" width="{x1-x0+10:.1f}" height="{y_bot - (y_ta_o458-14):.1f}" rx="6" fill="#007B77" fill-opacity="0.045"/>

      <!-- TagAlign ONT (1 -> 90 -> 458) -->
      <polyline points="{x_1:.1f},{y_ta_o1:.1f} {x_90:.1f},{y_ta_o90:.1f} {x_458:.1f},{y_ta_o458:.1f}" fill="none" stroke="#F08932" stroke-width="3.2" stroke-linecap="round" stroke-linejoin="round"/>
      <circle cx="{x_1:.1f}" cy="{y_ta_o1:.1f}" r="4.8" fill="#F08932"/>
      <circle cx="{x_90:.1f}" cy="{y_ta_o90:.1f}" r="4.8" fill="#F08932"/>
      <circle cx="{x_458:.1f}" cy="{y_ta_o458:.1f}" r="6" fill="#F08932" stroke="#FFFFFF" stroke-width="2"/>
      <text x="{x1+18:.1f}" y="{y_ta_o458-13:.1f}" font-family="DM Sans, sans-serif" font-weight="700" font-size="13" fill="#C96512">TagAlign · ONT</text>
      <text x="{x1+18:.1f}" y="{y_ta_o458+3:.1f}" font-family="DM Mono, monospace" font-size="11.2" fill="#C96512">{ta_o1:.1f} → {ta_o458:.1f}s (+{delta_ont:.1f}s)</text>

      <!-- TagAlign HiFi (1 -> 90 -> 458) -->
      <polyline points="{x_1:.1f},{y_ta_h1:.1f} {x_90:.1f},{y_ta_h90:.1f} {x_458:.1f},{y_ta_h458:.1f}" fill="none" stroke="#007B77" stroke-width="3.6" stroke-linecap="round" stroke-linejoin="round"/>
      <circle cx="{x_1:.1f}" cy="{y_ta_h1:.1f}" r="5" fill="#007B77"/>
      <circle cx="{x_90:.1f}" cy="{y_ta_h90:.1f}" r="5" fill="#007B77"/>
      <circle cx="{x_458:.1f}" cy="{y_ta_h458:.1f}" r="6.5" fill="#007B77" stroke="#FFFFFF" stroke-width="2"/>
      <text x="{x1+18:.1f}" y="{y_ta_h458+16:.1f}" font-family="DM Sans, sans-serif" font-weight="700" font-size="13.5" fill="#006662">TagAlign · HiFi</text>
      <text x="{x1+18:.1f}" y="{y_ta_h458+32:.1f}" font-family="DM Mono, monospace" font-size="11.2" fill="#006662">{ta_h1:.1f} → {ta_h458:.1f}s (+{delta_hifi:.1f}s)</text>
    </svg>"""

    logo_uri = f"data:image/svg+xml;base64,{b64_file(ASSETS / 'tagalign-logo-light.svg')}"
    font_css = "\n".join([
        f"@font-face {{ font-family:'Lora'; font-weight:700; src:url('data:font/ttf;base64,{b64_file(FONTS/'Lora_700Bold.ttf')}') format('truetype'); }}",
        f"@font-face {{ font-family:'DM Sans'; font-weight:400; src:url('data:font/ttf;base64,{b64_file(FONTS/'DMSans_400Regular.ttf')}') format('truetype'); }}",
        f"@font-face {{ font-family:'DM Sans'; font-weight:700; src:url('data:font/ttf;base64,{b64_file(FONTS/'DMSans_700Bold.ttf')}') format('truetype'); }}",
        f"@font-face {{ font-family:'DM Mono'; font-weight:400; src:url('data:font/ttf;base64,{b64_file(FONTS/'DMMono_400Regular.ttf')}') format('truetype'); }}",
    ])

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
    background: #FFFFFF;
    font-family: 'DM Sans', sans-serif;
    color: #102735;
    display: flex;
    flex-direction: column;
    padding: 32px 44px 26px 44px;
    border-top: 6px solid #007B77;
    overflow: hidden;
  }}
  .top-row {{
    display: flex;
    align-items: center;
    justify-content: space-between;
    margin-bottom: 14px;
  }}
  .brand {{
    display: flex;
    align-items: center;
    gap: 11px;
  }}
  .brand img {{
    width: 34px;
    height: 34px;
  }}
  .brand-name {{
    font-weight: 700;
    font-size: 21px;
    letter-spacing: -0.02em;
    color: #102735;
  }}
  .ver {{
    font-family: 'DM Mono', monospace;
    font-size: 12px;
    color: #007B77;
    margin-left: 2px;
  }}
  .context {{
    font-family: 'DM Mono', monospace;
    font-size: 12px;
    color: #6B8291;
  }}
  h1 {{
    font-family: 'Lora', serif;
    font-weight: 700;
    font-size: 38px;
    line-height: 1.14;
    letter-spacing: -0.015em;
    color: #102735;
    margin-bottom: 24px;
  }}
  h1 span {{
    color: #007B77;
  }}
  .main {{
    display: grid;
    grid-template-columns: 1.48fr 1fr;
    gap: 44px;
    flex: 1;
    align-items: center;
    min-height: 0;
  }}
  .chart-wrap {{
    height: 410px;
    display: flex;
    align-items: center;
  }}
  .stats {{
    display: flex;
    flex-direction: column;
    justify-content: center;
    border-left: 1.5px solid #E5EDF1;
    padding-left: 36px;
    height: 376px;
    gap: 24px;
  }}
  .stat {{
    display: flex;
    flex-direction: column;
    gap: 5px;
  }}
  .eyebrow {{
    font-family: 'DM Mono', monospace;
    font-size: 10.8px;
    letter-spacing: 0.06em;
    text-transform: uppercase;
    color: #6B8291;
    margin-bottom: 1px;
  }}
  .stat-num {{
    font-family: 'DM Sans', sans-serif;
    font-weight: 700;
    font-size: 29px;
    line-height: 1.12;
    letter-spacing: -0.02em;
    color: #102735;
  }}
  .stat-num span {{
    color: #007B77;
  }}
  .stat-label {{
    font-size: 13.8px;
    line-height: 1.4;
    color: #4E6878;
  }}
  .stat-label strong {{
    color: #102735;
  }}
  .divider {{
    height: 1px;
    background: #EDF2F5;
    width: 100%;
  }}
  .footer {{
    margin-top: 10px;
    display: flex;
    justify-content: flex-end;
    align-items: center;
  }}
  .footer-url {{
    font-family: 'DM Mono', monospace;
    font-size: 13px;
    color: #007B77;
  }}
</style>
</head>
<body>
  <div class="top-row">
    <div class="brand">
      <img src="{logo_uri}" alt="TagAlign" />
      <span class="brand-name">TagAlign</span>
      <span class="ver">v2.2.0-beta</span>
    </div>
    <div class="context">30× HG002 · PacBio HiFi &amp; ONT R10.4.1</div>
  </div>

  <h1>Search <span>458 human haplotypes</span> almost as fast as one</h1>

  <div class="main">
    <div class="chart-wrap">
      {chart_svg}
    </div>

    <div class="stats">
      <div class="stat">
        <div class="eyebrow">Chr20 · vs. sampled vg Giraffe (458 haps)</div>
        <div class="stat-num"><span>{spd_vg:.1f}×</span> faster · <span>{ram_red}%</span> less RAM</div>
        <div class="stat-label">Alignment time on HiFi (<strong>{spd_vg_tot:.0f}×</strong> faster including sample prep).</div>
      </div>

      <div class="divider"></div>

      <div class="stat">
        <div class="eyebrow">Chr20 · Variant calling vs. sampled vg</div>
        <div class="stat-num"><span>{ind_red}%</span> fewer indel errors</div>
        <div class="stat-label"><strong>{tr_red}%</strong> fewer in tandem repeats · <strong>{sv_fp_red}%</strong> fewer SV FPs.</div>
      </div>

      <div class="divider"></div>

      <div class="stat">
        <div class="eyebrow">Whole genome · vs. linear minimap2</div>
        <div class="stat-num"><span>{ta_wgs_min}</span> vs. {mm_wgs_min} min to BAM</div>
        <div class="stat-label">90 haps vs. GRCh38 · <strong>{cpu_red}%</strong> fewer CPU-hrs · ~${ta_usd:.2f}.</div>
      </div>
    </div>
  </div>

  <div class="footer">
    <span class="footer-url">github.com/asulovar/tagalign</span>
  </div>
</body>
</html>"""

    import argparse
    import tempfile

    ap = argparse.ArgumentParser(description="Render TagAlign 16:9 launch card PNG.")
    ap.add_argument("--out", default=str(ASSETS / "tagalign_launch_card.png"))
    ap.add_argument("--copy-out", default="", help="Optional secondary copy destination.")
    args = ap.parse_args()

    out_repo = Path(args.out).resolve()
    out_repo.parent.mkdir(parents=True, exist_ok=True)

    with tempfile.TemporaryDirectory(prefix="tagalign_card_") as td:
        tmp_html = Path(td) / "tagalign_launch_card.html"
        tmp_html.write_text(html, encoding="utf-8")
        with sync_playwright() as p:
            b = p.chromium.launch(args=["--no-sandbox"])
            page = b.new_page(viewport={"width": 1200, "height": 675}, device_scale_factor=2)
            page.goto(tmp_html.as_uri(), wait_until="load")
            page.screenshot(path=str(out_repo))
            b.close()

    if args.copy_out:
        dst = Path(args.copy_out).resolve()
        dst.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(out_repo, dst)
    print(f"Rendered minimalist launch card -> {out_repo} ({out_repo.stat().st_size/1024:.1f} KiB)")


if __name__ == "__main__":
    main()
