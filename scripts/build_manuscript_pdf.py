#!/usr/bin/env python3
"""
Render docs/manuscript.md into a print-ready Technical White Paper PDF using
Playwright + Chromium with native MathML/HTML math typography, bundled OFL
editorial fonts (Lora, DM Sans, DM Mono), and embedded high-DPI figures.
Zero external network dependencies (100% offline reproducible).
"""

import argparse
import base64
import html
import os
import re
from pathlib import Path
from playwright.sync_api import sync_playwright

# Exact display equation MathML renderings (matching docs/manuscript.md)
DISPLAY_EQUATIONS = {
    r"(j,u)=(d_i,\ \omega_i+o).\tag{1}": (
        '<div class="eq-block"><div class="eq-body">'
        '<math display="block" xmlns="http://www.w3.org/1998/Math/MathML">'
        '<mrow>'
        '<mo>(</mo><mi>j</mi><mo>,</mo><mspace width="0.18em"/><mi>u</mi><mo>)</mo>'
        '<mo>=</mo>'
        '<mo>(</mo><msub><mi>d</mi><mi>i</mi></msub><mo>,</mo><mspace width="0.28em"/>'
        '<msub><mi>&#x03C9;</mi><mi>i</mi></msub><mo>+</mo><mi>o</mi><mo>)</mo><mo>.</mo>'
        '</mrow></math>'
        '</div><span class="eq-num">(1)</span></div>'
    ),
    r"D_h=|\Delta t-\Delta q|,\qquad D_r=|\Delta r-\Delta q|,\qquad D_p=\bigl||\Delta p|-\Delta q\bigr|.": (
        '<div class="eq-block"><div class="eq-body">'
        '<math display="block" xmlns="http://www.w3.org/1998/Math/MathML">'
        '<mrow>'
        '<msub><mi>D</mi><mi>h</mi></msub><mo>=</mo>'
        '<mo>|</mo><mi>&#x0394;</mi><mi>t</mi><mo>&#x2212;</mo><mi>&#x0394;</mi><mi>q</mi><mo>|</mo><mo>,</mo>'
        '<mspace width="1.6em"/>'
        '<msub><mi>D</mi><mi>r</mi></msub><mo>=</mo>'
        '<mo>|</mo><mi>&#x0394;</mi><mi>r</mi><mo>&#x2212;</mo><mi>&#x0394;</mi><mi>q</mi><mo>|</mo><mo>,</mo>'
        '<mspace width="1.6em"/>'
        '<msub><mi>D</mi><mi>p</mi></msub><mo>=</mo>'
        '<mo>|</mo><mo>|</mo><mi>&#x0394;</mi><mi>p</mi><mo>|</mo><mo>&#x2212;</mo><mi>&#x0394;</mi><mi>q</mi><mo>|</mo><mo>.</mo>'
        '</mrow></math>'
        '</div></div>'
    ),
    r"\delta_{ji}=\begin{cases}D_h & h_i=h_j,\quad 0<\Delta t\le 120{,}000,\\D_r & h_i=h_j,\quad \Delta t=0\ \text{or}\ \Delta t>120{,}000,\\\min(D_r,D_p) & \text{otherwise}.\end{cases}\tag{2}": (
        '<div class="eq-block"><div class="eq-body">'
        '<math display="block" xmlns="http://www.w3.org/1998/Math/MathML">'
        '<mrow>'
        '<msub><mi>&#x03B4;</mi><mrow><mi>j</mi><mi>i</mi></mrow></msub><mo>=</mo>'
        '<mrow><mo stretchy="true" fence="true" symmetric="true">{</mo>'
        '<mtable columnalign="left left" columnspacing="1.4em" rowspacing="0.35em">'
        '<mtr>'
        '<mtd><msub><mi>D</mi><mi>h</mi></msub></mtd>'
        '<mtd><mrow><msub><mi>h</mi><mi>i</mi></msub><mo>=</mo><msub><mi>h</mi><mi>j</mi></msub><mo>,</mo>'
        '<mspace width="0.8em"/><mn>0</mn><mo>&lt;</mo><mi>&#x0394;</mi><mi>t</mi><mo>&#x2264;</mo><mn>120,000</mn><mo>,</mo></mrow></mtd>'
        '</mtr>'
        '<mtr>'
        '<mtd><msub><mi>D</mi><mi>r</mi></msub></mtd>'
        '<mtd><mrow><msub><mi>h</mi><mi>i</mi></msub><mo>=</mo><msub><mi>h</mi><mi>j</mi></msub><mo>,</mo>'
        '<mspace width="0.8em"/><mi>&#x0394;</mi><mi>t</mi><mo>=</mo><mn>0</mn>'
        '<mtext>&#xA0;or&#xA0;</mtext><mi>&#x0394;</mi><mi>t</mi><mo>&gt;</mo><mn>120,000</mn><mo>,</mo></mrow></mtd>'
        '</mtr>'
        '<mtr>'
        '<mtd><mrow><mi>min</mi><mo>(</mo><msub><mi>D</mi><mi>r</mi></msub><mo>,</mo><mspace width="0.18em"/><msub><mi>D</mi><mi>p</mi></msub><mo>)</mo></mrow></mtd>'
        '<mtd><mtext>otherwise.</mtext></mtd>'
        '</mtr>'
        '</mtable></mrow>'
        '</mrow></math>'
        '</div><span class="eq-num">(2)</span></div>'
    ),
    r"F_i=w_i+\max\!\left\{0,\ \max_{j\in N_i}\bigl[F_j-c_{ji}+4\,\mathbf{1}_{h_i=h_j}-\beta_i(\delta_{ji})\bigr]\right\}.\tag{3}": (
        '<div class="eq-block"><div class="eq-body">'
        '<math display="block" xmlns="http://www.w3.org/1998/Math/MathML">'
        '<mrow>'
        '<msub><mi>F</mi><mi>i</mi></msub><mo>=</mo><msub><mi>w</mi><mi>i</mi></msub><mo>+</mo>'
        '<mi>max</mi><mo>{</mo><mn>0</mn><mo>,</mo><mspace width="0.45em"/>'
        '<munder><mi>max</mi><mrow><mi>j</mi><mo>&#x2208;</mo><msub><mi>N</mi><mi>i</mi></msub></mrow></munder>'
        '<mo>[</mo><msub><mi>F</mi><mi>j</mi></msub><mo>&#x2212;</mo><msub><mi>c</mi><mrow><mi>j</mi><mi>i</mi></mrow></msub>'
        '<mo>+</mo><mn>4</mn><mspace width="0.14em"/>'
        '<msub><mn mathvariant="bold">1</mn><mrow><msub><mi>h</mi><mi>i</mi></msub><mo>=</mo><msub><mi>h</mi><mi>j</mi></msub></mrow></msub>'
        '<mo>&#x2212;</mo><msub><mi>&#x03B2;</mi><mi>i</mi></msub><mo>(</mo><msub><mi>&#x03B4;</mi><mrow><mi>j</mi><mi>i</mi></mrow></msub><mo>)</mo>'
        '<mo>]</mo><mo>}</mo><mo>.</mo>'
        '</mrow></math>'
        '</div><span class="eq-num">(3)</span></div>'
    ),
    r"Q_0=\operatorname{round}\!\left(60\,\frac{\max(0,S_1-S_2)}{S_1}\,\mu_{\mathrm{id}}(I)\,\mu_{\mathrm{clip}}(f)\right).\tag{4}": (
        '<div class="eq-block"><div class="eq-body">'
        '<math display="block" xmlns="http://www.w3.org/1998/Math/MathML">'
        '<mrow>'
        '<msub><mi>Q</mi><mn>0</mn></msub><mo>=</mo>'
        '<mtext>round</mtext><mo>(</mo>'
        '<mn>60</mn><mspace width="0.18em"/>'
        '<mfrac><mrow><mi>max</mi><mo>(</mo><mn>0</mn><mo>,</mo><msub><mi>S</mi><mn>1</mn></msub><mo>&#x2212;</mo><msub><mi>S</mi><mn>2</mn></msub><mo>)</mo></mrow><msub><mi>S</mi><mn>1</mn></msub></mfrac>'
        '<mspace width="0.2em"/><msub><mi>&#x03BC;</mi><mtext>id</mtext></msub><mo>(</mo><mi>I</mi><mo>)</mo>'
        '<mspace width="0.18em"/><msub><mi>&#x03BC;</mi><mtext>clip</mtext></msub><mo>(</mo><mi>f</mi><mo>)</mo>'
        '<mo>)</mo><mo>.</mo>'
        '</mrow></math>'
        '</div><span class="eq-num">(4)</span></div>'
    ),
}


def normalize_eq_key(expr: str) -> str:
    """Collapse internal line breaks cleanly so multi-line $$ blocks match robustly."""
    return "".join(line.strip() for line in expr.strip().splitlines())


def latex_inline_to_html(expr: str) -> str:
    """Convert inline LaTeX math expressions cleanly to semantic HTML math spans."""
    s = expr.strip()

    exact_map = {
        r"k": "<i>k</i>",
        r"r": "<i>r</i>",
        r"P": "<i>P</i>",
        r"H": "<i>H</i>",
        r"L": "<i>L</i>",
        r"m < H": "<i>m</i> &lt; <i>H</i>",
        r"H \le 128": "<i>H</i> &le; 128",
        r"\lceil H/64 \rceil": "&lceil;<i>H</i>/64&rceil;",
        r"0 \le \text{ref\_start} < \text{ref\_end} \le \text{ref\_len}": "0 &le; ref_start &lt; ref_end &le; ref_len",
        r"\Delta q": "&Delta;<i>q</i>",
        r"\Delta r": "&Delta;<i>r</i>",
        r"\Delta t": "&Delta;<i>t</i>",
        r"\Delta p": "&Delta;<i>p</i>",
        r"\delta = 0": "&delta; = 0",
        r"\lfloor 3L/2 \rfloor": "&lfloor;3<i>L</i>/2&rfloor;",
        r"\max(\lfloor L/2 \rfloor, 8)": "max(&lfloor;<i>L</i>/2&rfloor;, 8)",
        r"\min(\lfloor 0.008\,\delta \rfloor + 4\lceil \log_2(\delta + 1) \rceil,\; 3w_i)": (
            "min(&lfloor;0.008&thinsp;&delta;&rfloor; + 4&lceil;log<sub>2</sub>(&delta; + 1)&rceil;, 3<i>w</i><sub><i>i</i></sub>)"
        ),
        r"\min(\max(0, \ell_j - \Delta q),\; \lfloor w_i/2 \rfloor)": (
            "min(max(0, &#x2113;<sub><i>j</i></sub> &minus; &Delta;<i>q</i>), &lfloor;<i>w</i><sub><i>i</i></sub>/2&rfloor;)"
        ),
        r"\max(\lfloor \text{scale}/m \rfloor, 8)": "max(&lfloor;scale/<i>m</i>&rfloor;, 8)",
    }
    if s in exact_map:
        return f'<span class="math-inline">{exact_map[s]}</span>'

    s = html.escape(s)
    s = s.replace("{,}", ",")
    s = s.replace(r"\_", "_")
    s = re.sub(r"\\text\{([^}]+)\}", r"\1", s)
    s = re.sub(r"\\mathrm\{([^}]+)\}", r"\1", s)
    s = s.replace(r"\bar{\ell}", "&#x2113;&#x0304;")
    s = re.sub(r"(?<![A-Za-z0-9;])-(?=[0-9A-Za-z])", "&minus;", s)
    s = s.replace(" - ", " &minus; ")
    repls = [
        (r"\lvert", "|"), (r"\rvert", "|"),
        (r"\bigl", ""), (r"\bigr", ""),
        (r"\log", "log"), (r"\min", "min"), (r"\max", "max"), (r"\cdot", "&middot;"),
        (r"\{", "{"), (r"\}", "}"),
        (r"\phi", "&phi;"), (r"\delta", "&delta;"), (r"\Delta", "&Delta;"),
        (r"\sigma", "&sigma;"), (r"\beta", "&beta;"), (r"\gamma", "&gamma;"),
        (r"\alpha", "&alpha;"), (r"\omega", "&omega;"), (r"\mu", "&mu;"),
        (r"\ell", "&#x2113;"),
        (r"\le", "&le;"), (r"\ge", "&ge;"), (r"\ll", "&ll;"),
        (r"\lceil", "&lceil;"), (r"\rceil", "&rceil;"),
        (r"\lfloor", "&lfloor;"), (r"\rfloor", "&rfloor;"),
        (r"\propto", "&prop;"), (r"\approx", "&approx;"), (r"\to", "&rarr;"),
        (r"\in", "&isin;"), (r"\dots", "&hellip;"),
        (r"\%", "%"), (r"\,", "&thinsp;"), (r"\;", "&ensp;"),
    ]
    for k, v in repls:
        s = s.replace(k, v)

    s = re.sub(r"_\{([^}]+)\}", r"<sub>\1</sub>", s)
    s = re.sub(r"\^\{([^}]+)\}", r"<sup>\1</sup>", s)
    s = re.sub(r"_([A-Za-z0-9]+)", r"<sub>\1</sub>", s)
    s = re.sub(r"\^([A-Za-z0-9+]+)", r"<sup>\1</sup>", s)

    tokens = re.split(r"(<[^>]+>|&[A-Za-z0-9#]+;)", s)
    out = []
    for idx, tok in enumerate(tokens):
        if idx % 2 == 1:
            out.append(tok)
        else:
            tok = re.sub(r"\b([A-Za-z])\b", r"<i>\1</i>", tok)
            out.append(tok)
    s = "".join(out)
    return f'<span class="math-inline">{s}</span>'


def img_to_data_uri(path: str) -> str:
    with open(path, "rb") as fh:
        b64 = base64.b64encode(fh.read()).decode("ascii")
    ext = os.path.splitext(path)[1].lower()
    mime = "image/png" if ext == ".png" else "image/svg+xml"
    return f"data:{mime};base64,{b64}"


def font_face_css(docs_dir: str) -> str:
    """Embed bundled OFL fonts (Lora, DM Sans, DM Mono) so PDF matches Figures 1-4 identically."""
    font_dir = Path(docs_dir) / "figures" / "fonts"
    specs = [
        ("Lora", 700, "Lora_700Bold.ttf"),
        ("DM Sans", 400, "DMSans_400Regular.ttf"),
        ("DM Sans", 700, "DMSans_700Bold.ttf"),
        ("DM Mono", 400, "DMMono_400Regular.ttf"),
    ]
    blocks = []
    for fam, weight, fname in specs:
        fpath = font_dir / fname
        if fpath.exists():
            b64 = base64.b64encode(fpath.read_bytes()).decode("ascii")
            blocks.append(
                f"@font-face {{ font-family: '{fam}'; font-weight: {weight}; font-style: normal; "
                f"src: url('data:font/ttf;base64,{b64}') format('truetype'); }}"
            )
    return "\n  ".join(blocks)


def format_inline(text: str) -> str:
    """Format inline Markdown (code, bold, italic, links, inline math) safely."""
    placeholders = {}

    def stash(html_snip: str) -> str:
        key = f"@@PH{len(placeholders)}@@"
        placeholders[key] = html_snip
        return key

    # 1. Inline code spans `...`
    text = re.sub(r"`([^`]+)`", lambda m: stash(f"<code>{html.escape(m.group(1))}</code>"), text)

    # 2. Inline math $...$
    text = re.sub(r"(?<!\\)\$([^$]+)\$", lambda m: stash(latex_inline_to_html(m.group(1))), text)

    # 3. Links [label](url)
    def repl_link(m):
        lbl = html.escape(m.group(1))
        raw_url = m.group(2)
        url = html.escape(raw_url, quote=True)
        cls = ' class="xref"' if raw_url.startswith("#") else ""
        return stash(f'<a{cls} href="{url}">{lbl}</a>')
    text = re.sub(r"\[([^\]]+)\]\(([^)]+)\)", repl_link, text)

    # 3b. Bare http(s) URLs outside existing markdown links
    def repl_bare_url(m):
        raw_url = m.group(0)
        trail = ""
        while raw_url and raw_url[-1] in ".,;:)]":
            trail = raw_url[-1] + trail
            raw_url = raw_url[:-1]
        esc = html.escape(raw_url, quote=True)
        return stash(f'<a href="{esc}">{html.escape(raw_url)}</a>') + trail
    text = re.sub(r"https?://[^\s<>]+", repl_bare_url, text)

    # Escape remaining raw text (decode &#124; if present so phased genotypes render as '|')
    text = text.replace("&#124;", "|")
    text = html.escape(text)
    text = text.replace(r"\$", "$")

    # 4. Bold and italic
    text = re.sub(r"\*\*([^*]+)\*\*", r"<strong>\1</strong>", text)
    text = re.sub(r"(?<!\*)\*([^*]+)\*(?!\*)", r"<em>\1</em>", text)

    for key, val in reversed(list(placeholders.items())):
        text = text.replace(key, val)
    return text


def markdown_to_html(md_text: str, docs_dir: str) -> str:
    lines = md_text.splitlines()
    html_parts = []
    i = 0
    in_abstract = False
    n = len(lines)
    doc_title = "TagAlign: Fast Long-Read Alignment Across Hundreds of Human Haplotypes"

    while i < n:
        ln = lines[i].rstrip()

        if not ln.strip():
            i += 1
            continue

        # Skip GitHub-only <picture>...</picture> or top banner <img> blocks (PDF renders its own print masthead)
        if ln.strip().startswith("<picture>"):
            while i < n and "</picture>" not in lines[i]:
                i += 1
            if i < n:
                i += 1
            continue
        if ln.strip().startswith('<img src="assets/tagalign-banner'):
            i += 1
            continue

        # Horizontal rules
        if ln.strip() == "---":
            if in_abstract:
                html_parts.append("</div>")
                in_abstract = False
            i += 1
            continue

        # Title (H1)
        if ln.startswith("# "):
            raw_title = ln[2:].strip()
            doc_title = raw_title
            title = format_inline(raw_title)
            banner_path = os.path.join(docs_dir, "assets", "tagalign-banner-light.svg")
            html_parts.append('<div class="title-block">')
            if os.path.exists(banner_path):
                banner_uri = img_to_data_uri(banner_path)
                html_parts.append(
                    f'<div class="brand-masthead"><img class="brand-banner" src="{banner_uri}" alt="TagAlign" /></div>'
                )
            html_parts.append(f"<h1>{title}</h1>")
            i += 1
            while i < n and not lines[i].strip():
                i += 1
            meta_lines = []
            while i < n and lines[i].strip() and lines[i].strip() != "---":
                meta_lines.append(format_inline(lines[i].strip()))
                i += 1
            if meta_lines:
                html_parts.append('<div class="author-meta">' + "<br/>".join(meta_lines) + "</div>")
            html_parts.append("</div>")
            continue

        # H2 section headers
        if ln.startswith("## "):
            if in_abstract:
                html_parts.append("</div>")
                in_abstract = False
            h2_raw = ln[3:].strip()
            h2_id = re.sub(r"[^a-z0-9\s-]", "", h2_raw.lower()).strip().replace(" ", "-")
            h2_html = format_inline(h2_raw)
            if h2_raw == "Abstract":
                html_parts.append(f'<div id="{h2_id}" class="abstract-box">')
                html_parts.append(f'<div class="abstract-label">{h2_html}</div>')
                in_abstract = True
            elif h2_raw in ("Online Methods", "Methods", "5. Methods and Reproducibility", "Supplementary Information", "Supplemental Information"):
                html_parts.append(f'<h2 id="{h2_id}" class="page-break-before">{h2_html}</h2>')
            else:
                html_parts.append(f'<h2 id="{h2_id}">{h2_html}</h2>')
            i += 1
            continue

        # H3 subsection headers
        if ln.startswith("### "):
            h3_raw = ln[4:].strip()
            h3_id = re.sub(r"[^a-z0-9\s-]", "", h3_raw.lower()).strip().replace(" ", "-")
            h3_html = format_inline(h3_raw)
            extra = ""
            m_sn = re.match(r"^Supplementary Note (S\d+)\.", h3_raw)
            m_st = re.match(r"^Supplementary Table (S\d+)\.", h3_raw)
            if m_sn:
                extra = f'<span id="note-{m_sn.group(1)}"></span>'
            elif m_st:
                extra = f'<span id="table-{m_st.group(1)}"></span>'
            html_parts.append(f'<h3 id="{h3_id}">{extra}{h3_html}</h3>')
            i += 1
            continue

        # H4 sub-subsection headers
        if ln.startswith("#### "):
            h4_raw = ln[5:].strip()
            h4_id = re.sub(r"[^a-z0-9\s-]", "", h4_raw.lower()).strip().replace(" ", "-")
            h4_html = format_inline(h4_raw)
            extra = ""
            m_sub = re.match(r"^(S\d+[a-z])\.", h4_raw)
            if m_sub:
                extra = f'<span id="table-{m_sub.group(1)}"></span>'
            html_parts.append(f'<h4 id="{h4_id}">{extra}{h4_html}</h4>')
            i += 1
            continue

        # Fenced code block ```...```
        if ln.strip().startswith("```"):
            i += 1
            code_lines = []
            while i < n and not lines[i].strip().startswith("```"):
                code_lines.append(lines[i].rstrip())
                i += 1
            if i < n and lines[i].strip().startswith("```"):
                i += 1
            html_parts.append('<pre class="code-block">' + html.escape("\n".join(code_lines)) + "</pre>")
            continue

        # Display math block (single-line $$...$$ OR multi-line $$\n...\n$$)
        if ln.strip().startswith("$$"):
            if ln.strip().endswith("$$") and len(ln.strip()) > 4:
                expr = ln.strip()[2:-2].strip()
                i += 1
            else:
                i += 1
                eq_lines = []
                while i < n and not lines[i].strip().endswith("$$"):
                    eq_lines.append(lines[i].rstrip())
                    i += 1
                if i < n and lines[i].strip().endswith("$$"):
                    tail = lines[i].strip()[:-2].strip()
                    if tail:
                        eq_lines.append(tail)
                    i += 1
                expr = "\n".join(eq_lines).strip()
            key = normalize_eq_key(expr)
            if key not in DISPLAY_EQUATIONS:
                raise ValueError(f"Unmapped display equation: {key}")
            eq_html = DISPLAY_EQUATIONS[key]
            m_eq = re.search(r'<span class="eq-num">\((\d+)\)</span>', eq_html)
            if m_eq:
                eq_html = eq_html.replace('<div class="eq-block">', f'<div id="eq-{m_eq.group(1)}" class="eq-block">', 1)
            html_parts.append(eq_html)
            continue

        # Figure + caption grouped cleanly in a non-breaking <figure>
        m_img = re.match(r"^!\[([^\]]*)\]\(([^)]+)\)$", ln.strip())
        if m_img:
            alt_txt, rel_path = m_img.group(1), m_img.group(2)
            abs_img = rel_path if os.path.isabs(rel_path) else os.path.join(docs_dir, rel_path)
            data_uri = img_to_data_uri(abs_img)
            j = i + 1
            while j < n and not lines[j].strip():
                j += 1
            cap_html = ""
            fig_id = ""
            if j < n and (
                lines[j].startswith("**Figure ")
                or lines[j].startswith("**Supplementary Figure ")
                or lines[j].startswith("**Supplemental Figure ")
            ):
                cap_line = lines[j].strip()
                m_fig = re.match(r"^\*\*(?:Supplementary\s+|Supplemental\s+)?Figure\s+(S?\d+)\.", cap_line)
                if m_fig:
                    fig_id = f' id="fig-{m_fig.group(1)}"'
                cap_html = f"<figcaption>{format_inline(cap_line)}</figcaption>"
                i = j + 1
            else:
                i += 1
            html_parts.append(
                f'<figure{fig_id} class="paper-figure"><img src="{data_uri}" alt="{html.escape(alt_txt)}" />{cap_html}</figure>'
            )
            continue

        # Markdown Table (preserving column alignment from separator row and escaped \|)
        if ln.lstrip().startswith("|"):
            tbl_lines = []
            while i < n and lines[i].lstrip().startswith("|"):
                tbl_lines.append(lines[i].strip())
                i += 1

            def split_cells(row_str):
                inner = row_str.strip()
                if inner.startswith("|"):
                    inner = inner[1:]
                if inner.endswith("|") and not inner.endswith(r"\|"):
                    inner = inner[:-1]
                return [c.strip().replace(r"\|", "|") for c in re.split(r"(?<!\\)\|", inner)]

            headers = split_cells(tbl_lines[0])
            align_spec = split_cells(tbl_lines[1]) if len(tbl_lines) > 1 else []
            aligns = []
            for a in align_spec:
                a = a.strip()
                if a.startswith(":") and a.endswith(":"):
                    aligns.append("center")
                elif a.endswith(":"):
                    aligns.append("right")
                else:
                    aligns.append("left")
            body_rows = [split_cells(row_ln) for row_ln in tbl_lines[2:]]

            tbl_html = ['<div class="table-wrap"><table><thead><tr>']
            for idx, h in enumerate(headers):
                al = aligns[idx] if idx < len(aligns) else "left"
                cls = f' class="num"' if al == "right" else (' class="ctr"' if al == "center" else "")
                tbl_html.append(f"<th{cls}>{format_inline(h)}</th>")
            tbl_html.append("</tr></thead><tbody>")
            for row in body_rows:
                tds = []
                for idx, c in enumerate(row):
                    al = aligns[idx] if idx < len(aligns) else "left"
                    cls = f' class="num"' if al == "right" else (' class="ctr"' if al == "center" else "")
                    tds.append(f"<td{cls}>{format_inline(c)}</td>")
                tbl_html.append("<tr>" + "".join(tds) + "</tr>")
            tbl_html.append("</tbody></table></div>")
            html_parts.append("".join(tbl_html))
            continue

        # Unordered bullet list
        if ln.startswith("- "):
            items = []
            while i < n and lines[i].startswith("- "):
                items.append(f"<li>{format_inline(lines[i][2:].strip())}</li>")
                i += 1
            html_parts.append("<ul>" + "".join(items) + "</ul>")
            continue

        # Ordered list (compact styling + #ref-N anchors automatically under References)
        if re.match(r"^\d+\.\s+", ln):
            is_refs = bool(html_parts and html_parts[-1].endswith(">References</h2>"))
            items = []
            while i < n and re.match(r"^\d+\.\s+", lines[i]):
                m_item = re.match(r"^(\d+)\.\s+(.*)$", lines[i])
                ref_num, ref_body = m_item.group(1), m_item.group(2).strip()
                li_id = f' id="ref-{ref_num}"' if is_refs else ""
                items.append(f"<li{li_id}>{format_inline(ref_body)}</li>")
                i += 1
            cls = ' class="refs-list"' if is_refs else ""
            html_parts.append(f"<ol{cls}>" + "".join(items) + "</ol>")
            continue

        # Regular paragraph
        para_lines = [ln.strip()]
        i += 1
        while (
            i < n
            and lines[i].strip()
            and not lines[i].startswith(("#", "- ", "|", "![", "$$", "---", "```"))
            and not re.match(r"^\d+\.\s+", lines[i])
        ):
            para_lines.append(lines[i].strip())
            i += 1
        para_text = " ".join(para_lines)
        prev_was_table = bool(html_parts and html_parts[-1].startswith('<div class="table-wrap">'))
        k_next = i
        while k_next < n and not lines[k_next].strip():
            k_next += 1
        next_is_table = bool(k_next < n and lines[k_next].lstrip().startswith("|"))
        m_tbl_title = re.match(r"^\*\*(?:Supplementary\s+|Supplemental\s+)?Table\s+(S?\d+[a-z]?)\.", para_text)
        if m_tbl_title:
            html_parts.append(f'<p id="table-{m_tbl_title.group(1)}" class="table-title">{format_inline(para_text)}</p>')
        elif next_is_table:
            html_parts.append(f'<p class="table-intro">{format_inline(para_text)}</p>')
        elif prev_was_table and para_text.startswith("*") and para_text.endswith("*") and not para_text.startswith("**"):
            fn_html = f'<p class="table-footnote">{format_inline(para_text)}</p>'
            if html_parts[-1].endswith("</div>"):
                html_parts[-1] = html_parts[-1][:-6] + fn_html + "</div>"
            else:
                html_parts.append(fn_html)
        else:
            html_parts.append(f"<p>{format_inline(para_text)}</p>")

    if in_abstract:
        html_parts.append("</div>")

    logo_path = os.path.join(docs_dir, "assets", "tagalign-logo-light.svg")
    if os.path.exists(logo_path):
        logo_uri = img_to_data_uri(logo_path)
        html_parts.append(
            '<div class="doc-colophon">'
            f'<img class="colophon-logo" src="{logo_uri}" alt="TagAlign" />'
            '<span><strong>TagAlign v2.2.0-beta</strong> &middot; '
            'Fast Long-Read Alignment Across Hundreds of Human Haplotypes &middot; '
            '<a href="https://github.com/asulovar/tagalign">github.com/asulovar/tagalign</a></span>'
            '</div>'
        )

    body_html = "\n".join(html_parts)

    # Auto-link internal Table/Figure/Note/Equation mentions and bracketed reference citations
    # without touching existing <a> links, code/pre/math blocks, headings, or table titles.
    def _link_citation_group(m: re.Match) -> str:
        inner = m.group(1)
        linked = re.sub(r"\d+", lambda nm: f'<a class="cite" href="#ref-{nm.group(0)}">{nm.group(0)}</a>', inner)
        return f"[{linked}]"

    def _autolink_text(seg: str) -> str:
        seg = re.sub(
            r"\b(Supplementary\s+Note\s+(S\d+))\b",
            r'<a class="xref" href="#note-\2">\1</a>',
            seg,
        )
        seg = re.sub(
            r"(?<!Supplementary )(?<!Supplemental )\b(Note\s+(S\d+))\b",
            r'<a class="xref" href="#note-\2">\1</a>',
            seg,
        )
        seg = re.sub(
            r"\b(Supplementary\s+Figures\s+(S\d+))\s+and\s+(S\d+)\b",
            r'<a class="xref" href="#fig-\2">\1</a> and <a class="xref" href="#fig-\3">\3</a>',
            seg,
        )
        seg = re.sub(
            r"\b(Supplementary\s+Figure\s+(S\d+)(?:[a-e](?:[,–-][a-e])*)?)\b",
            r'<a class="xref" href="#fig-\2">\1</a>',
            seg,
        )
        seg = re.sub(
            r"\b(Supplementary\s+Table\s+(S\d+[a-z]?))\b",
            r'<a class="xref" href="#table-\2">\1</a>',
            seg,
        )
        seg = re.sub(
            r"(?<!Supplementary )(?<!Supplemental )\b(Figures\s+(\d+)[a-e]?),\s*(\d+)\b",
            r'<a class="xref" href="#fig-\2">\1</a>, <a class="xref" href="#fig-\3">\3</a>',
            seg,
        )
        seg = re.sub(
            r"(?<!Supplementary )(?<!Supplemental )\b(Figure\s+(\d+)(?:[a-e](?:[,–-][a-e])*)?)\b",
            r'<a class="xref" href="#fig-\2">\1</a>',
            seg,
        )
        seg = re.sub(
            r"(?<!Supplementary )(?<!Supplemental )\b(Tables?\s+(\d+[a-z]?)(?:[–-][a-z])?)\b",
            r'<a class="xref" href="#table-\2">\1</a>',
            seg,
        )
        seg = re.sub(
            r"\b(Equation\s+\((\d+)\))",
            r'<a class="xref" href="#eq-\2">\1</a>',
            seg,
        )
        seg = re.sub(r"\[(\d+(?:(?:,\s*|[–-])\d+)*)\]", _link_citation_group, seg)
        return seg

    def _autolink_html(doc: str) -> str:
        # Split out protected blocks (existing links, code/pre/math, headings, table-titles, strong figure labels, HTML tags)
        token_re = re.compile(
            r"(<a\b[^>]*>.*?</a>|<pre\b[^>]*>.*?</pre>|<code\b[^>]*>.*?</code>|<math\b[^>]*>.*?</math>|<h[1-4]\b[^>]*>.*?</h[1-4]>|<p\b[^>]*class=\"table-title\"[^>]*>.*?</p>|<strong>(?:Supplementary\s+|Supplemental\s+)?Figure\s+S?\d+\.[^<]*</strong>|<[^>]+>)",
            re.DOTALL,
        )
        parts = token_re.split(doc)
        for idx in range(0, len(parts), 2):
            if parts[idx]:
                parts[idx] = _autolink_text(parts[idx])
        return "".join(parts)

    body_html = _autolink_html(body_html)

    # Fail-closed check: every internal #anchor href must resolve to a real id in the document
    all_ids = set(re.findall(r'\bid="([^"]+)"', body_html))
    broken_anchors = [h for h in re.findall(r'href="#([^"]+)"', body_html) if h not in all_ids]
    assert not broken_anchors, f"Broken internal PDF anchors: {sorted(set(broken_anchors))}"

    # Fail-closed check: every reference in <ol class="refs-list"> must have an external link,
    # and no bare http(s):// or doi:10. text may remain outside <a> tags
    refs_match = re.search(r'<ol class="refs-list">(.*?)</ol>', body_html, flags=re.S)
    assert refs_match, "Missing <ol class='refs-list'> block in rendered HTML!"
    ref_lis = re.findall(r'<li id="(ref-\d+)">(.*?)</li>', refs_match.group(1), flags=re.S)
    unlinked_refs = [rid for rid, rhtml in ref_lis if 'href="http' not in rhtml]
    assert not unlinked_refs, f"References missing external hyperlinks: {unlinked_refs}"

    no_links_html = re.sub(r"<a\b[^>]*>.*?</a>|<pre\b[^>]*>.*?</pre>|<code\b[^>]*>.*?</code>", " ", body_html, flags=re.S)
    no_links_text = re.sub(r"<[^>]+>", " ", no_links_html)
    bare_url_leaks = re.findall(r"(?:https?://\S+|doi:10\.\S+|github\.com/\S+)", no_links_text, flags=re.I)
    assert not bare_url_leaks, f"Unlinked URL/DOI text found outside <a> tags: {bare_url_leaks}"

    plain_check = re.sub(r"<[^>]+>", " ", body_html)
    assert "$$" not in plain_check, "Found unrendered $$ in HTML!"
    assert r"\text{" not in plain_check and r"\lvert" not in plain_check, "Found unrendered LaTeX macro in HTML!"

    embedded_fonts = font_face_css(docs_dir)

    full_html = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8" />
<title>{html.escape(doc_title)}</title>
<style>
  {embedded_fonts}
  @page {{
    size: letter;
    margin: 0.58in 0.64in 0.62in 0.64in;
  }}
  * {{ box-sizing: border-box; }}
  body {{
    font-family: "Liberation Serif", "DejaVu Serif", Georgia, serif;
    font-size: 9.2pt;
    line-height: 1.44;
    color: #122D3F;
    margin: 0;
    padding: 0;
  }}
  .title-block {{
    margin-bottom: 10pt;
  }}
  .brand-masthead {{
    display: flex;
    align-items: center;
    padding-bottom: 7pt;
    margin-bottom: 10pt;
    border-bottom: 1.5px solid #122D3F;
  }}
  .brand-banner {{
    display: block;
    height: 32pt;
    width: auto;
  }}
  .doc-colophon {{
    display: flex;
    align-items: center;
    gap: 7pt;
    margin-top: 12pt;
    padding-top: 7pt;
    border-top: 0.75px solid #DAE4EA;
    font-family: "DM Sans", "Liberation Sans", sans-serif;
    font-size: 7.4pt;
    color: #3F596B;
    break-inside: avoid;
  }}
  .colophon-logo {{
    height: 15pt;
    width: 15pt;
    flex-shrink: 0;
  }}
  h1 {{
    font-family: "Lora", "Liberation Serif", Georgia, serif;
    font-size: 17.0pt;
    line-height: 1.18;
    font-weight: 700;
    color: #122D3F;
    margin: 0 0 7pt 0;
  }}
  .author-meta {{
    font-family: "DM Sans", "Liberation Sans", sans-serif;
    font-size: 8.2pt;
    line-height: 1.42;
    color: #3F596B;
  }}
  .author-meta a {{
    color: #00776E;
    text-decoration: underline;
    text-decoration-color: rgba(0, 119, 110, 0.50);
    text-underline-offset: 1.5pt;
    text-decoration-thickness: 0.65pt;
  }}
  .abstract-box {{
    background: #F3F7F9;
    border-left: 3px solid #00776E;
    padding: 8.5pt 11.5pt;
    margin: 8pt 0 12pt 0;
    font-size: 8.85pt;
    line-height: 1.42;
  }}
  .abstract-label {{
    font-family: "DM Mono", "DejaVu Sans Mono", monospace;
    font-size: 7.5pt;
    font-weight: 400;
    text-transform: uppercase;
    letter-spacing: 0.10em;
    color: #00776E;
    margin-bottom: 5pt;
  }}
  .abstract-box p {{
    margin: 0 0 5pt 0;
    text-align: justify;
  }}
  .abstract-box p:last-child {{
    margin-bottom: 0;
  }}
  h2 {{
    font-family: "DM Sans", "Liberation Sans", sans-serif;
    font-size: 11.6pt;
    font-weight: 700;
    color: #122D3F;
    border-bottom: 1.2px solid #DAE4EA;
    padding-bottom: 2.8pt;
    margin: 13pt 0 6.5pt 0;
    page-break-after: avoid;
    break-after: avoid;
  }}
  h2.page-break-before {{
    page-break-before: always;
    break-before: page;
    margin-top: 0;
  }}
  h3 {{
    font-family: "DM Sans", "Liberation Sans", sans-serif;
    font-size: 9.7pt;
    font-weight: 700;
    color: #00776E;
    margin: 10pt 0 4.5pt 0;
    page-break-after: avoid;
    break-after: avoid;
  }}
  h4 {{
    font-family: "DM Sans", "Liberation Sans", sans-serif;
    font-size: 8.8pt;
    font-weight: 700;
    color: #122D3F;
    margin: 8pt 0 3.5pt 0;
    page-break-after: avoid;
    break-after: avoid;
  }}
  p {{
    margin: 0 0 6.5pt 0;
    text-align: justify;
    hyphens: auto;
  }}
  ul, ol {{
    margin: 3.5pt 0 7pt 0;
    padding-left: 16pt;
  }}
  li {{
    margin-bottom: 3.8pt;
    text-align: justify;
  }}
  code {{
    font-family: "DM Mono", "DejaVu Sans Mono", monospace;
    font-size: 7.8pt;
    color: #122D3F;
    background: transparent;
    padding: 0 1pt;
  }}
  a {{
    color: #00776E;
    text-decoration: underline;
    text-decoration-color: rgba(0, 119, 110, 0.45);
    text-underline-offset: 1.4pt;
    text-decoration-thickness: 0.6pt;
  }}
  a code {{
    color: inherit;
  }}
  a.xref {{
    color: #006B63;
    text-decoration: underline;
    text-decoration-style: dotted;
    text-decoration-color: rgba(0, 107, 99, 0.50);
    text-underline-offset: 1.4pt;
    text-decoration-thickness: 0.6pt;
  }}
  a.cite {{
    color: #00776E;
    text-decoration: underline;
    text-decoration-color: rgba(0, 119, 110, 0.38);
    text-underline-offset: 1.2pt;
    text-decoration-thickness: 0.5pt;
  }}
  .math-inline {{
    font-family: "Liberation Serif", "DejaVu Serif", serif;
    white-space: nowrap;
  }}
  .eq-block {{
    display: flex;
    align-items: center;
    justify-content: space-between;
    margin: 7pt 0 8pt 0;
    padding: 4.5pt 9pt;
    background: #F3F7F9;
    border-left: 2.2px solid #9ED9CE;
    break-inside: avoid;
  }}
  .eq-body {{
    flex: 1;
    text-align: center;
    font-size: 9.5pt;
  }}
  .eq-num {{
    font-family: "DM Mono", "DejaVu Sans Mono", monospace;
    font-size: 8.0pt;
    color: #3F596B;
    margin-left: 10pt;
  }}
  figure.paper-figure {{
    margin: 8pt 0 10pt 0;
    padding: 4pt 0 4pt 0;
    border-top: 0.75px solid #DAE4EA;
    border-bottom: 0.75px solid #DAE4EA;
    break-inside: avoid;
    page-break-inside: avoid;
  }}
  figure.paper-figure img {{
    display: block;
    width: auto;
    max-width: 100%;
    max-height: 200mm;
    height: auto;
    margin: 0 auto 5pt auto;
  }}
  figcaption {{
    font-family: "DM Sans", "Liberation Sans", sans-serif;
    font-size: 7.75pt;
    line-height: 1.38;
    color: #3F596B;
    text-align: justify;
  }}
  figcaption strong {{
    color: #122D3F;
  }}
  .table-title {{
    font-family: "DM Sans", "Liberation Sans", sans-serif;
    font-size: 8.3pt;
    line-height: 1.35;
    color: #122D3F;
    break-after: avoid;
    page-break-after: avoid;
    margin: 8pt 0 3.5pt 0;
    text-align: left;
  }}
  .table-intro {{
    break-after: avoid;
    page-break-after: avoid;
    margin: 0 0 4.5pt 0;
  }}
  .table-footnote {{
    font-family: "DM Sans", "Liberation Sans", sans-serif;
    text-align: left;
    font-size: 7.6pt;
    line-height: 1.36;
    color: #3F596B;
    margin-top: 2.5pt;
    margin-bottom: 7.5pt;
    break-before: avoid;
    page-break-before: avoid;
  }}
  .table-wrap {{
    margin: 3.5pt 0 6pt 0;
    break-inside: avoid;
    page-break-inside: avoid;
  }}
  table {{
    width: 100%;
    border-collapse: collapse;
    font-family: "DM Sans", "Liberation Sans", sans-serif;
    font-size: 7.55pt;
    line-height: 1.30;
  }}
  thead tr {{
    border-top: 1.5px solid #122D3F;
    border-bottom: 1.2px solid #122D3F;
    background: #F3F7F9;
  }}
  th {{
    text-align: left;
    padding: 3.6pt 5pt;
    font-weight: 700;
    color: #122D3F;
  }}
  th.num, td.num {{
    text-align: right;
    font-variant-numeric: tabular-nums;
  }}
  th.ctr, td.ctr {{
    text-align: center;
  }}
  td {{
    padding: 3.0pt 5pt;
    border-bottom: 0.5px solid #DAE4EA;
    vertical-align: top;
    color: #122D3F;
  }}
  tbody tr:last-child td {{
    border-bottom: 1.5px solid #122D3F;
  }}
  .code-block {{
    background: #F3F7F9;
    border: 1px solid #DAE4EA;
    border-left: 3px solid #00776E;
    border-radius: 3px;
    padding: 5.5pt 8.5pt;
    margin: 5pt 0 7pt 0;
    font-family: "DM Mono", "DejaVu Sans Mono", monospace;
    font-size: 7.2pt;
    line-height: 1.34;
    color: #122D3F;
    white-space: pre-wrap;
    break-inside: avoid;
  }}
  .refs-list {{
    font-family: "DM Sans", "Liberation Sans", sans-serif;
    font-size: 7.5pt;
    line-height: 1.32;
    padding-left: 16pt;
    margin-top: 4pt;
    color: #122D3F;
  }}
  .refs-list li {{
    margin-bottom: 2.0pt;
  }}
</style>
</head>
<body>
{body_html}
</body>
</html>"""
    return full_html


def validate_rendered_html(html_str: str, repo_root=None) -> None:
    """Fail closed on unrendered math commands, broken placeholders, forbidden terms, or Table S1 manifest drift."""
    import json
    stripped = re.sub(r"<style[^>]*>.*?</style>", "", html_str, flags=re.S)
    stripped = re.sub(r"<pre[^>]*>.*?</pre>", "", stripped, flags=re.S)
    stripped = re.sub(r"<code>.*?</code>", "", stripped, flags=re.S)
    bad_macros = re.findall(r"\\(?:frac|text|operatorname|bigl|bigr|left|right|lvert|rvert|bar|lfloor|rfloor|lceil|rceil|log|min|max|cdot|\{|\}|tag)", stripped)
    if bad_macros:
        raise ValueError(f"Unrendered LaTeX macros leaked into HTML: {bad_macros[:5]}")
    if "@@PH" in stripped:
        raise ValueError("Unexpanded placeholder token found in rendered HTML")
    if "{,}" in stripped:
        raise ValueError("Unrendered LaTeX '{,}' grouping found in rendered HTML")
    body_before_refs = re.split(r"<h2\b[^>]*>References</h2>", stripped, maxsplit=1)[0]
    if "Nature Methods" in body_before_refs or "Brief Communication" in body_before_refs:
        raise ValueError("Forbidden journal label found in rendered white paper body")
    for banned in ("negative tax", "negative-tax", "gnu time", "tagidx06", "per-sample indexing tax", "competitor", "prior art", "edlib"):
        if banned in stripped.lower():
            raise ValueError(f"Forbidden/opaque term '{banned}' found in rendered white paper HTML")

    # Programmatically verify core tables (Tables 3, 4, 5, 6, S1, S3a, S4, S6) against benchmarks/v2.2.0_results_manifest.json
    if repo_root is not None:
        from decimal import Decimal, ROUND_HALF_UP
        mpath = Path(repo_root) / "benchmarks" / "v2.2.0_results_manifest.json"
        if mpath.exists():
            m = json.loads(mpath.read_text(encoding="utf-8"))
            plain = re.sub(r"<[^>]+>", " ", html_str)
            plain = re.sub(r"\s+", " ", plain)

            def fmt_hu(val: float, decimals: int) -> str:
                q = Decimal("10") ** (-decimals)
                return str(Decimal(str(val)).quantize(q, rounding=ROUND_HALF_UP))

            def require_token(label: str, token: str):
                if token not in plain:
                    raise ValueError(f"Manifest consistency error: missing {label} value '{token}' in rendered HTML!")

            # Table S1: all 14 WGS GIAB v4.2.1 small-variant rows
            for vt in ("SNP", "INDEL"):
                for sub in ("*", "Easy_NotInDifficult", "AllDifficult", "AllTandemRepeats", "Homopolymers_ge7bp", "LowMapAndSegDups", "SegDups"):
                    ta = m["small_variants"][vt][sub]["tagalign_v22"]
                    mm = m["small_variants"][vt][sub]["minimap2_v231"]
                    for token in (
                        f"{ta['total']:,}",
                        f"{ta['f1']:.4f}",
                        f"{ta['recall']:.4f}",
                        f"{ta['precision']:.4f}",
                        f"{mm['f1']:.4f}",
                        f"{mm['recall']:.4f}",
                        f"{mm['precision']:.4f}",
                    ):
                        require_token(f"Table S1 {vt}/{sub}", token)

            # Table 5 & 6: WGS runtime, RSS, outside-SD F1, SV F1
            ta_wgs = m["wgs_workflows"]["tagalign_v22"]["aligner_process"]
            mm_wgs = m["wgs_workflows"]["minimap2_v231"]["aligner_process"]
            for lbl, tok in [
                ("WGS TA CPU-h", fmt_hu(ta_wgs["total_cpu_hrs"], 2)),
                ("WGS mm2 CPU-h", fmt_hu(mm_wgs["total_cpu_hrs"], 2)),
                ("WGS TA RSS", fmt_hu(ta_wgs["max_rss_gib"], 2)),
                ("WGS mm2 RSS", fmt_hu(mm_wgs["max_rss_gib"], 2)),
                ("WGS Non-SD SNP TA F1", fmt_hu(m["outside_segdups"]["SNP"]["tagalign_v22"]["f1"], 4)),
                ("WGS Non-SD SNP mm2 F1", fmt_hu(m["outside_segdups"]["SNP"]["minimap2_v231"]["f1"], 4)),
                ("WGS Non-SD INDEL TA F1", fmt_hu(m["outside_segdups"]["INDEL"]["tagalign_v22"]["f1"], 4)),
                ("WGS Non-SD INDEL mm2 F1", fmt_hu(m["outside_segdups"]["INDEL"]["minimap2_v231"]["f1"], 4)),
                ("WGS CMRG TA F1", fmt_hu(m["sv_benchmarks"]["cmrg_v1_00"]["tagalign_v22"]["f1_pct"], 2)),
                ("WGS CMRG mm2 F1", fmt_hu(m["sv_benchmarks"]["cmrg_v1_00"]["minimap2_v231"]["f1_pct"], 2)),
                ("WGS v5.0q TA F1", fmt_hu(m["sv_benchmarks"]["giab_v5_0q_wgs"]["tagalign_v22"]["f1_pct"], 2)),
                ("WGS v5.0q mm2 F1", fmt_hu(m["sv_benchmarks"]["giab_v5_0q_wgs"]["minimap2_v231"]["f1_pct"], 2)),
            ]:
                require_token(lbl, tok)

            # Table 3 / S3a: chr20 HiFi scaling timings & RSS
            for cfg_k, entry in m["scaling_sweep_chr20"]["alignments"].items():
                if entry.get("status") == "ok" and entry.get("median_wall_s") is not None:
                    require_token(f"HiFi chr20 {cfg_k} wall", fmt_hu(entry["median_wall_s"], 1))
                    require_token(f"HiFi chr20 {cfg_k} rss", fmt_hu(entry.get("peak_rss_gib_exact", entry["peak_rss_gib"]), 2))

            # Table 3 / S3a: chr20 ONT scaling timings & RSS
            if m.get("chr20_ont_3way"):
                for cfg_k, entry in m["chr20_ont_3way"]["alignment_timings"].items():
                    require_token(f"ONT chr20 {cfg_k} wall", fmt_hu(entry["median_wall_s"], 1))
                    require_token(f"ONT chr20 {cfg_k} rss", fmt_hu(entry.get("peak_rss_gib_exact", entry["peak_rss_gib"]), 2))

            # Table 4 & Table S4: all 8 chr20 HiFi 3-way accuracy rows (Non-SD SNPs, SD SNPs, Indels, SV Truth+Query)
            if m.get("chr20_3way_accuracy"):
                acc = m["chr20_3way_accuracy"]
                for cfg_k in ("minimap2_h1", "tagalign_h1", "tagalign_h90", "tagalign_h458",
                              "vg_sampled_h90", "vg_sampled_h458", "vg_direct_h90", "vg_direct_h458"):
                    nsd = acc["non_sd_snps"][f"{cfg_k}_dv18"]
                    sd = acc["small_variants"][f"{cfg_k}_dv18"]["SNP:SegDups"]
                    ind = acc["small_variants"][f"{cfg_k}_dv18"]["INDEL:*"]
                    sv = acc["structural_variants_v50q"][cfg_k]
                    require_token(f"Table 4 {cfg_k} non-SD SNP F1", fmt_hu(nsd["f1_pct"], 3))
                    require_token(f"Table 4 {cfg_k} SD SNP F1", fmt_hu(sd["f1"], 2))
                    require_token(f"Table 4 {cfg_k} INDEL F1", fmt_hu(ind["f1"], 2))
                    require_token(f"Table 4 {cfg_k} SV F1", fmt_hu(sv["f1"] * 100.0, 2))
                    require_token(f"Table S4a {cfg_k} SV truth", f"{sv['TP-base']} / {sv['FN']}")
                    require_token(f"Table S4a {cfg_k} SV query", f"{sv['TP-comp']} / {sv['comp cnt']} ({sv['FP']})")

            # Table 4b & Table S4b: all 9 chr20 ONT R10.4.1 SUP 3-way accuracy rows
            if m.get("chr20_ont_3way") and m["chr20_ont_3way"].get("structural_variants_v50q"):
                ont = m["chr20_ont_3way"]
                for cfg_k in ("minimap2_lrhq_h1", "minimap2_mapont_h1", "tagalign_ont_h1",
                              "tagalign_ont_h90", "tagalign_ont_h458",
                              "vg_sampled_ont_h90", "vg_sampled_ont_h458",
                              "vg_direct_ont_h90", "vg_direct_ont_h458"):
                    sv = ont["structural_variants_v50q"][cfg_k]
                    require_token(f"Table 4b {cfg_k} SV F1", fmt_hu(sv["f1"] * 100.0, 2))
                    require_token(f"Table S4b {cfg_k} SV truth", f"{sv['TP-base']} / {sv['FN']}")
                    require_token(f"Table S4b {cfg_k} SV query", f"{sv['TP-comp']} / {sv['comp cnt']} ({sv['FP']})")
                    if cfg_k in ont.get("small_variants_dv18_ont_r104", {}):
                        nsd = ont["non_sd_snps"][cfg_k]
                        sd = ont["small_variants_dv18_ont_r104"][cfg_k]["SNP:SegDups"]
                        ind = ont["small_variants_dv18_ont_r104"][cfg_k]["INDEL:*"]
                        require_token(f"Table 4b {cfg_k} non-SD SNP F1", fmt_hu(nsd["f1_pct"], 3))
                        require_token(f"Table 4b {cfg_k} SD SNP F1", fmt_hu(sd["f1"], 2))
                        require_token(f"Table 4b {cfg_k} INDEL F1", fmt_hu(ind["f1"], 2))
                        require_token(f"Table S4b {cfg_k} SD SNP counts", f"{sd['fn']} / {sd['fp']}")
                        require_token(f"Table S4b {cfg_k} INDEL counts", f"{ind['fn']:,} / {ind['fp']:,}")


def resolve_chrome(cli_chrome: str | None) -> str | None:
    import shutil
    if cli_chrome:
        return cli_chrome
    env_bin = os.environ.get("CHROME_BIN")
    if env_bin:
        return env_bin
    for cand in ("google-chrome", "chromium", "chromium-browser"):
        found = shutil.which(cand)
        if found:
            return found
    return None


def main():
    import shutil
    import tempfile

    repo_root = Path(__file__).resolve().parent.parent
    parser = argparse.ArgumentParser(description="Build TagAlign Technical White Paper PDF offline.")
    parser.add_argument("--md", default=str(repo_root / "docs" / "manuscript.md"))
    parser.add_argument("--out-pdf", default=str(repo_root / "docs" / "TagAlign_v2.2.0-beta_WhitePaper.pdf"))
    parser.add_argument("--copy-pdf", default="", help="Optional secondary copy destination (e.g. artifact path).")
    parser.add_argument("--chrome", default="", help="Optional path to Chrome/Chromium executable (or CHROME_BIN env var).")
    args = parser.parse_args()

    md_path = Path(args.md).resolve()
    md_text = md_path.read_text(encoding="utf-8")
    docs_dir = str(md_path.parent)
    html_str = markdown_to_html(md_text, docs_dir)
    validate_rendered_html(html_str, repo_root=repo_root)

    header_logo_path = os.path.join(docs_dir, "assets", "tagalign-logo-light.svg")
    header_logo_html = ""
    if os.path.exists(header_logo_path):
        header_logo_uri = img_to_data_uri(header_logo_path)
        header_logo_html = (
            f'<img src="{header_logo_uri}" style="width:11px;height:11px;vertical-align:-2px;margin-right:4.5px;" />'
        )
    header_tpl = (
        '<div style="width:100%;font-family:DM Sans,Liberation Sans,sans-serif;font-size:6.9pt;'
        'color:#3F596B;padding:0 0.64in;display:flex;justify-content:space-between;align-items:center;">'
        f'<span style="display:inline-flex;align-items:center;">{header_logo_html}'
        '<span>Sulovari — TagAlign (v2.2.0-beta)</span></span>'
        '<span>Fast Long-Read Alignment Across Hundreds of Human Haplotypes</span></div>'
    )
    footer_tpl = (
        '<div style="width:100%;font-family:DM Mono,Liberation Mono,monospace;font-size:6.8pt;'
        'color:#3F596B;padding:0 0.64in;display:flex;justify-content:space-between;">'
        '<span>TagAlign v2.2.0-beta</span>'
        '<span>Page <span class="pageNumber"></span> of <span class="totalPages"></span></span></div>'
    )

    out_pdf = Path(args.out_pdf).resolve()
    out_pdf.parent.mkdir(parents=True, exist_ok=True)
    chrome_bin = resolve_chrome(args.chrome or None)

    with tempfile.TemporaryDirectory(prefix="tagalign_pdf_") as td:
        tmp_html = Path(td) / "manuscript_render.html"
        tmp_html.write_text(html_str, encoding="utf-8")
        with sync_playwright() as p:
            launch_kwargs = {"args": ["--no-sandbox"]}
            if chrome_bin:
                launch_kwargs["executable_path"] = chrome_bin
            browser = p.chromium.launch(**launch_kwargs)
            page = browser.new_page()
            page.goto(tmp_html.as_uri(), wait_until="load")
            page.pdf(
                path=str(out_pdf),
                format="Letter",
                print_background=True,
                display_header_footer=True,
                header_template=header_tpl,
                footer_template=footer_tpl,
                margin={"top": "0.58in", "bottom": "0.62in", "left": "0.64in", "right": "0.64in"},
            )
            browser.close()

    # Verify PDF Link annotations and named destinations directly in generated PDF bytes
    pdf_bytes = out_pdf.read_bytes()
    n_links = len(re.findall(rb"/Subtype\s*/Link", pdf_bytes))
    n_uris = len(re.findall(rb"/S\s*/URI", pdf_bytes))
    dest_links = [d.decode("latin1") for d in re.findall(rb"/Dest\s*/([^\s>\]/]+)", pdf_bytes)]
    m_dests_ref = re.search(rb"/Dests\s+(\d+)\s+0\s+R", pdf_bytes)
    assert m_dests_ref, "Generated PDF is missing a /Dests catalog entry!"
    dests_obj_id = m_dests_ref.group(1)
    m_dests_obj = re.search(rb"(?:^|\n)" + dests_obj_id + rb"\s+0\s+obj(.*?)endobj", pdf_bytes, flags=re.S)
    assert m_dests_obj, f"Missing /Dests object {dests_obj_id.decode()} in PDF!"
    defined_dests = set(d.decode("latin1") for d in re.findall(rb"/([^\s\[/>]+)\s*\[", m_dests_obj.group(1)))
    missing_dests = sorted(set(dest_links) - defined_dests)
    assert not missing_dests, f"PDF Link annotations point to undefined /Dests: {missing_dests}"

    if args.copy_pdf:
        dst = Path(args.copy_pdf).resolve()
        dst.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(out_pdf, dst)

    sz = out_pdf.stat().st_size / (1024 * 1024)
    print(
        f"Generated print-ready PDF -> {out_pdf} ({sz:.2f} MiB) | "
        f"clickable links: {n_links} ({n_uris} external URIs, {len(dest_links)} internal jumps)"
    )


if __name__ == "__main__":
    main()
