#!/usr/bin/env python3
"""
Render docs/manuscript.md into a print-ready Technical White Paper PDF using
Playwright + Chromium with native MathML/HTML math typography and embedded figures.
Zero external network dependencies (100% offline reproducible).
"""

import argparse
import base64
import html
import os
import re
from playwright.sync_api import sync_playwright

# Exact display equation MathML/HTML renderings (matching docs/manuscript.md bit-for-bit)
DISPLAY_EQUATIONS = {
    r"(i', o') = \bigl(d_i,\; \omega_i + o\bigr)": (
        '<div class="eq-block"><div class="eq-body">'
        '<math display="block" xmlns="http://www.w3.org/1998/Math/MathML">'
        '<mrow>'
        '<mo>(</mo><msup><mi>i</mi><mo>&#x2032;</mo></msup><mo>,</mo><mspace width="0.22em"/>'
        '<msup><mi>o</mi><mo>&#x2032;</mo></msup><mo>)</mo>'
        '<mo>=</mo>'
        '<mo>(</mo><msub><mi>d</mi><mi>i</mi></msub><mo>,</mo><mspace width="0.33em"/>'
        '<msub><mi>&#x03C9;</mi><mi>i</mi></msub><mo>+</mo><mi>o</mi><mo>)</mo>'
        '</mrow></math>'
        '</div><span class="eq-num">(1)</span></div>'
    ),
    r"f(i) = \max\!\left\{\, w(a_i),\;\; \max_{j \in \mathcal{N}(i)} \Bigl[\, f(j) + w(a_i) - \min\!\bigl(\text{ov}_{ji},\,\tfrac{1}{2}w(a_i)\bigr) + \gamma_{\text{hap}}(a_j, a_i) - \beta(\delta_{ji}) \,\Bigr] \right\}": (
        '<div class="eq-block"><div class="eq-body">'
        '<math display="block" xmlns="http://www.w3.org/1998/Math/MathML">'
        '<mrow>'
        '<mi>f</mi><mo>(</mo><mi>i</mi><mo>)</mo><mo>=</mo>'
        '<mi>max</mi><mo>{</mo>'
        '<mi>w</mi><mo>(</mo><msub><mi>a</mi><mi>i</mi></msub><mo>)</mo><mo>,</mo><mspace width="0.45em"/>'
        '<munder><mi>max</mi><mrow><mi>j</mi><mo>&#x2208;</mo><mi>&#x1D4A9;</mi><mo>(</mo><mi>i</mi><mo>)</mo></mrow></munder>'
        '<mo>[</mo>'
        '<mi>f</mi><mo>(</mo><mi>j</mi><mo>)</mo><mo>+</mo>'
        '<mi>w</mi><mo>(</mo><msub><mi>a</mi><mi>i</mi></msub><mo>)</mo><mo>&#x2212;</mo>'
        '<mi>min</mi><mo>(</mo><msub><mtext>ov</mtext><mrow><mi>j</mi><mi>i</mi></mrow></msub><mo>,</mo>'
        '<mfrac><mn>1</mn><mn>2</mn></mfrac><mi>w</mi><mo>(</mo><msub><mi>a</mi><mi>i</mi></msub><mo>)</mo><mo>)</mo>'
        '<mo>+</mo><msub><mi>&#x03B3;</mi><mtext>hap</mtext></msub><mo>(</mo><msub><mi>a</mi><mi>j</mi></msub><mo>,</mo><msub><mi>a</mi><mi>i</mi></msub><mo>)</mo>'
        '<mo>&#x2212;</mo><mi>&#x03B2;</mi><mo>(</mo><msub><mi>&#x03B4;</mi><mrow><mi>j</mi><mi>i</mi></mrow></msub><mo>)</mo>'
        '<mo>]</mo><mo>}</mo>'
        '</mrow></math>'
        '</div><span class="eq-num">(2)</span></div>'
    ),
    r"\delta_{ji} = \begin{cases} \bigl\lvert (\text{hp}_i - \text{hp}_j) - (q_i - q_j) \bigr\rvert & \text{if } h_i = h_j \text{ and } 0 < \text{hp}_i - \text{hp}_j \le 120\text{ kb} \\ \min\!\bigl(\lvert (r_i - r_j) - (q_i - q_j) \rvert,\; \lvert \lvert p_i - p_j \rvert - (q_i - q_j) \rvert\bigr) & \text{otherwise} \end{cases}": (
        '<div class="eq-block"><div class="eq-body">'
        '<math display="block" xmlns="http://www.w3.org/1998/Math/MathML">'
        '<mrow>'
        '<msub><mi>&#x03B4;</mi><mrow><mi>j</mi><mi>i</mi></mrow></msub><mo>=</mo>'
        '<mo>{</mo>'
        '<mtable columnalign="left left" columnspacing="1.2em" rowspacing="0.4em">'
        '<mtr>'
        '<mtd><mrow><mo>|</mo><mo>(</mo><msub><mtext>hp</mtext><mi>i</mi></msub><mo>&#x2212;</mo><msub><mtext>hp</mtext><mi>j</mi></msub><mo>)</mo>'
        '<mo>&#x2212;</mo><mo>(</mo><msub><mi>q</mi><mi>i</mi></msub><mo>&#x2212;</mo><msub><mi>q</mi><mi>j</mi></msub><mo>)</mo><mo>|</mo></mrow></mtd>'
        '<mtd><mrow><mtext>if&#xA0;</mtext><msub><mi>h</mi><mi>i</mi></msub><mo>=</mo><msub><mi>h</mi><mi>j</mi></msub>'
        '<mtext>&#xA0;and&#xA0;</mtext><mn>0</mn><mo>&lt;</mo><msub><mtext>hp</mtext><mi>i</mi></msub><mo>&#x2212;</mo><msub><mtext>hp</mtext><mi>j</mi></msub>'
        '<mo>&#x2264;</mo><mn>120</mn><mtext>&#xA0;kb</mtext></mrow></mtd>'
        '</mtr>'
        '<mtr>'
        '<mtd><mrow><mi>min</mi><mo>(</mo>'
        '<mo>|</mo><mo>(</mo><msub><mi>r</mi><mi>i</mi></msub><mo>&#x2212;</mo><msub><mi>r</mi><mi>j</mi></msub><mo>)</mo>'
        '<mo>&#x2212;</mo><mo>(</mo><msub><mi>q</mi><mi>i</mi></msub><mo>&#x2212;</mo><msub><mi>q</mi><mi>j</mi></msub><mo>)</mo><mo>|</mo><mo>,</mo><mspace width="0.33em"/>'
        '<mo>|</mo><mo>|</mo><msub><mi>p</mi><mi>i</mi></msub><mo>&#x2212;</mo><msub><mi>p</mi><mi>j</mi></msub><mo>|</mo>'
        '<mo>&#x2212;</mo><mo>(</mo><msub><mi>q</mi><mi>i</mi></msub><mo>&#x2212;</mo><msub><mi>q</mi><mi>j</mi></msub><mo>)</mo><mo>|</mo>'
        '<mo>)</mo></mrow></mtd>'
        '<mtd><mtext>otherwise</mtext></mtd>'
        '</mtr>'
        '</mtable>'
        '</mrow></math>'
        '</div><span class="eq-num">(3)</span></div>'
    ),
    r"Q = \operatorname{clamp}_{[0,60]}\!\left(\operatorname{round}\!\left(60 \cdot \frac{\max(0, S_1 - S_2)}{S_1} \cdot \mu_{\text{id}}(I_{\text{sub}}) \cdot \mu_{\text{clip}}(f_{\text{aln}})\right)\right)": (
        '<div class="eq-block"><div class="eq-body">'
        '<math display="block" xmlns="http://www.w3.org/1998/Math/MathML">'
        '<mrow>'
        '<mi>Q</mi><mo>=</mo>'
        '<msub><mtext>clamp</mtext><mrow><mo>[</mo><mn>0</mn><mo>,</mo><mn>60</mn><mo>]</mo></mrow></msub>'
        '<mo>(</mo><mtext>round</mtext><mo>(</mo>'
        '<mn>60</mn><mo>&#x22C5;</mo>'
        '<mfrac><mrow><mi>max</mi><mo>(</mo><mn>0</mn><mo>,</mo><msub><mi>S</mi><mn>1</mn></msub><mo>&#x2212;</mo><msub><mi>S</mi><mn>2</mn></msub><mo>)</mo></mrow><msub><mi>S</mi><mn>1</mn></msub></mfrac>'
        '<mo>&#x22C5;</mo><msub><mi>&#x03BC;</mi><mtext>id</mtext></msub><mo>(</mo><msub><mi>I</mi><mtext>sub</mtext></msub><mo>)</mo>'
        '<mo>&#x22C5;</mo><msub><mi>&#x03BC;</mi><mtext>clip</mtext></msub><mo>(</mo><msub><mi>f</mi><mtext>aln</mtext></msub><mo>)</mo>'
        '<mo>)</mo><mo>)</mo>'
        '</mrow></math>'
        '</div><span class="eq-num">(4)</span></div>'
    ),
}


def latex_inline_to_html(expr):
    """Convert inline LaTeX math expressions cleanly to semantic HTML math spans."""
    s = expr.strip()

    # Handle exact complex inline expressions first for typographic perfection
    exact_map = {
        r"N = \sum_{h=1}^{H} |P_h|": "<i>N</i> = &Sigma;<sub><i>h</i>=1</sub><sup><i>H</i></sup> |<i>P</i><sub><i>h</i></sub>|",
        r"\bar{\ell} = N/r = 95.3\text{ bp}": "&#x2113;&#x0304; = <i>N</i>/<i>r</i> = 95.3 bp",
        r"\beta(\delta) = \min(\lfloor 0.008\,\delta \rfloor + 4\lceil\log_2(\delta + 1)\rceil,\; 3 w(a_i))": (
            "&beta;(&delta;) = min(&lfloor;0.008&thinsp;&delta;&rfloor; + 4&lceil;log<sub>2</sub>(&delta; + 1)&rceil;, 3<i>w</i>(<i>a</i><sub><i>i</i></sub>))"
        ),
        r"\mu_{\text{id}}(I_{\text{sub}}) = \operatorname{clamp}_{[0.15, 1.0]}\bigl(1 - 15\max(0, I_0 - I_{\text{sub}})\bigr)": (
            "&mu;<sub>id</sub>(<i>I</i><sub>sub</sub>) = clamp<sub>[0.15, 1.0]</sub>(1 &minus; 15&thinsp;max(0, <i>I</i><sub>0</sub> &minus; <i>I</i><sub>sub</sub>))"
        ),
        r"S_2 = \max(S_{\text{intra}}, S_{\text{cross-chr}}, S_{\text{decoy}})": (
            "<i>S</i><sub>2</sub> = max(<i>S</i><sub>intra</sub>, <i>S</i><sub>cross-chr</sub>, <i>S</i><sub>decoy</sub>)"
        ),
        r"\alpha = \log(3.86)/\log(5.27) \approx 0.81": (
            "&alpha; = log(3.86)/log(5.27) &approx; 0.81"
        ),
        r"O(r_{\text{GBWT}} + \lvert V \rvert + \lvert M_{\text{min}} \rvert)": (
            "<i>O</i>(<i>r</i><sub>GBWT</sub> + |<i>V</i>| + |<i>M</i><sub>min</sub>|)"
        ),
        r"O(\lvert D_c \rvert + \lvert P_c \rvert)": (
            "<i>O</i>(|<i>D</i><sub><i>c</i></sub>| + |<i>P</i><sub><i>c</i></sub>|)"
        ),
        r"O(\lvert D_c \rvert + \lvert P_c \rvert) \le 20.04\text{ GiB}": (
            "<i>O</i>(|<i>D</i><sub><i>c</i></sub>| + |<i>P</i><sub><i>c</i></sub>|) &le; 20.04 GiB"
        ),
        r"O(|D|+|P|)": "<i>O</i>(|<i>D</i>| + |<i>P</i>|)",
        r"d_i = M[i].\mathrm{dest}": "<i>d</i><sub><i>i</i></sub> = <i>M</i>[<i>i</i>].dest",
        r"\omega_i = M[i].\mathrm{off}": "&omega;<sub><i>i</i></sub> = <i>M</i>[<i>i</i>].off",
        r"\ell_i = M[i].\mathrm{len}": "&#x2113;<sub><i>i</i></sub> = <i>M</i>[<i>i</i>].len",
        r"o \in [0, \ell_i)": "<i>o</i> &isin; [0, &#x2113;<sub><i>i</i></sub>)",
        r"\mathcal{G} = (V, E, \mathcal{P})": "&#x1D4A2; = (<i>V</i>, <i>E</i>, &#x1D4AB;)",
        r"\mathcal{G}_c = (V_c, E_c, \mathcal{P}_c)": "&#x1D4A2;<sub><i>c</i></sub> = (<i>V</i><sub><i>c</i></sub>, <i>E</i><sub><i>c</i></sub>, &#x1D4AB;<sub><i>c</i></sub>)",
        r"c \in \{1, \dots, 24\}": "<i>c</i> &isin; {1, &hellip;, 24}",
        r"\phi: V \to V^+": "&phi;: <i>V</i> &rarr; <i>V</i><sup>+</sup>",
        r"\phi: V_c \to V_c^+": "&phi;: <i>V</i><sub><i>c</i></sub> &rarr; <i>V</i><sub><i>c</i></sub><sup>+</sup>",
        r"P_h \in \mathcal{P}_c": "<i>P</i><sub><i>h</i></sub> &isin; &#x1D4AB;<sub><i>c</i></sub>",
        r"v \in V_c": "<i>v</i> &isin; <i>V</i><sub><i>c</i></sub>",
        r"a_i = (q_i, r_i, h_i, \text{hp}_i, p_i, \ell_i)": (
            "<i>a</i><sub><i>i</i></sub> = (<i>q</i><sub><i>i</i></sub>, <i>r</i><sub><i>i</i></sub>, <i>h</i><sub><i>i</i></sub>, hp<sub><i>i</i></sub>, <i>p</i><sub><i>i</i></sub>, &#x2113;<sub><i>i</i></sub>)"
        ),
        r"M[0 \dots r-1]": "<i>M</i>[0 &hellip; <i>r</i> &minus; 1]",
        r"-500 \le \Delta r \le 120\text{ kb}": "&minus;500 &le; &Delta;<i>r</i> &le; 120 kb",
        r"\Delta q \le 25\text{ kb}": "&Delta;<i>q</i> &le; 25 kb",
        r"(S_1 - S_2)/S_1 < 0.15": "(<i>S</i><sub>1</sub> &minus; <i>S</i><sub>2</sub>)/<i>S</i><sub>1</sub> &lt; 0.15",
        r"\delta = |\Delta h - \Delta q|": "&delta; = |&Delta;<i>h</i> &minus; &Delta;<i>q</i>|",
        r"O(\text{deg})": "<i>O</i>(deg)",
        r"\bar{\ell} = 95.3\text{ bp}": "&#x2113;&#x0304; = 95.3 bp",
        r"|\text{len}(\text{REF}) - \text{len}(\text{ALT})| \ge 50\text{ bp}": (
            "|len(REF) &minus; len(ALT)| &ge; 50 bp"
        ),
        r"f_{\text{aln}}": "<i>f</i><sub>aln</sub>",
        r"N_c = \sum_{h=1}^{H_c} |P_h|": "<i>N</i><sub><i>c</i></sub> = &Sigma;<sub><i>h</i>=1</sub><sup><i>H</i><sub><i>c</i></sub></sup> |<i>P</i><sub><i>h</i></sub>|",
        r"\omega_i + o \ge \ell_{i'}": "&omega;<sub><i>i</i></sub> + <i>o</i> &ge; &#x2113;<sub><i>i</i>&prime;</sub>",
        r"\delta_{ji} \le 60\text{ kb}": "&delta;<sub><i>ji</i></sub> &le; 60 kb",
        r"\bar{\ell} = 94.85\text{ bp}": "&#x2113;&#x0304; = 94.85 bp",
        r"0 \le \text{ref\_start} < \text{ref\_end} \le \text{ref\_len}": "0 &le; ref_start &lt; ref_end &le; ref_len",
        r"\mu_{\text{id}}(I_{\text{sub}})": "&mu;<sub>id</sub>(<i>I</i><sub>sub</sub>)",
        r"\mu_{\text{clip}}(f_{\text{aln}})": "&mu;<sub>clip</sub>(<i>f</i><sub>aln</sub>)",
    }
    if s in exact_map:
        return f'<span class="math-inline">{exact_map[s]}</span>'

    # General clean converter for remaining short inline expressions
    s = html.escape(s)
    s = s.replace(r"\_", "_")
    s = re.sub(r"\\text\{([^}]+)\}", r"\1", s)
    s = s.replace(r"\bar{\ell}", "&#x2113;&#x0304;")
    repls = [
        (r"\lvert", "|"), (r"\rvert", "|"),
        (r"\bigl", ""), (r"\bigr", ""),
        (r"\text{ bp}", " bp"), (r"\text{ kb}", " kb"), (r"\text{ GiB}", " GiB"),
        (r"\text{pos}", "pos"), (r"\text{len}", "len"), (r"\text{pfp}", "pfp"),
        (r"\text{hap}", "hap"), (r"\text{decoy}", "decoy"), (r"\text{sub}", "sub"),
        (r"\text{hp}", "hp"), (r"\text{deg}", "deg"),
        (r"\log", "log"), (r"\cdot", "&middot;"),
        (r"\phi", "&phi;"), (r"\delta", "&delta;"), (r"\Delta", "&Delta;"),
        (r"\sigma", "&sigma;"), (r"\beta", "&beta;"), (r"\gamma", "&gamma;"),
        (r"\alpha", "&alpha;"), (r"\omega", "&omega;"), (r"\mu", "&mu;"),
        (r"\ell", "&#x2113;"),
        (r"\le", "&le;"), (r"\ge", "&ge;"), (r"\ll", "&ll;"),
        (r"\propto", "&prop;"), (r"\approx", "&approx;"), (r"\to", "&rarr;"),
        (r"\in", "&isin;"), (r"\dots", "&hellip;"),
        (r"\%", "%"),
    ]
    for k, v in repls:
        s = s.replace(k, v)

    # Convert _{...} / ^{...} and single-char _x / ^x
    s = re.sub(r"_\{([^}]+)\}", r"<sub>\1</sub>", s)
    s = re.sub(r"\^\{([^}]+)\}", r"<sup>\1</sup>", s)
    s = re.sub(r"_([A-Za-z0-9]+)", r"<sub>\1</sub>", s)
    s = re.sub(r"\^([A-Za-z0-9+]+)", r"<sup>\1</sup>", s)

    # Italicize standalone single Latin math letters outside HTML tags/entities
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


def img_to_data_uri(path):
    with open(path, "rb") as fh:
        b64 = base64.b64encode(fh.read()).decode("ascii")
    ext = os.path.splitext(path)[1].lower()
    mime = "image/png" if ext == ".png" else "image/svg+xml"
    return f"data:{mime};base64,{b64}"


def format_inline(text):
    """Format inline Markdown (code, bold, italic, links, inline math) safely."""
    placeholders = {}

    def stash(html_snip):
        key = f"@@PH{len(placeholders)}@@"
        placeholders[key] = html_snip
        return key

    # 1. Inline code spans `...`
    def repl_code(m):
        return stash(f"<code>{html.escape(m.group(1))}</code>")
    text = re.sub(r"`([^`]+)`", repl_code, text)

    # 2. Inline math $...$
    def repl_math(m):
        return stash(latex_inline_to_html(m.group(1)))
    text = re.sub(r"(?<!\\)\$([^$]+)\$", repl_math, text)

    # 3. Links [label](url)
    def repl_link(m):
        lbl = html.escape(m.group(1))
        url = html.escape(m.group(2), quote=True)
        return stash(f'<a href="{url}">{lbl}</a>')
    text = re.sub(r"\[([^\]]+)\]\(([^)]+)\)", repl_link, text)

    # Escape remaining raw text
    text = html.escape(text)
    # Restore unescaped literal \$
    text = text.replace(r"\$", "$")

    # 4. Bold and italic
    text = re.sub(r"\*\*([^*]+)\*\*", r"<strong>\1</strong>", text)
    text = re.sub(r"(?<!\*)\*([^*]+)\*(?!\*)", r"<em>\1</em>", text)

    # Unstash placeholders
    for key, val in placeholders.items():
        text = text.replace(key, val)
    return text


def markdown_to_html(md_text, docs_dir):
    lines = md_text.splitlines()
    html_parts = []
    i = 0
    in_abstract = False
    n = len(lines)

    while i < n:
        ln = lines[i].rstrip()

        if not ln.strip():
            i += 1
            continue

        # Horizontal rules -> subtle section spacing
        if ln.strip() == "---":
            if in_abstract:
                html_parts.append("</div>")
                in_abstract = False
            i += 1
            continue

        # Title (H1)
        if ln.startswith("# "):
            title = format_inline(ln[2:].strip())
            html_parts.append('<div class="title-block">')
            html_parts.append('<div class="journal-kicker">TECHNICAL WHITE PAPER</div>')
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
            h2_html = format_inline(h2_raw)
            if h2_raw == "Abstract":
                html_parts.append('<div class="abstract-box">')
                html_parts.append(f'<div class="abstract-label">{h2_html}</div>')
                in_abstract = True
            elif h2_raw in ("Online Methods", "Methods", "Supplementary Material", "Supplemental Information"):
                html_parts.append(f'<h2 class="page-break-before">{h2_html}</h2>')
            else:
                html_parts.append(f"<h2>{h2_html}</h2>")
            i += 1
            continue

        # H3 subsection headers
        if ln.startswith("### "):
            h3_html = format_inline(ln[4:].strip())
            html_parts.append(f"<h3>{h3_html}</h3>")
            i += 1
            continue

        # Display math block $$...$$
        if ln.strip().startswith("$$") and ln.strip().endswith("$$"):
            expr = ln.strip()[2:-2].strip()
            if expr not in DISPLAY_EQUATIONS:
                raise ValueError(f"Unmapped display equation: {expr}")
            html_parts.append(DISPLAY_EQUATIONS[expr])
            i += 1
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
            if j < n and (
                lines[j].startswith("**Figure ")
                or lines[j].startswith("**Supplementary Figure ")
                or lines[j].startswith("**Supplemental Figure ")
            ):
                cap_html = f"<figcaption>{format_inline(lines[j].strip())}</figcaption>"
                i = j + 1
            else:
                i += 1
            html_parts.append(
                f'<figure class="paper-figure"><img src="{data_uri}" alt="{html.escape(alt_txt)}" />{cap_html}</figure>'
            )
            continue

        # Markdown Table
        if ln.lstrip().startswith("|"):
            tbl_lines = []
            while i < n and lines[i].lstrip().startswith("|"):
                tbl_lines.append(lines[i].strip())
                i += 1
            headers = [c.strip() for c in tbl_lines[0].strip("|").split("|")]
            body_rows = []
            for row_ln in tbl_lines[2:]:
                body_rows.append([c.strip() for c in row_ln.strip("|").split("|")])
            tbl_html = ['<div class="table-wrap"><table><thead><tr>']
            for h in headers:
                tbl_html.append(f"<th>{format_inline(h)}</th>")
            tbl_html.append("</tr></thead><tbody>")
            for row in body_rows:
                tbl_html.append("<tr>" + "".join(f"<td>{format_inline(c)}</td>" for c in row) + "</tr>")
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

        # Ordered list (fixed single-backslash regex!)
        if re.match(r"^\d+\.\s+", ln):
            items = []
            while i < n and re.match(r"^\d+\.\s+", lines[i]):
                items.append(f"<li>{format_inline(re.sub(r'^\d+\.\s+', '', lines[i]).strip())}</li>")
                i += 1
            html_parts.append("<ol>" + "".join(items) + "</ol>")
            continue

        # Regular paragraph
        para_lines = [ln.strip()]
        i += 1
        while (
            i < n
            and lines[i].strip()
            and not lines[i].startswith(("#", "- ", "|", "![", "$$", "---"))
            and not re.match(r"^\d+\.\s+", lines[i])
        ):
            para_lines.append(lines[i].strip())
            i += 1
        para_text = " ".join(para_lines)
        if re.match(r"^\*\*(?:Supplemental\s+)?Table\s+[S0-9]", para_text):
            html_parts.append(f'<p class="table-title">{format_inline(para_text)}</p>')
        else:
            html_parts.append(f"<p>{format_inline(para_text)}</p>")

    if in_abstract:
        html_parts.append("</div>")

    body_html = "\n".join(html_parts)
    plain_check = re.sub(r"<[^>]+>", " ", body_html)
    assert "$$" not in plain_check, "Found unrendered $$ in HTML!"
    assert r"\text{" not in plain_check and r"\lvert" not in plain_check, "Found unrendered LaTeX macro in HTML!"

    full_html = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8" />
<title>TagAlign uses a sampled Move-TAG index for long-read alignment to human pangenomes</title>
<style>
  @page {{
    size: letter;
    margin: 0.60in 0.64in 0.64in 0.64in;
  }}
  * {{ box-sizing: border-box; }}
  body {{
    font-family: "Liberation Serif", "DejaVu Serif", Georgia, serif;
    font-size: 9.2pt;
    line-height: 1.42;
    color: #0F172A;
    margin: 0;
    padding: 0;
  }}
  .title-block {{
    border-top: 3.5px solid #0F766E;
    padding-top: 10pt;
    margin-bottom: 10pt;
  }}
  .journal-kicker {{
    font-family: "Liberation Sans", "DejaVu Sans", sans-serif;
    font-size: 7.2pt;
    font-weight: 700;
    letter-spacing: 0.10em;
    color: #0F766E;
    margin-bottom: 5pt;
  }}
  h1 {{
    font-family: "Liberation Sans", "DejaVu Sans", sans-serif;
    font-size: 16.0pt;
    line-height: 1.20;
    font-weight: 700;
    color: #0F172A;
    margin: 0 0 7pt 0;
  }}
  .author-meta {{
    font-family: "Liberation Sans", "DejaVu Sans", sans-serif;
    font-size: 8.2pt;
    line-height: 1.40;
    color: #334155;
  }}
  .author-meta a {{
    color: #0F766E;
    text-decoration: none;
  }}
  .abstract-box {{
    background: #F8FAFC;
    border-left: 3px solid #0F766E;
    padding: 8pt 11pt;
    margin: 8pt 0 12pt 0;
    font-size: 8.85pt;
    line-height: 1.40;
  }}
  .abstract-label {{
    font-family: "Liberation Sans", "DejaVu Sans", sans-serif;
    font-size: 7.8pt;
    font-weight: 700;
    text-transform: uppercase;
    letter-spacing: 0.08em;
    color: #0F766E;
    margin-bottom: 3.5pt;
  }}
  .abstract-box p {{
    margin: 0;
    text-align: justify;
  }}
  h2 {{
    font-family: "Liberation Sans", "DejaVu Sans", sans-serif;
    font-size: 11.4pt;
    font-weight: 700;
    color: #0F172A;
    border-bottom: 1px solid #CBD5E1;
    padding-bottom: 2.5pt;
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
    font-family: "Liberation Sans", "DejaVu Sans", sans-serif;
    font-size: 9.6pt;
    font-weight: 700;
    color: #0F766E;
    margin: 10pt 0 4.5pt 0;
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
    font-family: "DejaVu Sans Mono", monospace;
    font-size: 7.9pt;
    color: #0F172A;
    background: transparent;
    padding: 0 1pt;
  }}
  a {{
    color: #0F766E;
    text-decoration: none;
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
    padding: 4.5pt 8pt;
    background: #FAFCFC;
    border-left: 2px solid #99F6E4;
    break-inside: avoid;
  }}
  .eq-body {{
    flex: 1;
    text-align: center;
    font-size: 9.5pt;
  }}
  .eq-num {{
    font-family: "Liberation Sans", "DejaVu Sans", sans-serif;
    font-size: 8.0pt;
    color: #475569;
    margin-left: 10pt;
  }}
  figure.paper-figure {{
    margin: 8pt 0 10pt 0;
    padding: 5pt 0 4pt 0;
    border-top: 0.75px solid #E2E8F0;
    border-bottom: 0.75px solid #E2E8F0;
    break-inside: avoid;
    page-break-inside: avoid;
  }}
  figure.paper-figure img {{
    display: block;
    width: 97%;
    height: auto;
    margin: 0 auto 5pt auto;
  }}
  figcaption {{
    font-family: "Liberation Sans", "DejaVu Sans", sans-serif;
    font-size: 7.7pt;
    line-height: 1.35;
    color: #334155;
    text-align: justify;
  }}
  figcaption strong {{
    color: #0F172A;
  }}
  .table-title {{
    break-after: avoid;
    page-break-after: avoid;
    margin: 8pt 0 4pt 0;
  }}
  .table-wrap {{
    margin: 4pt 0 7pt 0;
    break-inside: avoid;
    page-break-inside: avoid;
  }}
  table {{
    width: 100%;
    border-collapse: collapse;
    font-family: "Liberation Sans", "DejaVu Sans", sans-serif;
    font-size: 7.5pt;
    line-height: 1.28;
  }}
  thead tr {{
    border-top: 1.5px solid #0F172A;
    border-bottom: 1.5px solid #0F172A;
    background: #F8FAFC;
  }}
  th {{
    text-align: left;
    padding: 3.4pt 5pt;
    font-weight: 700;
    color: #0F172A;
  }}
  td {{
    padding: 2.9pt 5pt;
    border-bottom: 0.5px solid #E2E8F0;
    vertical-align: top;
  }}
  tbody tr:last-child td {{
    border-bottom: 1.5px solid #0F172A;
  }}
</style>
</head>
<body>
{body_html}
</body>
</html>"""
    return full_html


def validate_rendered_html(html_str: str) -> None:
    """Fail closed on unrendered math commands, broken placeholders, or forbidden headers."""
    # Strip <code>...</code> and <style>...</style> before checking prose
    stripped = re.sub(r"<style[^>]*>.*?</style>", "", html_str, flags=re.S)
    stripped = re.sub(r"<code>.*?</code>", "", stripped, flags=re.S)
    bad_macros = re.findall(r"\\(?:frac|text|operatorname|bigl|bigr|left|right|lvert|rvert|bar|lfloor|rfloor|lceil|rceil|log|cdot)", stripped)
    if bad_macros:
        raise ValueError(f"Unrendered LaTeX macros leaked into HTML: {bad_macros[:5]}")
    if "@@PH" in stripped:
        raise ValueError("Unexpanded placeholder token found in rendered HTML")
    if "Nature Methods" in stripped or "Brief Communication" in stripped:
        raise ValueError("Forbidden journal label found in rendered white paper HTML")
    for banned in ("negative tax", "negative-tax", "gnu time", "tagidx06", "per-sample indexing tax", "competitor"):
        if banned in stripped.lower():
            raise ValueError(f"Forbidden/opaque term '{banned}' found in rendered white paper HTML")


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
    from pathlib import Path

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
    validate_rendered_html(html_str)

    header_tpl = (
        '<div style="width:100%;font-family:Liberation Sans,sans-serif;font-size:7pt;'
        'color:#64748B;padding:0 0.64in;display:flex;justify-content:space-between;">'
        '<span>Sulovari — TagAlign v2.2.0-beta (Technical White Paper)</span>'
        '<span>Sampled Move-TAG long-read pangenome alignment</span></div>'
    )
    footer_tpl = (
        '<div style="width:100%;font-family:Liberation Sans,sans-serif;font-size:7.2pt;'
        'color:#64748B;padding:0 0.64in;display:flex;justify-content:space-between;">'
        '<span>github.com/asulovar/tagalign</span>'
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
                margin={"top": "0.60in", "bottom": "0.64in", "left": "0.64in", "right": "0.64in"},
            )
            browser.close()

    if args.copy_pdf:
        dst = Path(args.copy_pdf).resolve()
        dst.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(out_pdf, dst)

    sz = out_pdf.stat().st_size / (1024 * 1024)
    print(f"Generated print-ready PDF -> {out_pdf} ({sz:.2f} MiB)")


if __name__ == "__main__":
    main()
