#!/usr/bin/env python3
"""
16_build_npj_html_article.py
Convert latex_npj_microgravity/main.tex + references.bib into a publication-grade
Nature Portfolio / npj Microgravity online Research Article HTML page at
docs/manuscript.html, with sticky section navigation, clickable high-res figure
lightbox, full resolved bibliography, and direct PDF/Word/Supplementary links.
"""

from __future__ import annotations

import html
import pathlib
import re
import subprocess

REPO_ROOT = pathlib.Path(__file__).resolve().parents[1]
LATEX_DIR = REPO_ROOT / "latex_npj_microgravity"
DOCS_DIR = REPO_ROOT / "docs"
OUT_HTML = DOCS_DIR / "manuscript.html"

# Map latex_npj_microgravity/figures/*.png -> docs/assets/*.png
FIG_PATH_MAP = {
    "figures/graphical_abstract.png": "assets/graphical_abstract_npj.png",
    "figures/fig_synthesis_kinetics_and_buffering.png": "assets/fig13_npj_synthesis_kinetics_buffering.png",
    "figures/fig_pathway_venn_3way.png": "assets/fig14_pathway_venn_3way.png",
    "figures/fig_pathway_venn_2way_montage.png": "assets/fig15_pathway_venn_2way_montage.png",
    "figures/fig_gene_venn_3way.png": "assets/fig16_gene_venn_3way.png",
    "figures/fig_gene_venn_2way_montage.png": "assets/fig17_gene_venn_2way_montage.png",
    "figures/fig_ggplantmap_gene_clusters.png": "assets/fig18_ggplantmap_gene_clusters.png",
    "figures/fig_ggplantmap_pathway_clusters.png": "assets/fig19_ggplantmap_pathway_clusters.png",
    "figures/fig_cellchat_root_communication.png": "assets/fig20_cellchat_root_communication.png",
    "figures/fig_ppa_cellchat_spatial.png": "assets/fig21_ppa_cellchat_spatial.png",
    "figures/fig_systems_synthesis_montage.png": "assets/fig22_systems_synthesis_montage.png",
    "figures/fig_tissue_go_kegg_rpm_vs_iss.png": "assets/fig14_tissue_go_kegg_rpm_vs_iss.png",
    "figures/fig_wgcna_pca_systems_overview.png": "assets/fig15_wgcna_pca_systems_overview.png",
    "figures/fig_unified_3way_venns.png": "assets/fig05_unified_3way_venns.png",
    "figures/fig_scrna_atlas_niche_audit.png": "assets/fig06_scrna_atlas_niche_audit.png",
}


def run_pandoc_fragment() -> str:
    cmd = [
        "pandoc", "main.tex",
        "--from=latex",
        "--to=html5",
        "--citeproc",
        "--bibliography=references.bib",
        "--lua-filter=pdf_to_png.lua",
        "--mathml",
        "--section-divs",
    ]
    res = subprocess.run(cmd, cwd=LATEX_DIR, capture_output=True, text=True, check=True)
    return res.stdout


def rewrite_paths_and_enhance(body: str) -> tuple[str, list[tuple[str, str]]]:
    # Rewrite ../docs/assets/ -> assets/
    body = body.replace("../docs/assets/", "assets/")
    for src_rel, dst_rel in FIG_PATH_MAP.items():
        body = body.replace(f'src="{src_rel}"', f'src="{dst_rel}"')

    # Add loading="lazy" decoding="async" to figures (except first graphical abstract)
    img_idx = 0
    def _enhance_img(m: re.Match) -> str:
        nonlocal img_idx
        img_idx += 1
        tag = m.group(0)
        if img_idx == 1:
            return tag.replace("<img ", '<img fetchpriority="high" decoding="async" class="article-fig-img" ')
        return tag.replace("<img ", '<img loading="lazy" decoding="async" class="article-fig-img" ')

    body = re.sub(r"<img\s+[^>]+>", _enhance_img, body)

    # Wrap tables in responsive scroll container
    body = re.sub(r"(<table\b[^>]*>.*?</table>)", r'<div class="table-scroll">\1</div>', body, flags=re.S)

    # Extract h1/h2 sections for sticky TOC (ensure every h1/h2 has an id)
    toc: list[tuple[str, str]] = []
    sec_counter = 0

    def _add_heading_id(m: re.Match) -> str:
        nonlocal sec_counter
        lvl, attrs, inner = m.group(1), m.group(2), m.group(3)
        clean_text = re.sub(r"<[^>]+>", "", inner).strip()
        if not clean_text:
            return m.group(0)
        id_m = re.search(r'id="([^"]+)"', attrs)
        if id_m:
            hid = id_m.group(1)
        else:
            sec_counter += 1
            slug = re.sub(r"[^a-z0-9]+", "-", clean_text.lower()).strip("-")[:40]
            hid = f"sec-{sec_counter}-{slug}"
            attrs = f'{attrs} id="{hid}"'
        if lvl == "1":
            toc.append((hid, clean_text))
        return f"<h{lvl}{attrs}>{inner}</h{lvl}>"

    body = re.sub(r"<h([12])([^>]*)>(.*?)</h\1>", _add_heading_id, body, flags=re.S)

    # Add References heading if pandoc generated div#refs without heading
    if 'id="refs"' in body and ">References<" not in body:
        body = body.replace(
            '<div id="refs"',
            '<h1 id="sec-references">References</h1>\n<div id="refs"',
            1,
        )
        toc.append(("sec-references", "References"))

    return body, toc


def build_html(body: str, toc: list[tuple[str, str]]) -> str:
    toc_links = "\n".join(
        f'          <li><a href="#{html.escape(hid)}">{html.escape(title)}</a></li>'
        for hid, title in toc
    )

    return f"""<!doctype html>
<html lang="en">
<head>
  <meta charset="utf-8">
  <meta name="viewport" content="width=device-width, initial-scale=1">
  <meta name="color-scheme" content="light dark">
  <title>npj Microgravity Article View | Multi-scale plant root adaptation to microgravity (RPM_omics)</title>
  <meta name="description" content="npj Microgravity journal-style interactive article view of Multi-scale molecular, cellular, and physical adaptation of plant roots to simulated and orbital microgravity.">
  <style>
    :root {{
      --npj-crimson: #991b1b;
      --npj-crimson-dark: #f87171;
      --npj-navy: #0f172a;
      --npj-accent: #165e6d;
      --bg: #ffffff;
      --surface: #f8fafc;
      --text: #1e293b;
      --muted: #475569;
      --border: #e2e8f0;
      --code-bg: #f1f5f9;
      color-scheme: light dark;
    }}
    @media (prefers-color-scheme: dark) {{
      :root {{
        --bg: #0d1117;
        --surface: #161b22;
        --text: #e6edf3;
        --muted: #9ba7b4;
        --border: #30363d;
        --code-bg: #1f2630;
        --npj-crimson: #ef4444;
        --npj-accent: #58c1d1;
      }}
    }}
    * {{ box-sizing: border-box; }}
    html {{ scroll-behavior: smooth; }}
    dialog:modal {{ overscroll-behavior: contain; }}
    body {{
      margin: 0;
      background: var(--bg);
      color: var(--text);
      font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, "Helvetica Neue", Arial, sans-serif;
      line-height: 1.65;
    }}
    /* Nature Portfolio / npj Microgravity Masthead */
    .npj-topbar {{
      background: #0f172a;
      color: #f8fafc;
      border-bottom: 4px solid #991b1b;
    }}
    .npj-topbar-inner {{
      max-width: 1220px;
      margin: 0 auto;
      padding: 0.75rem 1.5rem;
      display: flex;
      flex-wrap: wrap;
      align-items: center;
      justify-content: space-between;
      gap: 0.75rem;
    }}
    .npj-brand {{
      display: flex;
      align-items: baseline;
      gap: 0.65rem;
      text-decoration: none;
      color: #ffffff;
    }}
    .npj-brand .np-tag {{
      font-family: Georgia, "Times New Roman", serif;
      font-size: 0.9rem;
      letter-spacing: 0.03em;
      color: #cbd5e1;
      border-right: 1px solid #475569;
      padding-right: 0.65rem;
    }}
    .npj-brand .journal-name {{
      font-size: 1.25rem;
      font-weight: 700;
      letter-spacing: -0.01em;
    }}
    .npj-brand .journal-name em {{
      font-style: italic;
      font-weight: 400;
      color: #fca5a5;
    }}
    .npj-top-actions {{
      display: flex;
      flex-wrap: wrap;
      gap: 0.5rem;
    }}
    .npj-top-actions a {{
      color: #e2e8f0;
      text-decoration: none;
      font-size: 0.85rem;
      font-weight: 600;
      padding: 0.35rem 0.75rem;
      border-radius: 6px;
      border: 1px solid #475569;
    }}
    .npj-top-actions a.primary {{
      background: #991b1b;
      border-color: #991b1b;
      color: #ffffff;
    }}
    .npj-top-actions a:hover {{
      border-color: #94a3b8;
      background: rgba(255,255,255,0.08);
    }}
    .npj-top-actions a.primary:hover {{
      background: #b91c1c;
    }}

    /* Article Header */
    .article-hero {{
      border-bottom: 1px solid var(--border);
      background: var(--surface);
      padding: 2.25rem 1.5rem 1.75rem;
    }}
    .article-hero-inner {{
      max-width: 1180px;
      margin: 0 auto;
    }}
    .article-badges {{
      display: flex;
      flex-wrap: wrap;
      gap: 0.5rem;
      margin-bottom: 0.85rem;
      font-size: 0.78rem;
      font-weight: 700;
      text-transform: uppercase;
      letter-spacing: 0.05em;
    }}
    .badge-type {{
      color: var(--npj-crimson);
    }}
    .badge-oa {{
      background: rgba(22, 163, 74, 0.14);
      color: #15803d;
      padding: 0.1rem 0.5rem;
      border-radius: 999px;
    }}
    @media (prefers-color-scheme: dark) {{
      .badge-oa {{ color: #4ade80; }}
    }}
    .article-hero h1 {{
      font-family: Georgia, "Palatino Linotype", "Book Antiqua", serif;
      font-size: clamp(1.7rem, 3vw, 2.35rem);
      line-height: 1.2;
      margin: 0 0 0.85rem;
      max-width: 960px;
      font-weight: 700;
    }}
    .author-line {{
      font-size: 1rem;
      font-weight: 600;
      margin: 0 0 0.3rem;
    }}
    .affil-line {{
      font-size: 0.88rem;
      color: var(--muted);
      margin: 0 0 1rem;
    }}
    .meta-strip {{
      display: flex;
      flex-wrap: wrap;
      gap: 1.25rem;
      font-size: 0.84rem;
      color: var(--muted);
      padding-top: 0.75rem;
      border-top: 1px solid var(--border);
    }}

    /* Two-column Reading Layout */
    .article-layout {{
      max-width: 1180px;
      margin: 0 auto;
      padding: 2rem 1.5rem 4rem;
      display: grid;
      grid-template-columns: 245px minmax(0, 1fr);
      gap: 2.5rem;
      align-items: start;
    }}
    @media (max-width: 920px) {{
      .article-layout {{
        grid-template-columns: 1fr;
        gap: 1.5rem;
      }}
      .toc-sidebar {{ position: static !important; }}
    }}

    .toc-sidebar {{
      position: sticky;
      top: 1.25rem;
      font-size: 0.86rem;
    }}
    .toc-box {{
      background: var(--surface);
      border: 1px solid var(--border);
      border-radius: 10px;
      padding: 1rem 1.1rem;
      margin-bottom: 1rem;
    }}
    .toc-box h2 {{
      font-size: 0.78rem;
      text-transform: uppercase;
      letter-spacing: 0.06em;
      color: var(--muted);
      margin: 0 0 0.65rem;
    }}
    .toc-list {{
      list-style: none;
      margin: 0;
      padding: 0;
    }}
    .toc-list li {{
      margin-bottom: 0.42rem;
    }}
    .toc-list a {{
      color: var(--text);
      text-decoration: none;
      display: block;
      padding: 0.15rem 0;
      border-left: 2px solid transparent;
      padding-left: 0.5rem;
    }}
    .toc-list a:hover {{
      color: var(--npj-crimson);
      border-left-color: var(--npj-crimson);
    }}
    .sidebar-btn {{
      display: block;
      text-align: center;
      padding: 0.5rem 0.75rem;
      border-radius: 7px;
      border: 1px solid var(--border);
      text-decoration: none;
      font-weight: 600;
      font-size: 0.84rem;
      color: var(--text);
      background: var(--bg);
      margin-bottom: 0.45rem;
    }}
    .sidebar-btn.crimson {{
      background: #991b1b;
      border-color: #991b1b;
      color: #ffffff;
    }}
    .sidebar-btn:hover {{
      border-color: var(--npj-accent);
    }}

    /* Editorial Prose */
    .article-body {{
      font-family: Georgia, "Palatino Linotype", "Book Antiqua", serif;
      font-size: 1.04rem;
      line-height: 1.75;
      max-width: 780px;
    }}
    .article-body h1 {{
      font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, Arial, sans-serif;
      font-size: 1.45rem;
      font-weight: 700;
      margin: 2.35rem 0 0.85rem;
      padding-bottom: 0.35rem;
      border-bottom: 2px solid var(--border);
      scroll-margin-top: 1.5rem;
    }}
    .article-body h2 {{
      font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, Arial, sans-serif;
      font-size: 1.12rem;
      font-weight: 700;
      margin: 1.7rem 0 0.55rem;
      color: var(--text);
    }}
    .article-body p {{
      margin: 0 0 1.05rem;
    }}
    .article-body code {{
      font-family: ui-monospace, SFMono-Regular, Menlo, Monaco, Consolas, monospace;
      font-size: 0.84em;
      background: var(--code-bg);
      padding: 0.1rem 0.32rem;
      border-radius: 4px;
    }}
    .article-body figure {{
      margin: 1.8rem 0;
      padding: 1rem;
      background: var(--surface);
      border: 1px solid var(--border);
      border-radius: 10px;
    }}
    .article-fig-img {{
      display: block;
      width: 100%;
      height: auto;
      border-radius: 6px;
      background: #ffffff;
      cursor: zoom-in;
      margin-bottom: 0.75rem;
      border: 1px solid var(--border);
    }}
    .article-body figcaption {{
      font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, Arial, sans-serif;
      font-size: 0.88rem;
      line-height: 1.55;
      color: var(--muted);
    }}
    .article-body figcaption strong {{
      color: var(--text);
    }}
    .table-scroll {{
      overflow-x: auto;
      margin: 1.5rem 0;
      border: 1px solid var(--border);
      border-radius: 8px;
    }}
    .article-body table {{
      width: 100%;
      border-collapse: collapse;
      font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, Arial, sans-serif;
      font-size: 0.82rem;
      line-height: 1.4;
    }}
    .article-body table caption {{
      text-align: left;
      padding: 0.75rem 0.9rem;
      font-weight: 600;
      background: var(--surface);
      border-bottom: 1px solid var(--border);
      color: var(--text);
    }}
    .article-body th, .article-body td {{
      padding: 0.48rem 0.65rem;
      border-bottom: 1px solid var(--border);
      text-align: left;
      vertical-align: top;
    }}
    .article-body thead th {{
      background: var(--surface);
      font-weight: 700;
      white-space: nowrap;
    }}
    .references {{
      font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, Arial, sans-serif;
      font-size: 0.86rem;
      line-height: 1.55;
    }}
    .csl-entry {{
      margin-bottom: 0.6rem;
      padding-left: 1.5rem;
      text-indent: -1.5rem;
    }}
    /* Native Lightbox Dialog */
    dialog#article-dialog {{
      max-width: min(94vw, 1280px);
      max-height: 92vh;
      padding: 0;
      border: 1px solid var(--border);
      border-radius: 12px;
      background: var(--bg);
      color: var(--text);
      box-shadow: 0 24px 64px rgba(0, 0, 0, 0.4);
    }}
    dialog#article-dialog::backdrop {{
      background: rgba(15, 23, 42, 0.78);
      backdrop-filter: blur(3px);
      overflow: hidden;
      overscroll-behavior: contain;
    }}
    .dlg-head {{
      display: flex;
      justify-content: space-between;
      align-items: center;
      padding: 0.75rem 1.1rem;
      border-bottom: 1px solid var(--border);
      background: var(--surface);
      gap: 0.75rem;
    }}
    .dlg-body {{
      padding: 1rem;
      overflow: auto;
      max-height: 68vh;
      background: #ffffff;
      text-align: center;
    }}
    .dlg-body img {{
      max-width: 100%;
      height: auto;
    }}
    .dlg-cap {{
      padding: 0.9rem 1.2rem;
      font-size: 0.88rem;
      line-height: 1.55;
      color: var(--muted);
      border-top: 1px solid var(--border);
      max-height: 22vh;
      overflow-y: auto;
    }}
    .dlg-close {{
      padding: 0.35rem 0.75rem;
      border-radius: 6px;
      border: 1px solid var(--border);
      background: var(--bg);
      color: var(--text);
      font-weight: 600;
      cursor: pointer;
    }}
  </style>
</head>
<body>
  <header class="npj-topbar">
    <div class="npj-topbar-inner">
      <a class="npj-brand" href="index.html">
        <span class="np-tag">nature portfolio</span>
        <span class="journal-name"><em>npj</em> Microgravity</span>
      </a>
      <div class="npj-top-actions">
        <a href="index.html">&larr; Interactive Showcase</a>
        <a href="index.html#supplementary-figures">Supplementary Figures (20)</a>
        <a class="primary" href="assets/npj_microgravity_manuscript.pdf" target="_blank" rel="noopener">Download PDF</a>
        <a href="assets/npj_microgravity_manuscript.docx" download>Word (.docx)</a>
      </div>
    </div>
  </header>

  <section class="article-hero">
    <div class="article-hero-inner">
      <div class="article-badges">
        <span class="badge-type">Article</span>
        <span class="badge-oa">Open Access</span>
        <span>Preprint / Submission Draft</span>
      </div>
      <h1>Multi-scale molecular, cellular, and physical adaptation of plant roots to simulated and orbital microgravity</h1>
      <p class="author-line">Richard J. Barker<sup>1,2*</sup> <span style="font-weight:400;color:var(--muted);">(ORCID: 0000-0001-5681-9857)</span></p>
      <p class="affil-line"><sup>1</sup>Purdue University, West Lafayette, IN, USA &bull; <sup>2</sup>Collaborative Science Environment (CoSE) &bull; *Correspondence: <a href="mailto:dr.richard.barker@gmail.com" style="color:var(--npj-accent);">dr.richard.barker@gmail.com</a></p>
      <div class="meta-strip">
        <span><strong>Target Journal:</strong> <em>npj Microgravity</em> (Research Article)</span>
        <span><strong>Figures:</strong> Graphical Abstract + 13 Main Figures + 20 Supplementary Figures</span>
        <span><strong>Repository:</strong> <a href="https://github.com/dr-richard-barker/RPM_omics" target="_blank" rel="noopener" style="color:var(--npj-accent);">dr-richard-barker/RPM_omics</a></span>
      </div>
    </div>
  </section>

  <div class="article-layout">
    <aside class="toc-sidebar" aria-label="Article navigation">
      <div class="toc-box">
        <h2>Sections</h2>
        <ul class="toc-list">
{toc_links}
        </ul>
      </div>
      <div class="toc-box">
        <h2>Downloads &amp; Companion</h2>
        <a class="sidebar-btn crimson" href="assets/npj_microgravity_manuscript.pdf" target="_blank" rel="noopener">Download PDF (2-Col npj, 6.5 MB)</a>
        <a class="sidebar-btn" href="assets/npj_microgravity_manuscript.docx" download>Download Word (.docx)</a>
        <a class="sidebar-btn" href="index.html#supplementary-figures">Supplementary Figures (20)</a>
        <a class="sidebar-btn" href="index.html#pathway-atlas">Pathway Atlas SVGs (11)</a>
        <a class="sidebar-btn" href="index.html#physiospace">Interactive Tables</a>
      </div>
    </aside>

    <article class="article-body">
{body}
    </article>
  </div>

  <dialog id="article-dialog" closedby="any" aria-labelledby="dlg-title">
    <div class="dlg-head">
      <strong id="dlg-title">Figure Preview</strong>
      <div style="display:flex;gap:0.5rem;align-items:center;">
        <a id="dlg-open" class="dlg-close" href="#" target="_blank" rel="noopener" style="text-decoration:none;">Open Full-Res</a>
        <form method="dialog" style="margin:0;"><button class="dlg-close" type="submit">Close</button></form>
      </div>
    </div>
    <div class="dlg-body"><img id="dlg-img" src="" alt=""></div>
    <div class="dlg-cap" id="dlg-cap"></div>
  </dialog>

  <script>
    const dlg = document.getElementById("article-dialog");
    const dlgImg = document.getElementById("article-dialog") && document.getElementById("dlg-img");
    const dlgCap = document.getElementById("dlg-cap");
    const dlgTitle = document.getElementById("dlg-title");
    const dlgOpen = document.getElementById("dlg-open");

    document.querySelectorAll(".article-fig-img").forEach((img, idx) => {{
      img.addEventListener("click", () => {{
        const fig = img.closest("figure");
        const cap = fig ? fig.querySelector("figcaption") : null;
        dlgImg.src = img.src;
        dlgImg.alt = img.alt || `Figure ${{idx + 1}}`;
        dlgTitle.textContent = `Figure Preview (${{img.src.split("/").pop()}})`;
        dlgCap.innerHTML = cap ? cap.innerHTML : "";
        dlgOpen.href = img.src;
        dlg.showModal();
      }});
    }});

    // Fallback light dismiss for browsers without closedBy support (e.g., Safari)
    if (!("closedBy" in HTMLDialogElement.prototype)) {{
      dlg.addEventListener("click", (e) => {{
        if (e.target !== dlg) return;
        const r = dlg.getBoundingClientRect();
        if (r.top <= e.clientY && e.clientY <= r.bottom && r.left <= e.clientX && e.clientX <= r.right) return;
        dlg.close();
      }});
    }}
  </script>
</body>
</html>
"""


def main() -> None:
    raw_body = run_pandoc_fragment()
    enhanced_body, toc = rewrite_paths_and_enhance(raw_body)
    full_html = build_html(enhanced_body, toc)
    OUT_HTML.write_text(full_html, encoding="utf-8")
    print(f"Built {OUT_HTML} ({len(full_html):,} bytes, {len(toc)} TOC sections)")


if __name__ == "__main__":
    main()
