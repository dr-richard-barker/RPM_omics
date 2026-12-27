#!/usr/bin/env python3
"""
07_project_pathway_atlas.py
Project OSD-120 CARA (Col-0 Dark Flight vs. Ground) differential expression onto
four curated Plant Pathway Atlas vector maps (PPA-05, PPA-09, PPA-10, PPA-14),
and also write a quantitative summary TSV comparing CARA Col-0 Dark, CARA Col-0 Light,
and CRA032965 scRNA-seq (LRC & Columella) mean log2FC per pathway node.
"""

from __future__ import annotations

import csv
import pathlib
import subprocess
import sys

REPO_ROOT = pathlib.Path(__file__).resolve().parents[1]
PPA_SRC = pathlib.Path(
    "/Users/drb_laptop/.gemini/antigravity/brain/d7ace7c0-6559-4ff9-b0b2-0b0385704c24/scratch/plant-pathway-atlas/src"
)
if not PPA_SRC.exists():
    raise FileNotFoundError(f"plant-pathway-atlas src not found at {PPA_SRC}")
sys.path.insert(0, str(PPA_SRC))

from plantpath.maps import compile_map, load_map
from plantpath.project import project_expression
from plantpath.render import render_svg

MAP_IDS = ["PPA-09", "PPA-14", "PPA-10", "PPA-05"]
MAPS_DIR = REPO_ROOT / "studies/pathway_atlas/maps"
OUT_DIR = REPO_ROOT / "integration/results/pathway_atlas"
DOCS_SVG_DIR = REPO_ROOT / "docs/assets/pathway_atlas"
OUT_DIR.mkdir(parents=True, exist_ok=True)
DOCS_SVG_DIR.mkdir(parents=True, exist_ok=True)


def load_std_csv(path: pathlib.Path) -> dict[str, tuple[float, float | None]]:
    out: dict[str, tuple[float, float | None]] = {}
    with path.open(encoding="utf-8") as f:
        for r in csv.DictReader(f):
            gid = (r.get("gene_id") or "").strip().split(".")[0].upper()
            lfc_s = r.get("log2FoldChange")
            if not gid or not lfc_s or lfc_s == "NA":
                continue
            try:
                lfc = float(lfc_s)
            except ValueError:
                continue
            padj_s = r.get("padj")
            padj = float(padj_s) if padj_s and padj_s != "NA" else None
            out[gid] = (lfc, padj)
    return out


def load_sc_ct(path: pathlib.Path, cell_type: str) -> dict[str, tuple[float, float | None]]:
    out: dict[str, tuple[float, float | None]] = {}
    with path.open(encoding="utf-8") as f:
        for r in csv.DictReader(f):
            if r.get("cell_type") != cell_type:
                continue
            gid = (r.get("gene") or "").strip().split(".")[0].upper()
            if not gid:
                continue
            lfc = float(r["avg_log2FC"])
            padj = float(r["p_val_adj"]) if r.get("p_val_adj") else None
            out[gid] = (lfc, padj)
    return out


def main() -> None:
    std_dir = REPO_ROOT / "integration/results/standardized"
    cara_dark = load_std_csv(std_dir / "OSD-120__CARA_Col0_Dark_FLT_vs_GC.csv")
    cara_light = load_std_csv(std_dir / "OSD-120__CARA_Col0_Light_FLT_vs_GC.csv")
    sc_lrc = load_sc_ct(REPO_ROOT / "results/downstream/celltype_degs_3D_vs_CK.csv", "LRC")
    sc_col = load_sc_ct(REPO_ROOT / "results/downstream/celltype_degs_3D_vs_CK.csv", "Columella")

    summary_rows: list[dict[str, object]] = []
    svg_paths: dict[str, pathlib.Path] = {}

    for mid in MAP_IDS:
        matches = sorted(MAPS_DIR.glob(f"{mid}_*.yaml"))
        if not matches:
            raise FileNotFoundError(f"No YAML found for {mid} in {MAPS_DIR}")
        spec = load_map(matches[0])
        laid_out = compile_map(spec)

        proj_d = project_expression(
            laid_out,
            cara_dark,
            study="OSD-120 CARA",
            contrast="Col-0 Dark FLT vs GC",
            aggregator="mean",
            alpha=0.05,
        )
        proj_l = project_expression(
            laid_out,
            cara_light,
            study="OSD-120 CARA",
            contrast="Col-0 Light FLT vs GC",
            aggregator="mean",
            alpha=0.05,
        )
        proj_lrc = project_expression(
            laid_out,
            sc_lrc,
            study="CRA032965",
            contrast="LRC 3D vs CK",
            aggregator="mean",
            alpha=0.05,
        )
        proj_col = project_expression(
            laid_out,
            sc_col,
            study="CRA032965",
            contrast="Columella 3D vs CK",
            aggregator="mean",
            alpha=0.05,
        )

        svg_str = render_svg(
            laid_out,
            projection=proj_d,
            theme="light",
            show_provenance=True,
            include_illustrations=False,
        )
        svg_file = OUT_DIR / f"{mid}_CARA_Col0_Dark.svg"
        svg_file.write_text(svg_str, encoding="utf-8")
        (DOCS_SVG_DIR / f"{mid}_CARA_Col0_Dark.svg").write_text(svg_str, encoding="utf-8")
        svg_paths[mid] = svg_file

        print(f"[{mid}] {spec.title}: {proj_d.provenance()}")
        for node in laid_out.nodes:
            def _val(proj, nid):
                nv = proj.values.get(nid)
                return round(nv.value, 3) if nv else ""
            summary_rows.append(
                {
                    "map_id": mid,
                    "map_title": spec.title,
                    "node_id": node.id,
                    "label": " ".join(node.lines),
                    "CARA_Col0_Dark_mean_lfc": _val(proj_d, node.id),
                    "CARA_Col0_Light_mean_lfc": _val(proj_l, node.id),
                    "CRA032965_LRC_mean_lfc": _val(proj_lrc, node.id),
                    "CRA032965_Columella_mean_lfc": _val(proj_col, node.id),
                }
            )

    tsv_path = OUT_DIR / "pathway_atlas_node_summary.tsv"
    with tsv_path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(summary_rows[0].keys()), delimiter="\t")
        writer.writeheader()
        writer.writerows(summary_rows)

    # Combine PPA-09 (Phytohormones) and PPA-14 (Root Radial Transport) into Figure 8 HTML -> PDF & PNG
    chrome = "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome"
    svg_09 = svg_paths["PPA-09"].read_text(encoding="utf-8")
    svg_14 = svg_paths["PPA-14"].read_text(encoding="utf-8")

    html_doc = f"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<style>
  @page {{ size: 11in 18.5in; margin: 0.25in; }}
  * {{ box-sizing: border-box; }}
  body {{
    margin: 0; padding: 14px 18px;
    background: #ffffff; color: #0f172a;
    font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif;
  }}
  h1 {{
    font-size: 15px; margin: 0 0 10px 0; text-align: center; font-weight: 700;
  }}
  .panel {{
    border: 1px solid #cbd5e1; border-radius: 6px; padding: 8px 10px; margin-bottom: 12px;
    background: #ffffff;
  }}
  .panel-label {{
    font-size: 12px; font-weight: 700; margin: 0 0 4px 0; color: #1e293b;
  }}
  .panel svg {{
    width: 100%; height: auto; display: block;
  }}
  .legend {{
    display: flex; align-items: center; justify-content: center; gap: 10px;
    font-size: 11px; color: #334155; margin-top: 2px;
  }}
  .bar {{
    width: 220px; height: 10px; border-radius: 3px;
    background: linear-gradient(90deg, #0072B2 0%, #ffffff 50%, #D55E00 100%);
    border: 1px solid #94a3b8;
  }}
</style>
</head>
<body>
  <h1>Plant Pathway Atlas Projections: CARA (OSD-120) Col-0 Dark (Flight vs. Ground)</h1>
  <div class="panel">
    <div class="panel-label">A. PPA-09 &mdash; Phytohormone Networks &amp; Crosstalk (12/12 nodes covered)</div>
    {svg_09}
  </div>
  <div class="panel">
    <div class="panel-label">B. PPA-14 &mdash; Root Radial Transport &amp; Casparian Strip Barrier (14/14 nodes covered)</div>
    {svg_14}
  </div>
  <div class="legend">
    <span>&minus;3.0 log<sub>2</sub>FC (Down)</span>
    <span class="bar"></span>
    <span>+3.0 log<sub>2</sub>FC (Up)</span>
  </div>
</body>
</html>
"""
    html_file = OUT_DIR / "fig8_pathway_atlas_projection.html"
    html_file.write_text(html_doc, encoding="utf-8")

    pdf_out = REPO_ROOT / "latex_scrnaseq/figures/fig8_pathway_atlas_projection.pdf"
    png_out = REPO_ROOT / "latex_scrnaseq/figures/fig8_pathway_atlas_projection.png"

    user_data = "/tmp/chrome_ppa_render"
    subprocess.run(
        [
            chrome, "--headless=new", "--disable-gpu", "--no-sandbox",
            f"--user-data-dir={user_data}",
            f"--print-to-pdf={pdf_out}",
            "--no-pdf-header-footer",
            html_file.as_uri(),
        ],
        check=True,
    )
    subprocess.run(
        [
            chrome, "--headless=new", "--disable-gpu", "--no-sandbox",
            f"--user-data-dir={user_data}",
            "--window-size=1100,1850",
            "--force-device-scale-factor=2",
            f"--screenshot={png_out}",
            html_file.as_uri(),
        ],
        check=True,
    )
    print(f"Saved {pdf_out} and {png_out}")


if __name__ == "__main__":
    main()
