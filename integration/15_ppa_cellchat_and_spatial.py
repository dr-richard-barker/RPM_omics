#!/usr/bin/env python3
"""
15_ppa_cellchat_and_spatial.py
Project CellChat_4_plants intercellular signaling and ggPlantmap spatial root/organ
clusters onto the full plant-pathway-atlas catalog (PPA-01..PPA-16 + custom PPA-17),
export quantitative 16-map spatial-niche tables, render high-res vector SVGs, and
assemble the 4-panel npj Microgravity composite figure.
"""

from __future__ import annotations

import csv
import math
import pathlib
import subprocess
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.image as mpimg
import numpy as np
import pandas as pd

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

MAPS_DIR = REPO_ROOT / "studies/pathway_atlas/maps"
OUT_DIR = REPO_ROOT / "integration/results/pathway_atlas_spatial_cellchat"
DOCS_SVG_DIR = REPO_ROOT / "docs/assets/pathway_atlas"
FIG_DIR = REPO_ROOT / "latex_npj_microgravity/figures"
OUT_DIR.mkdir(parents=True, exist_ok=True)
DOCS_SVG_DIR.mkdir(parents=True, exist_ok=True)
FIG_DIR.mkdir(parents=True, exist_ok=True)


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


def build_cellchat_gene_scores() -> dict[str, tuple[float, float | None]]:
    """
    Compute per-gene CellChat differential signaling log2 fold-change:
    log2((sum_prob_3D(g) + 1e-4) / (sum_prob_1g(g) + 1e-4)), paired with the
    pathway-level BH-adjusted Wilcoxon p-value from cellchat_pathway_flow.tsv.
    """
    cc = pd.read_csv(REPO_ROOT / "integration/results/cellchat_4_plants/cellchat_interactions_all.tsv", sep="\t")
    pw = pd.read_csv(REPO_ROOT / "integration/results/cellchat_4_plants/cellchat_pathway_flow.tsv", sep="\t")
    pw_padj = dict(zip(pw["pathway_name"], pw["wilcox_padj"]))

    gene_ck: dict[str, float] = {}
    gene_3d: dict[str, float] = {}
    gene_p: dict[str, float] = {}
    for _, r in cc.iterrows():
        p_val = float(pw_padj.get(r["pathway_name"], 1.0))
        for col in ("ligand", "receptor"):
            g = str(r[col]).strip().split(".")[0].upper()
            if not g or g == "NAN":
                continue
            gene_ck[g] = gene_ck.get(g, 0.0) + float(r["prob_ck"])
            gene_3d[g] = gene_3d.get(g, 0.0) + float(r["prob_3d"])
            gene_p[g] = min(gene_p.get(g, 1.0), p_val)

    out: dict[str, tuple[float, float | None]] = {}
    for g in set(gene_ck) | set(gene_3d):
        lfc = math.log2((gene_3d.get(g, 0.0) + 1e-4) / (gene_ck.get(g, 0.0) + 1e-4))
        out[g] = (lfc, gene_p.get(g, 1.0))
    return out


def svg_to_png(svg_path: pathlib.Path, png_path: pathlib.Path, scale: int = 2) -> None:
    import re
    svg_txt = svg_path.read_text(encoding="utf-8")
    m = re.search(r'viewBox="0 0 ([0-9.]+) ([0-9.]+)"', svg_txt)
    w = int(math.ceil(float(m.group(1)))) if m else 1200
    h = int(math.ceil(float(m.group(2)))) if m else 800
    html_tmp = png_path.with_suffix(".html")
    html_tmp.write_text(
        f'<!DOCTYPE html><html><body style="margin:0;padding:0;background:white;overflow:hidden;">{svg_txt}</body></html>',
        encoding="utf-8",
    )
    chrome = "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome"
    cmd = [
        chrome, "--headless=new", "--disable-gpu", "--no-sandbox",
        "--user-data-dir=/tmp/chrome_ppa_render2",
        f"--window-size={w},{h}",
        f"--force-device-scale-factor={scale}",
        f"--screenshot={png_path}",
        html_tmp.as_uri(),
    ]
    subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    html_tmp.unlink(missing_ok=True)


def main() -> None:
    sc_path = REPO_ROOT / "results/downstream/celltype_degs_3D_vs_CK.csv"
    std_dir = REPO_ROOT / "integration/results/standardized"

    # Load layers
    cc_scores = build_cellchat_gene_scores()
    sc_qc  = load_sc_ct(sc_path, "QC")
    sc_col = load_sc_ct(sc_path, "Columella")
    sc_lrc = load_sc_ct(sc_path, "LRC")
    sc_atr = load_sc_ct(sc_path, "Atrichoblast")
    sc_tri = load_sc_ct(sc_path, "Trichoblast")
    osd565_root = load_std_csv(std_dir / "OSD-565__ROOT_clino4min_vs_static.csv")
    osd565_leaf = load_std_csv(std_dir / "OSD-565__LEAF_clino4min_vs_static.csv")

    # Compute Atrichoblast - Trichoblast epidermal contrast per gene
    atr_minus_tri: dict[str, tuple[float, float | None]] = {}
    for g in set(sc_atr) | set(sc_tri):
        a_lfc, a_p = sc_atr.get(g, (0.0, 1.0))
        t_lfc, t_p = sc_tri.get(g, (0.0, 1.0))
        diff = a_lfc - t_lfc
        min_p = min(a_p if a_p is not None else 1.0, t_p if t_p is not None else 1.0)
        atr_minus_tri[g] = (diff, min_p)

    # 1) Render key declarative SVG maps using plantpath
    render_specs = [
        ("PPA-17", "PPA-17_CellChat_3D_vs_1g", cc_scores, "CellChat_4_plants (CRA032965)",
         "3D Clinostat vs 1g (log2 Signaling Flow)", 2.5),
        ("PPA-12", "PPA-12_Transportome_Atr_vs_Tri", atr_minus_tri, "CRA032965 Epidermal Dichotomy",
         "Atrichoblast - Trichoblast (Delta log2FC)", 1.5),
        ("PPA-16", "PPA-16_Plasmodesmata_Atrichoblast", sc_atr, "CRA032965 scRNA-seq",
         "Atrichoblast 3D Clinostat vs 1g", 1.5),
        ("PPA-09", "PPA-09_Phytohormones_CellChat", cc_scores, "CellChat_4_plants (CRA032965)",
         "3D Clinostat vs 1g (log2 Signaling Flow)", 2.5),
        ("PPA-14", "PPA-14_RadialTransport_Atr_vs_Tri", atr_minus_tri, "CRA032965 Epidermal Dichotomy",
         "Atrichoblast - Trichoblast (Delta log2FC)", 1.5),
        ("PPA-06", "PPA-06_Lipid_Atrichoblast", sc_atr, "CRA032965 scRNA-seq",
         "Atrichoblast 3D Clinostat vs 1g", 1.5),
        ("PPA-11", "PPA-11_ProteinQC_Atr_vs_Tri", atr_minus_tri, "CRA032965 Epidermal Dichotomy",
         "Atrichoblast - Trichoblast (Delta log2FC)", 1.5),
    ]

    png_map: dict[str, pathlib.Path] = {}
    node_rows: list[dict[str, object]] = []

    for mid, stem, expr_dict, study_lbl, contrast_lbl, clim in render_specs:
        matches = sorted(MAPS_DIR.glob(f"{mid}_*.yaml"))
        if not matches:
            raise FileNotFoundError(f"Missing YAML for {mid} in {MAPS_DIR}")
        spec = load_map(matches[0])
        laid_out = compile_map(spec)
        proj = project_expression(
            laid_out, expr_dict, study=study_lbl, contrast=contrast_lbl,
            aggregator="mean", alpha=0.05
        )
        svg_str = render_svg(
            laid_out,
            projection=proj,
            theme="light",
            show_provenance=False,
            include_illustrations=False,
        )
        svg_out = OUT_DIR / f"{stem}.svg"
        svg_out.write_text(svg_str, encoding="utf-8")
        # Copy key SVGs to docs/assets/pathway_atlas/
        if stem in ("PPA-17_CellChat_3D_vs_1g", "PPA-12_Transportome_Atr_vs_Tri", "PPA-16_Plasmodesmata_Atrichoblast"):
            (DOCS_SVG_DIR / f"{stem}.svg").write_text(svg_str, encoding="utf-8")

        png_out = OUT_DIR / f"{stem}.png"
        svg_to_png(svg_out, png_out, scale=2)
        png_map[stem] = png_out

        for nid, nval in proj.values.items():
            node_rows.append({
                "map_id": mid,
                "render_stem": stem,
                "node_id": nid,
                "value": nval.value,
                "n_measured": getattr(nval, "n_genes", getattr(nval, "n_measured", 1)),
                "significant": getattr(nval, "significant", False),
            })

    pd.DataFrame(node_rows).to_csv(OUT_DIR / "ppa_projected_nodes_detail.tsv", sep="\t", index=False)

    # 2) Panoramic 16-map (+ PPA-17) Spatial-Niche Matrix across all 17 maps x 7 contexts
    contexts = [
        ("QC", sc_qc),
        ("Columella", sc_col),
        ("LRC", sc_lrc),
        ("Atrichoblast", sc_atr),
        ("Trichoblast", sc_tri),
        ("OSD-565 Root", osd565_root),
        ("OSD-565 Leaf", osd565_leaf),
    ]
    mat_rows: list[dict[str, object]] = []
    for yml in sorted(MAPS_DIR.glob("PPA-*.yaml")):
        spec = load_map(yml)
        laid_out = compile_map(spec)
        mid = spec.id
        short_title = f"{mid}: {spec.title.split('&')[0].strip()}"
        if len(short_title) > 34:
            short_title = short_title[:31] + "..."
        for ctx_name, expr_dict in contexts:
            try:
                proj = project_expression(laid_out, expr_dict, study=ctx_name, contrast=ctx_name,
                                          aggregator="mean", alpha=0.05)
                vals = [nv.value for nv in proj.values.values() if nv.value is not None]
                n_sig_nodes = sum(1 for nv in proj.values.values() if getattr(nv, "significant", False))
            except Exception:
                vals = []
                n_sig_nodes = 0
            mat_rows.append({
                "map_id": mid,
                "map_label": short_title,
                "context": ctx_name,
                "mean_lfc": float(np.mean(vals)) if vals else np.nan,
                "n_nodes_measured": len(vals),
                "n_nodes_sig": n_sig_nodes,
            })

    mat_df = pd.DataFrame(mat_rows)
    mat_df.to_csv(OUT_DIR / "ppa_16map_spatial_niche_matrix.tsv", sep="\t", index=False)

    # 3) Compose 4-panel npj Microgravity Figure (a: PPA-17 CellChat, b: PPA-12 Atr-Tri,
    #    c: PPA-16 Plasmodesmata, d: 17-Map Panoramic Spatial-Niche Heatmap)
    fig = plt.figure(figsize=(15.5, 11.8), dpi=300, facecolor="white")
    gs = fig.add_gridspec(2, 2, width_ratios=[1.08, 1.0], height_ratios=[1.02, 1.02],
                          wspace=0.14, hspace=0.16, left=0.02, right=0.945, top=0.91, bottom=0.06)

    def show_panel(ax, img_path: pathlib.Path, title: str, crop_bottom: float = 0.87):
        img = mpimg.imread(str(img_path))
        img = img[:int(img.shape[0] * crop_bottom), :, :]
        ax.imshow(img)
        ax.set_title(title, fontsize=10.5, fontweight="bold", loc="left", pad=6, color="#1A1A1A")
        ax.axis("off")

    ax_a = fig.add_subplot(gs[0, 0])
    show_panel(ax_a, png_map["PPA-17_CellChat_3D_vs_1g"],
               "a  PPA-17 Root Intercellular Signaling (CellChat_4_plants: 3D Clinostat vs. 1g)")

    ax_b = fig.add_subplot(gs[0, 1])
    show_panel(ax_b, png_map["PPA-12_Transportome_Atr_vs_Tri"],
               "b  PPA-12 Transportome: Epidermal Dichotomy (Atrichoblast - Trichoblast)")

    ax_c = fig.add_subplot(gs[1, 0])
    show_panel(ax_c, png_map["PPA-16_Plasmodesmata_Atrichoblast"],
               "c  PPA-16 Plasmodesmata & Apoplastic Peptide Gating (Atrichoblast 3D vs. 1g)")

    # Panel d: Panoramic 17-Map Spatial-Niche Heatmap
    ax_d = fig.add_subplot(gs[1, 1])
    piv = mat_df.pivot(index="map_label", columns="context", values="mean_lfc")
    col_order = ["QC", "Columella", "LRC", "Atrichoblast", "Trichoblast", "OSD-565 Root", "OSD-565 Leaf"]
    piv = piv[col_order]
    # Keep PPA-01..PPA-17 in order
    piv = piv.loc[sorted(piv.index)]
    sig_piv = mat_df.pivot(index="map_label", columns="context", values="n_nodes_sig").loc[piv.index, col_order]

    arr = piv.values
    vmax = max(0.6, float(np.nanpercentile(np.abs(arr), 96)))
    cmap = matplotlib.colors.LinearSegmentedColormap.from_list(
        "okabe_div", ["#0072B2", "#F7F7F7", "#D55E00"]
    )
    im = ax_d.imshow(arr, cmap=cmap, vmin=-vmax, vmax=vmax, aspect="auto")
    ax_d.set_xticks(range(len(col_order)))
    ax_d.set_xticklabels(col_order, rotation=32, ha="right", fontsize=8.4, fontweight="bold", color="#222222")
    ax_d.set_yticks(range(len(piv.index)))
    ax_d.set_yticklabels(piv.index, fontsize=7.6, color="#222222")
    ax_d.set_title("d  Panoramic Plant Pathway Atlas x Root-Niche & Organ Matrix",
                   fontsize=10.5, fontweight="bold", loc="left", pad=6, color="#1A1A1A")

    # Overlay number of significant nodes in each cell (if >= 2)
    for i in range(arr.shape[0]):
        for j in range(arr.shape[1]):
            val = arr[i, j]
            ns = sig_piv.iloc[i, j]
            if not np.isnan(val) and ns >= 2:
                txt_col = "white" if abs(val) > 0.55 * vmax else "#1A1A1A"
                ax_d.text(j, i, f"{val:+.2f}", ha="center", va="center",
                          fontsize=6.4, fontweight="bold", color=txt_col)

    # Subtle vertical separator between scRNA-seq niches and OSD-565 whole-seedling organs
    ax_d.axvline(4.5, color="#1A1A1A", linewidth=1.1, linestyle="--")
    for spine in ax_d.spines.values():
        spine.set_visible(False)

    cbar = fig.colorbar(im, ax=ax_d, fraction=0.042, pad=0.025)
    cbar.set_label("Mean Node log2FC", fontsize=8.2, fontweight="bold")
    cbar.ax.tick_params(labelsize=7.5)

    fig.suptitle(
        "Plant Pathway Atlas Projection of Root-Tip Cell-Cell Communication and Spatial Niche Clusters",
        fontsize=13.5, fontweight="bold", x=0.03, ha="left", y=0.97, color="#111111"
    )
    fig.text(
        0.03, 0.935,
        "Declarative plantpath SVG maps (PPA-01..PPA-17) integrating CellChat_4_plants signaling flow, CRA032965 epidermal/LRC scRNA-seq, and OSD-565 organ contrasts",
        fontsize=9.2, color="#4A4A4A", ha="left"
    )

    for ext in ("pdf", "svg", "png"):
        out_f = FIG_DIR / f"fig_ppa_cellchat_spatial.{ext}"
        fig.savefig(out_f, dpi=300, facecolor="white")
    plt.close(fig)
    print("DONE: PPA CellChat & Spatial projections complete!")


if __name__ == "__main__":
    main()
