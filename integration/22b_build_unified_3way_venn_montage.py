#!/usr/bin/env python3
"""Build unified 4-panel Main Figure 5 combining:
  a-b: 3-Way Area-Proportional GO:BP Pathway Venns (Induced & Repressed)
  c-d: 3-Way Area-Proportional Ortholog-Linked Gene Venns (Induced & Repressed)

Outputs:
  latex_npj_microgravity/figures/fig_unified_3way_venns.{pdf,svg,png}
  docs/assets/fig05_unified_3way_venns.png
"""
from __future__ import annotations

import csv
import pathlib
import shutil
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
from matplotlib_venn import venn3, venn3_circles

C_ORBITAL = "#D55E00"   # Vermilion (ISS)
C_GROUND  = "#0072B2"   # Blue (Ground RPM / Clinostat Arabidopsis)
C_RICE    = "#009E73"   # Green (Rice 3D Clinostat)
C_DARK    = "#0F172A"
C_MUTED   = "#334155"


def read_tsv(path: pathlib.Path) -> list[dict]:
    with path.open(newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def main() -> None:
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Helvetica", "Arial", "DejaVu Sans"],
        "figure.facecolor": "#FFFFFF",
        "axes.facecolor": "#FFFFFF",
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    })

    repo = pathlib.Path(__file__).resolve().parent.parent
    pw_rows = read_tsv(repo / "integration/results/pathway_venn/venn_3way_regions.tsv")
    gn_rows = read_tsv(repo / "integration/results/gene_venn/gene_venn_3way_regions_collapsed.tsv")

    pw = {"Induced": {}, "Repressed": {}}
    for r in pw_rows:
        pw[r["direction"]][r["region_code"]] = int(r["n_pathways"])

    gn = {"Induced": {}, "Repressed": {}}
    for r in gn_rows:
        gn[r["direction"]][r["region_code"]] = int(r["n_genes"])

    fig = plt.figure(figsize=(14.0, 12.2))
    gs = fig.add_gridspec(4, 2, height_ratios=[3.2, 1.15, 3.2, 1.15], hspace=0.14, wspace=0.12,
                          left=0.03, right=0.97, top=0.95, bottom=0.02)

    specs = [
        # (row_venn, row_box, col, letter, title, counts, labels, callouts)
        (
            0, 1, 0, "a",
            "Induced GO:BP Pathways (fgsea NES > 0, BH padj < 0.05)",
            pw["Induced"],
            ("Orbital Spaceflight\n(ISS: OSD-193, OSD-120)",
             "Ground RPM / Clinostat\n(Arabidopsis roots)",
             "Rice 3D Clinostat\n(DRA013338 1:1)"),
            [
                (f"All 3 shared ({pw['Induced']['111']}):", "ribosome & ribonucleoprotein biogenesis, rRNA processing"),
                (f"ISS + Ground Ath ({pw['Induced']['110']}):", "cellular response to hypoxia / decreased oxygen levels"),
                (f"ISS-only ({pw['Induced']['100']}):", "oxidative stress, defense/immune response, phosphorylation"),
                (f"Ground Ath-only ({pw['Induced']['010']}):", "jasmonic acid & fatty-acid biosynth. (thigmomorphogenesis)"),
            ],
        ),
        (
            0, 1, 1, "b",
            "Repressed GO:BP Pathways (fgsea NES < 0, BH padj < 0.05)",
            pw["Repressed"],
            ("Orbital Spaceflight\n(ISS: OSD-193, OSD-120)",
             "Ground RPM / Clinostat\n(Arabidopsis roots)",
             "Rice 3D Clinostat\n(DRA013338 1:1)"),
            [
                (f"ISS-only ({pw['Repressed']['100']}):", "DNA damage/repair (RECA3), chromatin org., mitotic cell cycle"),
                (f"ISS + Ground Ath ({pw['Repressed']['110']}):", "decreased oxygen / hypoxia (protoplast-inverted)"),
                (f"Ground Ath-only ({pw['Repressed']['010']}):", "ROS/H2O2 response, heat acclimation, ATP synthesis"),
                (f"Rice-only ({pw['Repressed']['001']}) / All 3 ({pw['Repressed']['111']}):", "rRNA/ER stress (0h); protein maturation shared across all 3"),
            ],
        ),
        (
            2, 3, 0, "c",
            "Induced Ortholog DEGs (14,154-Gene Rice-Arabidopsis Universe)",
            gn["Induced"],
            ("Orbital Spaceflight\n(ISS roots)",
             "Ground RPM / Clinostat\n(Arabidopsis roots)",
             "Rice 3D Clinostat\n(DRA013338 0h & 3h)"),
            [
                (f"All 3 shared ({gn['Induced']['111']}):", "SAP1, AtPMEI11, EDF3, PSL4, eL8z (47 strict 1:1: ATERDJ3B, RPL7A)"),
                (f"ISS + Ground Ath ({gn['Induced']['110']}):", "ATWRKY40, TPS22, GASA4, AGR, AtGSTU25, GAT"),
                (f"Ground Ath + Rice ({gn['Induced']['011']}):", "ATLOX3, ATLOX4, AtAUX1, AtCRT1a, AtHsp90-7"),
                (f"ISS-only ({gn['Induced']['100']}) / ISS+Rice ({gn['Induced']['101']}):", "PRX35, RECA3, ANAC059 / HUP26, Hop2, Hop3, AT-HSFA7A"),
            ],
        ),
        (
            2, 3, 1, "d",
            "Repressed Ortholog DEGs (14,154-Gene Rice-Arabidopsis Universe)",
            gn["Repressed"],
            ("Orbital Spaceflight\n(ISS roots)",
             "Ground RPM / Clinostat\n(Arabidopsis roots)",
             "Rice 3D Clinostat\n(DRA013338 0h & 3h)"),
            [
                (f"All 3 shared ({gn['Repressed']['111']}):", "APX1, HRU1, GAMMA-TIP, PIP2;2, HSP70-3 (22 strict 1:1: ATTIL)"),
                (f"ISS + Ground Ath ({gn['Repressed']['110']}):", "ATEXP7, PER7, ALPHA-DOX1, AT-HSFB1, PIA1"),
                (f"Ground Ath + Rice ({gn['Repressed']['011']}):", "ATHSP17.6A, HSP17.6C, AtMTP1, ATHSP17.4"),
                (f"ISS-only ({gn['Repressed']['100']}) / ISS+Rice ({gn['Repressed']['101']}):", "AtAUX1, ASPG1, ROC1, SNIPER1 / eL27y, eL30z, AIGH3C2"),
            ],
        ),
    ]

    for rv, rb, col, letter, title, c, labels, callouts in specs:
        ax = fig.add_subplot(gs[rv, col])
        subsets = (c["100"], c["010"], c["110"], c["001"], c["101"], c["011"], c["111"])
        v = venn3(
            subsets=subsets,
            set_labels=labels,
            set_colors=(C_ORBITAL, C_GROUND, C_RICE),
            alpha=0.34,
            ax=ax,
        )
        vc = venn3_circles(subsets=subsets, linestyle="solid", linewidth=1.25, ax=ax)
        for circle, col_hex in zip(vc, [C_ORBITAL, C_GROUND, C_RICE]):
            circle.set_edgecolor(col_hex)

        for lbl in v.set_labels:
            if lbl is not None:
                lbl.set_fontsize(8.8)
                lbl.set_fontweight("bold")
                lbl.set_color(C_DARK)
        for lbl in v.subset_labels:
            if lbl is not None:
                lbl.set_fontsize(8.8)
                lbl.set_fontweight("bold")
                lbl.set_color(C_DARK)

        ax.set_title(f"{letter}   {title}", fontsize=10.0, fontweight="bold", loc="center", color=C_DARK, pad=8)

        # Clean summary card beneath Venn
        ax_box = fig.add_subplot(gs[rb, col])
        ax_box.set_xlim(0, 1)
        ax_box.set_ylim(0, 1)
        ax_box.axis("off")
        box = FancyBboxPatch(
            (0.01, 0.04), 0.98, 0.92,
            boxstyle="round,pad=0.02,rounding_size=0.04",
            facecolor="#F8FAFC", edgecolor="#CBD5E1", linewidth=1.0,
        )
        ax_box.add_patch(box)
        ys = [0.81, 0.59, 0.37, 0.15]
        for y, (k_txt, v_txt) in zip(ys, callouts):
            ax_box.text(0.03, y, k_txt, fontsize=8.0, fontweight="bold", color=C_DARK, va="center")
            ax_box.text(0.32, y, v_txt, fontsize=7.9, color=C_MUTED, va="center")

    out_dir = repo / "latex_npj_microgravity/figures"
    docs_dir = repo / "docs/assets"
    for ext in ("pdf", "svg", "png"):
        kw = {"dpi": 300} if ext == "png" else {}
        fig.savefig(out_dir / f"fig_unified_3way_venns.{ext}", facecolor="white", **kw)
    plt.close(fig)
    shutil.copy2(out_dir / "fig_unified_3way_venns.png", docs_dir / "fig05_unified_3way_venns.png")
    print("[Unified Fig 5] Saved fig_unified_3way_venns.{pdf,svg,png}")


if __name__ == "__main__":
    main()
