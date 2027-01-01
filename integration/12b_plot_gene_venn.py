#!/usr/bin/env python3
"""Render npj Microgravity-styled area-proportional gene-level Venn diagrams
linked across species via Ensembl Plants Compara 112 rice-Arabidopsis orthologs.

Outputs:
  latex_npj_microgravity/figures/fig_gene_venn_3way.{pdf,png,svg}
  latex_npj_microgravity/figures/fig_gene_venn_2way_montage.{pdf,png,svg}
"""

from __future__ import annotations

import csv
import pathlib
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
from matplotlib_venn import venn2, venn2_circles, venn3, venn3_circles

C_ORBITAL = "#D55E00"
C_GROUND = "#0072B2"
C_RICE = "#009E73"
C_RIBO = "#CC79A7"
C_SCRNA = "#E69F00"
C_DARK = "#111827"
C_MUTED = "#4B5563"


def read_tsv(path: pathlib.Path) -> list[dict]:
    with path.open(newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def style_npj_rc() -> None:
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Helvetica", "Arial", "DejaVu Sans"],
        "axes.titlesize": 10.5,
        "figure.facecolor": "#FFFFFF",
        "axes.facecolor": "#FFFFFF",
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    })


def plot_3way_genes(data_dir: pathlib.Path, out_dir: pathlib.Path) -> None:
    rows = read_tsv(data_dir / "gene_venn_3way_regions_collapsed.tsv")
    by_dir = {"Induced": {}, "Repressed": {}}
    for r in rows:
        by_dir[r["direction"]][r["region_code"]] = int(r["n_genes"])

    fig = plt.figure(figsize=(13.2, 6.9))
    gs = fig.add_gridspec(2, 2, height_ratios=[3.6, 1.4], hspace=0.06, wspace=0.14)

    panel_specs = [
        (
            0, "a", "Induced ortholog-linked DEGs (padj < 0.05; 14,154 ortholog universe)", "Induced",
            [
                ("All 3 shared (189):", "SAP1, AtPMEI11, EDF3, PSL4, eL8z (1:1: 48, ATERDJ3B)"),
                ("ISS + Ground Ath (441):", "ATWRKY40, TPS22, GASA4, AGR, AtDTX50, GAT"),
                ("Ground Ath + Rice (1,035):", "ATLOX3, ATLOX4, AtAUX1, AtCRT1a, AtHsp90-7"),
                ("ISS + Rice (159):", "HUP26, Hop2, Hop3, ATHS83, AT-HSFA7A"),
                ("ISS-only (326) / Rice (3,481):", "PRX35, RECA3, ANAC059 / APX1, HSP17.6C, ATHSP101"),
            ],
        ),
        (
            1, "b", "Repressed ortholog-linked DEGs (padj < 0.05; 14,154 ortholog universe)", "Repressed",
            [
                ("All 3 shared (150):", "APX1, HRU1, GAMMA-TIP, PIP2;2, HSP70-3 (1:1 core: 20 incl. ATTIL)"),
                ("ISS + Ground Ath (318):", "ATEXP7, PER7, ALPHA-DOX1, AT-HSFB1, PIA1"),
                ("Ground Ath + Rice (400):", "ATVHA-C2, HSP17.6C, ATMBF1C, ATHSP17.4, Hop3"),
                ("ISS + Rice (328):", "eL27y, eL30x, eS12y, AtNPF2.10, AtGH9C2"),
                ("ISS-only (729) / Ground (910):", "AtAUX1, ASPG1, ROC1 / SNIPER1, HSP26.5, ATHSP101"),
            ],
        ),
    ]

    for col, letter, title, dir_key, callouts in panel_specs:
        ax = fig.add_subplot(gs[0, col])
        c = by_dir[dir_key]
        subsets = (c["100"], c["010"], c["110"], c["001"], c["101"], c["011"], c["111"])
        labels = (
            "Orbital Spaceflight\n(ISS: OSD-193, OSD-120)",
            "Ground RPM / Clinostat\n(Arabidopsis roots)",
            "Rice 3D Clinostat\n(DRA013338 orthologs)",
        )
        v = venn3(
            subsets=subsets,
            set_labels=labels,
            set_colors=(C_ORBITAL, C_GROUND, C_RICE),
            alpha=0.34,
            ax=ax,
        )
        vc = venn3_circles(subsets=subsets, linestyle="solid", linewidth=1.2, ax=ax)
        for circle, col_hex in zip(vc, [C_ORBITAL, C_GROUND, C_RICE]):
            circle.set_edgecolor(col_hex)

        for lbl in v.set_labels:
            if lbl is not None:
                lbl.set_fontsize(8.6)
                lbl.set_fontweight("bold")
                lbl.set_color(C_DARK)
        for lbl in v.subset_labels:
            if lbl is not None:
                lbl.set_fontsize(8.4)
                lbl.set_fontweight("bold")
                lbl.set_color(C_DARK)

        fig.text(0.08 if col == 0 else 0.54, 0.93, letter, fontsize=13, fontweight="bold", color=C_DARK, va="top")
        ax.set_title(title, fontsize=9.4, fontweight="bold", color=C_DARK, pad=12)

        ax_txt = fig.add_subplot(gs[1, col])
        ax_txt.set_xlim(0, 100)
        ax_txt.set_ylim(0, 100)
        ax_txt.axis("off")
        box = FancyBboxPatch(
            (1.2, 4), 97.6, 92,
            boxstyle="round,pad=0.3,rounding_size=2.0",
            facecolor="#F8FAFC", edgecolor="#CBD5E1", linewidth=1.0
        )
        ax_txt.add_patch(box)
        y_pos = 84
        for lead, body in callouts:
            ax_txt.text(2.8, y_pos, lead, fontsize=7.1, fontweight="bold", color=C_DARK, va="top", ha="left")
            ax_txt.text(35.0, y_pos, body, fontsize=7.0, color=C_MUTED, va="top", ha="left")
            y_pos -= 17.5

    for ext in ("pdf", "svg", "png"):
        kw = {"dpi": 300} if ext == "png" else {}
        fig.savefig(out_dir / f"fig_gene_venn_3way.{ext}", bbox_inches="tight", **kw)
    plt.close(fig)
    print(f"[3-way Gene Venn] Saved to {out_dir}")


def plot_2way_gene_montage(data_dir: pathlib.Path, out_dir: pathlib.Path) -> None:
    rows = {r["panel"]: r for r in read_tsv(data_dir / "gene_venn_2way_montage_regions.tsv")}

    fig, axes = plt.subplots(2, 2, figsize=(13.2, 10.8))
    fig.subplots_adjust(hspace=0.58, wspace=0.14)

    panel_meta = [
        (
            "a", axes[0, 0], (C_GROUND, C_ORBITAL),
            "Ground RPM/Clinostat vs. Orbital Flight (Induced DEGs)",
            ("Ground RPM/Clinostat\n(Arabidopsis roots)", "Orbital Spaceflight\n(ISS roots)"),
            "Shared (51.4% of ISS): SAP1, TPS22, LEA7, ATWRKY40\n"
            "Ground-only (4,650): ATLOX3, ATLOX4, AtAUX1, TEB, FRK4\n"
            "ISS-only (921): PRX35, RECA3, EBF2, ANAC059",
        ),
        (
            "b", axes[0, 1], (C_GROUND, C_ORBITAL),
            "Ground RPM/Clinostat vs. Orbital Flight (Repressed DEGs)",
            ("Ground RPM/Clinostat\n(Arabidopsis roots)", "Orbital Spaceflight\n(ISS roots)"),
            "Shared (33.5% of ISS): APX1, ATEXP7, AtCOR47, EXT15, PER7\n"
            "Ground-only (2,641): SNIPER1, HSP26.5, HSP17.4B, ATHSP101\n"
            "ISS-only (1,598): AtAUX1, ASPG1, ATRHM1, ROC1",
        ),
        (
            "c", axes[1, 0], (C_GROUND, C_RIBO),
            "3D Clinostat RNA-seq vs. Ribo-seq (STAR+DESeq2 Buffering)",
            ("CRA028515\nRNA-seq", "CRA028542\nRibo-seq"),
            "Shared (76.4% of Ribo DEGs): ATLOX3, ATLOX4, JAZ2, ATWRKY40, JAS1\n"
            "RNA-only (86.6% buffered): CCA1, RVE1, XTH31, SAMDC2\n"
            "Ribo-only (228 translation-exclusive): lipid modification & catabolism",
        ),
        (
            "d", axes[1, 1], (C_GROUND, C_SCRNA),
            "Intact Bulk Clinostat vs. Protoplasted scRNA-seq (CRA032965)",
            ("Intact Bulk Clinostat\n(CRA028515 + OSD-565)", "Protoplasted scRNA-seq\n(CRA032965)"),
            "Shared (1,634 DEGs, J = 0.189): SAP1, MT1C, ATEXP7\n"
            "Bulk-only (4,069): intact JA/lipoxygenase & metabolic transcripts\n"
            "scRNA-only (2,923): cell-type-specific & protoplasting-shifted loci",
        ),
    ]

    for pid, ax, colors, title, set_lbls, summary in panel_meta:
        r = rows[pid]
        subsets = (int(r["n_onlyA"]), int(r["n_onlyB"]), int(r["n_both"]))
        jacc = float(r["jaccard"])
        v = venn2(
            subsets=subsets,
            set_labels=set_lbls,
            set_colors=colors,
            alpha=0.35,
            ax=ax,
        )
        vc = venn2_circles(subsets=subsets, linestyle="solid", linewidth=1.25, ax=ax)
        for circle, col_hex in zip(vc, colors):
            circle.set_edgecolor(col_hex)

        for lbl in v.set_labels:
            if lbl is not None:
                lbl.set_fontsize(8.8)
                lbl.set_fontweight("bold")
                lbl.set_color(C_DARK)
        if pid == "c" and v.set_labels[1] is not None:
            px, py = v.set_labels[1].get_position()
            v.set_labels[1].set_position((px + 0.14, py - 0.10))
        for lbl in v.subset_labels:
            if lbl is not None:
                lbl.set_fontsize(9.6)
                lbl.set_fontweight("bold")
                lbl.set_color(C_DARK)

        ax.text(-0.10, 1.14, pid, transform=ax.transAxes, fontsize=13, fontweight="bold", color=C_DARK, va="top")
        ax.set_title(f"{title}\n(Jaccard J = {jacc:.3f})", fontsize=9.5, fontweight="bold", color=C_DARK, pad=10)

        ax.text(
            0.5, -0.14, summary,
            transform=ax.transAxes, ha="center", va="top",
            fontsize=7.5, color=C_MUTED, linespacing=1.35,
            bbox=dict(boxstyle="round,pad=0.4", facecolor="#F8FAFC", edgecolor="#CBD5E1", lw=0.9)
        )

    for ext in ("pdf", "svg", "png"):
        kw = {"dpi": 300} if ext == "png" else {}
        fig.savefig(out_dir / f"fig_gene_venn_2way_montage.{ext}", bbox_inches="tight", **kw)
    plt.close(fig)
    print(f"[2-way Gene Montage] Saved to {out_dir}")


def main() -> None:
    style_npj_rc()
    repo = pathlib.Path(__file__).resolve().parent.parent
    data_dir = repo / "integration" / "results" / "gene_venn"
    out_dir = repo / "latex_npj_microgravity" / "figures"
    out_dir.mkdir(parents=True, exist_ok=True)
    plot_3way_genes(data_dir, out_dir)
    plot_2way_gene_montage(data_dir, out_dir)


if __name__ == "__main__":
    main()
