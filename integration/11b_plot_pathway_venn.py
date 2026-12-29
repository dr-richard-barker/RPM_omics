#!/usr/bin/env python3
"""Render npj Microgravity-styled area-proportional Venn diagrams from fgsea GO:BP tables.

Outputs:
  latex_npj_microgravity/figures/fig_pathway_venn_3way.{pdf,png,svg}
  latex_npj_microgravity/figures/fig_pathway_venn_2way_montage.{pdf,png,svg}
"""

from __future__ import annotations

import csv
import pathlib
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
from matplotlib_venn import venn2, venn2_circles, venn3, venn3_circles

# Okabe-Ito colorblind-safe palette (npj Microgravity clean style)
C_ORBITAL = "#D55E00"   # Vermilion (ISS orbital spaceflight)
C_GROUND = "#0072B2"    # Blue (Ground RPM/clinostat Arabidopsis)
C_RICE = "#009E73"      # Bluish green (Rice 3D clinostat)
C_RIBO = "#CC79A7"      # Reddish purple (Ribo-seq)
C_SCRNA = "#E69F00"     # Orange (scRNA-seq)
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


def plot_3way(data_dir: pathlib.Path, out_dir: pathlib.Path) -> None:
    rows = read_tsv(data_dir / "venn_3way_regions.tsv")
    by_dir = {"Induced": {}, "Repressed": {}}
    for r in rows:
        by_dir[r["direction"]][r["region_code"]] = int(r["n_pathways"])

    fig = plt.figure(figsize=(13.2, 6.8))
    gs = fig.add_gridspec(2, 2, height_ratios=[3.6, 1.35], hspace=0.06, wspace=0.14)

    panel_specs = [
        (
            0, "a", "Induced GO:BP pathways (NES > 0, BH padj < 0.05)", "Induced",
            [
                ("All 3 shared (24):", "ribosome biogenesis, ribonucleoprotein biogenesis, rRNA processing"),
                ("ISS + Ground Ath (111):", "cellular response to hypoxia / decreased oxygen levels"),
                ("ISS-only (191):", "oxidative stress, defense & immune, phosphorylation"),
                ("Ground Ath-only (74):", "jasmonic acid & fatty acid biosynth., light harvesting"),
                ("Rice-only (3):", "cellular response to heat, DNA replication initiation"),
            ],
        ),
        (
            1, "b", "Repressed GO:BP pathways (NES < 0, BH padj < 0.05)", "Repressed",
            [
                ("ISS-only (390):", "DNA damage/repair, chromatin org., mitotic cell cycle"),
                ("ISS + Ground Ath (128):", "decreased oxygen / hypoxia (protoplast-inverted)"),
                ("Ground Ath-only (113):", "ROS & H2O2 response, heat acclimation, ATP synthesis"),
                ("Rice-only (10):", "rRNA processing, ER stress, biotic/immune regulation"),
                ("All 3 shared (1):", "protein maturation (plus protein folding in Ground + Rice)"),
            ],
        ),
    ]

    for col, letter, title, dir_key, callouts in panel_specs:
        ax = fig.add_subplot(gs[0, col])
        c = by_dir[dir_key]
        # matplotlib-venn order: (Abc, aBc, ABc, abC, AbC, aBC, ABC) = (100, 010, 110, 001, 101, 011, 111)
        subsets = (c["100"], c["010"], c["110"], c["001"], c["101"], c["011"], c["111"])
        labels = (
            "Orbital Spaceflight\n(ISS: OSD-193, OSD-120)",
            "Ground RPM / Clinostat\n(Arabidopsis roots)",
            "Rice 3D Clinostat\n(DRA013338 1:1 orthologs)",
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
                lbl.set_fontsize(8.8)
                lbl.set_fontweight("bold")
                lbl.set_color(C_DARK)
        for lbl in v.subset_labels:
            if lbl is not None:
                val = lbl.get_text()
                lbl.set_fontsize(8.8 if val and int(val) >= 10 else 7.8)
                lbl.set_fontweight("bold")
                lbl.set_color(C_DARK)

        # Panel letter (npj style: bold lowercase a, b) and title
        ax.text(-0.04, 1.05, letter, transform=ax.transAxes, fontsize=13, fontweight="bold", color=C_DARK, va="top")
        ax.set_title(title, fontsize=10.2, fontweight="bold", color=C_DARK, pad=10)

        # Callout box beneath Venn
        ax_txt = fig.add_subplot(gs[1, col])
        ax_txt.set_xlim(0, 100)
        ax_txt.set_ylim(0, 100)
        ax_txt.axis("off")
        box = FancyBboxPatch(
            (1.5, 4), 97, 92,
            boxstyle="round,pad=0.3,rounding_size=2.0",
            facecolor="#F8FAFC", edgecolor="#CBD5E1", linewidth=1.0
        )
        ax_txt.add_patch(box)
        y_pos = 84
        for lead, body in callouts:
            ax_txt.text(3.2, y_pos, f"{lead}", fontsize=7.3, fontweight="bold", color=C_DARK, va="top", ha="left")
            ax_txt.text(33.5, y_pos, body, fontsize=7.2, color=C_MUTED, va="top", ha="left")
            y_pos -= 17.5

    for ext in ("pdf", "svg", "png"):
        kw = {"dpi": 300} if ext == "png" else {}
        fig.savefig(out_dir / f"fig_pathway_venn_3way.{ext}", bbox_inches="tight", **kw)
    plt.close(fig)
    print(f"[3-way Venn] Saved to {out_dir}")


def plot_2way_montage(data_dir: pathlib.Path, out_dir: pathlib.Path) -> None:
    rows = {r["panel"]: r for r in read_tsv(data_dir / "venn_2way_montage_regions.tsv")}

    fig, axes = plt.subplots(2, 2, figsize=(13.2, 10.8))
    fig.subplots_adjust(hspace=0.58, wspace=0.14)

    panel_meta = [
        (
            "a", axes[0, 0], (C_GROUND, C_ORBITAL),
            "Ground RPM/Clinostat vs. Orbital Flight (Induced, NES > 0)",
            ("Ground RPM/Clinostat\n(Arabidopsis roots)", "Orbital Spaceflight\n(ISS roots)"),
            "Ground-only: JA/fatty acid biosynth., light harvesting\n"
            "Shared (63.7% of RPM): ribosome biogenesis, rRNA proc., hypoxia\n"
            "ISS-only: oxidative stress, defense/immune, phosphorylation",
        ),
        (
            "b", axes[0, 1], (C_GROUND, C_ORBITAL),
            "Ground RPM/Clinostat vs. Orbital Flight (Repressed, NES < 0)",
            ("Ground RPM/Clinostat\n(Arabidopsis roots)", "Orbital Spaceflight\n(ISS roots)"),
            "Ground-only: ROS/H2O2, heat acclimation, ATP synthesis\n"
            "Shared (53.1% of RPM): decreased oxygen / hypoxia\n"
            "ISS-only: DNA damage/repair, chromatin org., mitotic cell cycle",
        ),
        (
            "c", axes[1, 0], (C_GROUND, C_RIBO),
            "3D Clinostat RNA-seq vs. Ribo-seq (Translational Buffering)",
            ("CRA028515\nRNA-seq", "CRA028542\nRibo-seq"),
            "RNA-only (buffered): iron & inorganic ion homeostasis, aromatic AA\n"
            "Shared (J = 0.490): wounding, JA signaling & biosynthesis\n"
            "Ribo-only (amplified): long-chain fatty acid & lipid modification",
        ),
        (
            "d", axes[1, 1], (C_GROUND, C_SCRNA),
            "Intact Bulk Clinostat vs. Protoplasted scRNA-seq",
            ("Intact Bulk Clinostat\n(CRA028515 + OSD-565)", "Protoplasted scRNA-seq\n(CRA032965)"),
            "Bulk-only: RNA modification, ATP & carbohydrate metabolism, JA\n"
            "Shared (67.4% of scRNA): ribosome biogenesis, hypoxia\n"
            "scRNA-only: heat response, ROS/H2O2, water transport",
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
        for lbl in v.subset_labels:
            if lbl is not None:
                lbl.set_fontsize(10.0)
                lbl.set_fontweight("bold")
                lbl.set_color(C_DARK)

        ax.text(-0.04, 1.12, pid, transform=ax.transAxes, fontsize=13, fontweight="bold", color=C_DARK, va="top")
        ax.set_title(f"{title}\n(Jaccard J = {jacc:.3f})", fontsize=9.6, fontweight="bold", color=C_DARK, pad=8)

        ax.text(
            0.5, -0.14, summary,
            transform=ax.transAxes, ha="center", va="top",
            fontsize=7.6, color=C_MUTED, linespacing=1.35,
            bbox=dict(boxstyle="round,pad=0.4", facecolor="#F8FAFC", edgecolor="#CBD5E1", lw=0.9)
        )

    for ext in ("pdf", "svg", "png"):
        kw = {"dpi": 300} if ext == "png" else {}
        fig.savefig(out_dir / f"fig_pathway_venn_2way_montage.{ext}", bbox_inches="tight", **kw)
    plt.close(fig)
    print(f"[2-way Montage] Saved to {out_dir}")


def main() -> None:
    style_npj_rc()
    repo = pathlib.Path(__file__).resolve().parent.parent
    data_dir = repo / "integration" / "results" / "pathway_venn"
    out_dir = repo / "latex_npj_microgravity" / "figures"
    out_dir.mkdir(parents=True, exist_ok=True)
    plot_3way(data_dir, out_dir)
    plot_2way_montage(data_dir, out_dir)


if __name__ == "__main__":
    main()
