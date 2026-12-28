#!/usr/bin/env python3
"""Generate publication-ready vector Graphical Abstract for the npj Microgravity manuscript.

Outputs:
  latex_npj_microgravity/figures/graphical_abstract.{pdf,png,svg}
"""

from __future__ import annotations

import pathlib
import matplotlib.pyplot as plt
import matplotlib.patches as patches
from matplotlib.patches import FancyBboxPatch, Polygon

# Okabe-Ito colorblind-safe palette
C_BLUE = "#0072B2"
C_VERM = "#D55E00"
C_GREEN = "#009E73"
C_PURPLE = "#CC79A7"
C_DARK = "#1F2937"
C_MUTED = "#4B5563"
C_BG_LIGHT = "#F8FAFC"
C_BORDER = "#CBD5E1"


def add_card(ax, x, y, w, h, title, title_bg, body_lines, border_color=C_BORDER, fill="#FFFFFF"):
    box = FancyBboxPatch(
        (x, y), w, h,
        boxstyle="round,pad=0.3,rounding_size=1.0",
        facecolor=fill, edgecolor=border_color, linewidth=1.3, zorder=2
    )
    ax.add_patch(box)
    hdr_h = 3.0
    hdr = FancyBboxPatch(
        (x, y + h - hdr_h), w, hdr_h,
        boxstyle="round,pad=0.3,rounding_size=0.9",
        facecolor=title_bg, edgecolor=title_bg, linewidth=0.8, zorder=3
    )
    ax.add_patch(hdr)
    ax.text(
        x + w / 2, y + h - hdr_h / 2, title,
        ha="center", va="center", fontsize=9.4, fontweight="bold", color="#FFFFFF", zorder=4
    )
    top_y = y + h - hdr_h - 1.4
    step = (h - hdr_h - 2.0) / max(len(body_lines), 1)
    for idx, (text, bold, color) in enumerate(body_lines):
        ax.text(
            x + 0.9, top_y - idx * step, text,
            ha="left", va="top", fontsize=8.0,
            fontweight="bold" if bold else "normal",
            color=color, zorder=4
        )


def draw_root_tip(ax, cx=50.0, y_top=44.2, y_tip=19.2):
    """Draw a clean longitudinal Arabidopsis root-tip schematic with 9 annotated tissues."""
    ys = [y_tip + i * (y_top - y_tip) / 40 for i in range(41)]
    half_w_outer = [6.2 * ((y - y_tip) / (y_top - y_tip)) ** 0.42 for y in ys]
    half_w_epi = [4.9 * ((y - (y_tip + 1.8)) / (y_top - (y_tip + 1.8))) ** 0.40 if y > y_tip + 1.8 else 0 for y in ys]
    half_w_cort = [3.6 * ((y - (y_tip + 3.2)) / (y_top - (y_tip + 3.2))) ** 0.38 if y > y_tip + 3.2 else 0 for y in ys]
    half_w_endo = [2.6 * ((y - (y_tip + 4.2)) / (y_top - (y_tip + 4.2))) ** 0.35 if y > y_tip + 4.2 else 0 for y in ys]
    half_w_stele = [1.6 * ((y - (y_tip + 5.1)) / (y_top - (y_tip + 5.1))) ** 0.30 if y > y_tip + 5.1 else 0 for y in ys]

    # 1. Lateral Root Cap (LRC) - outer envelope
    lrc_pts = [(cx - w, y) for y, w in zip(ys, half_w_outer)] + [(cx + w, y) for y, w in reversed(list(zip(ys, half_w_outer)))]
    ax.add_patch(Polygon(lrc_pts, closed=True, facecolor="#FDE68A", edgecolor=C_VERM, linewidth=1.3, zorder=3))

    # 2. Epidermis (Atrichoblast / Trichoblast)
    epi_pts = [(cx - w, y) for y, w in zip(ys, half_w_epi) if w > 0] + [(cx + w, y) for y, w in reversed(list(zip(ys, half_w_epi))) if w > 0]
    ax.add_patch(Polygon(epi_pts, closed=True, facecolor="#BAE6FD", edgecolor=C_BLUE, linewidth=1.0, zorder=4))

    # 3. Cortex
    cort_pts = [(cx - w, y) for y, w in zip(ys, half_w_cort) if w > 0] + [(cx + w, y) for y, w in reversed(list(zip(ys, half_w_cort))) if w > 0]
    ax.add_patch(Polygon(cort_pts, closed=True, facecolor="#E2E8F0", edgecolor="#64748B", linewidth=0.9, zorder=5))

    # 4. Endodermis
    endo_pts = [(cx - w, y) for y, w in zip(ys, half_w_endo) if w > 0] + [(cx + w, y) for y, w in reversed(list(zip(ys, half_w_endo))) if w > 0]
    ax.add_patch(Polygon(endo_pts, closed=True, facecolor="#F1F5F9", edgecolor="#64748B", linewidth=0.8, zorder=6))

    # 5. Pericycle / Vascular stele
    stele_pts = [(cx - w, y) for y, w in zip(ys, half_w_stele) if w > 0] + [(cx + w, y) for y, w in reversed(list(zip(ys, half_w_stele))) if w > 0]
    ax.add_patch(Polygon(stele_pts, closed=True, facecolor="#DDD6FE", edgecolor=C_PURPLE, linewidth=1.0, zorder=7))

    # 6. Quiescent Center (QC)
    qc = patches.Ellipse((cx, y_tip + 5.2), width=2.6, height=1.25, facecolor=C_VERM, edgecolor="#7C2D12", linewidth=1.1, zorder=8)
    ax.add_patch(qc)
    ax.text(cx, y_tip + 5.2, "QC", ha="center", va="center", fontsize=6.8, fontweight="bold", color="#FFFFFF", zorder=9)

    # 7. Columella statocytes (below QC)
    for row_idx, ry in enumerate([y_tip + 3.6, y_tip + 2.2]):
        w_col = 2.0 if row_idx == 0 else 1.4
        rect = FancyBboxPatch(
            (cx - w_col, ry - 0.52), w_col * 2, 1.04,
            boxstyle="round,pad=0.04,rounding_size=0.18",
            facecolor="#FED7AA", edgecolor=C_VERM, linewidth=0.85, zorder=8
        )
        ax.add_patch(rect)
        for sx in [-w_col * 0.55, 0.0, w_col * 0.55]:
            ax.add_patch(patches.Circle((cx + sx, ry), 0.20, facecolor="#9A3412", zorder=9))

    # Internal anatomical labels
    ax.text(cx, 38.0, "Vascular &\nPericycle", ha="center", va="center", fontsize=6.2, fontweight="bold", color="#5B21B6", zorder=9)
    ax.text(cx - 3.1, 35.0, "Cortex", ha="center", va="center", fontsize=6.2, color=C_DARK, rotation=83, zorder=9)
    ax.text(cx + 4.2, 35.0, "Epidermis", ha="center", va="center", fontsize=6.2, fontweight="bold", color=C_BLUE, rotation=-83, zorder=9)
    ax.text(cx - 5.4, 34.0, "LRC", ha="center", va="center", fontsize=6.2, fontweight="bold", color="#9A3412", rotation=84, zorder=9)


def main() -> None:
    out_dir = pathlib.Path(__file__).resolve().parent.parent / "latex_npj_microgravity" / "figures"
    out_dir.mkdir(parents=True, exist_ok=True)

    plt.rcParams["font.family"] = "sans-serif"
    plt.rcParams["font.sans-serif"] = ["DejaVu Sans", "Arial", "Helvetica"]

    fig, ax = plt.subplots(figsize=(15, 8.25))
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 56)
    ax.axis("off")
    fig.patch.set_facecolor("#FFFFFF")

    # ---- Top Banner ----
    banner = FancyBboxPatch(
        (1.2, 50.8), 97.6, 4.1,
        boxstyle="round,pad=0.2,rounding_size=0.9",
        facecolor=C_DARK, edgecolor=C_DARK, zorder=2
    )
    ax.add_patch(banner)
    ax.text(
        50, 53.3,
        "Tissue-Specific Multi-Scale Adaptation of Plant Roots to Simulated & Orbital Microgravity",
        ha="center", va="center", fontsize=12.8, fontweight="bold", color="#FFFFFF", zorder=3
    )
    ax.text(
        50, 51.6,
        "Cross-species synthesis: Rice DRA013338 (25 runs) + Arabidopsis CRA028515/42 (RNA & Ribo-seq) + CRA032965 (27,653 cells) + NASA OSDR (OSD-120/193/208/251/565/121)",
        ha="center", va="center", fontsize=8.1, color="#CBD5E1", zorder=3
    )

    # ---- LEFT ZONE ----
    add_card(
        ax, 1.5, 35.8, 28.0, 13.4,
        "1. 1g Reference Control", C_GREEN,
        [
            ("• Directional 1g gravity vector", False, C_DARK),
            ("• Polarized PIN3/PIN7 in columella", False, C_DARK),
            ("• Straight downward growth (45.3°)", False, C_DARK),
            ("• Baseline redox (CVAE err = 0.131)", False, C_MUTED),
        ],
        border_color=C_GREEN, fill="#F0FDF4"
    )

    add_card(
        ax, 1.5, 19.6, 28.0, 14.8,
        "2. Ground RPM / 3D Clinostat (<10⁻³ g)", C_BLUE,
        [
            ("• Convective gas exchange preserved", False, C_DARK),
            ("• Faithful root core (ρ = +0.316 vs scRNA)", True, C_BLUE),
            ("• Rice DRA013338 0h → 3h recovery flip:", True, C_DARK),
            ("  0h (−0.205) → 1.5h (+0.076) → 3h (+0.159)", False, C_MUTED),
            ("• qsor1-NIL accelerates 3h match (+0.204)", True, C_VERM),
        ],
        border_color=C_BLUE, fill="#EFF6FF"
    )

    add_card(
        ax, 1.5, 3.4, 28.0, 14.8,
        "3. Orbital Spaceflight (ISS)", C_VERM,
        [
            ("• True μg + reduced boundary convection", False, C_DARK),
            ("• Strongest root match (OSD-193 ρ = +0.347)", True, C_DARK),
            ("• 2.9× orbital redox load (OSD-120 err = 0.385)", True, C_VERM),
            ("• Light-gated APX2: +4.8 (Dark) vs −2.6 (Light)", False, C_DARK),
            ("• Light substitutes for gravity cue (CARA)", False, C_MUTED),
        ],
        border_color=C_VERM, fill="#FFF7ED"
    )

    # ---- CENTER ZONE ----
    center_bg = FancyBboxPatch(
        (31.0, 3.4), 38.0, 45.8,
        boxstyle="round,pad=0.3,rounding_size=1.1",
        facecolor=C_BG_LIGHT, edgecolor=C_BORDER, linewidth=1.3, zorder=1
    )
    ax.add_patch(center_bg)
    ax.text(
        50.0, 47.4, "Tissue-Specific Root-Tip Model\n(CRA032965: 27,653 Cells, 9 Lineages)",
        ha="center", va="center", fontsize=8.8, fontweight="bold", color=C_DARK, zorder=3
    )

    draw_root_tip(ax, cx=50.0, y_top=44.2, y_tip=19.2)

    # Left callout 1: Adaptive Niche Epicenter (stays in x=31.7..43.2)
    ax.annotate(
        "Adaptive Niche Epicenter\n"
        "• QC: Up +0.110 (ρ=+0.321)\n"
        "• LRC: 19.7→32.8% (+0.080)\n"
        "• Atricho: 8.3→16.9% (+0.078)",
        xy=(45.0, 25.0), xytext=(31.8, 36.8),
        ha="left", va="center", fontsize=6.9, color=C_DARK,
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#FEF3C7", edgecolor=C_VERM, lw=1.0),
        arrowprops=dict(arrowstyle="->", color=C_VERM, lw=1.2, connectionstyle="arc3,rad=0.2"),
        zorder=10
    )

    # Left/Bottom callout 2: Columella Statocytes (cleanly below root tip, pointing to statocytes)
    ax.annotate(
        "Columella Statocytes (3.0→7.6%)\n"
        "• PIN3/7 repressed (pin37=0.52–0.59)\n"
        "• Lost direction (51.2° vs 45.3°)\n"
        "• NO radial swelling (thinner 4/6)",
        xy=(49.0, 22.0), xytext=(31.8, 14.3),
        ha="left", va="center", fontsize=6.8, color=C_DARK,
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#FFEDD5", edgecolor=C_VERM, lw=1.0),
        arrowprops=dict(arrowstyle="->", color=C_VERM, lw=1.2, connectionstyle="arc3,rad=-0.15"),
        zorder=10
    )

    # Right callout 3: Depleted / Repressed Lineages (right-aligned inside x<=68.2)
    ax.annotate(
        "Depleted / Repressed\n"
        "• Trichoblast: 19.5→3.8%\n"
        "  (5× contraction)\n"
        "• Pericycle & Vascular:\n"
        "  −0.026 to −0.038",
        xy=(54.8, 35.5), xytext=(68.2, 38.2),
        ha="right", va="center", fontsize=6.9, color=C_DARK,
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#F3E8FF", edgecolor=C_PURPLE, lw=1.0),
        arrowprops=dict(arrowstyle="->", color=C_PURPLE, lw=1.2, connectionstyle="arc3,rad=-0.18"),
        zorder=10
    )

    # Right callout 4: Protoplasting Audit (right-aligned inside x<=68.2)
    ax.text(
        68.2, 22.5,
        "Protoplasting Audit\n"
        "• HSP17 & hypoxia\n"
        "  inverted in scRNA\n"
        "• Intact CARA/OSD-193\n"
        "  anchors polarity",
        ha="right", va="center", fontsize=6.9, color=C_MUTED,
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#FFFFFF", edgecolor="#94A3B8", lw=0.95, ls="--"),
        zorder=10
    )

    # Bottom Variance Partitioning Bar (strictly inside x=32.0..68.0)
    vp_box = FancyBboxPatch(
        (32.0, 4.2), 36.0, 5.4,
        boxstyle="round,pad=0.2,rounding_size=0.7",
        facecolor="#FFFFFF", edgecolor=C_BLUE, linewidth=1.1, zorder=9
    )
    ax.add_patch(vp_box)
    ax.text(
        50.0, 7.9,
        "75–83% Cell-Intrinsic  |  17–25% Compositional DEGs",
        ha="center", va="center", fontsize=7.6, fontweight="bold", color=C_BLUE, zorder=10
    )
    ax.text(
        50.0, 5.5,
        "Validated on OSD-208 (Zone I distal tip 10.5% vs Zone II 0.0%)",
        ha="center", va="center", fontsize=6.9, color=C_MUTED, zorder=10
    )

    # ---- RIGHT ZONE ----
    add_card(
        ax, 70.5, 34.4, 28.0, 14.8,
        "4. Conserved 127-Gene Root Core", C_DARK,
        [
            ("• Monocot (rice) ↔ Eudicot (Arabidopsis)", True, C_DARK),
            ("• Circadian clock ↓: CIR1, CCA1, RVE1", False, C_DARK),
            ("• Cell wall: XTH31 ↓ (−2.45), EXO ↑", False, C_DARK),
            ("• RNA control: GRP7 ↑, ECT8 ↓ (m⁶A)", False, C_DARK),
            ("• Proteostasis ↑: HSP70-9 (protein folding)", False, C_VERM),
        ],
        border_color=C_DARK, fill="#F8FAFC"
    )

    add_card(
        ax, 70.5, 19.0, 28.0, 14.0,
        "5. Ribosome Buffering (CRA028542)", C_PURPLE,
        [
            ("• 83.1% unchanged across RNA & Ribo-seq", False, C_DARK),
            ("• Concordance drops: ρ +0.316 → +0.089", True, C_PURPLE),
            ("• Buffered mRNAs: CCA1, RVE1, XTH31", False, C_DARK),
            ("• Amplified targets: AT2G25735, AT1G50740", False, C_DARK),
        ],
        border_color=C_PURPLE, fill="#FDF4FF"
    )

    add_card(
        ax, 70.5, 3.4, 28.0, 14.2,
        "6. Space Agronomy & BLSS Toolkit", C_GREEN,
        [
            ("• DRO1/qSOR1 root-angle alleles (0.16g/0.38g)", True, C_DARK),
            ("• Directional LEDs replace g & curb ROS", False, C_DARK),
            ("• Chaperone (HSP70-9) & redox priming", False, C_DARK),
            ("• <2 min snap-freeze + root-tip sampling", False, C_MUTED),
        ],
        border_color=C_GREEN, fill="#ECFDF5"
    )

    # Connecting arrows across columns
    for ay in [42.0, 27.0, 11.0]:
        ax.annotate("", xy=(31.0, ay), xytext=(29.5, ay),
                    arrowprops=dict(arrowstyle="->", color=C_MUTED, lw=1.6))
        ax.annotate("", xy=(70.5, ay), xytext=(69.0, ay),
                    arrowprops=dict(arrowstyle="->", color=C_MUTED, lw=1.6))

    fig.savefig(out_dir / "graphical_abstract.pdf", bbox_inches="tight")
    fig.savefig(out_dir / "graphical_abstract.svg", bbox_inches="tight")
    fig.savefig(out_dir / "graphical_abstract.png", dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"[Graphical Abstract] Saved PDF, SVG, and PNG to {out_dir}")


if __name__ == "__main__":
    main()
