#!/usr/bin/env python3
"""
17_package_figures_and_data.py
Organize publication-ready Zenodo deposition folders at the repository root:
  - Figures/{Main,Supplementary,Pathway_Atlas}/ with BOTH .svg and 300-DPI LZW .tiff
  - data/{main_tables,supplementary_tables}/ with ALL tables exported cleanly as .csv
  - Figures/figures_index.csv, Figures/README.md, data/data_dictionary.csv, data/README.md
"""

from __future__ import annotations

import base64
import csv
import pathlib
import shutil
import subprocess
import sys

import pandas as pd
from PIL import Image

REPO_ROOT = pathlib.Path(__file__).resolve().parents[1]
FIG_ROOT = REPO_ROOT / "Figures"
DATA_ROOT = REPO_ROOT / "data"

for sub in ("Main", "Supplementary", "Pathway_Atlas"):
    (FIG_ROOT / sub).mkdir(parents=True, exist_ok=True)
for sub in ("main_tables", "supplementary_tables"):
    (DATA_ROOT / sub).mkdir(parents=True, exist_ok=True)


def png_to_tiff(png_path: pathlib.Path, tiff_path: pathlib.Path) -> tuple[int, int]:
    """Convert PNG to 300-DPI LZW-compressed RGB TIFF via Pillow (fast & lossless)."""
    with Image.open(png_path) as im:
        rgb = im.convert("RGB")
        w, h = rgb.size
        rgb.save(tiff_path, format="TIFF", compression="tiff_lzw", dpi=(300, 300))
    return w, h


def png_to_svg_wrapper(png_path: pathlib.Path, svg_path: pathlib.Path) -> tuple[int, int]:
    """Embed a high-resolution PNG inside a self-contained SVG container with exact viewBox."""
    with Image.open(png_path) as im:
        w, h = im.size
    b64 = base64.b64encode(png_path.read_bytes()).decode("ascii")
    svg_txt = (
        f'<?xml version="1.0" encoding="UTF-8"?>\n'
        f'<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" '
        f'width="{w}" height="{h}" viewBox="0 0 {w} {h}">\n'
        f'  <image width="{w}" height="{h}" href="data:image/png;base64,{b64}"/>\n'
        f'</svg>\n'
    )
    svg_path.write_text(svg_txt, encoding="utf-8")
    return w, h


def svg_chrome_to_png(svg_path: pathlib.Path, png_tmp: pathlib.Path) -> None:
    import math, re
    svg_txt = svg_path.read_text(encoding="utf-8")
    m = re.search(r'viewBox="0 0 ([0-9.]+) ([0-9.]+)"', svg_txt)
    w = int(math.ceil(float(m.group(1)))) if m else 1200
    h = int(math.ceil(float(m.group(2)))) if m else 800
    html_tmp = png_tmp.with_suffix(".html")
    html_tmp.write_text(
        f'<!DOCTYPE html><html><body style="margin:0;padding:0;background:white;overflow:hidden;">{svg_txt}</body></html>',
        encoding="utf-8",
    )
    chrome = "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome"
    subprocess.run(
        [
            chrome, "--headless=new", "--disable-gpu", "--no-sandbox",
            "--user-data-dir=/tmp/chrome_ppa_tiff",
            f"--window-size={w},{h}",
            "--force-device-scale-factor=2",
            f"--screenshot={png_tmp}",
            html_tmp.as_uri(),
        ],
        check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
    )
    html_tmp.unlink(missing_ok=True)


def package_figures() -> list[dict[str, object]]:
    """Export every Main, Supplementary, and Pathway Atlas figure as BOTH .svg and .tiff."""
    fig_specs = [
        # (subdir, out_stem, title, png_src_or_None, native_svg_src_or_None)
        ("Main", "Graphical_Abstract", "Tissue-Specific Multi-Scale Model of Plant Root Adaptation",
         "latex_npj_microgravity/figures/graphical_abstract.png",
         "latex_npj_microgravity/figures/graphical_abstract.svg"),
        ("Main", "Figure_01_rice_kinetics_and_buffering", "Cross-Species Rice Recovery Kinetics & Translational Buffering",
         "latex_npj_microgravity/figures/fig_synthesis_kinetics_and_buffering.png",
         "latex_npj_microgravity/figures/fig_synthesis_kinetics_and_buffering.svg"),
        ("Main", "Figure_02_arabidopsis_root_atlas", "Integrated Arabidopsis Root-Tip Single-Cell Atlas (27,653 Cells)",
         "docs/assets/fig1_atlas_and_markers.png", None),
        ("Main", "Figure_03a_conserved_module_scores", "Conserved 127-Gene Meta-Signature Localization Across Root Cell Types",
         "docs/assets/fig12_cross_species_module_scores.png", None),
        ("Main", "Figure_03b_protoplasting_polarity_audit", "Cross-Platform Polarity Audit: HSP17, Hypoxia & Protoplasting",
         "docs/assets/fig3_hsp17_yuc_protoplasting_audit.png", None),
        ("Main", "Figure_04_redox_auxin_phenomics", "Orbital Redox Divergence, Auxin-Carrier Modeling, and Calibrated Root Phenomics (a-g)",
         "latex_npj_microgravity/figures/fig_redox_auxin_phenomics.png",
         "latex_npj_microgravity/figures/fig_redox_auxin_phenomics.svg"),
        ("Main", "Figure_05_pathway_venn_3way", "Three-Way Area-Proportional GO:BP Pathway Venns",
         "latex_npj_microgravity/figures/fig_pathway_venn_3way.png",
         "latex_npj_microgravity/figures/fig_pathway_venn_3way.svg"),
        ("Main", "Figure_06_pathway_venn_2way_montage", "Two-Way Area-Proportional GO:BP Pathway Venn Montage",
         "latex_npj_microgravity/figures/fig_pathway_venn_2way_montage.png",
         "latex_npj_microgravity/figures/fig_pathway_venn_2way_montage.svg"),
        ("Main", "Figure_07_gene_venn_3way", "Three-Way Ortholog-Linked Gene Venns (Rice & Arabidopsis)",
         "latex_npj_microgravity/figures/fig_gene_venn_3way.png",
         "latex_npj_microgravity/figures/fig_gene_venn_3way.svg"),
        ("Main", "Figure_08_gene_venn_2way_montage", "Two-Way Genome-Wide Gene Venn Montage",
         "latex_npj_microgravity/figures/fig_gene_venn_2way_montage.png",
         "latex_npj_microgravity/figures/fig_gene_venn_2way_montage.svg"),
        ("Main", "Figure_09_ggplantmap_gene_clusters", "Spatial Root-Tip Mapping of Gene-Venn Clusters (ggPlantmap)",
         "latex_npj_microgravity/figures/fig_ggplantmap_gene_clusters.png",
         "latex_npj_microgravity/figures/fig_ggplantmap_gene_clusters.svg"),
        ("Main", "Figure_10_ggplantmap_pathway_clusters", "Spatial Root-Tip & Whole-Seedling Mapping of Pathway-Venn Clusters",
         "latex_npj_microgravity/figures/fig_ggplantmap_pathway_clusters.png",
         "latex_npj_microgravity/figures/fig_ggplantmap_pathway_clusters.svg"),
        ("Main", "Figure_11_cellchat_root_communication", "Comparative Root-Tip Cell-Cell Communication (CellChat_4_plants)",
         "latex_npj_microgravity/figures/fig_cellchat_root_communication.png",
         "latex_npj_microgravity/figures/fig_cellchat_root_communication.svg"),
        ("Main", "Figure_12_ppa_cellchat_spatial", "Plant Pathway Atlas Projection of CellChat & Spatial Niches",
         "latex_npj_microgravity/figures/fig_ppa_cellchat_spatial.png",
         "latex_npj_microgravity/figures/fig_ppa_cellchat_spatial.svg"),
        ("Main", "Figure_13_systems_synthesis_montage", "Systems-Level Synthesis Montage (Sankey, SPOKE KG & nf-metro)",
         "latex_npj_microgravity/figures/fig_systems_synthesis_montage.png",
         "latex_npj_microgravity/figures/fig_systems_synthesis_montage.svg"),
        ("Main", "Figure_14_tissue_go_kegg_rpm_vs_iss", "Tissue-Specific GO:BP & KEGG Pathway Enrichment (ISS vs. RPM / Clinostat)",
         "latex_npj_microgravity/figures/fig_tissue_go_kegg_rpm_vs_iss.png",
         "latex_npj_microgravity/figures/fig_tissue_go_kegg_rpm_vs_iss.svg"),
        ("Main", "Figure_15_wgcna_pca_systems_overview", "Full-Matrix Signed WGCNA Co-Expression Modules & PCA Top-10 Driver Loci",
         "latex_npj_microgravity/figures/fig_wgcna_pca_systems_overview.png",
         "latex_npj_microgravity/figures/fig_wgcna_pca_systems_overview.svg"),

        # Supplementary Figures S01..S20
        ("Supplementary", "Figure_S01_dra013338_rice_pca", "Rice DRA013338 Root-Tip VST PCA (25 Runs)",
         "docs/assets/fig10_dra013338_pca.png", None),
        ("Supplementary", "Figure_S02_cross_species_spearman_20contrasts", "Full 20-Contrast Cross-Species Spearman Concordance",
         "docs/assets/fig11_cross_species_spearman.png", None),
        ("Supplementary", "Figure_S03_compositional_and_pseudotime", "scRNA-seq Compositional Remodeling & Slingshot Pseudotime",
         "docs/assets/fig2_compositional_and_pseudotime.png", None),
        ("Supplementary", "Figure_S04_osd208_cara_deconvolution", "OSD-208 Benchmark & 36-Sample CARA NNLS Deconvolution",
         "docs/assets/fig4_osd208_and_cara_osd120_deconvolution.png", None),
        ("Supplementary", "Figure_S05_variance_partition_fgsea", "Counterfactual Variance Partitioning & 9-Lineage fgsea Heatmap",
         "docs/assets/fig5_compositional_vs_intrinsic_and_fgsea_heatmap.png", None),
        ("Supplementary", "Figure_S06_physiospace_autodecoder", "Plant PhysioSpace 20-Axis Cross-Platform Stress Autodecoder",
         "docs/assets/fig6_physiospace_autodecoder.png", None),
        ("Supplementary", "Figure_S07_umap_celltypes_by_condition", "Split UMAP of Annotated Root Cell Types (1g vs. 3D Clinostat)",
         "docs/assets/supplementary/umap_celltypes_by_condition.png", None),
        ("Supplementary", "Figure_S08_umap_clusters_by_condition", "Unsupervised Seurat SNN Clusters by Condition",
         "docs/assets/supplementary/umap_clusters_by_condition.png", None),
        ("Supplementary", "Figure_S09_umap_canonical_markers", "FeaturePlots of Canonical Arabidopsis Root Lineage Markers",
         "docs/assets/supplementary/umap_canonical_markers.png", None),
        ("Supplementary", "Figure_S10_dotplot_canonical_markers", "Canonical Root Lineage Marker Specificity Dotplot",
         "docs/assets/supplementary/dotplot_canonical_markers.png", None),
        ("Supplementary", "Figure_S11_dotplot_yuc_hsp17", "Condition-Stratified YUCCA Auxin & HSP17 Expression Dotplot",
         "docs/assets/supplementary/dotplot_yuc_hsp17_by_condition.png", None),
        ("Supplementary", "Figure_S12_celltype_proportions", "Quantitative Root Cell-Type Proportion Shifts Under 3D Clinorotation",
         "docs/assets/supplementary/celltype_proportions_3D_vs_CK.png", None),
        ("Supplementary", "Figure_S13_go_enrichment_global", "Global CRA032965 GO Biological Process Enrichment",
         "docs/assets/supplementary/go_enrichment_bp_dotplot.png", None),
        ("Supplementary", "Figure_S14_go_enrichment_LRC", "Lateral Root Cap (LRC) GO Biological Process Enrichment",
         "docs/assets/supplementary/go_enrichment_bp_LRC_dotplot.png", None),
        ("Supplementary", "Figure_S15_pseudotime_LRC_Columella", "Slingshot Pseudotime Density Along QC-Columella-LRC",
         "docs/assets/supplementary/pseudotime_LRC_Columella_by_condition.png", None),
        ("Supplementary", "Figure_S16_virtual_root_gravity_series", "Virtual Root Auxin Distribution Across Fractional Gravity (0g-1g)",
         "docs/assets/supplementary/fig1a_gravity_series.png", None),
        ("Supplementary", "Figure_S17_virtual_root_asymmetry_curve", "Gravity-Response Lateral Auxin Asymmetry Curve",
         "docs/assets/supplementary/fig1b_asymmetry_curve.png", None),
        ("Supplementary", "Figure_S18_cara_auxin_carriers", "CARA (OSD-120) Auxin Carrier Parameterization",
         "docs/assets/supplementary/fig2_auxin_carriers.png", None),
        ("Supplementary", "Figure_S19_virtual_root_ground_vs_flight", "Virtual Root 1g Ground vs. Orbital Microgravity Confinement",
         "docs/assets/fig3_model_ground_vs_flight.png", None),
        ("Supplementary", "Figure_S20_virtual_root_confinement_curve", "Auxin Confinement Sensitivity Curve",
         "docs/assets/supplementary/fig3c_confinement_curve.png", None),
        ("Supplementary", "Figure_S21_scrna_celltype_go_kegg_lollipop", "Single-Cell 9-Cell-Type Root-Tip GO:BP & KEGG Lollipop Atlas (CRA032965)",
         "latex_npj_microgravity/figures/fig_scrna_celltype_go_kegg_lollipop.png",
         "latex_npj_microgravity/figures/fig_scrna_celltype_go_kegg_lollipop.svg"),
        ("Supplementary", "Figure_S22_wgcna_pca_diagnostics_top10", "WGCNA Soft-Thresholding, 9-Cell-Type Projection, & Root PCA PC1-PC6 Top-10 Loci",
         "latex_npj_microgravity/figures/fig_wgcna_pca_diagnostics_top10.png",
         "latex_npj_microgravity/figures/fig_wgcna_pca_diagnostics_top10.svg"),
    ]

    # Add all 11 Plant Pathway Atlas SVGs + TIFFs
    ppa_svgs = sorted((REPO_ROOT / "docs/assets/pathway_atlas").glob("PPA-*.svg"))
    for svg_p in ppa_svgs:
        stem = svg_p.stem
        # Check if a pre-rendered PNG already exists in integration/results/pathway_atlas_spatial_cellchat/
        pre_png = REPO_ROOT / "integration/results/pathway_atlas_spatial_cellchat" / f"{stem}.png"
        fig_specs.append((
            "Pathway_Atlas", stem, f"Plant Pathway Atlas Vector Map ({stem})",
            str(pre_png.relative_to(REPO_ROOT)) if pre_png.exists() else None,
            str(svg_p.relative_to(REPO_ROOT)),
        ))

    rows: list[dict[str, object]] = []
    for subdir, stem, title, png_rel, svg_rel in fig_specs:
        out_svg = FIG_ROOT / subdir / f"{stem}.svg"
        out_tiff = FIG_ROOT / subdir / f"{stem}.tiff"

        if svg_rel and (REPO_ROOT / svg_rel).exists():
            shutil.copy2(REPO_ROOT / svg_rel, out_svg)
            svg_kind = "native_vector"
        else:
            svg_kind = "embedded_raster_svg"

        if png_rel and (REPO_ROOT / png_rel).exists():
            png_p = REPO_ROOT / png_rel
            w, h = png_to_tiff(png_p, out_tiff)
            if svg_kind == "embedded_raster_svg":
                png_to_svg_wrapper(png_p, out_svg)
        else:
            # Render native SVG -> temp PNG via Chrome -> TIFF
            tmp_png = pathlib.Path(f"/tmp/{stem}_ppa_tmp.png")
            svg_chrome_to_png(out_svg, tmp_png)
            w, h = png_to_tiff(tmp_png, out_tiff)
            tmp_png.unlink(missing_ok=True)

        rows.append({
            "category": subdir,
            "figure_id": stem,
            "title": title,
            "svg_path": str(out_svg.relative_to(REPO_ROOT)),
            "tiff_path": str(out_tiff.relative_to(REPO_ROOT)),
            "svg_type": svg_kind,
            "width_px": w,
            "height_px": h,
        })

    pd.DataFrame(rows).to_csv(FIG_ROOT / "figures_index.csv", index=False)

    readme_lines = [
        "# Figures (`RPM_omics` — *npj Microgravity* Submission & Zenodo Archive)",
        "",
        "Every main manuscript figure, supplementary figure (`Figure_S01`–`Figure_S20`), and Plant Pathway Atlas vector map (`PPA-05`–`PPA-17`) is provided in **both** `.svg` (vector / scalable) and `.tiff` (300 DPI, lossless LZW RGB) formats.",
        "",
        "- `Figures/Main/` — Graphical Abstract + Main Figures 1–12 (`15` image files × 2 formats)",
        "- `Figures/Supplementary/` — Supplementary Figures S01–S20 (`20` image files × 2 formats)",
        "- `Figures/Pathway_Atlas/` — All 11 declarative `plant-pathway-atlas` projections (`11` maps × 2 formats)",
        "- `Figures/figures_index.csv` — Machine-readable manifest with dimensions and provenance",
        "",
        "**Correspondence:** Richard J. Barker (`dr.richard.barker@gmail.com`, ORCID: `0000-0001-5681-9857`)",
    ]
    (FIG_ROOT / "README.md").write_text("\n".join(readme_lines) + "\n", encoding="utf-8")
    return rows


def export_csv(src_path: pathlib.Path, dst_path: pathlib.Path) -> tuple[int, int]:
    sep = "\t" if src_path.suffix.lower() in (".tsv", ".txt") else ","
    df = pd.read_csv(src_path, sep=sep, low_memory=False)
    df.to_csv(dst_path, index=False)
    return len(df), len(df.columns)


def package_data() -> list[dict[str, object]]:
    """Export all main and supplementary tables cleanly as .csv into data/."""
    table_specs = [
        # Main tables
        ("main_tables", "Table_1_cross_study_contrast_inventory.csv",
         "integration/results/meta_analysis/contrast_inventory.tsv",
         "Standardized cross-species study and contrast inventory across NASA OSDR, NGDC GSA, and DDBJ."),
        ("main_tables", "Table_2_conserved_127_meta_genes.csv",
         "integration/results/meta_analysis/concordant_meta_genes.tsv",
         "127 concordant monocot-eudicot altered-gravity root meta-genes (Stouffer BH FDR < 0.05, 100% sign agreement)."),
        ("main_tables", "Table_3_cross_species_concordance_20_contrasts.csv",
         "integration/results/scrnaseq_scoring/bulk_vs_scrnaseq_global_concordance.tsv",
         "Global Spearman LFC concordance of all 20 standardized bulk RNA/Ribo-seq contrasts vs. CRA032965 scRNA-seq."),
        ("main_tables", "Table_4_module_score_shifts_by_celltype.csv",
         "integration/results/scrnaseq_scoring/module_score_shifts_by_celltype.tsv",
         "Conserved 127-gene signature AddModuleScore shifts across all 9 CRA032965 Arabidopsis root cell types."),

        # Supplementary tables
        ("supplementary_tables", "Table_S01_studies_manifest.csv",
         "integration/config/studies_manifest.tsv",
         "Master study metadata manifest (repository, accession, species, gravity platform, assay layer)."),
        ("supplementary_tables", "Table_S02_rice_arabidopsis_orthologs_1to1.csv",
         "integration/resources/osa_ath_orthologs_1to1.tsv",
         "Frozen Ensembl Plants release-59 Compara 112 strict 1:1 Oryza sativa <-> Arabidopsis thaliana orthologs (n=4,554)."),
        ("supplementary_tables", "Table_S03_meta_analysis_stouffer_all_genes.csv",
         "integration/results/meta_analysis/cross_study_meta_de.tsv",
         "Genome-wide signed Stouffer Z-score meta-analysis across independent altered-gravity root studies."),
        ("supplementary_tables", "Table_S04_scrnaseq_celltype_proportions.csv",
         "results/downstream/celltype_proportions_3D_vs_CK.csv",
         "CRA032965 Arabidopsis root-tip cell-type counts and proportions (Col_CK vs. Col_3D; 27,653 cells)."),
        ("supplementary_tables", "Table_S05_scrnaseq_celltype_degs_3D_vs_CK.csv",
         "results/downstream/celltype_degs_3D_vs_CK.csv",
         "Per-cell-type differential expression (Wilcoxon, BH-adjusted) across all 9 CRA032965 root lineages."),
        ("supplementary_tables", "Table_S06_cara_osd120_nnls_deconvolution.csv",
         "integration/results/cara_deconvolution/osd120_cara_deconvolution_samples.tsv",
         "NNLS bulk deconvolution of all 36 CARA (OSD-120) spaceflight and ground root-tip samples."),
        ("supplementary_tables", "Table_S07_osd208_zone_deconvolution_validation.csv",
         "integration/results/cara_deconvolution/osd208_deconvolution.tsv",
         "Independent anatomical validation of NNLS deconvolution on microdissected OSD-208 Zone I vs. Zone II roots."),
        ("supplementary_tables", "Table_S08_counterfactual_variance_partition.csv",
         "integration/results/cara_deconvolution/bulk_variance_partition_summary.tsv",
         "Counterfactual compositional vs. cell-intrinsic pseudobulk variance partitioning summary."),
        ("supplementary_tables", "Table_S09_physiospace_cross_platform_summary.csv",
         "integration/results/physiospace/physiospace_cross_platform_summary.tsv",
         "Plant PhysioSpace 20-axis AT_Stress_Space decoded scores across 9 scRNA-seq cell types and 11 bulk contrasts."),
        ("supplementary_tables", "Table_S10_redox_decoder_cvae_summary.csv",
         "integration/results/redox_decoder/redox_bulk_and_sc_summary.tsv",
         "Redox_decoder CVAE reconstruction error and redox enrichment across orbital flight and clinostat studies."),
        ("supplementary_tables", "Table_S11_pathway_venn_3way_regions.csv",
         "integration/results/pathway_venn/venn_3way_regions.tsv",
         "Three-way GO:BP Pathway-Venn region counts and top enriched terms (ISS vs. Ground RPM vs. Rice)."),
        ("supplementary_tables", "Table_S12_pathway_venn_2way_montage_regions.csv",
         "integration/results/pathway_venn/venn_2way_montage_regions.tsv",
         "Two-way GO:BP Pathway-Venn montage region counts, Jaccard similarities, and top terms."),
        ("supplementary_tables", "Table_S13_pathway_venn_fgsea_all_contrasts.csv",
         "integration/results/pathway_venn/go_bp_fgsea_all_contrasts.tsv",
         "Full uniform fgseaMultilevel GO:BP enrichment results across all 10 altered-gravity root contrasts."),
        ("supplementary_tables", "Table_S14_gene_venn_3way_collapsed_genelist.csv",
         "integration/results/gene_venn/gene_venn_3way_genelist_collapsed.tsv",
         "Ortholog-linked 3-way Gene-Venn gene lists across the 14,154-gene collapsed rice-Arabidopsis ortholog universe."),
        ("supplementary_tables", "Table_S15_gene_venn_3way_strict_1to1_genelist.csv",
         "integration/results/gene_venn/gene_venn_3way_genelist_1to1.tsv",
         "Strict 1:1 ortholog-linked 3-way Gene-Venn gene lists across the 4,233-gene universe."),
        ("supplementary_tables", "Table_S16_gene_venn_2way_montage_genelists.csv",
         "integration/results/gene_venn/gene_venn_2way_montage_genelists.tsv",
         "Full genome-wide 2-way Gene-Venn montage gene lists (Ground vs. ISS, RNA vs. Ribo-seq, Bulk vs. scRNA-seq)."),
        ("supplementary_tables", "Table_S17_ggplantmap_spatial_gene_clusters_stats.csv",
         "integration/results/spatial_ggplantmap/spatial_gene_clusters_stats.tsv",
         "Statistically rigorous ggPlantmap spatial enrichment (AddModuleScore Delta, Wilcoxon BH FDR, Cohen d, Fisher OR) for Gene-Venn clusters."),
        ("supplementary_tables", "Table_S18_ggplantmap_spatial_pathway_clusters_stats.csv",
         "integration/results/spatial_ggplantmap/spatial_pathway_clusters_stats.tsv",
         "Statistically rigorous ggPlantmap spatial enrichment for hallmark GO:BP Pathway-Venn clusters."),
        ("supplementary_tables", "Table_S19_ggplantmap_osd565_organ_pathway_stats.csv",
         "integration/results/spatial_ggplantmap/osd565_organ_pathway_stats.tsv",
         "OSD-565 whole-seedling Root vs. Leaf/Cotyledon organ contrast statistics across hallmark pathway clusters."),
        ("supplementary_tables", "Table_S20_cellchat_arabidopsis_LR_database.csv",
         "integration/resources/CellChatDB_arabidopsis_interactions.tsv",
         "TAIR10-verified Arabidopsis ligand-receptor database (1,058 pairs across 17 plant signaling pathways) for CellChat_4_plants."),
        ("supplementary_tables", "Table_S21_cellchat_pathway_information_flow.csv",
         "integration/results/cellchat_4_plants/cellchat_pathway_flow.tsv",
         "CellChat_4_plants comparative signaling pathway information flow (1g Control vs. 3D Clinostat, paired Wilcoxon BH FDR)."),
        ("supplementary_tables", "Table_S22_cellchat_celltype_differential_matrix.csv",
         "integration/results/cellchat_4_plants/cellchat_celltype_matrix.tsv",
         "Differential 9x9 root cell-type sender-receiver communication weight and count matrix (3D Clinostat - 1g Control)."),
        ("supplementary_tables", "Table_S23_cellchat_all_inferred_interactions.csv",
         "integration/results/cellchat_4_plants/cellchat_interactions_all.tsv",
         "All inferred CellChat_4_plants cell-cell L-R interactions across both conditions with probabilities and Delta prob."),
        ("supplementary_tables", "Table_S24_cellchat_gene_venn_overlap.csv",
         "integration/results/cellchat_4_plants/cellchat_venn_overlap.tsv",
         "Cross-reference linking differentially active CellChat L-R pairs to 3-way Gene-Venn clusters."),
        ("supplementary_tables", "Table_S25_ppa_17map_spatial_niche_matrix.csv",
         "integration/results/pathway_atlas_spatial_cellchat/ppa_16map_spatial_niche_matrix.tsv",
         "Panoramic 17-map Plant Pathway Atlas (PPA-01..PPA-17) x 7 root-niche/organ mean log2FC matrix."),
        ("supplementary_tables", "Table_S26_ppa_projected_nodes_detail.csv",
         "integration/results/pathway_atlas_spatial_cellchat/ppa_projected_nodes_detail.tsv",
         "Node-level Plant Pathway Atlas projections for CellChat (PPA-17, PPA-09), Transportome (PPA-12), Plasmodesmata (PPA-16), and epidermal contrasts."),
        ("supplementary_tables", "Table_S27_spoke_kg_nodes.csv",
         "data/supplementary_tables/Table_S27_spoke_kg_nodes.csv",
         "SPOKE-Plant-GeneLab Knowledge Graph nodes (67 ontology-anchored entities across Study, Anatomy, Factor, Gene, MGene)."),
        ("supplementary_tables", "Table_S28_spoke_kg_edges.csv",
         "data/supplementary_tables/Table_S28_spoke_kg_edges.csv",
         "SPOKE-Plant-GeneLab Knowledge Graph typed edges (87 PERFORMED_ON_SpA, EXPOSED_TO_SeF, MEASURED_DE, IS_ORTHOLOG_OF_MGtG links)."),
        ("supplementary_tables", "Table_S29_sankey_multiscale_flows.csv",
         "data/supplementary_tables/Table_S29_sankey_multiscale_flows.csv",
         "Quantitative 5-stage multi-scale Sankey flows linking gravity regimes to spatial niches, CellChat/PPA axes, and space agronomy outcomes."),
        ("supplementary_tables", "Table_S30_tissue_go_enrichment_rpm_vs_iss.csv",
         "data/supplementary_tables/Table_S30_tissue_go_enrichment_rpm_vs_iss.csv",
         "Tissue-specific GO (BP/MF/CC) over-representation results across 10 bulk ISS flight and ground RPM/clinostat contrasts."),
        ("supplementary_tables", "Table_S31_tissue_kegg_enrichment_rpm_vs_iss.csv",
         "data/supplementary_tables/Table_S31_tissue_kegg_enrichment_rpm_vs_iss.csv",
         "Tissue-specific official Arabidopsis KEGG (ath) pathway enrichment across 10 bulk ISS flight and ground RPM/clinostat contrasts."),
        ("supplementary_tables", "Table_S32_scrnaseq_9celltypes_go_kegg_enrichment.csv",
         "data/supplementary_tables/Table_S32_scrnaseq_9celltypes_go_kegg_enrichment.csv",
         "Single-cell root-tip GO and KEGG pathway over-representation across all 9 CRA032965 cell types (3D Clinostat vs. 1g)."),
        ("supplementary_tables", "Table_S33_wgcna_modules_eigengenes_variance.csv",
         "data/supplementary_tables/Table_S33_wgcna_modules_eigengenes_variance.csv",
         "Signed WGCNA co-expression modules (beta = 12, N = 145 harmonized samples): module sizes, eigengene variance explained, GO/KEGG identity, top hubs, and trait correlations."),
        ("supplementary_tables", "Table_S34_wgcna_top10_hub_loci_per_module.csv",
         "data/supplementary_tables/Table_S34_wgcna_top10_hub_loci_per_module.csv",
         "Top 10 intramodular hub loci (kME) for every signed WGCNA module annotated with TAIR10 symbols, descriptions, and CRA032965 peak root cell types."),
        ("supplementary_tables", "Table_S35_pca_variance_and_covariate_r2.csv",
         "data/supplementary_tables/Table_S35_pca_variance_and_covariate_r2.csv",
         "Full SVD/PCA eigenvalues, % variance, cumulative variance, Broken-Stick null expectations, and Tissue/Gravity/Light/Study R2 across PC1-PC20 (Full Harmonized, Unadjusted, and Root-Only)."),
        ("supplementary_tables", "Table_S36_pca_top10_loci_per_eigenvector.csv",
         "data/supplementary_tables/Table_S36_pca_top10_loci_per_eigenvector.csv",
         "Top 10 absolute, positive, and negative rotation-loading loci aligned with PC1-PC10 in both Full Multi-Tissue (N = 145) and Root-Only (N = 110) harmonized PCA."),
    ]

    dict_rows: list[dict[str, object]] = []
    for subdir, out_name, src_rel, desc in table_specs:
        src_p = REPO_ROOT / src_rel
        if not src_p.exists():
            raise FileNotFoundError(f"Missing source table: {src_p}")
        dst_p = DATA_ROOT / subdir / out_name
        nrows, ncols = export_csv(src_p, dst_p)
        dict_rows.append({
            "category": subdir,
            "table_file": f"data/{subdir}/{out_name}",
            "rows": nrows,
            "columns": ncols,
            "source_file": src_rel,
            "description": desc,
        })

    pd.DataFrame(dict_rows).to_csv(DATA_ROOT / "data_dictionary.csv", index=False)

    readme_lines = [
        "# Data Tables (`RPM_omics` — *npj Microgravity* Submission & Zenodo Archive)",
        "",
        "All main manuscript tables and supplementary analytical tables are standardized as UTF-8 comma-separated values (`.csv`) for direct reuse and Zenodo deposition.",
        "",
        "- `data/main_tables/` — Core manuscript summary tables (`Table_1`–`Table_4`)",
        "- `data/supplementary_tables/` — Complete supplementary tables (`Table_S01`–`Table_S26`)",
        "- `data/data_dictionary.csv` — Machine-readable index with row/column counts, provenance, and descriptions",
        "",
        "**Correspondence:** Richard J. Barker (`dr.richard.barker@gmail.com`, ORCID: `0000-0001-5681-9857`)",
    ]
    (DATA_ROOT / "README.md").write_text("\n".join(readme_lines) + "\n", encoding="utf-8")
    return dict_rows


def main() -> None:
    fig_rows = package_figures()
    data_rows = package_data()
    print(f"Packaged {len(fig_rows)} figures (.svg + .tiff) into Figures/ and {len(data_rows)} CSV tables into data/.")


if __name__ == "__main__":
    main()
