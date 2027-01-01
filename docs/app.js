const MAIN_FIGURES = [
  {
    badge: "Main Fig. 1",
    isMain: true,
    src: "assets/fig13_npj_synthesis_kinetics_buffering.png",
    title: "Figure 1. Cross-Species Rice Recovery Kinetics & Translational Buffering",
    caption: "a, Monotonic Spearman correlation flip of reprocessed rice DRA013338 root tips (4,238 strict 1:1 Ensembl Compara 112 orthologs; pooled, qsor1-NIL, and Sasanishiki) versus Arabidopsis CRA032965 scRNA-seq across 0h (-0.205, p = 6.3e-11), 0.5h (-0.175), 1.5h (+0.076), and 3h (+0.159; qsor1-NIL +0.204, 76.1% same-direction DEGs) post-clinorotation gravistimulation. b, Genome-wide CRA028515 RNA-seq versus matched CRA028542 Ribo-seq (27,628 genes; 3D clinostat vs. 1g) demonstrating >80% translational buffering of circadian/cell-wall mRNA shifts (CCA1, RVE1, XTH31) alongside selective translational amplification (AT2G25735, AT1G50740)."
  },
  {
    badge: "Main Fig. 2",
    isMain: true,
    src: "assets/fig1_atlas_and_markers.png",
    title: "Figure 2. Integrated Arabidopsis Root-Tip Single-Cell Atlas (27,653 Cells)",
    caption: "Reprocessed CRA032965 Arabidopsis root-tip scRNA-seq (688.3M paired-end reads; native STARsolo v2.7.11b achieving <0.2% deviation from Cell Ranger v7.1.0; Seurat integration across Col_CK 13,696 cells and Col_3D 13,957 cells). Split UMAP embedding resolves nine annotated root lineages (QC, Columella, LRC, Atrichoblast, Trichoblast, Cortex, Endodermis, Pericycle, Vascular) validated by canonical marker gene dotplot specificity."
  },
  {
    badge: "Main Fig. 3a",
    isMain: true,
    src: "assets/fig12_cross_species_module_scores.png",
    title: "Figure 3a. Conserved 127-Gene Meta-Signature Localization Across Root Cell Types",
    caption: "Seurat AddModuleScore perturbation shifts (Col_3D minus Col_CK, 100 expression-matched control bins) of the 127 concordant cross-species altered-gravity meta-genes (Stouffer BH FDR < 0.05, 100% sign agreement across >= 2 studies). Activation concentrates in the root-cap and non-hair epidermal niche: QC (+0.110), LRC (+0.080), and Atrichoblast (+0.078), with attenuated or reversed responses in inner stele and Trichoblast lineages."
  },
  {
    badge: "Main Fig. 3b",
    isMain: true,
    src: "assets/fig3_hsp17_yuc_protoplasting_audit.png",
    title: "Figure 3b. Cross-Platform Polarity Audit: HSP17, Hypoxia & Protoplasting",
    caption: "Resolves the sign inversion between protoplasted CRA032965 scRNA-seq lineages and intact snap-frozen CARA (OSD-120) spaceflight root tips: HSP17 class-I/II small heat-shock chaperones and core hypoxia enzymes (ADH1, PDC1, SUS1) are strongly downregulated (-1.87 to -2.50 log2FC) in 3D-clinostat protoplasts relative to 1g protoplasts, opposite to intact snap-frozen orbital roots, establishing handling/dissociation time as a critical experimental confounder."
  },
  {
    badge: "Main Fig. 4",
    isMain: true,
    src: "assets/fig_redox_auxin_phenomics.png",
    title: "Figure 4 (Manuscript Fig. 5). Orbital Redox Divergence, Auxin-Carrier Modeling, and Calibrated Root Phenomics (a–g)",
    caption: "Unified 7-panel synthesis of orbital redox load, auxin-transport remodeling, and calibrated root phenomics. a, Redox_decoder CVAE (20,869 AGI genes) mean reconstruction error across focal OSDR studies vs. 38-study spaceflight mean (0.274) and 3,453-sample ground baseline (0.131), showing 2.9-fold elevation in CARA (OSD-120, 0.385; p = 2.1e-66). b, Spearman rank alignment with CVAE redox-error weights across 17 bulk and scRNA-seq contexts (top 4 ranks are true orbital flight contrasts, rho = +0.239 to +0.344). c, Canonical ROS-species and scavenging marker heatmap (17 loci; Okabe-Ito scale capped at ±2.5 log2FC) showing the 7.4 log2FC light-gated APX2 polarity reversal (+4.8 CARA Dark vs. -2.6 Light) and columella RBOHF induction (+2.2). d, Cross-platform auxin carrier log2FC (PIN1-4, PIN7, AUX1, LAX2-3) confirming concordant PIN3/PIN7 repression in Columella (pin37 = 0.52; PIN7 -1.63***) and CARA Col-0 Dark (pin37 = 0.59) paired with PIN2/AUX1 induction in LRC/epidermis. e, Virtual Root gravity asymmetry curve across 0g (0%), Moon (10%), Mars (21%), Earth (36%), and hyper-g (41%). f, Calibrated directional phenomics confirming increased root-angle dispersion in orbital microgravity (OSD-121: 51.2 deg vs. 45.3 deg, p < 1e-4; ABRS corroboration). g, CARA RootNav length vs. diameter change across 6 genotype x light regimes (shorter in 6/6, narrower in 4/6), refuting obligate 'short-fat' radial swelling."
  },
  {
    badge: "Main Fig. 5",
    isMain: true,
    src: "assets/fig14_pathway_venn_3way.png",
    title: "Figure 5. Three-Way Area-Proportional GO:BP Pathway Venns (ISS vs. Ground RPM vs. Rice)",
    caption: "Uniform threshold-free fgseaMultilevel enrichment (1,741 Arabidopsis GO:BP sets, size 15-500, BH padj < 0.05) across Orbital Spaceflight (OSD-193 4d/8d, OSD-120 Light/Dark), Ground RPM/Clinostat Arabidopsis (CRA028515, OSD-565 root, CRA032965), and Rice 3D Clinostat (DRA013338 0h/3h, 4,238 strict 1:1 orthologs). a, Induced pathways: 24/37 rice pathways (64.9%) are conserved across all three regimes (ribosome/rRNA biogenesis), while ISS uniquely induces 191 oxidative/immune pathways and ground clinostats uniquely induce 74 jasmonate/fatty-acid pathways. b, Repressed pathways: ISS uniquely represses 390 DNA-repair, chromatin, and mitotic cell-cycle pathways."
  },
  {
    badge: "Main Fig. 6",
    isMain: true,
    src: "assets/fig15_pathway_venn_2way_montage.png",
    title: "Figure 6. Two-Way Area-Proportional GO:BP Pathway Venn Montage",
    caption: "Pairwise fgseaMultilevel GO:BP overlaps (BH padj < 0.05) with Jaccard similarity (J): a, Induced pathways in Ground RPM/Clinostats vs. ISS flight (135 shared, 63.7% of ground, J = 0.329); b, Repressed pathways in Ground vs. ISS (129 shared, J = 0.203); c, 3D-clinostat bulk RNA-seq (CRA028515) vs. Ribo-seq (CRA028542: 47 shared, J = 0.490; 26 ion-homeostasis pathways buffered at mRNA; 23 lipid-modification pathways translation-exclusive); d, Intact bulk clinostat roots vs. protoplasted CRA032965 scRNA-seq (62 shared, 67.4% of scRNA, J = 0.144)."
  },
  {
    badge: "Main Fig. 7",
    isMain: true,
    src: "assets/fig16_gene_venn_3way.png",
    title: "Figure 7. Three-Way Ortholog-Linked Gene Venns (Rice & Arabidopsis)",
    caption: "Area-proportional DEG overlaps restricted to the shared 14,154-gene collapsed Ensembl Plants Compara 112 rice-Arabidopsis ortholog universe (BH padj < 0.05; scRNA |log2FC| >= 0.25). a, Induced orthologs: 189 genes conserved across all three regimes (48 strict 1:1 including SAP1, AtPMEI11, EDF3, ATERDJ3B, RPL7A), 441 shared by Arabidopsis flight and ground analogues, and 1,035 shared by ground Arabidopsis and rice. b, Repressed orthologs: 150 genes conserved across all three regimes (20 strict 1:1 including APX1, HRU1, GAMMA-TIP, PIP2;2, HSP70-3)."
  },
  {
    badge: "Main Fig. 8",
    isMain: true,
    src: "assets/fig17_gene_venn_2way_montage.png",
    title: "Figure 8. Two-Way Genome-Wide Gene Venn Montage (Arabidopsis Roots)",
    caption: "Full TAIR10 genome DEG overlaps (BH padj < 0.05): a, Ground RPM/Clinostats vs. ISS Induced DEGs (943 shared, 49.8% of ISS-induced, J = 0.151); b, Repressed DEGs (748 shared, 31.1% of ISS-repressed, J = 0.160); c, 3D-clinostat RNA-seq vs. Ribo-seq (705 shared, 80.1% of Ribo-seq DEGs; 3,934 RNA-only buffered = 84.8% of RNA DEGs); d, Intact bulk clinostats vs. protoplasted scRNA-seq (1,504 shared, J = 0.190)."
  },
  {
    badge: "Main Fig. 9",
    isMain: true,
    src: "assets/fig18_ggplantmap_gene_clusters.png",
    title: "Figure 9. Spatial Root-Tip Mapping of Gene-Venn Clusters (ggPlantmap)",
    caption: "Paired Arabidopsis root-tip longitudinal (ggPm.At.roottip.longitudinal) and maturation cross-section (ggPm.At.rootmatur.crosssection) vector maps colored by CRA032965 AddModuleScore Delta (3D Clinostat minus 1g Control; 27,653 cells; Wilcoxon BH FDR and one-sided Fisher exact DEG over-representation). a, 3-Way Conserved Up (n = 189) activates specifically in QC (+0.138, OR = 8.63), Atrichoblasts (+0.131, OR = 13.51), and LRC (+0.096, OR = 7.87), while Trichoblasts diverge. b-f, 3-Way Down, ISS-Only Up/Down (flat across ground clinostats), Ground-Only Up, and Ground+ISS Shared Down. g-h, Perturbation shift + Fisher OR matrix and unified 10-tissue ROI key."
  },
  {
    badge: "Main Fig. 10",
    isMain: true,
    src: "assets/fig19_ggplantmap_pathway_clusters.png",
    title: "Figure 10. Spatial Root-Tip & Whole-Seedling Mapping of Pathway-Venn Clusters",
    caption: "a-e, Paired ggPlantmap root-tip maps of CRA032965 AddModuleScore shifts for the five hallmark GO:BP pathway-Venn sectors: Ribosome & rRNA Biogenesis activates in QC/LRC/Atrichoblasts while turning negative in Trichoblasts; ISS-only Oxidative/Immune pathways are uniformly repressed under ground 3D clinorotation; Hypoxia Response is deeply repressed across the root tip. f, h, OSD-565 whole-seedling organ map (ggPm.At.seedling.saltdrought) revealing exact organ polarity reversal for Hypoxia Response (Leaf/Cotyledon mean log2FC = +0.16*** vs. Root -0.10***). g, Pathway x cell-type shift matrix."
  },
  {
    badge: "Main Fig. 11",
    isMain: true,
    src: "assets/fig20_cellchat_root_communication.png",
    title: "Figure 11. Comparative Root-Tip Cell-Cell Communication (CellChat_4_plants)",
    caption: "CellChat v2 (dr-richard-barker/CellChat_4_plants) across all 9 root cell types in CRA032965 (1g Control n = 13,696 vs. 3D Clinostat n = 13,957; 973 expressed TAIR10 L-R pairs across 17 plant signaling pathways). a, Global signaling surges +52.0% in interaction count (1,724 -> 2,621) and +21.8% in weight (0.252 -> 0.307). b, Differential 9x9 sender-receiver heatmap isolating an intense reciprocal LRC <-> Atrichoblast hotspot (5.17x-10.74x) alongside weakened Pericycle -> Endodermis coupling. c, Pathway information flow showing significant gains in AUXIN_Transport (4.28x, padj = 1.06e-7), BR_Signaling (23.8x), de novo ROS_eATP, and PEP_DAMP (2.79x), and repression of PIP_Immune (-42.6%) and RALF (-11.8%). d, Top 16 differential L-R pairs led by PIN2-AUX1, YUC9/YUC8-AUX1, JAR1-JAZ1, and CLE13-BAM1."
  },
  {
    badge: "Main Fig. 12",
    isMain: true,
    src: "assets/fig21_ppa_cellchat_spatial.png",
    title: "Figure 12. Plant Pathway Atlas Projection of CellChat & Spatial Niches (PPA-01..PPA-17)",
    caption: "Declarative plantpath projections integrating CellChat_4_plants, CRA032965 scRNA-seq, and OSD-565 organ contrasts. a, Native PPA-17 Root-Tip Intercellular Signaling colored by CellChat log2 flow ratio (YUC/PIN/AUX1 +2.18 to +3.07, PEP_DAMP +1.32, ROS_eATP +0.79 vs. PIP_Immune -0.85, IDA -1.06). b, PPA-12 Transportome epidermal dichotomy (Atrichoblast - Trichoblast: TIP -1.85, PIP -1.51, AHA -1.46, V-ATPase -0.97). c, PPA-16 Plasmodesmata in Atrichoblasts (RALF-FERONIA -0.91 vs. CLV3/CLV1 +0.61, PDCB glucanases +0.39). d, Panoramic 17-map x 7-context spatial-niche and organ matrix."
  },
  {
    badge: "Main Fig. 13",
    isMain: true,
    src: "assets/fig22_systems_synthesis_montage.png",
    title: "Figure 13. Systems-Level Synthesis Montage (Sankey, SPOKE KG & nf-metro Map)",
    caption: "a, Quantitative 5-stage Sankey diagram tracing flows from gravity regimes through conserved/buffered filters, ggPlantmap spatial niches, and CellChat/PPA signaling axes to BLSS space agronomy outcomes. b, Five-layer SPOKE-Plant-GeneLab Knowledge Graph (67 nodes, 87 ontology edges conforming to Plant_OSDR_Model_Context_Protocol_-MCP-) uniting Factor (PECO), Study (OSDR/GSA/DDBJ), Anatomy (PO), Arabidopsis Gene (TAIR10), and rice MGene (RAP-DB, including qSOR1). c, Six-line nf-metro transit pipeline map. Interactive web explorers are linked directly above."
  },
  {
    badge: "Main Fig. 14",
    isMain: true,
    src: "assets/fig14_tissue_go_kegg_rpm_vs_iss.png",
    title: "Figure 14. Tissue-Specific GO:BP & KEGG Pathway Enrichment (ISS vs. RPM / Clinostat)",
    caption: "Diverging lollipop (a, GO:BP) and bar-lollipop (b, official Arabidopsis KEGG ath pathways) plots comparing induced (vermilion) and repressed (blue) DEGs across ten tissue contrasts spanning ISS spaceflight (OSD-120 Dark/Light root tip, OSD-193 8d root, OSD-251 seedling) and ground clinostats (CRA028515 RNA, CRA028542 Ribo, OSD-565 root & leaf, rice DRA013338 0h & 3h). Captures root-specific Ribosome (ath03010) induction, the rice 0h->3h ER-processing (ath04141) vs. ribosome-biogenesis (ath03008) flip, ISS photosystem/light repression, and organ-divergent phenylpropanoid (ath00940) remodeling (Tables S30-S31)."
  },
  {
    badge: "Main Fig. 15",
    isMain: true,
    src: "assets/fig15_wgcna_pca_systems_overview.png",
    title: "Figure 15. Full-Matrix Signed WGCNA Co-Expression Modules & PCA Top-10 Driver Loci",
    caption: "a, Signed WGCNA (beta = 12, N = 145 study-harmonized intact Arabidopsis samples, 8,000 variable genes) module-trait correlations across 8 modules (M1-M8; 48-69% within-module variance). b, Eigenvector dimensionality showing 8 WGCNA Module Eigengenes capture 68.0% of total variance alongside 7 Broken-Stick-significant PCs (50% in 3 PCs, 80% in 29 PCs). c-d, Full (N = 145) and Root-only (N = 110) harmonized PCA ordinations. e, Top 10 rotation-loading loci aligned with Full PC1 (AtGAD1 vs. leaf plastids), Full PC2, Root PC2 (TMK1, ACA8, ABCG35), and gravity-axis Root PC6 (R2 = 42.6%: WAV3, AtATR1, PDV1, LHY; Tables S33-S36)."
  }
];

const SUPP_FIGURES = [
  {
    badge: "Figure S1",
    category: "cross-species",
    src: "assets/fig10_dra013338_pca.png",
    title: "Figure S1. Rice DRA013338 Root-Tip VST PCA Across All 25 Reprocessed Runs",
    caption: "Variance-stabilized (DESeq2 VST) principal component analysis of all 25 paired-end Illumina NovaSeq 6000 runs from Kuya et al. (2023) reprocessed natively with STAR 2.7.11b (87.8-94.3% uniquely mapped to Ensembl Plants release-59 IRGSP-1.0; 24,381 tested genes). Samples separate cleanly along PC1 by genotype (qsor1-NIL vs. Sasanishiki) and along PC2 by post-simulated-microgravity gravistimulation timepoint (1g, 0h, 0.5h, 1.5h, 3h), confirming complete replicate concordance and absence of batch outliers."
  },
  {
    badge: "Figure S2",
    category: "cross-species",
    src: "assets/fig11_cross_species_spearman.png",
    title: "Figure S2. Full 20-Contrast Cross-Species Spearman LFC Concordance Benchmark",
    caption: "Ranked Spearman log2FC correlation across all 20 standardized altered-gravity bulk RNA-seq and Ribo-seq contrasts (Arabidopsis NASA OSDR OSD-120, OSD-193, OSD-251, OSD-565; CRA028515/CRA028542; rice DRA013338 across 4,238 strict 1:1 orthologs) compared against global CRA032965 scRNA-seq DEGs. Demonstrates highest concordance for intact ISS roots (OSD-193 8d, rho = +0.347), clinorotated roots (OSD-565 and CRA028515, rho = +0.316), tissue specificity via matched OSD-565 leaf negative control (rho = -0.044), translational buffering in CRA028542 Ribo-seq (rho = +0.089), and the monotonic 0h -> 3h rice recovery flip."
  },
  {
    badge: "Figure S3",
    category: "deconvolution",
    src: "assets/fig2_compositional_and_pseudotime.png",
    title: "Figure S3. scRNA-seq Compositional Remodeling, Asymmetric DEGs & Slingshot Pseudotime",
    caption: "Summary of cell-type compositional shifts and lineage progression in CRA032965 (27,653 cells; Col_CK vs. Col_3D). Under 3D clinorotation, Lateral Root Cap expands from 19.72% to 32.78% and Columella from 3.03% to 7.57% while Trichoblast declines from 19.48% to 3.84%, accompanied by strongly asymmetric per-lineage DEG counts and shifted Slingshot differentiation pseudotime distributions along the QC -> Columella/LRC axis."
  },
  {
    badge: "Figure S4",
    category: "deconvolution",
    src: "assets/fig4_osd208_and_cara_osd120_deconvolution.png",
    title: "Figure S4. OSD-208 Anatomical Validation & 36-Sample CARA (OSD-120) NNLS Deconvolution",
    caption: "Non-negative least squares (NNLS) bulk deconvolution using the 9-lineage CRA032965 single-cell reference signature matrix. Left: Independent anatomical validation on microdissected OSD-208 root zones recovers distal tip identity (LRC + Columella + QC) exclusively in 0.5 mm Zone I (10.5%) versus 0.0% in 1.5 mm Zone II. Right: Deconvolution of all 36 CARA (OSD-120) spaceflight and ground root-tip samples reveals light-driven shifts in Pericycle (p = 9.5e-7) and Atrichoblast (p = 3.2e-3) proportions and flight-elevated Trichoblast signal (padj = 0.015)."
  },
  {
    badge: "Figure S5",
    category: "deconvolution",
    src: "assets/fig5_compositional_vs_intrinsic_and_fgsea_heatmap.png",
    title: "Figure S5. Counterfactual Compositional vs. Intrinsic Variance Partitioning & fgsea Heatmap",
    caption: "Left: Counterfactual pseudobulk decomposition holding either cell-type proportions or cell-intrinsic expression constant demonstrates that compositional remodeling accounts for 16.7%-25.0% of concordant bulk altered-gravity DEGs while cell-intrinsic transcriptional reprogramming drives 75.0%-83.3%. Right: Nine-lineage fgsea enrichment heatmap localizing CARA Light/Dark, hypoxia, ribosome, and cell-wall signatures across all CRA032965 root cell types."
  },
  {
    badge: "Figure S6",
    category: "deconvolution",
    src: "assets/fig6_physiospace_autodecoder.png",
    title: "Figure S6. Plant PhysioSpace 20-Axis Cross-Platform Stress Autodecoder",
    caption: "Projection of all 9 CRA032965 scRNA-seq cell types and 11 intact bulk altered-gravity contrasts onto the 20-axis Arabidopsis AT_Stress_Space reference (Plant PhysioSpace; Esfahani et al., 2021). Clearly separates negative Wounding, Osmotic, and Hypoxia scores in protoplasted scRNA-seq lineages from positive stress decoding in intact snap-frozen CARA spaceflight root tips, while identifying LRC (rho = 0.75) as the closest single-cell analogue to 2D-clinostat roots and Endodermis (rho = 0.62) to 4-day ISS roots."
  },
  {
    badge: "Figure S7",
    category: "scrnaseq",
    src: "assets/supplementary/umap_celltypes_by_condition.png",
    title: "Figure S7. High-Resolution Split UMAP of Annotated Root Cell Types (1g vs. 3D Clinostat)",
    caption: "Standalone Seurat v6 integrated UMAP of all 27,653 QC-filtered CRA032965 Arabidopsis root-tip cells split by condition (Col_CK 1g control, n = 13,696; Col_3D 3D clinostat, n = 13,957) and colored by the nine annotated root-tip cell identities, highlighting expansion of distal cap clusters (LRC, Columella) and depletion of Trichoblasts."
  },
  {
    badge: "Figure S8",
    category: "scrnaseq",
    src: "assets/supplementary/umap_clusters_by_condition.png",
    title: "Figure S8. Unsupervised Seurat SNN Cluster Embedding (Resolution 0.8) by Condition",
    caption: "Unsupervised Louvain shared-nearest-neighbor (SNN) clustering (integrated_snn_res.0.8; 30 principal components, Seurat v6 CCA/RPCA integration) of all 27,653 QC-filtered CRA032965 Arabidopsis root-tip cells split by condition (Col_CK 1g control, n = 13,696 vs. Col_3D 3D clinostat, n = 13,957) prior to biological lineage annotation. Every unsupervised cluster contains cells from both conditions, verifying clean cross-sample integration without batch-specific artifacts."
  },
  {
    badge: "Figure S9",
    category: "scrnaseq",
    src: "assets/supplementary/umap_canonical_markers.png",
    title: "Figure S9. Spatial FeaturePlots of Canonical Arabidopsis Root Lineage Marker Genes",
    caption: "Expression projections of canonical Arabidopsis root-tip identity markers across the integrated UMAP embedding (WOX5 for QC, PIN3/SMB for Columella/LRC, GL2/CPC for Atrichoblast/Trichoblast, CO2/SCR for Cortex/Endodermis, WOL/APL for Pericycle/Vascular), validating cell-type assignments against Denyer et al. (2019) and Shahan et al. (2022)."
  },
  {
    badge: "Figure S10",
    category: "scrnaseq",
    src: "assets/supplementary/dotplot_canonical_markers.png",
    title: "Figure S10. Canonical Root Lineage Marker Specificity Dotplot",
    caption: "Seurat DotPlot displaying percentage of expressing cells (circle diameter) and Z-scaled average log-normalized expression (color scale) for canonical Arabidopsis thaliana root-tip lineage markers (WOX5 for QC, PIN3/PIN7 for Columella, SMB/BEARSKIN for LRC, GL2/WER for Atrichoblast, CPC/RHD6 for Trichoblast, CO2 for Cortex, SCR/MYB36 for Endodermis, WOL/APL for Pericycle and Vascular stele) across all 27,653 cells of CRA032965, validating lineage identity against Denyer et al. (2019) and Shahan et al. (2022)."
  },
  {
    badge: "Figure S11",
    category: "scrnaseq",
    src: "assets/supplementary/dotplot_yuc_hsp17_by_condition.png",
    title: "Figure S11. Condition-Stratified Expression of YUCCA Auxin & HSP17 Chaperone Genes",
    caption: "Per-cell-type condition-stratified dotplot comparing 1g control versus 3D clinostat expression of key YUCCA auxin biosynthesis genes (YUC3, YUC5, YUC8, YUC9) and class-I/II HSP17 small heat-shock proteins across all nine root lineages, illustrating cell-type-specific HSP17 downregulation in Col_3D protoplasts."
  },
  {
    badge: "Figure S12",
    category: "scrnaseq",
    src: "assets/supplementary/celltype_proportions_3D_vs_CK.png",
    title: "Figure S12. Quantitative Root Cell-Type Proportion Shifts Under 3D Clinorotation",
    caption: "Stacked and paired proportion comparison of all nine annotated root cell types between Col_CK (1g control, n = 13,696) and Col_3D (3D clinostat, n = 13,957), quantifying the LRC (+13.06 percentage points), Columella (+4.54 pp), and Atrichoblast (+8.52 pp) expansions versus Trichoblast (-15.64 pp) contraction."
  },
  {
    badge: "Figure S13",
    category: "scrnaseq",
    src: "assets/supplementary/go_enrichment_bp_dotplot.png",
    title: "Figure S13. Global CRA032965 GO Biological Process Enrichment (3D Clinostat vs. 1g)",
    caption: "Over-representation analysis (clusterProfiler::enrichGO, org.At.tair.db GO Biological Process, Benjamini-Hochberg padj < 0.05) of global CRA032965 differential expression (Col_3D vs. Col_CK; n = 27,653 cells; Wilcoxon test, |avg_log2FC| >= 0.25, padj < 0.05). Dot size encodes gene count, x-axis shows GeneRatio, and color encodes BH-adjusted p-value, highlighting conserved ribosome/rRNA biogenesis alongside protoplast-sensitive hypoxia, heat acclimation, and cell-wall organization terms."
  },
  {
    badge: "Figure S14",
    category: "scrnaseq",
    src: "assets/supplementary/go_enrichment_bp_LRC_dotplot.png",
    title: "Figure S14. Lateral Root Cap (LRC)-Specific GO Biological Process Enrichment",
    caption: "Lineage-specific GO:BP over-representation analysis (clusterProfiler, org.At.tair.db, BH padj < 0.05) restricted to Lateral Root Cap (LRC) DEGs between 3D clinostat (n = 4,575 cells) and 1g control (n = 2,701 cells; total n = 7,276 LRC cells in CRA032965). Demonstrates concentrated LRC enrichment of cytoplasmic translation, ribosome assembly, oxidative stress buffering, and secretory cell-wall remodeling consistent with the expanding LRC signaling hub identified by ggPlantmap and CellChat_4_plants."
  },
  {
    badge: "Figure S15",
    category: "scrnaseq",
    src: "assets/supplementary/pseudotime_LRC_Columella_by_condition.png",
    title: "Figure S15. Slingshot Pseudotime Trajectory Density Along the QC-Columella-LRC Lineage",
    caption: "Condition-stratified Slingshot differentiation pseudotime density distributions anchored at the Quiescent Center (QC) and extending distally through Columella statocytes and Lateral Root Cap (LRC) cells in CRA032965 (Col_CK 1g control vs. Col_3D 3D clinostat). Illustrates accelerated distal cap maturation and accumulation of late-pseudotime LRC states under 3D clinorotation, corroborating the 19.72% -> 32.78% LRC expansion and counterfactual compositional partitioning."
  },
  {
    badge: "Figure S16",
    category: "biophysics",
    src: "assets/supplementary/fig1a_gravity_series.png",
    title: "Figure S16. Virtual Root Auxin Distribution Across Fractional Gravity Regimes (0g to 1g)",
    caption: "Cell-based Virtual Root biophysical auxin-transport simulations (CARA_GeneLab_AWG, CC0-1.0; Grieneisen et al. / Barker et al. open model) mapping steady-state indole-3-acetic acid (IAA) concentration fields across the Arabidopsis root apex from orbital microgravity (0g) through lunar (0.16g), Martian (0.38g), and terrestrial (1.0g) gravity vectors. Demonstrates progressive collapse of lateral epidermal auxin asymmetry as gravitational acceleration decreases below 0.3g."
  },
  {
    badge: "Figure S17",
    category: "biophysics",
    src: "assets/supplementary/fig1b_asymmetry_curve.png",
    title: "Figure S17. Gravity-Response Lateral Auxin Asymmetry Dose-Response Curve",
    caption: "Quantitative Virtual Root dose-response curve (CARA_GeneLab_AWG, CC0-1.0) plotting the lateral epidermal auxin asymmetry index across continuous gravitational acceleration (0g to 1.0g). Defines the nonlinear physical sensitivity threshold below which directional gravitropic auxin bias vanishes, contextualizing why orbital flight (0g) and 3D clinorotation (<1e-3 g) produce randomized root growth angles (OSD-121: 51.2 deg vs. 45.3 deg, p < 1e-4)."
  },
  {
    badge: "Figure S18",
    category: "biophysics",
    src: "assets/supplementary/fig2_auxin_carriers.png",
    title: "Figure S18. CARA (OSD-120) Auxin Carrier Transcriptional Parameterization (PIN/AUX1/LAX)",
    caption: "Transcriptional fold-change profile of polar auxin efflux carriers (PIN1, PIN2, PIN3, PIN4, PIN7), influx symporters (AUX1, LAX1-LAX3), and ABCB transporters in intact snap-frozen CARA (OSD-120) ISS spaceflight root tips (Col-0 Dark and Light regimes). Empirically anchors the Virtual Root pin37 = 0.59 (Col-0 Dark) efflux scaling parameter, independently corroborated by CRA032965 single-cell Columella PIN3/PIN7 repression (pin37 = 0.52; PIN7 log2FC = -1.63)."
  },
  {
    badge: "Figure S19",
    category: "biophysics",
    src: "assets/fig3_model_ground_vs_flight.png",
    title: "Figure S19. Virtual Root 1g Ground vs. Orbital Microgravity Auxin Confinement",
    caption: "Side-by-side Virtual Root steady-state auxin simulations comparing terrestrial 1g reference (pin37 = 1.0) against orbital microgravity parameterized with empirical CARA Col-0 Dark PIN3/PIN7 repression (pin37 = 0.59; CARA_GeneLab_AWG, CC0-1.0). Shows loss of lateral auxin redistribution bias alongside heightened auxin confinement within the QC and columella stem-cell niche, linking transcriptional carrier downregulation directly to observed physical phenotypes."
  },
  {
    badge: "Figure S20",
    category: "biophysics",
    src: "assets/supplementary/fig3c_confinement_curve.png",
    title: "Figure S20. Auxin Confinement Sensitivity Curve & Hypoxic-Root Growth Coupling",
    caption: "Biophysical sensitivity curve quantifying QC auxin retention as a function of PIN3/PIN7 efflux scaling (pin37 from 0.2 to 1.0), demonstrating that the empirically observed repression in both CARA bulk flight (0.59) and CRA032965 Columella (0.52) sits on the steep shoulder of auxin confinement. Companion plots: Virtual Root hypoxic-root response (fig4_hypoxic_root.png) and growth-coupling model (fig5_growth_coupling.png) are archived in docs/assets/."
  },
  {
    badge: "Figure S21",
    category: "scrna",
    src: "assets/figS21_scrna_celltype_go_kegg_lollipop.png",
    title: "Figure S21. Single-Cell 9-Cell-Type Root-Tip GO:BP & KEGG Lollipop Atlas (CRA032965)",
    caption: "Diverging GO:BP (a) and official KEGG ath pathway (b) enrichment across all 9 CRA032965 root cell types (3D Clinostat vs. 1g; Table S32). Highlights the exact 180-degree Atrichoblast vs. Trichoblast mirror split (Ribosome/Spliceosome vs. Oxidative phosphorylation ath00190), Columella vacuolar acidification (ath04142), Cortex circadian/flavonoid induction (ath04712/ath00941), Endodermis sulfur metabolism (ath00920), and Vascular phosphatidylinositol signaling (ath04070/ath00562)."
  },
  {
    badge: "Figure S22",
    category: "cross-species",
    src: "assets/figS22_wgcna_pca_diagnostics_top10.png",
    title: "Figure S22. WGCNA Soft-Threshold Diagnostics, 9-Cell-Type Projection, & Root PCA Top-10 Loci",
    caption: "a-b, Signed WGCNA soft-threshold scale-free R2 and mean connectivity (beta = 12). c, Spatial projection of WGCNA modules M1-M8 onto all 9 CRA032965 root cell types (M7 cell-cycle/kinesin QC surge +1.79; M5 hypoxia outer-layer LRC/Atrichoblast inversion vs. neutral QC; M8 KAI2/flavonoid cortex induction). d, Per-PC covariate R2 attribution comparing unadjusted vs. study-harmonized N = 145 matrices. e, Expanded Root-only (N = 110) PCA Top-10 driver loci across PC1-PC4 and gravity-axis PC6 (Tables S33-S36)."
  }
];

const PATHWAY_MAPS = [
  {
    badge: "PPA-17 (SVG)",
    category: "cellchat",
    src: "assets/pathway_atlas/PPA-17_CellChat_3D_vs_1g.svg",
    title: "PPA-17: Root-Tip Intercellular Signaling (CellChat_4_plants 3D vs. 1g)",
    caption: "Native declarative Plant Pathway Atlas map (studies/pathway_atlas/maps/PPA-17_root_cellchat_signaling.yaml) projected with per-gene CellChat_4_plants differential signaling flow (log2[(sum_prob_3D + 1e-4) / (sum_prob_1g + 1e-4)] across 973 expressed TAIR10 L-R pairs in CRA032965). Highlights intense activation of polar auxin (AUXIN_EFFLUX_PIN +3.07, AUXIN_INFLUX_PERCEPTION +2.54, AUXIN_SYNTHESIS_YUC +2.18), PEP_DAMP_PEPTIDES (+1.32), de novo ROS_EATP_RELAY (+0.79), and BR_SIGNALING_AXIS (+0.60) alongside suppression of PIP_IMMUNE_TONE (-0.85) and IDA_LRC_SLOUGHING (-1.06)."
  },
  {
    badge: "PPA-12 (SVG)",
    category: "epidermal",
    src: "assets/pathway_atlas/PPA-12_Transportome_Atr_vs_Tri.svg",
    title: "PPA-12: Plant Transportome (Atrichoblast - Trichoblast Dichotomy)",
    caption: "Official Plant Pathway Atlas Transportome map (PPA-12; capturing 5 of 20 curated loci in the 3-way conserved 111 gene core) colored by the CRA032965 epidermal contrast (Atrichoblast minus Trichoblast Delta log2FC). Pinpoints tonoplast TIP1;1/TIP2;1 aquaporins (-1.85), plasma-membrane PIP1;1/PIP2;1 aquaporins (-1.51), PM H+-ATPase AHA1/2 (-1.46), and vacuolar V-ATPase (-0.97) proton pumps as the exact turgor machinery selectively preserved in tip-growing root-hair trichoblasts versus downregulated in non-hair atrichoblasts."
  },
  {
    badge: "PPA-16 (SVG)",
    category: "cellchat",
    src: "assets/pathway_atlas/PPA-16_Plasmodesmata_Atrichoblast.svg",
    title: "PPA-16: Plasmodesmata Gating & Apoplastic Peptides (Atrichoblast 3D vs. 1g)",
    caption: "Official Plant Pathway Atlas Plasmodesmata & Intercellular Signaling map (PPA-16) projected with CRA032965 Atrichoblast 3D-clinostat vs. 1g log2FC (n = 3,496 Atrichoblast cells). Links apoplastic peptide remodeling (repressed RALF-FERONIA cell-wall integrity sensor -0.91; induced CLV3/CLV1 stem-niche feedback +0.61) directly to symplastic plasmodesmata pore-dilation beta-1,3-glucanases (PDCB1/2 +0.39), demonstrating coordinated apoplastic and symplastic adaptation."
  },
  {
    badge: "PPA-09 (SVG)",
    category: "cellchat",
    src: "assets/pathway_atlas/PPA-09_Phytohormones_CellChat.svg",
    title: "PPA-09: Phytohormone Networks (CellChat_4_plants Signaling Flow)",
    caption: "Official Plant Pathway Atlas Phytohormone Networks & Crosstalk map (PPA-09; 12 curated hormone biosynthesis/perception nodes across 25 TAIR10 loci) projected with CellChat_4_plants differential signaling flow (3D clinostat vs. 1g control in CRA032965). Visualizes coordinated amplification of the Auxin (4.28x, BH padj = 1.06e-7), Brassinosteroid (23.8x, padj = 1.21e-5), and Jasmonate oxylipin relay along the reciprocal LRC <-> Atrichoblast signaling axis."
  },
  {
    badge: "PPA-14 (SVG)",
    category: "epidermal",
    src: "assets/pathway_atlas/PPA-14_RadialTransport_Atr_vs_Tri.svg",
    title: "PPA-14: Root Radial Transport (Atrichoblast - Trichoblast Dichotomy)",
    caption: "Official Plant Pathway Atlas Root Radial Transport & Casparian Strip Barrier map (PPA-14; 14 nodes, 24 curated TAIR10 loci overlapping 10 Atrichoblast and 11 Trichoblast DEGs) colored by Atrichoblast minus Trichoblast Delta log2FC in CRA032965. Contrasts outer epidermal solute/water transport divergence against inner endodermal Casparian barrier homeostasis and weakened Pericycle -> Endodermis CellChat coupling."
  },
  {
    badge: "PPA-06 (SVG)",
    category: "epidermal",
    src: "assets/pathway_atlas/PPA-06_Lipid_Atrichoblast.svg",
    title: "PPA-06: Lipid Metabolism & Oxylipin Flux (Atrichoblast 3D vs. 1g)",
    caption: "Official Plant Pathway Atlas Lipid Metabolism map (PPA-06; 12 nodes, 25 loci overlapping 9 Ground-RPM-only 010 genes) projected with CRA032965 Atrichoblast 3D-clinostat vs. 1g log2FC. Atrichoblasts exhibit a strong positive lipid/oxylipin shift (+0.39 map mean vs. -0.34 in Trichoblasts), mechanistically linking ground clinorotation to fatty-acid remodeling, jasmonate precursor flux, and Ribo-seq translation-exclusive lipid pathways."
  },
  {
    badge: "PPA-11 (SVG)",
    category: "epidermal",
    src: "assets/pathway_atlas/PPA-11_ProteinQC_Atr_vs_Tri.svg",
    title: "PPA-11: Protein Quality Control & ER Proteostasis (Atrichoblast - Trichoblast)",
    caption: "Official Plant Pathway Atlas Protein Quality Control map (PPA-11; 12 nodes covering ER folding chaperones, unfolded protein response, ERAD, and ubiquitin-proteasome turnover; 6 Atrichoblast / 11 Trichoblast DEGs) colored by Atrichoblast minus Trichoblast Delta log2FC. Complements the conserved 127-gene chaperone priming (HSP70-9) and >80% CRA028542 Ribo-seq translational buffering findings."
  },
  {
    badge: "PPA-09 (CARA)",
    category: "cara",
    src: "assets/pathway_atlas/PPA-09_CARA_Col0_Dark.svg",
    title: "PPA-09: Phytohormone Networks (CARA Col-0 Dark Orbital Flight vs. Ground)",
    caption: "Official Plant Pathway Atlas Phytohormone Networks & Crosstalk map (PPA-09; 12/12 addressable nodes covered) projected with intact ISS orbital spaceflight RNA-seq from CARA (NASA OSDR OSD-120, Col-0 Dark Flight vs. Ground Control, mean node log2FC, Okabe-Ito diverging scale). Captures orbital auxin efflux repression (PIN3/PIN7 pin37 = 0.59) alongside ABA, jasmonate, gibberellin, and ethylene crosstalk in snap-frozen root tips."
  },
  {
    badge: "PPA-14 (CARA)",
    category: "cara",
    src: "assets/pathway_atlas/PPA-14_CARA_Col0_Dark.svg",
    title: "PPA-14: Root Radial Transport (CARA Col-0 Dark Orbital Flight vs. Ground)",
    caption: "Official Plant Pathway Atlas Root Radial Transport & Casparian Strip map (PPA-14; 14/14 addressable nodes covered) projected with intact ISS orbital CARA (OSD-120) Col-0 Dark Flight vs. Ground Control mean log2FC. Traces radial water, nutrient, and hormone transport from outer epidermis through cortex and endodermal Casparian strip to vascular xylem under true orbital microgravity."
  },
  {
    badge: "PPA-10 (CARA)",
    category: "cara",
    src: "assets/pathway_atlas/PPA-10_CARA_Col0_Dark.svg",
    title: "PPA-10: Biotic & Abiotic Stress Signaling (CARA Col-0 Dark Orbital Flight)",
    caption: "Official Plant Pathway Atlas Biotic & Abiotic Stress Signaling map (PPA-10; 12/12 addressable nodes covered) projected with intact ISS orbital CARA (OSD-120) Col-0 Dark Flight vs. Ground Control mean log2FC. Highlights heat-shock factor (HSF), CBF/DREB, MAPK cascade, and PTI immune signaling modules that diverge sharply between intact orbital flight roots and protoplasted ground clinostat cells."
  },
  {
    badge: "PPA-05 (CARA)",
    category: "cara",
    src: "assets/pathway_atlas/PPA-05_CARA_Col0_Dark.svg",
    title: "PPA-05: ROS & Redox Homeostasis (CARA Col-0 Dark Orbital Flight)",
    caption: "Official Plant Pathway Atlas ROS & Redox Homeostasis map (PPA-05; 13/13 addressable nodes covered) projected with intact ISS orbital CARA (OSD-120) Col-0 Dark Flight vs. Ground Control mean log2FC. Maps NADPH oxidase (RBOH), superoxide dismutase (SOD), Foyer-Halliwell-Asada ascorbate-glutathione cycle (including APX2 +4.8 log2FC in Dark vs. -2.6 in Light), catalases, and thioredoxins, corroborating the 2.9-fold Redox_decoder orbital redox load."
  }
];

const dialog = document.getElementById("fig-dialog");
const dialogImg = document.getElementById("fig-dialog-img");
const dialogTitle = document.getElementById("fig-dialog-title");
const dialogCaption = document.getElementById("fig-dialog-caption");
const dialogBadge = document.getElementById("fig-dialog-badge");
const dialogOpenBtn = document.getElementById("fig-open-btn");
const prevBtn = document.getElementById("fig-prev-btn");
const nextBtn = document.getElementById("fig-next-btn");

let activeGallery = [];
let activeIndex = 0;

function openLightbox(gallery, idx) {
  activeGallery = gallery;
  activeIndex = ((idx % gallery.length) + gallery.length) % gallery.length;
  const fig = activeGallery[activeIndex];
  if (dialogBadge) {
    dialogBadge.textContent = fig.badge || "Figure";
    dialogBadge.className = fig.isMain ? "fig-badge main" : "fig-badge";
  }
  dialogTitle.textContent = fig.title;
  dialogImg.src = fig.src;
  dialogImg.alt = fig.title;
  dialogCaption.textContent = fig.caption;
  if (dialogOpenBtn) dialogOpenBtn.href = fig.src;
  if (prevBtn) prevBtn.disabled = gallery.length <= 1;
  if (nextBtn) nextBtn.disabled = gallery.length <= 1;
  if (!dialog.open) dialog.showModal();
}

if (prevBtn) prevBtn.addEventListener("click", () => openLightbox(activeGallery, activeIndex - 1));
if (nextBtn) nextBtn.addEventListener("click", () => openLightbox(activeGallery, activeIndex + 1));

document.addEventListener("keydown", (e) => {
  if (!dialog || !dialog.open || activeGallery.length <= 1) return;
  if (e.key === "ArrowLeft") { e.preventDefault(); openLightbox(activeGallery, activeIndex - 1); }
  if (e.key === "ArrowRight") { e.preventDefault(); openLightbox(activeGallery, activeIndex + 1); }
});

// Fallback light-dismiss for browsers without <dialog closedby="any">
if (dialog && !("closedBy" in HTMLDialogElement.prototype)) {
  dialog.addEventListener("click", (event) => {
    if (event.target !== dialog) return;
    const rect = dialog.getBoundingClientRect();
    const isContent = (
      rect.top <= event.clientY &&
      event.clientY <= rect.top + rect.height &&
      rect.left <= event.clientX &&
      event.clientX <= rect.left + rect.width
    );
    if (!isContent) dialog.close();
  });
}

function renderGallery(items, containerId) {
  const grid = document.getElementById(containerId);
  if (!grid) return;
  grid.innerHTML = "";
  if (items.length === 0) {
    const empty = document.createElement("p");
    empty.style.color = "var(--muted)";
    empty.textContent = "No figures match the current filter.";
    grid.appendChild(empty);
    return;
  }
  items.forEach((fig, idx) => {
    const card = document.createElement("article");
    card.className = "fig-card";

    const btn = document.createElement("button");
    btn.type = "button";
    btn.setAttribute("aria-label", `Inspect ${fig.title}`);
    btn.addEventListener("click", () => openLightbox(items, idx));

    const img = document.createElement("img");
    img.src = fig.src;
    img.alt = fig.title;
    img.loading = "lazy";
    img.decoding = "async";
    btn.appendChild(img);

    const meta = document.createElement("div");
    meta.className = "fig-meta";

    const badgeRow = document.createElement("div");
    badgeRow.className = "fig-badge-row";
    const badge = document.createElement("span");
    badge.className = fig.isMain ? "fig-badge main" : "fig-badge";
    badge.textContent = fig.badge || "Figure";
    badgeRow.appendChild(badge);

    const h3 = document.createElement("h3");
    h3.textContent = fig.title;
    const p = document.createElement("p");
    p.className = "fig-legend-preview";
    p.textContent = fig.caption;

    const actions = document.createElement("div");
    actions.className = "fig-card-actions";
    const legendBtn = document.createElement("button");
    legendBtn.type = "button";
    legendBtn.textContent = "Full Figure & Legend";
    legendBtn.addEventListener("click", () => openLightbox(items, idx));
    const dlLink = document.createElement("a");
    dlLink.href = fig.src;
    dlLink.target = "_blank";
    dlLink.rel = "noopener";
    dlLink.textContent = fig.src.endsWith(".svg") ? "Open SVG" : "Full-Res PNG";
    actions.append(legendBtn, dlLink);

    meta.append(badgeRow, h3, p, actions);
    card.append(btn, meta);
    grid.appendChild(card);
  });
}

let currentSuppCat = "all";
let currentSuppQuery = "";

function updateSuppGallery() {
  const q = currentSuppQuery.trim().toLowerCase();
  const filtered = SUPP_FIGURES.filter((f) => {
    const catOk = currentSuppCat === "all" || f.category === currentSuppCat;
    const qOk = !q || f.title.toLowerCase().includes(q) || f.caption.toLowerCase().includes(q) || f.badge.toLowerCase().includes(q);
    return catOk && qOk;
  });
  renderGallery(filtered, "supp-figure-grid");
}

function renderFigures() {
  renderGallery(MAIN_FIGURES, "figure-grid");
  updateSuppGallery();
  renderGallery(PATHWAY_MAPS, "pathway-grid");

  // Wire Graphical Abstract spotlight click
  const gaImg = document.getElementById("ga-spotlight-img");
  if (gaImg) {
    gaImg.addEventListener("click", () => {
      openLightbox([{
        badge: "Graphical Abstract",
        isMain: true,
        src: "assets/graphical_abstract_npj.png",
        title: "Graphical Abstract. Tissue-Specific Multi-Scale Model of Plant Root Adaptation",
        caption: document.querySelector(".ga-legend")?.textContent?.trim() || ""
      }], 0);
    });
  }

  // Wire supplementary filter pills
  const pillGroup = document.getElementById("supp-filter-pills");
  if (pillGroup) {
    pillGroup.querySelectorAll(".filter-pill").forEach((pill) => {
      pill.addEventListener("click", () => {
        pillGroup.querySelectorAll(".filter-pill").forEach((b) => b.setAttribute("aria-pressed", "false"));
        pill.setAttribute("aria-pressed", "true");
        currentSuppCat = pill.dataset.cat || "all";
        updateSuppGallery();
      });
    });
  }

  // Wire supplementary live search
  const searchInput = document.getElementById("supp-search");
  if (searchInput) {
    searchInput.addEventListener("input", (e) => {
      currentSuppQuery = e.target.value || "";
      updateSuppGallery();
    });
  }
}

function fmtNum(val, digits = 1) {
  if (val === null || val === undefined || Number.isNaN(val)) return "—";
  return Number(val).toFixed(digits);
}

function renderPhysioTable(rows) {
  const platform = document.getElementById("ps-platform-filter").value;
  const sortKey = document.getElementById("ps-sort").value;
  const filtered = rows
    .filter((r) => platform === "all" || r.platform === platform)
    .slice()
    .sort((a, b) => {
      if (sortKey === "context") return a.context.localeCompare(b.context);
      return Number(b[sortKey]) - Number(a[sortKey]);
    });

  const tbody = document.querySelector("#ps-table tbody");
  tbody.innerHTML = "";
  for (const r of filtered) {
    const tr = document.createElement("tr");
    const cells = [
      { tag: "th", label: "Context", text: r.context },
      { tag: "td", label: "Platform", text: r.platform === "scRNA-seq (CRA032965)" ? "scRNA-seq" : "Intact Bulk" },
      { tag: "td", label: "Top Positive Axis", text: `${r.top_pos_stress} (${fmtNum(r.top_pos_score)})` },
      { tag: "td", label: "Top Negative Axis", text: `${r.top_neg_stress} (${fmtNum(r.top_neg_score)})` },
      { tag: "td", label: "Hypoxia", text: fmtNum(r.hypoxia_score) },
      { tag: "td", label: "Heat", text: fmtNum(r.heat_score) },
      { tag: "td", label: "Osmotic", text: fmtNum(r.osmotic_score) },
      { tag: "td", label: "Wounding", text: fmtNum(r.wounding_score) }
    ];
    for (const c of cells) {
      const el = document.createElement(c.tag);
      el.textContent = c.text;
      if (c.tag === "td") el.setAttribute("data-label", c.label);
      tr.appendChild(el);
    }
    tbody.appendChild(tr);
  }
}

function renderConcordanceTable(concRows, partRows) {
  const tbody = document.querySelector("#conc-table tbody");
  tbody.innerHTML = "";
  const findPart = (studyKey) => {
    if (studyKey.includes("CRA028515")) return partRows.find((p) => p.study.includes("CRA028515"));
    if (studyKey.includes("OSD-565") && studyKey.includes("ROOT")) return partRows.find((p) => p.study.includes("OSD-565"));
    if (studyKey.includes("OSD-193")) return partRows.find((p) => p.study.includes("OSD-193"));
    if (studyKey.includes("OSD-120") && studyKey.includes("Light")) return partRows.find((p) => p.study.includes("Light"));
    if (studyKey.includes("OSD-120") && studyKey.includes("Dark")) return partRows.find((p) => p.study.includes("Dark"));
    return null;
  };

  for (const r of concRows) {
    const p = findPart(r.bulk_study);
    const tr = document.createElement("tr");
    const cells = [
      { tag: "th", label: "Bulk Study", text: r.bulk_study },
      { tag: "td", label: "Shared Genes", text: String(r.n_shared_genes) },
      { tag: "td", label: "Global rho", text: fmtNum(r.spearman_rho, 3) },
      { tag: "td", label: "Same-Dir (%)", text: `${fmtNum(r.same_dir_frac * 100, 1)}%` },
      { tag: "td", label: "Comp. rho", text: p ? fmtNum(p.rho_comp, 3) : "—" },
      { tag: "td", label: "Intrinsic rho", text: p ? fmtNum(p.rho_intr, 3) : "—" },
      { tag: "td", label: "Comp.-Driven (%)", text: p ? `${fmtNum(p.pct_comp_driven, 1)}%` : "—" }
    ];
    for (const c of cells) {
      const el = document.createElement(c.tag);
      el.textContent = c.text;
      if (c.tag === "td") el.setAttribute("data-label", c.label);
      tr.appendChild(el);
    }
    tbody.appendChild(tr);
  }
}

function renderScorecardTable(rows) {
  const tbody = document.querySelector("#scorecard-table tbody");
  if (!tbody || !Array.isArray(rows)) return;
  tbody.innerHTML = "";
  for (const r of rows) {
    const tr = document.createElement("tr");
    const cells = [
      { tag: "th", label: "Model Prediction", text: r.prediction },
      { tag: "td", label: "Empirical Evidence", text: r.evidence },
      { tag: "td", label: "Verdict", text: r.verdict }
    ];
    for (const c of cells) {
      const el = document.createElement(c.tag);
      el.textContent = c.text;
      if (c.tag === "td") el.setAttribute("data-label", c.label);
      tr.appendChild(el);
    }
    tbody.appendChild(tr);
  }
}

function renderRedoxTable(rows) {
  const tbody = document.querySelector("#redox-table tbody");
  if (!tbody || !Array.isArray(rows)) return;
  tbody.innerHTML = "";
  const sorted = rows.slice().sort((a, b) => {
    if (a.platform !== b.platform) return a.platform === "Intact Bulk" ? -1 : 1;
    return Number(b.rho) - Number(a.rho);
  });
  for (const r of sorted) {
    const tr = document.createElement("tr");
    const cells = [
      { tag: "th", label: "Study / Lineage", text: r.context },
      { tag: "td", label: "Regime", text: r.regime },
      { tag: "td", label: "Genes", text: String(r.n_genes) },
      { tag: "td", label: "Top-500 (Sig.)", text: `${r.n_top500} (${r.n_top500_sig})` },
      { tag: "td", label: "Spearman rho", text: fmtNum(r.rho, 3) },
      { tag: "td", label: "|LFC| Enrich.", text: `${fmtNum(r.fold_enrich, 2)}x` },
      { tag: "td", label: "Mean Top-500 log2FC", text: (r.mean_signed_top500 >= 0 ? "+" : "") + fmtNum(r.mean_signed_top500, 3) }
    ];
    for (const c of cells) {
      const el = document.createElement(c.tag);
      el.textContent = c.text;
      if (c.tag === "td") el.setAttribute("data-label", c.label);
      tr.appendChild(el);
    }
    tbody.appendChild(tr);
  }
}

function renderMetaGenesTable(rows) {
  const tbody = document.querySelector("#metagenes-table tbody");
  if (!tbody || !Array.isArray(rows)) return;
  tbody.innerHTML = "";
  const fmtSci = (v) => (v === null || v === undefined || Number.isNaN(v)) ? "—" : (v < 0.001 ? Number(v).toExponential(2) : Number(v).toFixed(3));
  for (const r of rows) {
    const tr = document.createElement("tr");
    const cells = [
      { tag: "th", label: "TAIR ID", text: r.gene_id },
      { tag: "td", label: "Symbol", text: r.symbol },
      { tag: "td", label: "k", text: String(r.k) },
      { tag: "td", label: "Mean log2FC", text: (r.mean_log2FC >= 0 ? "+" : "") + fmtNum(r.mean_log2FC, 2) },
      { tag: "td", label: "Stouffer Z", text: (r.stouffer_z >= 0 ? "+" : "") + fmtNum(r.stouffer_z, 2) },
      { tag: "td", label: "BH padj", text: fmtSci(r.stouffer_padj) },
      { tag: "td", label: "Ribo log2FC", text: r.ribo_log2FC === null ? "—" : (r.ribo_log2FC >= 0 ? "+" : "") + fmtNum(r.ribo_log2FC, 2) },
      { tag: "td", label: "Ribo padj", text: fmtSci(r.ribo_padj) }
    ];
    for (const c of cells) {
      const el = document.createElement(c.tag);
      el.textContent = c.text;
      if (c.tag === "td") el.setAttribute("data-label", c.label);
      tr.appendChild(el);
    }
    tbody.appendChild(tr);
  }
}

async function init() {
  renderFigures();
  const res = await fetch("data/summary_metrics.json");
  const data = await res.json();
  renderPhysioTable(data.physiospace_summary);
  renderConcordanceTable(data.osdr_concordance, data.variance_partition);
  if (data.auxin_and_phenomics && data.auxin_and_phenomics.scorecard) {
    renderScorecardTable(data.auxin_and_phenomics.scorecard);
  }
  if (data.redox_decoder && data.redox_decoder.summary) {
    renderRedoxTable(data.redox_decoder.summary);
  }
  if (data.cross_species_meta && data.cross_species_meta.meta_analysis) {
    renderMetaGenesTable(data.cross_species_meta.meta_analysis.top_meta_genes);
  }

  document.getElementById("ps-platform-filter").addEventListener("change", () => renderPhysioTable(data.physiospace_summary));
  document.getElementById("ps-sort").addEventListener("change", () => renderPhysioTable(data.physiospace_summary));
}

init().catch((err) => {
  console.error("Failed to load summary_metrics.json", err);
});
