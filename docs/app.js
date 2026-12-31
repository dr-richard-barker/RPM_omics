const FIGURES = [
  {
    src: "assets/fig1_atlas_and_markers.png",
    title: "Figure 1. Integrated Arabidopsis Root-Tip Atlas (27,653 Cells)",
    caption: "UMAP embedding split by Col_CK (1g) and Col_3D (3D clinostat) across nine annotated root lineages with canonical marker dotplot specificity."
  },
  {
    src: "assets/fig2_compositional_and_pseudotime.png",
    title: "Figure 2. Compositional Remodeling, DEGs & Slingshot Pseudotime",
    caption: "LRC expands from 19.72% to 32.78% and Columella from 3.03% to 7.57% under simulated microgravity, accompanied by asymmetric DEGs and shifted pseudotime distributions."
  },
  {
    src: "assets/fig3_hsp17_yuc_protoplasting_audit.png",
    title: "Figure 3. Cross-Platform Polarity Audit: HSP17, Hypoxia & Auxin",
    caption: "HSP17 chaperones and core hypoxia genes reverse polarity between protoplasted CRA032965 lineages and intact snap-frozen CARA (OSD-120) spaceflight root tips."
  },
  {
    src: "assets/fig4_osd208_and_cara_osd120_deconvolution.png",
    title: "Figure 4. OSD-208 Validation & CARA (OSD-120) NNLS Deconvolution",
    caption: "Anatomical benchmark recovers distal tip (LRC+Columella+QC) exclusively in 0.5 mm Zone I (10.5% vs 0.0%) and deconvolves all 36 CARA spaceflight root-tip samples."
  },
  {
    src: "assets/fig5_compositional_vs_intrinsic_and_fgsea_heatmap.png",
    title: "Figure 5. Compositional vs. Intrinsic Partitioning & fgsea Heatmap",
    caption: "Compositional shifts explain 16.7%–25.0% of concordant bulk DEGs; fgsea localizes CARA Light/Dark, hypoxia, and cell-wall signatures across all nine root cell types."
  },
  {
    src: "assets/fig6_physiospace_autodecoder.png",
    title: "Figure 6. Plant PhysioSpace Cross-Platform Stress Autodecoder",
    caption: "20-axis AT_Stress_Space PhysioScores and pairwise Spearman correlations comparing all nine CRA032965 scRNA-seq cell types against intact bulk OSDR/clinostat studies."
  },
  {
    src: "assets/fig7_auxin_pin37_and_phenomics.png",
    title: "Figure 7. Auxin Carriers (PIN3/7), Gravity Curve & Root Phenomics",
    caption: "CRA032965 Columella corroborates CARA Col-0 Dark PIN3/7 repression (pin37 = 0.52 vs 0.59). OSD-121 shows higher angle dispersion (p < 1e-4) and RootNav shows modest shortening with genotype x light-dependent diameter shifts."
  },
  {
    src: "assets/fig3_model_ground_vs_flight.png",
    title: "Virtual Root: 1g vs. Microgravity Auxin Confinement (CARA CC0-1.0)",
    caption: "Cell-based auxin-transport model parameterised with OSD-120 Col-0 Dark pin37 = 0.59 showing loss of lateral bias and QC auxin confinement."
  },
  {
    src: "assets/fig5_growth_coupling.png",
    title: "Illustrative Auxin-to-Growth Coupling Model (CARA CC0-1.0)",
    caption: "Theoretical growth-anisotropy coupling diagram shown alongside empirical CARA RootNav length and diameter measurements."
  },
  {
    src: "assets/fig9_redox_decoder_root_response.png",
    title: "Figure 9. Redox_decoder CVAE Analysis: Orbital Flight vs. Clinostats",
    caption: "CARA (OSD-120) hits 2.9x ground redox reconstruction error; true flight contrasts rank top-4; APX2 flips 7.4 log2FC between CARA Dark (+4.8) and Light (-2.6); top-500 redox genes remain positive across 8/9 CRA032965 lineages."
  },
  {
    src: "assets/fig10_dra013338_pca.png",
    title: "Figure 10. DRA013338 Rice Root-Tip PCA (VST, 25 Reprocessed Runs)",
    caption: "All 25 paired-end Oryza sativa runs (87.8–94.3% uniquely mapped to IRGSP-1.0) separate cleanly by genotype (qsor1-NIL vs. Sasanishiki) and post-microgravity recovery time point (1g, 0h, 0.5h, 1.5h, 3h)."
  },
  {
    src: "assets/fig11_cross_species_spearman.png",
    title: "Figure 11. Cross-Species Bulk vs. CRA032965 scRNA-seq Concordance",
    caption: "Spearman LFC correlation of all 20 standardized contrasts vs. CRA032965 global 3D vs. CK DEGs: OSD-193 (+0.347), OSD-565 root (+0.316), CRA028515 (+0.316), leaf negative control (-0.044), and monotonic rice 0h (-0.205) to 3h (+0.159 / +0.204) recovery flip."
  },
  {
    src: "assets/fig12_cross_species_module_scores.png",
    title: "Figure 12. Conserved Meta-Signature Shifts Across Root Cell Types",
    caption: "AddModuleScore shifts (Col_3D - Col_CK) of the 127-gene conserved cross-species signature peak in QC (+0.110), LRC (+0.080), and Atrichoblast (+0.078)."
  },
  {
    src: "assets/fig13_npj_synthesis_kinetics_buffering.png",
    title: "Figure 13. Rice 0h -> 3h Recovery Flip & Translational Buffering (npj Microgravity)",
    caption: "Panel A: Monotonic Spearman rho flip of rice DRA013338 (pooled, qsor1-NIL, Sasanishiki) vs. CRA032965 across 0-3h recovery. Panel B: CRA028515 RNA vs. CRA028542 Ribo-seq showing buffered clock/wall genes (CCA1, RVE1, XTH31) and amplified targets (AT2G25735, AT1G50740)."
  },
  {
    src: "assets/graphical_abstract_npj.png",
    title: "Graphical Abstract. Tissue-Specific Multi-Scale Root Model (npj Microgravity)",
    caption: "Integrative model linking 1g, RPM/clinostat, and ISS regimes to root-tip niche adaptation (QC, LRC, Atrichoblast, Columella PIN3/7), rice 0h->3h recovery (qsor1-NIL), conserved 127-gene core, ribosome buffering, and BLSS space agronomy."
  },
  {
    src: "assets/fig14_pathway_venn_3way.png",
    title: "Figure 14. Three-Way Area-Proportional GO:BP Pathway Venns (ISS vs. Ground RPM vs. Rice)",
    caption: "Uniform fgseaMultilevel (1,741 GO:BP sets, BH padj < 0.05): 24/37 induced rice pathways (64.9%) are shared across Arabidopsis clinostats and ISS flight (ribosome/rRNA biogenesis), while ISS uniquely induces oxidative/immune stress (191) and represses DNA repair/chromatin/cell cycle (390)."
  },
  {
    src: "assets/fig15_pathway_venn_2way_montage.png",
    title: "Figure 15. Two-Way Area-Proportional Pathway Venn Montage (npj Microgravity)",
    caption: "2x2 montage: (a) Ground RPM vs. ISS Induced (135 shared, J=0.329); (b) Ground RPM vs. ISS Repressed (129 shared, J=0.203); (c) 3D Clinostat RNA-seq vs. Ribo-seq (47 shared, J=0.490; ion homeostasis buffered vs. lipid modification amplified); (d) Bulk vs. scRNA-seq (62 shared, 67.4% of scRNA)."
  },
  {
    src: "assets/fig16_gene_venn_3way.png",
    title: "Figure 16. Three-Way Area-Proportional Gene Venns (Rice-Arabidopsis Orthologs)",
    caption: "Across the 14,154-gene collapsed Ensembl Compara 112 ortholog universe: 189 induced (48 strict 1:1; SAP1, AtPMEI11, EDF3, ATERDJ3B) and 150 repressed (20 strict 1:1; APX1, HRU1, GAMMA-TIP, PIP2;2, HSP70-3) DEGs are conserved across ISS flight, Arabidopsis ground RPMs, and rice DRA013338."
  },
  {
    src: "assets/fig17_gene_venn_2way_montage.png",
    title: "Figure 17. Two-Way Area-Proportional Gene Venn Montage (Arabidopsis Roots)",
    caption: "Full TAIR10 genome DEGs: (a) Ground RPM vs. ISS Induced (943 shared, 49.8% of ISS, J=0.151); (b) Repressed (748 shared, J=0.160); (c) 3D Clinostat RNA vs. Ribo-seq (705 shared, 80.1% of Ribo, 84.8% of RNA buffered); (d) Bulk vs. scRNA-seq (1,504 shared, J=0.190)."
  },
  {
    src: "assets/fig18_ggplantmap_gene_clusters.png",
    title: "Figure 18. Spatial Root-Tip Mapping of Gene-Venn Clusters (ggPlantmap)",
    caption: "Paired longitudinal root-tip and maturation cross-section vector maps (CRA032965 AddModuleScore Delta, Wilcoxon BH FDR, Fisher OR): 3-Way Conserved Up genes activate specifically in QC (+0.138, OR=8.63), Atrichoblasts (+0.131, OR=13.51), and LRC (+0.096), whereas Trichoblasts diverge and ISS-only clusters stay flat."
  },
  {
    src: "assets/fig19_ggplantmap_pathway_clusters.png",
    title: "Figure 19. Spatial Root-Tip & Whole-Seedling Mapping of Pathway-Venn Clusters (ggPlantmap)",
    caption: "Ribosome/rRNA biogenesis activates in QC/LRC/Atrichoblasts while turning negative in Trichoblasts; ISS-only oxidative/immune pathways are repressed across all ground clinostat cell types; OSD-565 Hypoxia Response reverses polarity between Root (LFC=-0.10***) and Leaf/Cotyledon (+0.16***)."
  },
  {
    src: "assets/fig20_cellchat_root_communication.png",
    title: "Figure 20. Comparative Root-Tip Cell-Cell Communication (CellChat_4_plants)",
    caption: "CellChat v2 across 973 TAIR10 Arabidopsis L-R pairs (17 pathways): 3D clinorotation surges total interactions +52.0% (1,724 -> 2,621) and weight +21.8% (0.252 -> 0.307), driven by a reciprocal LRC <-> Atrichoblast hotspot (5.17x; PIN2-AUX1, YUC9-AUX1, JAR1-JAZ1), with 4.28x AUXIN_Transport, 23.8x BR_Signaling, de novo ROS_eATP, and suppressed PIP_Immune/RALF."
  },
  {
    src: "assets/fig21_ppa_cellchat_spatial.png",
    title: "Figure 21. Plant Pathway Atlas Projection of CellChat & Spatial Root Niches (PPA-01..PPA-17)",
    caption: "Declarative plantpath projections: (a) native PPA-17 Root Intercellular Signaling (YUC/PIN/AUX1 +2.18 to +3.07 log2 flow, PEP_DAMP +1.32, ROS_eATP +0.79 vs. PIP_Immune -0.85, IDA -1.06); (b) PPA-12 Transportome epidermal dichotomy (TIP -1.85, PIP -1.51, AHA -1.46, V-ATPase -0.97); (c) PPA-16 Plasmodesmata (RALF/FER -0.91 vs. CLV3/CLV1 +0.61, PDCB +0.39); (d) 17-map x 7-context spatial-niche heatmap."
  }
];

const PATHWAY_MAPS = [
  {
    src: "assets/pathway_atlas/PPA-09_CARA_Col0_Dark.svg",
    title: "PPA-09: Phytohormone Networks & Crosstalk (12/12 nodes)",
    caption: "Auxin, ABA, JA, GA, and ethylene modules colored by CARA Col-0 Dark Flight vs. Ground mean log2FC (Okabe-Ito scale)."
  },
  {
    src: "assets/pathway_atlas/PPA-14_CARA_Col0_Dark.svg",
    title: "PPA-14: Root Radial Transport & Casparian Strip (14/14 nodes)",
    caption: "Radial solute uptake from epidermis through cortex and endodermis to xylem under CARA Col-0 Dark Flight vs. Ground."
  },
  {
    src: "assets/pathway_atlas/PPA-10_CARA_Col0_Dark.svg",
    title: "PPA-10: Biotic & Abiotic Stress Pathways (12/12 nodes)",
    caption: "Heat shock factors, CBF/DREB regulon, MAPK cascades, and PTI signaling in CARA Col-0 Dark Flight vs. Ground."
  },
  {
    src: "assets/pathway_atlas/PPA-05_CARA_Col0_Dark.svg",
    title: "PPA-05: ROS & Redox Homeostasis (13/13 addressable nodes)",
    caption: "RBOH, SOD, Foyer-Halliwell-Asada cycle, catalases, and thioredoxins in CARA Col-0 Dark Flight vs. Ground."
  },
  {
    src: "assets/pathway_atlas/PPA-17_CellChat_3D_vs_1g.svg",
    title: "PPA-17: Root-Tip Intercellular Signaling (CellChat_4_plants 3D vs. 1g)",
    caption: "Native declarative PPA map of CellChat differential signaling flow across auxin (PIN/AUX1/YUC), BR, JA, PEP-DAMP, ROS/eATP, CLE, RALF, PIP immune, CIF, and IDA axes."
  },
  {
    src: "assets/pathway_atlas/PPA-12_Transportome_Atr_vs_Tri.svg",
    title: "PPA-12: Plant Transportome (Atrichoblast - Trichoblast Dichotomy)",
    caption: "Epidermal divergence showing trichoblast preservation of TIP/PIP aquaporins and AHA/V-ATPase proton pumps versus atrichoblast downregulation."
  },
  {
    src: "assets/pathway_atlas/PPA-16_Plasmodesmata_Atrichoblast.svg",
    title: "PPA-16: Plasmodesmata Gating & Apoplastic Peptides (Atrichoblast 3D vs. 1g)",
    caption: "Coordinated apoplastic (RALF-FERONIA repression, CLV3/CLV1 induction) and symplastic (PDCB pore-dilation glucanase induction) remodeling in atrichoblasts."
  }
];

const dialog = document.getElementById("fig-dialog");
const dialogImg = document.getElementById("fig-dialog-img");
const dialogTitle = document.getElementById("fig-dialog-title");
const dialogCaption = document.getElementById("fig-dialog-caption");

// Fallback light-dismiss for browsers without <dialog closedby="any">
if (!("closedBy" in HTMLDialogElement.prototype)) {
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
  for (const fig of items) {
    const card = document.createElement("article");
    card.className = "fig-card";

    const btn = document.createElement("button");
    btn.type = "button";
    btn.setAttribute("aria-label", `Zoom ${fig.title}`);
    btn.addEventListener("click", () => {
      dialogTitle.textContent = fig.title;
      dialogImg.src = fig.src;
      dialogImg.alt = fig.title;
      dialogCaption.textContent = fig.caption;
      dialog.showModal();
    });

    const img = document.createElement("img");
    img.src = fig.src;
    img.alt = fig.title;
    img.loading = "lazy";
    btn.appendChild(img);

    const meta = document.createElement("div");
    meta.className = "fig-meta";
    const h3 = document.createElement("h3");
    h3.textContent = fig.title;
    const p = document.createElement("p");
    p.textContent = fig.caption;
    meta.append(h3, p);

    card.append(btn, meta);
    grid.appendChild(card);
  }
}

function renderFigures() {
  renderGallery(FIGURES, "figure-grid");
  renderGallery(PATHWAY_MAPS, "pathway-grid");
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
