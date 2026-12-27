#!/usr/bin/env Rscript
# GO/KEGG enrichment, YUC/HSP17 profiling, and Slingshot pseudotime analysis
# Builds on outputs from scripts/06_downstream_seurat.R

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(dplyr)
  library(clusterProfiler)
  library(enrichplot)
  library(org.At.tair.db)
  library(slingshot)
  library(SingleCellExperiment)
  library(DelayedMatrixStats)
})

project_root <- "/Users/drb_laptop/Documents/RPM_omics"
out_dir      <- file.path(project_root, "results", "downstream")
rds_path     <- file.path(out_dir, "arabidopsis_root_integrated.rds")

if (!file.exists(rds_path)) {
  stop("Missing Seurat RDS object: ", rds_path, ". Run 06_downstream_seurat.R first.")
}

combined <- readRDS(rds_path)
DefaultAssay(combined) <- "RNA"
if ("cell_type" %in% colnames(combined@meta.data)) {
  Idents(combined) <- "cell_type"
} else {
  Idents(combined) <- "seurat_clusters"
}

message("[1/4] Profiling auxin biosynthesis (YUC) and HSP17 genes across cell types & conditions...")
target_genes <- c(
  "AT1G04610", # YUC3
  "AT5G43890", # YUC5
  "AT1G04180", # YUC9
  "AT3G46230", # HSP17.4A
  "AT1G59860", # HSP17.6A
  "AT5G12020", # HSP17.6II
  "AT5G59720", # HSP18.2 / HSP17-related
  "AT2G29500"  # HSP17.6B
)
present_targets <- intersect(target_genes, rownames(combined))
if (length(present_targets) > 0) {
  p_dot <- DotPlot(combined, features = present_targets, split.by = "condition", cols = c("steelblue", "firebrick")) +
    RotatedAxis() +
    labs(title = "Auxin Biosynthesis (YUC) and HSP17 Expression by Cell Type & Condition")
  ggsave(file.path(out_dir, "dotplot_yuc_hsp17_by_condition.png"), p_dot, width = 11, height = 7, dpi = 300)
}

run_go_bp <- function(gene_vec, csv_out, png_out, plot_title) {
  if (length(gene_vec) < 10) {
    message("Fewer than 10 significant DEGs for ", plot_title, "; skipping.")
    return(invisible(NULL))
  }
  ego <- enrichGO(
    gene          = gene_vec,
    OrgDb         = org.At.tair.db,
    keyType       = "TAIR",
    ont           = "BP",
    pAdjustMethod = "BH",
    pvalueCutoff  = 0.05,
    qvalueCutoff  = 0.05
  )
  if (!is.null(ego) && nrow(as.data.frame(ego)) > 0) {
    write.csv(as.data.frame(ego), csv_out, row.names = FALSE)
    p_go <- dotplot(ego, showCategory = 20) + ggtitle(plot_title)
    ggsave(png_out, p_go, width = 10, height = 8, dpi = 300)
  }
}

message("[2/4] Running GO enrichment on global Col_3D vs Col_CK DEGs...")
deg_csv <- file.path(out_dir, "global_degs_3D_vs_CK.csv")
if (file.exists(deg_csv)) {
  degs <- read.csv(deg_csv)
  sig_genes <- degs %>%
    filter(p_val_adj < 0.05, abs(avg_log2FC) > 0.5) %>%
    pull(gene) %>%
    unique()
  run_go_bp(
    sig_genes,
    file.path(out_dir, "go_enrichment_bp_3D_vs_CK.csv"),
    file.path(out_dir, "go_enrichment_bp_dotplot.png"),
    "GO Biological Process: Global DEGs (Col_3D vs Col_CK)"
  )
}

message("[3/4] Running GO enrichment on LRC Col_3D vs Col_CK DEGs...")
ct_deg_csv <- file.path(out_dir, "celltype_degs_3D_vs_CK.csv")
if (file.exists(ct_deg_csv)) {
  ct_degs <- read.csv(ct_deg_csv)
  lrc_genes <- ct_degs %>%
    filter(cell_type == "LRC", p_val_adj < 0.05, abs(avg_log2FC) > 0.5) %>%
    pull(gene) %>%
    unique()
  run_go_bp(
    lrc_genes,
    file.path(out_dir, "go_enrichment_bp_LRC_3D_vs_CK.csv"),
    file.path(out_dir, "go_enrichment_bp_LRC_dotplot.png"),
    "GO Biological Process: LRC DEGs (Col_3D vs Col_CK)"
  )
}

message("[4/4] Running Slingshot pseudotime on UMAP embedding...")
sce <- as.SingleCellExperiment(combined, assay = "RNA")
reducedDims(sce) <- list(UMAP = Embeddings(combined, "umap"))
colData(sce)$seurat_clusters <- as.character(combined$seurat_clusters)
sce <- slingshot(sce, clusterLabels = "seurat_clusters", reducedDim = "UMAP")

pt <- slingPseudotime(sce)
pt_df <- as.data.frame(pt)
pt_df$cell <- rownames(pt_df)
pt_df$condition <- combined$condition
pt_df$cell_type <- if ("cell_type" %in% colnames(combined@meta.data)) combined$cell_type else as.character(combined$seurat_clusters)
write.csv(pt_df, file.path(out_dir, "slingshot_pseudotime.csv"), row.names = FALSE)
saveRDS(sce, file.path(out_dir, "arabidopsis_root_slingshot_sce.rds"))

lineage_cols <- grep("^Lineage", colnames(pt_df), value = TRUE)
if (length(lineage_cols) > 0) {
  pt_sub <- pt_df %>%
    filter(cell_type %in% c("LRC", "Columella")) %>%
    mutate(mean_pt = rowMeans(across(all_of(lineage_cols)), na.rm = TRUE)) %>%
    filter(!is.na(mean_pt))
  if (nrow(pt_sub) > 0) {
    p_pt <- ggplot(pt_sub, aes(x = mean_pt, fill = condition)) +
      geom_density(alpha = 0.45) +
      facet_wrap(~cell_type, scales = "free_y") +
      labs(x = "Slingshot Pseudotime (Mean across Lineages)", y = "Cell Density",
           title = "Pseudotime Distribution in LRC and Columella (Col_CK vs Col_3D)") +
      theme_bw(base_size = 12)
    ggsave(file.path(out_dir, "pseudotime_LRC_Columella_by_condition.png"), p_pt, width = 10, height = 5, dpi = 300)
  }
}

message("Enrichment and pseudotime analysis complete.")
