#!/usr/bin/env Rscript
# Downstream scRNA-seq analysis for Arabidopsis root tips (Col_CK vs Col_3D)
# Mirrors Xu et al. (2026) using STARsolo (OSDR GL-DPPD-7111) count matrices

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(dplyr)
})

options(future.globals.maxSize = 8 * 1024^3)

project_root <- "/Users/drb_laptop/Documents/RPM_omics"
starsolo_dir <- file.path(project_root, "results", "starsolo")
out_dir      <- file.path(project_root, "results", "downstream")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

load_sample <- function(sample_id, condition) {
  mtx_dir <- file.path(starsolo_dir, sample_id, paste0(sample_id, "_Solo.out"), "Gene", "filtered")
  if (!dir.exists(mtx_dir)) {
    stop("Missing STARsolo filtered matrix directory: ", mtx_dir)
  }
  counts <- ReadMtx(
    mtx = file.path(mtx_dir, "matrix.mtx"),
    cells = file.path(mtx_dir, "barcodes.tsv"),
    features = file.path(mtx_dir, "features.tsv"),
    feature.column = 1
  )
  obj <- CreateSeuratObject(counts = counts, project = sample_id, min.cells = 3, min.features = 200)
  obj$condition <- condition
  obj$sample_id <- sample_id
  # Arabidopsis mitochondrial (ATMG*) and chloroplast (ATCG*) gene percentages
  obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = "^ATMG")
  obj[["percent.cp"]] <- PercentageFeatureSet(obj, pattern = "^ATCG")
  obj
}

filter_mean_2sd <- function(obj) {
  keep_feature <- abs(obj$nFeature_RNA - mean(obj$nFeature_RNA)) <= 2 * sd(obj$nFeature_RNA)
  keep_count   <- abs(obj$nCount_RNA   - mean(obj$nCount_RNA))   <= 2 * sd(obj$nCount_RNA)
  keep_mt      <- obj$percent.mt <= (mean(obj$percent.mt) + 2 * sd(obj$percent.mt))
  subset(obj, cells = colnames(obj)[keep_feature & keep_count & keep_mt])
}

message("[1/6] Loading STARsolo matrices...")
ck <- load_sample("Col_CK", "control")
d3 <- load_sample("Col_3D", "simulated_microgravity")
message(sprintf("Raw cells: Col_CK=%d, Col_3D=%d", ncol(ck), ncol(d3)))

ck <- filter_mean_2sd(ck)
d3 <- filter_mean_2sd(d3)
message(sprintf("Filtered cells (mean +/- 2 SD): Col_CK=%d, Col_3D=%d", ncol(ck), ncol(d3)))

message("[2/6] Normalizing & integrating samples...")
objs <- lapply(list(ck, d3), function(x) {
  x <- NormalizeData(x, verbose = FALSE)
  FindVariableFeatures(x, selection.method = "vst", nfeatures = 2000, verbose = FALSE)
})

features <- SelectIntegrationFeatures(object.list = objs, nfeatures = 2000)
anchors  <- FindIntegrationAnchors(object.list = objs, anchor.features = features, verbose = FALSE)
combined <- IntegrateData(anchorset = anchors, verbose = FALSE)

DefaultAssay(combined) <- "integrated"
combined <- ScaleData(combined, verbose = FALSE)
combined <- RunPCA(combined, npcs = 30, verbose = FALSE)
combined <- FindNeighbors(combined, dims = 1:30, verbose = FALSE)
combined <- FindClusters(combined, resolution = 0.8, verbose = FALSE)
combined <- RunUMAP(combined, dims = 1:30, verbose = FALSE)
combined <- RunTSNE(combined, dims = 1:30, verbose = FALSE)

message("[3/6] Joining RNA layers & annotating 9 Arabidopsis root cell types...")
DefaultAssay(combined) <- "RNA"
combined <- JoinLayers(combined, assay = "RNA")

lineage_markers <- list(
  Endodermis   = c("AT2G36100", "AT5G57620"), # CASP1, MYB36
  Vascular     = c("AT4G35350", "AT1G79430", "AT1G71930"), # XCP1, APL, VND7
  LRC          = c("AT1G79580", "AT1G33280", "AT4G10350"), # SMB, BRN1, BRN2
  Pericycle    = c("AT3G58190", "AT5G11030"), # LBD29, ALF4
  QC           = c("AT3G20840", "AT3G11260", "AT1G51190"), # PLT1, WOX5, PLT2
  Columella    = c("AT2G04025", "AT1G26870", "AT3G59420"), # RGF3, FEZ, ACR4
  Cortex       = c("AT5G15630", "AT1G09750", "AT3G21670"), # COBL4, CORTEX, NPF6.4
  Atrichoblast = c("AT1G79840", "AT5G14750"), # GL2, WER
  Trichoblast  = c("AT1G12040", "AT5G49270")  # LRX1, COBL9
)

all_panel_genes <- intersect(unique(unlist(lineage_markers)), rownames(combined))
avg_expr <- AverageExpression(combined, assays = "RNA", features = all_panel_genes,
                              group.by = "seurat_clusters", layer = "data")$RNA
avg_mat <- as.matrix(avg_expr)
# Z-score each marker gene across clusters, handling zero-variance rows safely
z_mat <- t(apply(avg_mat, 1, function(r) {
  s <- sd(r)
  if (is.na(s) || s == 0) rep(0, length(r)) else (r - mean(r)) / s
}))
colnames(z_mat) <- colnames(avg_mat)

cluster_ids <- colnames(z_mat)
lineage_scores <- sapply(names(lineage_markers), function(lin) {
  genes <- intersect(lineage_markers[[lin]], rownames(z_mat))
  if (length(genes) == 0) return(rep(-Inf, length(cluster_ids)))
  colMeans(z_mat[genes, , drop = FALSE])
})
rownames(lineage_scores) <- cluster_ids
assigned_lineage <- colnames(lineage_scores)[apply(lineage_scores, 1, which.max)]
names(assigned_lineage) <- gsub("^g", "", cluster_ids)

clust_vec <- as.character(combined$seurat_clusters)
combined$cell_type <- unname(assigned_lineage[clust_vec])

message("[4/6] Plotting canonical Arabidopsis root tip markers & cell-type proportions...")
root_markers <- c(
  "AT2G36100", # CASP1 - Endodermis
  "AT4G35350", # XCP1  - Vascular
  "AT1G79580", # SMB   - Lateral root cap (LRC)
  "AT3G58190", # LBD29 - Pericycle
  "AT3G20840", # PLT1  - Quiescent center (QC)
  "AT2G04025", # RGF3  - Columella
  "AT5G15630", # COBL4 - Cortex
  "AT1G79840", # GL2   - Atrichoblast
  "AT1G12040"  # LRX1  - Trichoblast
)
present_markers <- intersect(root_markers, rownames(combined))
if (length(present_markers) > 0) {
  p_mark <- FeaturePlot(combined, features = present_markers, ncol = 3)
  ggsave(file.path(out_dir, "umap_canonical_markers.png"), p_mark, width = 14, height = 12, dpi = 300)

  Idents(combined) <- "cell_type"
  p_dot <- DotPlot(combined, features = present_markers) + RotatedAxis()
  ggsave(file.path(out_dir, "dotplot_canonical_markers.png"), p_dot, width = 10, height = 6, dpi = 300)
}

Idents(combined) <- "seurat_clusters"
p_umap <- DimPlot(combined, reduction = "umap", split.by = "condition", label = TRUE)
ggsave(file.path(out_dir, "umap_clusters_by_condition.png"), p_umap, width = 12, height = 5, dpi = 300)

Idents(combined) <- "cell_type"
p_umap_ct <- DimPlot(combined, reduction = "umap", group.by = "cell_type", split.by = "condition", label = TRUE, repel = TRUE)
ggsave(file.path(out_dir, "umap_celltypes_by_condition.png"), p_umap_ct, width = 13, height = 5.5, dpi = 300)

prop_df <- combined@meta.data %>%
  group_by(condition, cell_type) %>%
  summarise(n_cells = n(), .groups = "drop") %>%
  group_by(condition) %>%
  mutate(pct = 100 * n_cells / sum(n_cells)) %>%
  ungroup()
write.csv(prop_df, file.path(out_dir, "celltype_proportions_3D_vs_CK.csv"), row.names = FALSE)

p_prop <- ggplot(prop_df, aes(x = condition, y = pct, fill = cell_type)) +
  geom_col(position = "stack", width = 0.6) +
  labs(x = "Condition", y = "Percentage of Cells (%)", fill = "Cell Type",
       title = "Arabidopsis Root Tip Cell-Type Proportions (Col_CK vs Col_3D)") +
  theme_bw(base_size = 12)
ggsave(file.path(out_dir, "celltype_proportions_3D_vs_CK.png"), p_prop, width = 8, height = 6, dpi = 300)

message("[5/6] Computing cluster markers, global DEGs, and cell-type-specific DEGs...")
Idents(combined) <- "seurat_clusters"
cluster_markers <- FindAllMarkers(combined, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25, verbose = FALSE)
write.csv(cluster_markers, file.path(out_dir, "cluster_markers.csv"), row.names = FALSE)

Idents(combined) <- "condition"
global_degs <- FindMarkers(combined, ident.1 = "simulated_microgravity", ident.2 = "control",
                           min.pct = 0.1, logfc.threshold = 0.25, verbose = FALSE)
global_degs$gene <- rownames(global_degs)
write.csv(global_degs, file.path(out_dir, "global_degs_3D_vs_CK.csv"), row.names = FALSE)

ct_deg_list <- list()
for (ct in sort(unique(combined$cell_type))) {
  sub_obj <- subset(combined, subset = cell_type == ct)
  tab <- table(sub_obj$condition)
  if (all(c("control", "simulated_microgravity") %in% names(tab)) &&
      tab[["control"]] >= 10 && tab[["simulated_microgravity"]] >= 10) {
    Idents(sub_obj) <- "condition"
    degs_ct <- FindMarkers(sub_obj, ident.1 = "simulated_microgravity", ident.2 = "control",
                           min.pct = 0.1, logfc.threshold = 0.25, verbose = FALSE)
    if (nrow(degs_ct) > 0) {
      degs_ct$gene <- rownames(degs_ct)
      degs_ct$cell_type <- ct
      ct_deg_list[[ct]] <- degs_ct
    }
  }
}
if (length(ct_deg_list) > 0) {
  all_ct_degs <- bind_rows(ct_deg_list)
  write.csv(all_ct_degs, file.path(out_dir, "celltype_degs_3D_vs_CK.csv"), row.names = FALSE)
}

message("[6/6] Saving Seurat object...")
Idents(combined) <- "cell_type"
saveRDS(combined, file.path(out_dir, "arabidopsis_root_integrated.rds"))
message("Downstream analysis complete. Outputs in: ", out_dir)
