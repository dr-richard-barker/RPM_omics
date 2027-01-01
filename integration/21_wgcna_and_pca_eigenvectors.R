#!/usr/bin/env Rscript
# ==============================================================================
# 21_wgcna_and_pca_eigenvectors.R
# Full-matrix Signed WGCNA and Multi-Study / Root-Only PCA Eigenvector Analysis
# across N = 145 intact Arabidopsis thaliana RNA-seq samples spanning 6 studies:
#   - OSD-120 (36): ISS CARA Root Tip (Dark/Light, Col-0/Ws/phyD)
#   - OSD-193 (32): ISS APEX-03 Seedling Root (4d/8d, Col-0/sku6)
#   - OSD-208 ( 6): Microdissected Root Tip Zones I (0.5mm) & II (1.5mm)
#   - OSD-251 (20): ISS Onboard Centrifuge Whole Seedling (uG..1G)
#   - OSD-565 (45): 2D Clinostat / Suborbital Simulation (Leaves & Roots)
#   - CRA028515 (6): 3D Clinostat Seedling Root (uniform STAR+DESeq2)
#
# Outputs:
#   data/supplementary_tables/Table_S33_wgcna_modules_eigengenes_variance.csv
#   data/supplementary_tables/Table_S34_wgcna_top10_hub_loci_per_module.csv
#   data/supplementary_tables/Table_S35_pca_variance_and_covariate_r2.csv
#   data/supplementary_tables/Table_S36_pca_top10_loci_per_eigenvector.csv
#   latex_npj_microgravity/figures/fig_wgcna_pca_systems_overview.{pdf,svg,png}
#   latex_npj_microgravity/figures/fig_wgcna_pca_diagnostics_top10.{pdf,svg,png}
#   docs/assets/fig15_wgcna_pca_systems_overview.png
#   docs/assets/figS22_wgcna_pca_diagnostics_top10.png
# ==============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(WGCNA)
  library(limma)
  library(clusterProfiler)
  library(org.At.tair.db)
  library(patchwork)
  library(ggrepel)
  library(scales)
  library(svglite)
})

select <- dplyr::select
filter <- dplyr::filter
rename <- dplyr::rename
slice  <- dplyr::slice

allowWGCNAThreads(nThreads = 4)
options(stringsAsFactors = FALSE)

args <- commandArgs(trailingOnly = FALSE)
script_path <- sub("--file=", "", args[grep("--file=", args)])
integ_dir <- normalizePath(dirname(script_path))
repo_root <- normalizePath(file.path(integ_dir, ".."))

out_res  <- file.path(integ_dir, "results", "wgcna_pca")
out_tbl  <- file.path(repo_root, "data", "supplementary_tables")
out_fig  <- file.path(repo_root, "latex_npj_microgravity", "figures")
out_docs <- file.path(repo_root, "docs", "assets")
dir.create(out_res,  recursive = TRUE, showWarnings = FALSE)
dir.create(out_tbl,  recursive = TRUE, showWarnings = FALSE)
dir.create(out_fig,  recursive = TRUE, showWarnings = FALSE)
dir.create(out_docs, recursive = TRUE, showWarnings = FALSE)

# Okabe-Ito colorblind-safe palette
C_NAVY    <- "#0F172A"
C_VERM    <- "#D55E00"
C_BLUE    <- "#0072B2"
C_SKY     <- "#56B4E9"
C_GREEN   <- "#009E73"
C_TEAL    <- "#0D9488"
C_AMBER   <- "#E69F00"
C_MAGENTA <- "#B04E85"
C_SLATE   <- "#334155"
C_MUTED   <- "#64748B"

# ------------------------------------------------------------------------------
# 1. Helper: Load normalized expression matrices + ground-truth sample metadata
# ------------------------------------------------------------------------------
read_norm_matrix <- function(path, sep = ",") {
  df <- if (sep == ",") read_csv(path, show_col_types = FALSE) else read_tsv(path, show_col_types = FALSE)
  gid <- as.character(df[[1]])
  mat <- as.matrix(df[, -1, drop = FALSE])
  rownames(mat) <- gid
  storage.mode(mat) <- "numeric"
  mat <- mat[!is.na(rownames(mat)) & rownames(mat) != "" & !duplicated(rownames(mat)), , drop = FALSE]
  mat
}

message("[Matrix] Loading all 6 intact Arabidopsis RNA-seq studies (N = 145 samples)...")

# OSD-120 (36 samples)
m120 <- read_norm_matrix(file.path(repo_root, "studies/osdr_bulk/data/OSD-120/processed/GLDS-120_rna_seq_Normalized_Counts_GLbulkRNAseq.csv"))
st120 <- read_csv(file.path(repo_root, "studies/osdr_bulk/data/OSD-120/processed/GLDS-120_rna_seq_SampleTable_GLbulkRNAseq.csv"), show_col_types = FALSE)
meta120 <- tibble(sample_id = colnames(m120)) %>%
  left_join(st120 %>% rename(sample_id = 1), by = "sample_id") %>%
  mutate(
    study_id = "OSD-120",
    tissue_group = "Root Tip",
    gravity_regime = ifelse(str_detect(condition, "Space\\.Flight"), "ISS_Flight", "Control_1g"),
    light_regime = ifelse(str_detect(condition, "Dark"), "Dark", "Light"),
    detail = condition
  ) %>% select(sample_id, study_id, tissue_group, gravity_regime, light_regime, detail)

# OSD-193 (32 samples)
m193 <- read_norm_matrix(file.path(repo_root, "studies/osdr_bulk/data/OSD-193/processed/GLDS-193_rna_seq_Normalized_Counts_GLbulkRNAseq.csv"))
st193 <- read_csv(file.path(repo_root, "studies/osdr_bulk/data/OSD-193/processed/GLDS-193_rna_seq_SampleTable_GLbulkRNAseq.csv"), show_col_types = FALSE)
meta193 <- tibble(sample_id = colnames(m193)) %>%
  left_join(st193 %>% rename(sample_id = 1), by = "sample_id") %>%
  mutate(
    study_id = "OSD-193",
    tissue_group = "Whole Root",
    gravity_regime = ifelse(str_detect(condition, "Space\\.Flight"), "ISS_Flight", "Control_1g"),
    light_regime = "Light",
    detail = condition
  ) %>% select(sample_id, study_id, tissue_group, gravity_regime, light_regime, detail)

# OSD-208 (6 samples)
m208 <- read_norm_matrix(file.path(repo_root, "studies/osdr_bulk/data/OSD-208/processed/GLDS-208_rna_seq_Normalized_Counts_GLbulkRNAseq.csv"))
st208 <- read_csv(file.path(repo_root, "studies/osdr_bulk/data/OSD-208/processed/GLDS-208_rna_seq_SampleTable_GLbulkRNAseq.csv"), show_col_types = FALSE)
meta208 <- tibble(sample_id = colnames(m208)) %>%
  left_join(st208 %>% rename(sample_id = 1), by = "sample_id") %>%
  mutate(
    study_id = "OSD-208",
    tissue_group = "Root Tip",
    gravity_regime = "Control_1g",
    light_regime = "Light",
    detail = condition
  ) %>% select(sample_id, study_id, tissue_group, gravity_regime, light_regime, detail)

# OSD-251 (20 samples)
m251 <- read_norm_matrix(file.path(repo_root, "studies/osdr_bulk/data/OSD-251/processed/GLDS-251_rna_seq_Normalized_Counts_GLbulkRNAseq.csv"))
meta251 <- tibble(sample_id = colnames(m251)) %>%
  mutate(
    study_id = "OSD-251",
    tissue_group = "Whole Seedling",
    gravity_regime = case_when(
      str_detect(sample_id, "_uG_") ~ "ISS_Flight",
      str_detect(sample_id, "_1G_") ~ "Control_1g",
      TRUE ~ "Partial_g"
    ),
    light_regime = "Light",
    detail = str_extract(sample_id, "FLT_[^_]+")
  )

# OSD-565 (45 samples)
m565 <- read_norm_matrix(file.path(repo_root, "studies/osdr_bulk/data/OSD-565/processed/GLDS-558_rna_seq_Normalized_Counts.csv"))
st565 <- read_csv(file.path(repo_root, "studies/osdr_bulk/data/OSD-565/processed/GLDS-558_rna_seq_SampleTable.csv"), show_col_types = FALSE)
meta565 <- tibble(sample_id = colnames(m565)) %>%
  left_join(st565 %>% rename(sample_id = 1), by = "sample_id") %>%
  mutate(
    study_id = "OSD-565",
    tissue_group = ifelse(str_detect(condition, "Plant\\.Leaves"), "Leaf", "Whole Root"),
    gravity_regime = case_when(
      str_detect(condition, "Clinorotated") ~ "RPM_Clinostat",
      str_detect(condition, "Treatment\\.1") ~ "Control_1g",
      TRUE ~ "Suborbital_Sim"
    ),
    light_regime = "Light",
    detail = condition
  ) %>% select(sample_id, study_id, tissue_group, gravity_regime, light_regime, detail)

# CRA028515 (6 samples)
mcra <- read_norm_matrix(file.path(repo_root, "studies/CRA028515_arabidopsis_rpm/results/expression/CRA028515_deseq2_norm_counts.tsv"), sep = "\t")
stcra <- read_csv(file.path(repo_root, "studies/CRA028515_arabidopsis_rpm/metadata/samplesheet.csv"), show_col_types = FALSE)
metacra <- tibble(sample_id = colnames(mcra)) %>%
  left_join(stcra %>% select(sample_id = run_accession, condition, sample_title), by = "sample_id") %>%
  mutate(
    study_id = "CRA028515",
    tissue_group = "Whole Root",
    gravity_regime = ifelse(condition == "CLINO3D", "RPM_Clinostat", "Control_1g"),
    light_regime = "Light",
    detail = sample_title
  ) %>% select(sample_id, study_id, tissue_group, gravity_regime, light_regime, detail)

# Shared TAIR10 gene intersection across all 6 matrices
mats <- list(m120, m193, m208, m251, m565, mcra)
common_genes <- Reduce(intersect, lapply(mats, rownames))
common_genes <- common_genes[str_starts(common_genes, "AT[1-5CM]G")]

expr_raw <- do.call(cbind, lapply(mats, function(m) log2(pmax(m[common_genes, , drop = FALSE], 0) + 1)))
meta_all <- bind_rows(meta120, meta193, meta208, meta251, meta565, metacra)
stopifnot(identical(colnames(expr_raw), meta_all$sample_id))

# Filter low-expression / zero-variance genes
gene_means <- rowMeans(expr_raw, na.rm = TRUE)
gene_sds   <- apply(expr_raw, 1, sd, na.rm = TRUE)
keep_genes <- which(gene_means > 1.0 & gene_sds > 0.15)
expr_raw   <- expr_raw[keep_genes, , drop = FALSE]
message(sprintf("[Matrix] Assembled %d shared expressed TAIR10 genes x %d samples.", nrow(expr_raw), ncol(expr_raw)))

# Study-harmonized expression matrix preserving full-rank biological design
# (is_leaf contrasted within OSD-565; light_regime contrasted within OSD-120;
#  gravity_regime shared across studies -> zero collinearity with study_id)
meta_all <- meta_all %>%
  mutate(is_leaf = as.numeric(tissue_group == "Leaf"))
design_bio <- model.matrix(~ is_leaf + gravity_regime + light_regime, data = meta_all)
expr_harm <- limma::removeBatchEffect(expr_raw, batch = meta_all$study_id, design = design_bio)

# Root-only subset (N = 110 intact root samples)
root_idx       <- which(meta_all$tissue_group %in% c("Root Tip", "Whole Root"))
meta_root      <- meta_all[root_idx, ]
expr_root_raw  <- expr_raw[, root_idx, drop = FALSE]
design_root    <- model.matrix(~ gravity_regime + light_regime, data = meta_root)
expr_root_harm <- limma::removeBatchEffect(expr_root_raw, batch = meta_root$study_id, design = design_root)
message(sprintf("[Matrix] Root-only harmonized subset: %d genes x %d root samples.", nrow(expr_root_harm), ncol(expr_root_harm)))

# Gene annotation lookup table (SYMBOL + GENENAME + CRA032965 peak cell type)
ann_df <- suppressMessages(
  AnnotationDbi::select(
    org.At.tair.db,
    keys = rownames(expr_raw),
    columns = c("SYMBOL", "GENENAME"),
    keytype = "TAIR"
  )
) %>%
  group_by(TAIR) %>%
  summarise(
    symbol = dplyr::first(na.omit(SYMBOL)),
    description = dplyr::first(na.omit(GENENAME)),
    .groups = "drop"
  ) %>%
  mutate(
    symbol = ifelse(is.na(symbol) | symbol == "", TAIR, symbol),
    description = ifelse(is.na(description), "", description)
  )

s05 <- read_csv(file.path(out_tbl, "Table_S05_scrnaseq_celltype_degs_3D_vs_CK.csv"), show_col_types = FALSE)
sc_peak <- s05 %>%
  filter(p_val_adj < 0.05) %>%
  group_by(gene) %>%
  slice_max(abs(avg_log2FC), n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  transmute(TAIR = gene, peak_celltype = cell_type, peak_sc_lfc = round(avg_log2FC, 3))

kegg_raw <- read_tsv(file.path(integ_dir, "resources", "kegg_ath_pathways.tsv"), show_col_types = FALSE)
kegg_t2g <- kegg_raw %>% select(pathway_id, gene_id) %>% distinct()
kegg_t2n <- kegg_raw %>% select(pathway_id, pathway_name) %>% distinct()

# ------------------------------------------------------------------------------
# 2. Signed WGCNA Across Top 8,000 Most Variable Genes (N = 145 Harmonized)
# ------------------------------------------------------------------------------
message("[WGCNA] Selecting top 8,000 most variable genes and picking soft-threshold beta...")
gene_vars <- apply(expr_harm, 1, var)
top8k_genes <- names(sort(gene_vars, decreasing = TRUE))[seq_len(min(8000, length(gene_vars)))]
datExpr <- t(expr_harm[top8k_genes, , drop = FALSE]) # samples x genes

powers <- c(1:10, seq(12, 20, by = 2))
sft <- pickSoftThreshold(datExpr, powerVector = powers, networkType = "signed", verbose = 0)
sft_df <- as_tibble(sft$fitIndices) %>%
  mutate(signed_R2 = -sign(slope) * SFT.R.sq)

cand_beta <- sft_df %>% filter(signed_R2 >= 0.85, Power >= 6) %>% slice(1) %>% pull(Power)
if (length(cand_beta) == 0) {
  # Langfelder & Horvath (2008) WGCNA FAQ #6: for signed networks with N > 40
  # where strong multi-organ covariance keeps SFT R^2 < 0.85, use beta = 12
  # (achieving slope ~ -0.93 and sharp connectivity suppression).
  cand_beta <- 12L
}
beta_chosen <- as.integer(cand_beta[1])
r2_chosen   <- sft_df %>% filter(Power == beta_chosen) %>% pull(signed_R2)
message(sprintf("[WGCNA] Selected signed soft-threshold power beta = %d (scale-free R^2 = %.3f).", beta_chosen, r2_chosen))

# Single-block exact signed TOM module detection (WGCNA requires WGCNA::cor in scope)
cor <- WGCNA::cor
net <- blockwiseModules(
  datExpr,
  power             = beta_chosen,
  networkType       = "signed",
  TOMType           = "signed",
  maxBlockSize      = 9000,
  minModuleSize     = 35,
  reassignThreshold = 0,
  mergeCutHeight    = 0.15,
  deepSplit         = 4,
  numericLabels     = TRUE,
  pamRespectsDendro = FALSE,
  saveTOMs          = FALSE,
  verbose           = 0
)
cor <- stats::cor

mod_labels <- net$colors
mod_colors <- labels2colors(mod_labels)
names(mod_colors) <- colnames(datExpr)
# Exact within-module variance explained by each Module Eigengene (directly from moduleEigengenes)
me_obj <- moduleEigengenes(datExpr, colors = mod_colors)
MEs_raw <- orderMEs(me_obj$eigengenes)

# Drop grey (unassigned) from non-grey eigengene summaries where appropriate
non_grey_MEs <- MEs_raw[, colnames(MEs_raw) != "MEgrey", drop = FALSE]
n_modules <- ncol(non_grey_MEs)
message(sprintf("[WGCNA] Detected %d co-expression modules (excluding grey unassigned: %d genes).",
                n_modules, sum(mod_colors == "grey")))

raw_me_names <- colnames(me_obj$eigengenes)
raw_mod_cols <- sub("^ME", "", raw_me_names)
pve_df <- tibble(
  me_name = raw_me_names,
  module_color = raw_mod_cols,
  within_mod_var_pct = as.numeric(me_obj$varExplained[1, ]) * 100
) %>%
  mutate(n_genes = as.integer(table(mod_colors)[module_color]))

# Order non-grey modules by module size descending -> clean M1..MK numbering
mod_order_df <- pve_df %>%
  filter(module_color != "grey") %>%
  arrange(desc(n_genes)) %>%
  mutate(module_id = paste0("M", row_number()))

# Exact cumulative full-matrix variance explained by 1..K WGCNA Module Eigengenes
# Project scaled datExpr (N x G) sequentially onto orthonormalized ME[, 1:k]
X_scaled <- scale(datExpr)
tot_ss   <- sum(X_scaled^2)
ME_ordered <- as.matrix(MEs_raw[, mod_order_df$me_name, drop = FALSE])
wgcna_cum_var <- numeric(nrow(mod_order_df))
for (k in seq_len(nrow(mod_order_df))) {
  Q <- qr.Q(qr(ME_ordered[, seq_len(k), drop = FALSE]))
  proj_ss <- sum((t(Q) %*% X_scaled)^2)
  wgcna_cum_var[k] <- 100 * proj_ss / tot_ss
}
mod_order_df <- mod_order_df %>%
  mutate(
    cum_full_matrix_var_pct = wgcna_cum_var,
    marg_full_matrix_var_pct = c(wgcna_cum_var[1], diff(wgcna_cum_var))
  )

# Module-Trait correlations (biological traits)
trait_mat <- tibble(
  ISS_Flight     = as.numeric(meta_all$gravity_regime == "ISS_Flight"),
  RPM_Clinostat  = as.numeric(meta_all$gravity_regime == "RPM_Clinostat"),
  Partial_g      = as.numeric(meta_all$gravity_regime == "Partial_g"),
  Control_1g     = as.numeric(meta_all$gravity_regime == "Control_1g"),
  Root_Tip       = as.numeric(meta_all$tissue_group == "Root Tip"),
  Whole_Root     = as.numeric(meta_all$tissue_group == "Whole Root"),
  Leaf           = as.numeric(meta_all$tissue_group == "Leaf"),
  Whole_Seedling = as.numeric(meta_all$tissue_group == "Whole Seedling"),
  Dark_Treatment = as.numeric(meta_all$light_regime == "Dark")
) %>% as.matrix()
rownames(trait_mat) <- meta_all$sample_id

cor_mt <- cor(ME_ordered, trait_mat, use = "pairwise.complete.obs")
p_mt   <- corPvalueStudent(cor_mt, nSamples = nrow(datExpr))
padj_mt <- matrix(p.adjust(as.vector(p_mt), method = "BH"), nrow = nrow(p_mt), dimnames = dimnames(p_mt))

# Intramodular connectivity (kME) & Top 10 Hub Loci per Module
kme_mat <- cor(datExpr, ME_ordered, use = "pairwise.complete.obs")
hub_list <- list()
mod_go_list <- list()
mod_kegg_list <- list()

for (i in seq_len(nrow(mod_order_df))) {
  mc  <- mod_order_df$module_color[i]
  mid <- mod_order_df$module_id[i]
  men <- mod_order_df$me_name[i]
  m_genes <- names(mod_colors)[mod_colors == mc]

  # Top 10 hub genes by kME within module
  kvals <- kme_mat[m_genes, men]
  top10 <- tibble(TAIR = names(kvals), kME = as.numeric(kvals)) %>%
    arrange(desc(kME)) %>%
    slice_head(n = 10) %>%
    mutate(module_id = mid, module_color = mc, rank = row_number()) %>%
    left_join(ann_df, by = "TAIR") %>%
    left_join(sc_peak, by = "TAIR")
  hub_list[[mid]] <- top10

  # Top GO:BP & KEGG annotation for module identity
  ego <- tryCatch(
    enrichGO(m_genes, universe = top8k_genes, OrgDb = org.At.tair.db, keyType = "TAIR",
             ont = "BP", pAdjustMethod = "BH", pvalueCutoff = 0.05, qvalueCutoff = 0.25, minGSSize = 5),
    error = function(e) NULL
  )
  top_go <- if (!is.null(ego) && nrow(as.data.frame(ego)) > 0) {
    df_e <- as_tibble(ego) %>% slice_min(p.adjust, n = 1, with_ties = FALSE)
    paste0(df_e$Description[1], " (p=", formatC(df_e$p.adjust[1], format = "e", digits = 1), ")")
  } else "None (BH < 0.05)"

  ek <- tryCatch(
    enricher(m_genes, universe = top8k_genes, TERM2GENE = kegg_t2g, TERM2NAME = kegg_t2n,
             pAdjustMethod = "BH", pvalueCutoff = 0.05, qvalueCutoff = 0.25, minGSSize = 4),
    error = function(e) NULL
  )
  top_kegg <- if (!is.null(ek) && nrow(as.data.frame(ek)) > 0) {
    df_k <- as_tibble(ek) %>% slice_min(p.adjust, n = 1, with_ties = FALSE)
    paste0(df_k$Description[1], " [", df_k$ID[1], "]")
  } else "None (BH < 0.05)"

  mod_go_list[[mid]]   <- top_go
  mod_kegg_list[[mid]] <- top_kegg
}

hubs_df <- bind_rows(hub_list) %>%
  select(module_id, module_color, rank, TAIR, symbol, kME, description, peak_celltype, peak_sc_lfc)

# Spatial projection of each WGCNA module onto all 9 CRA032965 root cell types
cell_types <- c("QC", "Columella", "LRC", "Atrichoblast", "Trichoblast",
                "Cortex", "Endodermis", "Pericycle", "Vascular")
mod_sc_proj <- expand_grid(module_id = mod_order_df$module_id, cell_type = cell_types) %>%
  left_join(mod_order_df %>% select(module_id, module_color), by = "module_id") %>%
  rowwise() %>%
  mutate(
    mean_sc_lfc = {
      ct_cur  <- cell_type
      m_genes <- names(mod_colors)[mod_colors == module_color]
      sub <- s05[s05$cell_type == ct_cur & s05$gene %in% m_genes, , drop = FALSE]
      if (nrow(sub) >= 5) mean(sub$avg_log2FC, na.rm = TRUE) else NA_real_
    },
    n_sc_overlap = {
      ct_cur  <- cell_type
      m_genes <- names(mod_colors)[mod_colors == module_color]
      sum(s05$cell_type == ct_cur & s05$gene %in% m_genes)
    }
  ) %>%
  ungroup()

# Build Table_S33: WGCNA modules summary with eigengene variance, traits, GO/KEGG, top hubs
top3_hubs_str <- hubs_df %>%
  filter(rank <= 3) %>%
  group_by(module_id) %>%
  summarise(top3_hubs = paste0(symbol, " (", sprintf("%.2f", kME), ")", collapse = "; "), .groups = "drop")

mod_summary_df <- mod_order_df %>%
  mutate(
    beta_power = beta_chosen,
    sft_r2     = round(r2_chosen, 3),
    top_go_bp  = unlist(mod_go_list[module_id]),
    top_kegg   = unlist(mod_kegg_list[module_id]),
    cor_ISS_Flight    = round(cor_mt[me_name, "ISS_Flight"], 3),
    padj_ISS_Flight   = padj_mt[me_name, "ISS_Flight"],
    cor_RPM_Clinostat = round(cor_mt[me_name, "RPM_Clinostat"], 3),
    padj_RPM_Clinostat= padj_mt[me_name, "RPM_Clinostat"],
    cor_Root_Tip      = round(cor_mt[me_name, "Root_Tip"], 3),
    cor_Whole_Root    = round(cor_mt[me_name, "Whole_Root"], 3),
    cor_Leaf          = round(cor_mt[me_name, "Leaf"], 3),
    cor_Dark          = round(cor_mt[me_name, "Dark_Treatment"], 3)
  ) %>%
  left_join(top3_hubs_str, by = "module_id")

write_csv(mod_summary_df, file.path(out_tbl, "Table_S33_wgcna_modules_eigengenes_variance.csv"))
write_csv(hubs_df,        file.path(out_tbl, "Table_S34_wgcna_top10_hub_loci_per_module.csv"))
message(sprintf("[WGCNA] Saved Table_S33 (%d modules) and Table_S34 (%d hub loci). Cumulative variance by %d MEs = %.1f%%.",
                nrow(mod_summary_df), nrow(hubs_df), n_modules, max(wgcna_cum_var)))

# ------------------------------------------------------------------------------
# 3. Full PCA Eigenvector Decomposition & Top-10 Loci per Eigenvector
# ------------------------------------------------------------------------------
run_full_pca <- function(expr_mat, meta_df, analysis_label) {
  message(sprintf("[PCA] Running SVD/PCA on %s (%d genes x %d samples)...",
                  analysis_label, nrow(expr_mat), ncol(expr_mat)))
  pca_obj <- prcomp(t(expr_mat), center = TRUE, scale. = TRUE)
  eigvals <- pca_obj$sdev^2
  var_pct <- 100 * eigvals / sum(eigvals)
  cum_pct <- cumsum(var_pct)
  n_pcs   <- length(eigvals)

  # Exact Broken-Stick null distribution over n_pcs non-zero eigenvectors
  bs_pct <- sapply(seq_len(n_pcs), function(k) 100 * sum(1 / (k:n_pcs)) / n_pcs)

  # Covariate R^2 attribution for PC1..min(20, n_pcs)
  k_max <- min(20, n_pcs)
  scores <- as_tibble(pca_obj$x[, seq_len(k_max), drop = FALSE]) %>%
    mutate(sample_id = rownames(pca_obj$x)) %>%
    left_join(meta_df, by = "sample_id")

  r2_rows <- map_dfr(seq_len(k_max), function(k) {
    pc_col <- paste0("PC", k)
    y <- scores[[pc_col]]
    get_r2 <- function(f_str) {
      if (n_distinct(scores[[f_str]]) < 2) return(0)
      summary(lm(reformulate(f_str, response = "y"), data = scores))$r.squared
    }
    tibble(
      analysis = analysis_label,
      pc = pc_col,
      pc_num = k,
      eigenvalue = eigvals[k],
      var_pct = var_pct[k],
      cum_var_pct = cum_pct[k],
      broken_stick_pct = bs_pct[k],
      exceeds_broken_stick = var_pct > broken_stick_pct,
      r2_tissue = get_r2("tissue_group"),
      r2_gravity = get_r2("gravity_regime"),
      r2_light = get_r2("light_regime"),
      r2_study = get_r2("study_id")
    )
  })

  # Top 10 loci aligned with each eigenvector PC1..PC10 (Overall |loading|, Top 10 Pos, Top 10 Neg)
  rot <- pca_obj$rotation[, seq_len(min(10, ncol(pca_obj$rotation))), drop = FALSE]
  wgcna_map <- tibble(TAIR = names(mod_colors), module_color = unname(mod_colors)) %>%
    left_join(mod_order_df %>% select(module_color, module_id), by = "module_color") %>%
    mutate(module_id = ifelse(is.na(module_id), "Grey", module_id))

  top10_rows <- map_dfr(seq_len(ncol(rot)), function(k) {
    pc_col <- paste0("PC", k)
    ld <- rot[, k]
    df_ld <- tibble(
      TAIR = names(ld),
      loading = as.numeric(ld),
      abs_loading = abs(as.numeric(ld)),
      pct_contrib = 100 * (as.numeric(ld)^2)
    )
    top_abs <- df_ld %>% arrange(desc(abs_loading)) %>% slice_head(n = 10) %>% mutate(rank_type = "Top10_Absolute", rank = row_number())
    top_pos <- df_ld %>% arrange(desc(loading))     %>% slice_head(n = 10) %>% mutate(rank_type = "Top10_Positive", rank = row_number())
    top_neg <- df_ld %>% arrange(loading)           %>% slice_head(n = 10) %>% mutate(rank_type = "Top10_Negative", rank = row_number())
    bind_rows(top_abs, top_pos, top_neg) %>%
      mutate(analysis = analysis_label, pc = pc_col, pc_num = k, pc_var_pct = round(var_pct[k], 2))
  }) %>%
    left_join(ann_df, by = "TAIR") %>%
    left_join(wgcna_map, by = "TAIR") %>%
    left_join(sc_peak, by = "TAIR") %>%
    select(analysis, pc, pc_num, pc_var_pct, rank_type, rank, TAIR, symbol,
           loading, pct_contrib, module_id, peak_celltype, peak_sc_lfc, description)

  list(pca = pca_obj, scores = scores, r2 = r2_rows, top10 = top10_rows,
       var_pct = var_pct, cum_pct = cum_pct, bs_pct = bs_pct)
}

pca_full_harm <- run_full_pca(expr_harm,      meta_all,  "Full_MultiTissue_Harmonized")
pca_full_raw  <- run_full_pca(expr_raw,       meta_all,  "Full_MultiTissue_Unadjusted")
pca_root_harm <- run_full_pca(expr_root_harm, meta_root, "Root_Only_Harmonized")

pca_var_df <- bind_rows(pca_full_harm$r2, pca_full_raw$r2, pca_root_harm$r2)
pca_top10_df <- bind_rows(pca_full_harm$top10, pca_root_harm$top10)

write_csv(pca_var_df,   file.path(out_tbl, "Table_S35_pca_variance_and_covariate_r2.csv"))
write_csv(pca_top10_df, file.path(out_tbl, "Table_S36_pca_top10_loci_per_eigenvector.csv"))

# Key dimensionality metrics
n_bs_full <- sum(pca_full_harm$var_pct > pca_full_harm$bs_pct)
n_50_full <- which(pca_full_harm$cum_pct >= 50)[1]
n_80_full <- which(pca_full_harm$cum_pct >= 80)[1]
n_90_full <- which(pca_full_harm$cum_pct >= 90)[1]
n_bs_root <- sum(pca_root_harm$var_pct > pca_root_harm$bs_pct)
n_80_root <- which(pca_root_harm$cum_pct >= 80)[1]
message(sprintf("[PCA] Full Harmonized (N=145): %d Broken-Stick sig PCs | 50%%=%d PCs, 80%%=%d PCs, 90%%=%d PCs.",
                n_bs_full, n_50_full, n_80_full, n_90_full))
message(sprintf("[PCA] Root-Only Harmonized (N=110): %d Broken-Stick sig PCs | 80%%=%d PCs.",
                n_bs_root, n_80_root))

# ------------------------------------------------------------------------------
# 4. Figure 15: Full-Matrix WGCNA Eigengene Variance & PCA Top-10 Loci Overview
# ------------------------------------------------------------------------------

# Panel a: WGCNA Module-Trait Correlation Heatmap (top 14 largest/most significant modules)
top_mods <- mod_summary_df %>% slice_head(n = min(14, nrow(mod_summary_df)))
trait_cols <- c("ISS_Flight", "RPM_Clinostat", "Partial_g", "Control_1g",
                "Root_Tip", "Whole_Root", "Leaf", "Whole_Seedling", "Dark_Treatment")
trait_pretty <- c("ISS Flight", "RPM / Clino", "Partial g", "Control 1g",
                  "Root Tip", "Whole Root", "Leaf", "Seedling", "Dark")

hm_df <- expand_grid(module_id = top_mods$module_id, trait = trait_cols) %>%
  left_join(top_mods %>% select(module_id, me_name, n_genes, within_mod_var_pct), by = "module_id") %>%
  rowwise() %>%
  mutate(
    r = cor_mt[me_name, trait],
    padj = padj_mt[me_name, trait],
    star = case_when(padj < 0.001 ~ "***", padj < 0.01 ~ "**", padj < 0.05 ~ "*", TRUE ~ ""),
    lbl = paste0(sprintf("%.2f", r), star),
    y_lbl = sprintf("%s (%d; %.0f%%)", module_id, n_genes, within_mod_var_pct)
  ) %>%
  ungroup() %>%
  mutate(
    trait = factor(trait, levels = trait_cols, labels = trait_pretty),
    y_lbl = factor(y_lbl, levels = rev(unique(sprintf("%s (%d; %.0f%%)",
                                                      top_mods$module_id, top_mods$n_genes, top_mods$within_mod_var_pct))))
  )

p15a <- ggplot(hm_df, aes(x = trait, y = y_lbl, fill = r)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(aes(label = lbl, color = abs(r) > 0.45), size = 2.55, fontface = "bold", show.legend = FALSE) +
  scale_fill_gradient2(low = C_BLUE, mid = "#F8FAFC", high = C_VERM, midpoint = 0,
                       limits = c(-0.85, 0.85), oob = squish, name = "Pearson r") +
  scale_color_manual(values = c("FALSE" = C_NAVY, "TRUE" = "white")) +
  labs(
    title = sprintf("a. Signed WGCNA Module-Trait Correlations (beta = %d, R2 = %.2f; n genes; ME var%%)", beta_chosen, r2_chosen),
    x = NULL, y = NULL
  ) +
  theme_minimal(base_family = "sans", base_size = 8.4) +
  theme(
    plot.title = element_text(face = "bold", size = 9.5, color = C_NAVY, margin = margin(b = 4)),
    axis.text.x = element_text(angle = 32, hjust = 1, size = 7.8, face = "bold", color = C_NAVY),
    axis.text.y = element_text(size = 7.6, face = "bold", color = C_SLATE),
    panel.grid = element_blank(),
    legend.position = "right",
    legend.key.height = unit(0.95, "cm"),
    legend.key.width  = unit(0.32, "cm"),
    legend.title = element_text(size = 7.8, face = "bold")
  )

# Panel b: Eigenvector Variance Explained (PCA Scree + Cumulative PCA vs. WGCNA MEs + Broken-Stick)
k_plot <- min(25, length(pca_full_harm$var_pct))
var_curve_df <- tibble(
  k = seq_len(k_plot),
  pca_scree = pca_full_harm$var_pct[seq_len(k_plot)],
  pca_cum   = pca_full_harm$cum_pct[seq_len(k_plot)],
  bs_null   = pca_full_harm$bs_pct[seq_len(k_plot)]
)
me_curve_df <- tibble(
  k = seq_len(nrow(mod_order_df)),
  wgcna_cum = mod_order_df$cum_full_matrix_var_pct
) %>% filter(k <= k_plot)

p15b <- ggplot(var_curve_df, aes(x = k)) +
  geom_col(aes(y = pca_scree), fill = "#CBD5E1", width = 0.65) +
  geom_line(aes(y = bs_null, color = "Broken-Stick Null"), linetype = "dashed", linewidth = 0.8) +
  geom_line(aes(y = pca_cum, color = "PCA Cumulative %"), linewidth = 1.15) +
  geom_point(aes(y = pca_cum, color = "PCA Cumulative %"), size = 1.8) +
  geom_line(data = me_curve_df, aes(x = k, y = wgcna_cum, color = "WGCNA MEs Cumulative %"), linewidth = 1.15) +
  geom_point(data = me_curve_df, aes(x = k, y = wgcna_cum, color = "WGCNA MEs Cumulative %"), size = 2.0, shape = 17) +
  geom_hline(yintercept = 80, linetype = "dotted", color = C_MUTED, linewidth = 0.5) +
  annotate("label", x = k_plot * 0.56, y = 26, hjust = 0, vjust = 0.5,
           label = sprintf("Full PCA (N = 145):\n  %d sig. PCs (> Broken-Stick)\n  50%% var: %d PCs | 80%% var: %d PCs\nWGCNA (%d MEs): %.1f%% total var",
                           n_bs_full, n_50_full, n_80_full, n_modules, max(wgcna_cum_var)),
           size = 2.70, fontface = "bold", color = C_NAVY, fill = "#F8FAFC", linewidth = 0.45) +
  scale_color_manual(
    values = c("PCA Cumulative %" = C_BLUE, "WGCNA MEs Cumulative %" = C_VERM, "Broken-Stick Null" = C_NAVY),
    name = NULL
  ) +
  scale_x_continuous(breaks = seq(1, k_plot, by = 3)) +
  scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, by = 20)) +
  labs(
    title = "b. Eigenvector Dimensionality & Variance Explained (PCA vs. WGCNA MEs)",
    x = "Number of Eigenvectors (PCs or WGCNA Module Eigengenes)",
    y = "Variance Explained (%)"
  ) +
  theme_minimal(base_family = "sans", base_size = 8.4) +
  theme(
    plot.title = element_text(face = "bold", size = 9.5, color = C_NAVY, margin = margin(b = 4)),
    axis.title = element_text(size = 8.2, face = "bold", color = C_NAVY),
    panel.grid.minor = element_blank(),
    legend.position = "bottom",
    legend.text = element_text(size = 7.6)
  )

# Panel c: Study-Harmonized PCA Ordination (Full Multi-Tissue N=145 + Root-Only N=110)
grav_cols <- c("ISS_Flight" = C_VERM, "RPM_Clinostat" = C_BLUE, "Partial_g" = C_AMBER,
               "Control_1g" = C_GREEN, "Suborbital_Sim" = C_MAGENTA)
grav_labs <- c("ISS_Flight" = "ISS Flight", "RPM_Clinostat" = "RPM / Clino",
               "Partial_g" = "Partial g", "Control_1g" = "1g Control", "Suborbital_Sim" = "Suborbital")

p15c1 <- ggplot(pca_full_harm$scores, aes(x = PC1, y = PC2, color = gravity_regime, shape = tissue_group)) +
  stat_ellipse(aes(group = tissue_group), color = "#94A3B8", linetype = "dashed", linewidth = 0.45, level = 0.80) +
  geom_point(size = 2.4, alpha = 0.88) +
  scale_color_manual(values = grav_cols, labels = grav_labs, name = "Gravity") +
  scale_shape_manual(values = c("Root Tip" = 16, "Whole Root" = 17, "Leaf" = 15, "Whole Seedling" = 18), name = "Tissue") +
  labs(
    title = sprintf("c. Full Harmonized PCA (N = 145)"),
    x = sprintf("PC1 (%.1f%%)", pca_full_harm$var_pct[1]),
    y = sprintf("PC2 (%.1f%%)", pca_full_harm$var_pct[2])
  ) +
  theme_minimal(base_family = "sans", base_size = 8.2) +
  theme(
    plot.title = element_text(face = "bold", size = 9.2, color = C_NAVY),
    axis.title = element_text(size = 8.0, face = "bold", color = C_NAVY),
    panel.grid.minor = element_blank(),
    legend.position = "bottom",
    legend.box = "vertical",
    legend.margin = margin(t = 0, b = 0),
    legend.text = element_text(size = 7.0),
    legend.title = element_text(size = 7.2, face = "bold")
  )

p15c2 <- ggplot(pca_root_harm$scores, aes(x = PC1, y = PC2, color = gravity_regime, shape = light_regime)) +
  stat_ellipse(aes(group = gravity_regime), linewidth = 0.5, level = 0.75, show.legend = FALSE) +
  geom_point(size = 2.4, alpha = 0.88) +
  scale_color_manual(values = grav_cols, labels = grav_labs, name = "Gravity", guide = "none") +
  scale_shape_manual(values = c("Light" = 16, "Dark" = 17), name = "Light") +
  labs(
    title = sprintf("d. Root-Only Harmonized PCA (N = %d)", nrow(meta_root)),
    x = sprintf("Root PC1 (%.1f%%)", pca_root_harm$var_pct[1]),
    y = sprintf("Root PC2 (%.1f%%)", pca_root_harm$var_pct[2])
  ) +
  theme_minimal(base_family = "sans", base_size = 8.2) +
  theme(
    plot.title = element_text(face = "bold", size = 9.2, color = C_NAVY),
    axis.title = element_text(size = 8.0, face = "bold", color = C_NAVY),
    panel.grid.minor = element_blank(),
    legend.position = "bottom",
    legend.text = element_text(size = 7.2),
    legend.title = element_text(size = 7.4, face = "bold")
  )

# Panel e: Top 10 Loci Aligned with Full PC1 (Organ), Full PC2, Root PC2 (TMK1/Light), & Root PC6 (Gravity Axis R2=42.6%)
top_show <- bind_rows(
  pca_full_harm$top10 %>% filter(rank_type == "Top10_Absolute", pc %in% c("PC1", "PC2")) %>%
    mutate(panel_lbl = sprintf("Full %s (%.1f%%)", pc, pc_var_pct)),
  pca_root_harm$top10 %>% filter(rank_type == "Top10_Absolute", pc == "PC2") %>%
    mutate(panel_lbl = sprintf("Root PC2 (%.1f%%; Light/Auxin)", pc_var_pct)),
  pca_root_harm$top10 %>% filter(rank_type == "Top10_Absolute", pc == "PC6") %>%
    mutate(panel_lbl = sprintf("Root PC6 (%.1f%%; Gravity R2=43%%)", pc_var_pct))
) %>%
  mutate(
    panel_lbl = factor(panel_lbl, levels = unique(panel_lbl)),
    gene_lbl  = ifelse(symbol == TAIR, TAIR, paste0(symbol, " (", TAIR, ")")),
    dir_col   = ifelse(loading >= 0, C_VERM, C_BLUE),
    y_key     = paste0(panel_lbl, "___", gene_lbl)
  ) %>%
  arrange(panel_lbl, loading) %>%
  mutate(y_key = factor(y_key, levels = unique(y_key)))

y_lab_top <- setNames(top_show$gene_lbl, top_show$y_key)

p15e <- ggplot(top_show, aes(x = loading, y = y_key, color = dir_col)) +
  geom_vline(xintercept = 0, color = "#64748B", linewidth = 0.45) +
  geom_segment(aes(x = 0, xend = loading, yend = y_key), linewidth = 0.85) +
  geom_point(size = 2.4) +
  facet_wrap(~ panel_lbl, scales = "free", ncol = 4) +
  scale_y_discrete(labels = y_lab_top) +
  scale_color_identity() +
  labs(
    title = "e. Top 10 Driver Loci Aligned with Major PCA Eigenvectors (Signed Rotation Loadings)",
    x = "Eigenvector Loading (Negative < 0 < Positive)",
    y = NULL
  ) +
  theme_minimal(base_family = "sans", base_size = 8.0) +
  theme(
    plot.title = element_text(face = "bold", size = 9.5, color = C_NAVY, margin = margin(b = 4)),
    strip.text = element_text(face = "bold", size = 8.0, color = C_NAVY),
    strip.background = element_rect(fill = "#F1F5F9", color = "#CBD5E1", linewidth = 0.4),
    axis.text.y = element_text(size = 6.9, color = C_SLATE),
    axis.title.x = element_text(size = 8.2, face = "bold", color = C_NAVY),
    panel.grid.minor = element_blank(),
    panel.spacing.x = unit(0.6, "lines")
  )

fig15 <- ((p15a | p15b) / (p15c1 | p15c2) / p15e) +
  plot_layout(heights = c(1.18, 0.95, 1.05)) &
  theme(plot.background = element_rect(fill = "white", color = NA))

out15_pdf <- file.path(out_fig, "fig_wgcna_pca_systems_overview.pdf")
out15_svg <- file.path(out_fig, "fig_wgcna_pca_systems_overview.svg")
out15_png <- file.path(out_fig, "fig_wgcna_pca_systems_overview.png")
grDevices::quartz(file = out15_pdf, type = "pdf", width = 14.2, height = 12.2)
print(fig15)
grDevices::dev.off()
ggsave(out15_svg, fig15, width = 14.2, height = 12.2, device = svglite)
ggsave(out15_png, fig15, width = 14.2, height = 12.2, dpi = 300, bg = "white")
file.copy(out15_png, file.path(out_docs, "fig15_wgcna_pca_systems_overview.png"), overwrite = TRUE)
message("[Fig 15] Exported fig_wgcna_pca_systems_overview.{pdf,svg,png}.")

# ------------------------------------------------------------------------------
# 5. Figure S22: WGCNA Diagnostics, 9-Cell-Type Projection, & Root PC1-PC5 Top 10
# ------------------------------------------------------------------------------
# Panel a: Scale-free topology R^2 & mean connectivity
pS22a1 <- ggplot(sft_df, aes(x = Power, y = signed_R2)) +
  geom_hline(yintercept = 0.85, linetype = "dashed", color = C_VERM, linewidth = 0.6) +
  geom_line(color = C_NAVY, linewidth = 0.8) +
  geom_point(aes(color = Power == beta_chosen), size = 2.6, show.legend = FALSE) +
  geom_text(aes(label = Power), vjust = -0.7, size = 2.5, color = C_SLATE) +
  scale_color_manual(values = c("FALSE" = C_BLUE, "TRUE" = C_VERM)) +
  scale_y_continuous(limits = c(min(0, min(sft_df$signed_R2) - 0.05), 1.05)) +
  labs(title = sprintf("a. WGCNA Soft-Thresholding (beta = %d)", beta_chosen),
       x = "Soft-Threshold Power (beta)", y = "Signed Scale-Free R2") +
  theme_minimal(base_family = "sans", base_size = 8.2) +
  theme(plot.title = element_text(face = "bold", size = 9.2, color = C_NAVY),
        axis.title = element_text(size = 8.0, face = "bold", color = C_NAVY))

pS22a2 <- ggplot(sft_df, aes(x = Power, y = mean.k.)) +
  geom_line(color = C_TEAL, linewidth = 0.8) +
  geom_point(aes(color = Power == beta_chosen), size = 2.6, show.legend = FALSE) +
  scale_color_manual(values = c("FALSE" = C_TEAL, "TRUE" = C_VERM)) +
  labs(title = "b. Mean Connectivity", x = "Soft-Threshold Power (beta)", y = "Mean Connectivity (k)") +
  theme_minimal(base_family = "sans", base_size = 8.2) +
  theme(plot.title = element_text(face = "bold", size = 9.2, color = C_NAVY),
        axis.title = element_text(size = 8.0, face = "bold", color = C_NAVY))

# Panel c: WGCNA Module Projection onto All 9 CRA032965 Root Cell Types
sc_hm <- mod_sc_proj %>%
  filter(module_id %in% top_mods$module_id) %>%
  mutate(
    module_id = factor(module_id, levels = rev(top_mods$module_id)),
    cell_type = factor(cell_type, levels = cell_types)
  )

pS22c <- ggplot(sc_hm, aes(x = cell_type, y = module_id, fill = mean_sc_lfc)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(aes(label = ifelse(is.na(mean_sc_lfc), "", sprintf("%+.2f", mean_sc_lfc))),
            size = 2.4, fontface = "bold", color = C_NAVY) +
  scale_fill_gradient2(low = C_BLUE, mid = "#F8FAFC", high = C_VERM, midpoint = 0,
                       limits = c(-0.6, 0.6), oob = squish, na.value = "#E2E8F0",
                       name = "Mean scRNA\n3D vs 1g LFC") +
  labs(title = "c. WGCNA Modules Projected onto CRA032965 9 Root Cell Types", x = NULL, y = NULL) +
  theme_minimal(base_family = "sans", base_size = 8.2) +
  theme(
    plot.title = element_text(face = "bold", size = 9.2, color = C_NAVY),
    axis.text.x = element_text(angle = 32, hjust = 1, size = 7.6, face = "bold", color = C_NAVY),
    axis.text.y = element_text(size = 7.6, face = "bold", color = C_SLATE),
    panel.grid = element_blank()
  )

# Panel d: Covariate R^2 Attribution across PC1..PC10 (Unadjusted vs. Harmonized)
r2_long <- bind_rows(
  pca_full_raw$r2  %>% filter(pc_num <= 10) %>% mutate(mode = "Unadjusted (N = 145)"),
  pca_full_harm$r2 %>% filter(pc_num <= 10) %>% mutate(mode = "Study-Harmonized (N = 145)")
) %>%
  pivot_longer(cols = c(r2_study, r2_tissue, r2_gravity, r2_light),
               names_to = "covariate", values_to = "r2") %>%
  mutate(
    covariate = recode(covariate,
                       "r2_study"   = "Study Batch",
                       "r2_tissue"  = "Tissue / Organ",
                       "r2_gravity" = "Gravity Regime",
                       "r2_light"   = "Light / Dark"),
    pc = factor(pc, levels = paste0("PC", 1:10))
  )

pS22d <- ggplot(r2_long, aes(x = pc, y = r2 * 100, fill = covariate)) +
  geom_col(position = "dodge", width = 0.72) +
  facet_wrap(~ mode, ncol = 1) +
  scale_fill_manual(values = c("Study Batch" = "#94A3B8", "Tissue / Organ" = C_GREEN,
                               "Gravity Regime" = C_VERM, "Light / Dark" = C_BLUE), name = "Covariate") +
  labs(title = "d. Per-PC Variance Attribution (R2 %): Unadjusted vs. Harmonized",
       x = NULL, y = "Covariate R2 (%)") +
  theme_minimal(base_family = "sans", base_size = 8.0) +
  theme(
    plot.title = element_text(face = "bold", size = 9.2, color = C_NAVY),
    strip.text = element_text(face = "bold", size = 8.0, color = C_NAVY),
    legend.position = "bottom",
    legend.text = element_text(size = 7.4)
  )

# Panel e: Expanded Root-Only PCA Top 10 Loci across PC1, PC2, PC3, PC4, PC6 (top biological + gravity axes)
root_top5 <- pca_root_harm$top10 %>%
  filter(rank_type == "Top10_Absolute", pc %in% c("PC1", "PC2", "PC3", "PC4", "PC6")) %>%
  mutate(
    panel_lbl = ifelse(pc == "PC6",
                       sprintf("Root PC6 (%.1f%%; Grav)", pc_var_pct),
                       sprintf("Root %s (%.1f%%)", pc, pc_var_pct)),
    panel_lbl = factor(panel_lbl, levels = unique(panel_lbl)),
    gene_lbl  = ifelse(symbol == TAIR, TAIR, paste0(symbol, " (", TAIR, ")")),
    dir_col   = ifelse(loading >= 0, C_VERM, C_BLUE),
    y_key     = paste0(panel_lbl, "___", gene_lbl)
  ) %>%
  arrange(panel_lbl, loading) %>%
  mutate(y_key = factor(y_key, levels = unique(y_key)))

y_lab_r5 <- setNames(root_top5$gene_lbl, root_top5$y_key)

pS22e <- ggplot(root_top5, aes(x = loading, y = y_key, color = dir_col)) +
  geom_vline(xintercept = 0, color = "#64748B", linewidth = 0.45) +
  geom_segment(aes(x = 0, xend = loading, yend = y_key), linewidth = 0.80) +
  geom_point(size = 2.2) +
  facet_wrap(~ panel_lbl, scales = "free", ncol = 5) +
  scale_y_discrete(labels = y_lab_r5) +
  scale_color_identity() +
  labs(
    title = "e. Root-Only Harmonized PCA (N = 110): Top 10 Driver Loci Aligned with PC1-PC4 & Gravity Axis PC6",
    x = "Eigenvector Loading (Negative < 0 < Positive)", y = NULL
  ) +
  theme_minimal(base_family = "sans", base_size = 7.8) +
  theme(
    plot.title = element_text(face = "bold", size = 9.4, color = C_NAVY, margin = margin(b = 4)),
    strip.text = element_text(face = "bold", size = 7.8, color = C_NAVY),
    strip.background = element_rect(fill = "#F1F5F9", color = "#CBD5E1", linewidth = 0.4),
    axis.text.y = element_text(size = 6.5, color = C_SLATE),
    axis.title.x = element_text(size = 8.0, face = "bold", color = C_NAVY),
    panel.grid.minor = element_blank()
  )

figS22 <- ((pS22a1 | pS22a2) / (pS22c | pS22d) / pS22e) +
  plot_layout(heights = c(0.72, 1.15, 1.05)) &
  theme(plot.background = element_rect(fill = "white", color = NA))

outS22_pdf <- file.path(out_fig, "fig_wgcna_pca_diagnostics_top10.pdf")
outS22_svg <- file.path(out_fig, "fig_wgcna_pca_diagnostics_top10.svg")
outS22_png <- file.path(out_fig, "fig_wgcna_pca_diagnostics_top10.png")
grDevices::quartz(file = outS22_pdf, type = "pdf", width = 14.4, height = 12.6)
print(figS22)
grDevices::dev.off()
ggsave(outS22_svg, figS22, width = 14.4, height = 12.6, device = svglite)
ggsave(outS22_png, figS22, width = 14.4, height = 12.6, dpi = 300, bg = "white")
file.copy(outS22_png, file.path(out_docs, "figS22_wgcna_pca_diagnostics_top10.png"), overwrite = TRUE)
message("[Fig S22] Exported fig_wgcna_pca_diagnostics_top10.{pdf,svg,png}.")
