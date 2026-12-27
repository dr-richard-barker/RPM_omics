#!/usr/bin/env Rscript
# Map conserved bulk RPM/clinostat/spaceflight gene signatures onto CRA032965 Arabidopsis root-tip scRNA-seq
# and compute per-cell-type module score shifts, Fisher exact DEG overlaps, and LFC Spearman correlations.

suppressPackageStartupMessages({
  library(Seurat)
  library(tidyverse)
})

args <- commandArgs(trailingOnly = FALSE)
script_path <- sub("--file=", "", args[grep("--file=", args)])
integ_dir <- normalizePath(dirname(script_path))
repo_root <- normalizePath(file.path(integ_dir, ".."))

meta_path <- file.path(integ_dir, "results", "meta_analysis", "cross_study_meta_de.tsv")
std_dir <- file.path(integ_dir, "results", "standardized")
out_dir <- file.path(integ_dir, "results", "scrnaseq_scoring")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

rds_path <- file.path(repo_root, "results", "downstream", "arabidopsis_root_integrated.rds")
if (!file.exists(rds_path)) {
  candidates <- list.files(file.path(repo_root, "results"), pattern = "\\.rds$", recursive = TRUE, full.names = TRUE)
  if (length(candidates) == 0 || !file.exists(meta_path)) {
    message("[scRNA-seq Scoring] Waiting for Seurat .rds and cross_study_meta_de.tsv.")
    quit(save = "no", status = 0)
  }
  rds_path <- candidates[1]
}

message("[scRNA-seq Scoring] Loading Seurat object: ", rds_path)
seu <- readRDS(rds_path)
DefaultAssay(seu) <- if ("RNA" %in% Assays(seu)) "RNA" else DefaultAssay(seu)
meta_df <- read_tsv(meta_path, show_col_types = FALSE)

# Ensure RNA layers are joined for Seurat v5 AddModuleScore compatibility
if (inherits(seu[[DefaultAssay(seu)]], "Assay5")) {
  seu <- JoinLayers(seu)
}

# Build conserved bulk signatures (relaxed |mean_log2FC| > 0.25 if >0.5 yields too few genes)
pick_sig <- function(dir_sign, min_n = 15) {
  for (thr in c(0.5, 0.25, 0.0)) {
    g <- meta_df %>%
      filter(k >= 2, stouffer_padj < 0.05, concordance == 1, n_nominal >= 2,
             sign(stouffer_z) == dir_sign, abs(mean_log2FC) >= thr) %>%
      pull(gene_id) %>%
      intersect(rownames(seu))
    if (length(g) >= min_n) return(list(genes = g, lfc_thr = thr))
  }
  list(genes = character(0), lfc_thr = NA_real_)
}

up_sig <- pick_sig(1)
dn_sig <- pick_sig(-1)
message(sprintf("[scRNA-seq Scoring] Conserved signatures mapped to scRNA-seq: Up = %d (|LFC|>=%.2f), Down = %d (|LFC|>=%.2f)",
                length(up_sig$genes), up_sig$lfc_thr, length(dn_sig$genes), dn_sig$lfc_thr))

if (length(up_sig$genes) >= 5) {
  seu <- AddModuleScore(seu, features = list(up_sig$genes), name = "Conserved_RPM_Up", seed = 42)
}
if (length(dn_sig$genes) >= 5) {
  seu <- AddModuleScore(seu, features = list(dn_sig$genes), name = "Conserved_RPM_Down", seed = 42)
}

score_cols <- grep("^Conserved_RPM_", colnames(seu@meta.data), value = TRUE)
cell_df <- seu@meta.data %>%
  as_tibble(rownames = "cell_id") %>%
  select(cell_id, any_of(c("condition", "seurat_clusters", "cell_type")), all_of(score_cols))
write_tsv(cell_df, file.path(out_dir, "cra032965_rpm_module_scores.tsv"))

# Summarize shift (simulated_microgravity - control) per cell type with Wilcoxon test
if (all(c("cell_type", "condition") %in% colnames(cell_df)) && length(score_cols) > 0) {
  shift_tbl <- cell_df %>%
    pivot_longer(all_of(score_cols), names_to = "signature", values_to = "score") %>%
    group_by(cell_type, signature) %>%
    summarise(
      mean_CK = mean(score[condition == "control"], na.rm = TRUE),
      mean_3D = mean(score[condition == "simulated_microgravity"], na.rm = TRUE),
      delta_3D_minus_CK = mean_3D - mean_CK,
      n_CK = sum(condition == "control"),
      n_3D = sum(condition == "simulated_microgravity"),
      wilcox_p = tryCatch(
        wilcox.test(score[condition == "simulated_microgravity"], score[condition == "control"])$p.value,
        error = function(e) NA_real_
      ),
      .groups = "drop"
    ) %>%
    mutate(wilcox_padj = p.adjust(wilcox_p, method = "BH")) %>%
    arrange(signature, desc(delta_3D_minus_CK))
  write_tsv(shift_tbl, file.path(out_dir, "module_score_shifts_by_celltype.tsv"))
  print(shift_tbl)

  p_mod <- ggplot(shift_tbl, aes(x = reorder(cell_type, delta_3D_minus_CK), y = delta_3D_minus_CK, fill = signature)) +
    geom_col(position = position_dodge(width = 0.75), width = 0.7) +
    geom_hline(yintercept = 0, linewidth = 0.4, colour = "grey30") +
    coord_flip() +
    labs(
      title = "Conserved Bulk Altered-Gravity Module Score Shift in CRA032965 Root scRNA-seq",
      subtitle = "Delta = mean(Col_3D) - mean(Col_CK)",
      x = "Root Cell Type",
      y = "Mean Module Score Shift"
    ) +
    theme_bw(base_size = 11) +
    theme(legend.position = "bottom")
  ggsave(file.path(out_dir, "module_scores_by_celltype.pdf"), p_mod, width = 8, height = 5)
  ggsave(file.path(out_dir, "module_scores_by_celltype.png"), p_mod, width = 8, height = 5, dpi = 200)
}

# Compare standardized bulk contrasts directly to CRA032965 global & cell-type scRNA-seq DEGs
global_deg_path <- file.path(repo_root, "results", "downstream", "global_degs_3D_vs_CK.csv")
cell_deg_path <- file.path(repo_root, "results", "downstream", "celltype_degs_3D_vs_CK.csv")

if (file.exists(global_deg_path)) {
  sc_glob <- read_csv(global_deg_path, show_col_types = FALSE) %>%
    transmute(gene_id = gene, sc_lfc = avg_log2FC, sc_padj = p_val_adj)
  std_files <- list.files(std_dir, pattern = "\\.csv$", full.names = TRUE)

  cor_rows <- map_dfr(std_files, function(f) {
    bdf <- read_csv(f, show_col_types = FALSE)
    j <- inner_join(bdf, sc_glob, by = "gene_id")
    ct <- cor.test(j$log2FoldChange, j$sc_lfc, method = "spearman", exact = FALSE)
    sig_sc <- j$sc_padj < 0.05 & abs(j$sc_lfc) > 0.25
    sig_bk <- !is.na(j$padj) & j$padj < 0.05
    ov <- sum(sig_sc & sig_bk)
    conc <- if (ov > 0) mean(sign(j$log2FoldChange[sig_sc & sig_bk]) == sign(j$sc_lfc[sig_sc & sig_bk])) else NA_real_
    tibble(
      bulk_study = paste(unique(bdf$study_id), unique(bdf$contrast), unique(bdf$assay_layer), sep = "|"),
      n_shared_genes = nrow(j),
      spearman_rho = unname(ct$estimate),
      spearman_p = ct$p.value,
      n_both_sig = ov,
      same_dir_frac = conc
    )
  })
  write_tsv(cor_rows, file.path(out_dir, "bulk_vs_scrnaseq_global_concordance.tsv"))
  message("[scRNA-seq Scoring] Bulk vs scRNA-seq global DEG concordance:")
  print(cor_rows)

  p_cor <- ggplot(cor_rows, aes(x = reorder(bulk_study, spearman_rho), y = spearman_rho, fill = spearman_rho > 0)) +
    geom_col(width = 0.65, show.legend = FALSE) +
    geom_hline(yintercept = 0, linewidth = 0.4) +
    coord_flip() +
    scale_fill_manual(values = c("TRUE" = "#2b8cbe", "FALSE" = "#d95f0e")) +
    labs(
      title = "Spearman LFC Correlation: Bulk Studies vs CRA032965 scRNA-seq (Global 3D vs CK)",
      x = NULL, y = "Spearman rho"
    ) +
    theme_bw(base_size = 11)
  ggsave(file.path(out_dir, "bulk_vs_scrnaseq_spearman.pdf"), p_cor, width = 8, height = 4.2)
  ggsave(file.path(out_dir, "bulk_vs_scrnaseq_spearman.png"), p_cor, width = 8, height = 4.2, dpi = 200)
}

if (file.exists(cell_deg_path)) {
  sc_ct <- read_csv(cell_deg_path, show_col_types = FALSE) %>%
    transmute(gene_id = gene, cell_type, sc_lfc = avg_log2FC, sc_padj = p_val_adj)
  std_files <- list.files(std_dir, pattern = "\\.csv$", full.names = TRUE)

  ct_cor <- map_dfr(std_files, function(f) {
    bdf <- read_csv(f, show_col_types = FALSE)
    lbl <- paste(unique(bdf$study_id), unique(bdf$contrast), unique(bdf$assay_layer), sep = "|")
    sc_ct %>%
      inner_join(bdf, by = "gene_id") %>%
      group_by(cell_type) %>%
      summarise(
        bulk_study = lbl,
        n_shared = n(),
        spearman_rho = cor(log2FoldChange, sc_lfc, method = "spearman", use = "complete.obs"),
        .groups = "drop"
      )
  })
  write_tsv(ct_cor, file.path(out_dir, "bulk_vs_scrnaseq_celltype_spearman.tsv"))
}

message("[scRNA-seq Scoring] Module scoring & concordance complete -> ", out_dir)
