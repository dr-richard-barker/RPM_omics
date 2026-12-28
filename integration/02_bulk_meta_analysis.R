#!/usr/bin/env Rscript
# Cross-study meta-analysis of altered-gravity responses on a common Arabidopsis TAIR10 gene space.
# Input: integration/results/standardized/*.csv (from 00_standardize_contrasts.R)
#
# Methods
#  * Signed Stouffer Z: z_i = sign(LFC_i) * qnorm(1 - p_i/2); Z = sum(z_i)/sqrt(k). Unweighted, because
#    studies differ in platform/statistics (author edgeR-style vs OSDR DESeq2) and sample sizes are similar (n=3-4).
#  * Direction concordance = |sum(sign(LFC))| / k.
#  * Only RNA-layer contrasts enter the core meta-analysis; Ribo-seq (translation) is reported alongside.
#  * Pairwise Spearman correlation of LFCs across contrasts (genes tested in both).
#  * GO BP over-representation (clusterProfiler, org.At.tair.db) for concordant meta-genes.

suppressPackageStartupMessages({
  library(tidyverse)
})

args <- commandArgs(trailingOnly = FALSE)
script_path <- sub("--file=", "", args[grep("--file=", args)])
integ_dir <- normalizePath(dirname(script_path))
std_dir <- file.path(integ_dir, "results", "standardized")
meta_out <- file.path(integ_dir, "results", "meta_analysis")
dir.create(meta_out, recursive = TRUE, showWarnings = FALSE)

std_files <- list.files(std_dir, pattern = "\\.csv$", full.names = TRUE)
if (length(std_files) < 2) {
  message("[Meta] Fewer than 2 standardized contrasts; run 00_standardize_contrasts.R first.")
  quit(save = "no", status = 0)
}

all_de <- map_dfr(std_files, read_csv, show_col_types = FALSE) %>%
  mutate(key = paste(study_id, contrast, assay_layer, sep = "|"))

inventory <- all_de %>%
  group_by(key, study_id, contrast, species_source, tissue, platform, assay_layer, stats_source) %>%
  summarise(n_genes = n(), n_padj05 = sum(padj < 0.05, na.rm = TRUE), .groups = "drop")
write_tsv(inventory, file.path(meta_out, "contrast_inventory.tsv"))
print(inventory %>% select(key, n_genes, n_padj05))

# Pairwise LFC correlation matrix
wide <- all_de %>% select(gene_id, key, log2FoldChange) %>%
  pivot_wider(names_from = key, values_from = log2FoldChange)
cor_mat <- cor(select(wide, -gene_id), method = "spearman", use = "pairwise.complete.obs")
write_tsv(as_tibble(cor_mat, rownames = "contrast"), file.path(meta_out, "lfc_spearman_matrix.tsv"))

# Core RNA-layer meta-analysis (one representative contrast per study+tissue)
# Core cross-study meta-analysis: one representative root/seedling RNA contrast per independent study.
# (Leaf and rice genotype/recovery sub-contrasts remain in contrast_inventory & lfc_spearman_matrix.)
rna <- all_de %>%
  filter(
    assay_layer == "RNA",
    tissue != "leaf",
    !(study_id == "DRA013338" & contrast != "pooled_SMG0h_vs_1g")
  ) %>%
  mutate(p_clamped = pmin(pmax(pvalue, 1e-300), 1),
         z = sign(log2FoldChange) * qnorm(p_clamped / 2, lower.tail = FALSE))

meta_res <- rna %>%
  group_by(gene_id) %>%
  summarise(
    k = n(),
    contributing = paste(key, collapse = ";"),
    mean_log2FC = mean(log2FoldChange),
    n_up_sig = sum(padj < 0.05 & log2FoldChange > 0, na.rm = TRUE),
    n_down_sig = sum(padj < 0.05 & log2FoldChange < 0, na.rm = TRUE),
    n_nominal = sum(pvalue < 0.05, na.rm = TRUE),
    concordance = abs(sum(sign(log2FoldChange))) / n(),
    stouffer_z = sum(z) / sqrt(n()),
    .groups = "drop"
  ) %>%
  mutate(stouffer_p = 2 * pnorm(-abs(stouffer_z)),
         stouffer_padj = p.adjust(stouffer_p, method = "BH")) %>%
  arrange(stouffer_padj)

# Attach translation layer (Ribo-seq) where available
ribo <- all_de %>% filter(assay_layer == "RIBO") %>%
  select(gene_id, ribo_log2FC = log2FoldChange, ribo_padj = padj)
meta_res <- meta_res %>% left_join(ribo, by = "gene_id")

write_tsv(meta_res, file.path(meta_out, "cross_study_meta_de.tsv"))

k_max <- max(meta_res$k)
# Robust core: >=2 contrasts, BH < 0.05, all same direction, and nominal p < 0.05 in >=2 independent
# studies (guards against one very deep study, e.g. CRA028515, driving the combined Z on its own).
core <- meta_res %>% filter(k >= 2, stouffer_padj < 0.05, concordance == 1, n_nominal >= 2)
write_tsv(core, file.path(meta_out, "concordant_meta_genes.tsv"))
message(sprintf("[Meta] %d genes in >=2 RNA contrasts; %d concordant meta-genes (Stouffer BH < 0.05, all same sign).",
                sum(meta_res$k >= 2), nrow(core)))

if (requireNamespace("clusterProfiler", quietly = TRUE) && requireNamespace("org.At.tair.db", quietly = TRUE)) {
  universe <- unique(rna$gene_id)
  for (dir_lbl in c("up", "down")) {
    genes <- core %>% filter(if (dir_lbl == "up") stouffer_z > 0 else stouffer_z < 0) %>% pull(gene_id)
    if (length(genes) < 10) next
    ego <- clusterProfiler::enrichGO(genes, OrgDb = org.At.tair.db::org.At.tair.db, keyType = "TAIR",
                                     ont = "BP", universe = universe, pAdjustMethod = "BH", qvalueCutoff = 0.05)
    if (!is.null(ego) && nrow(as.data.frame(ego)) > 0) {
      write_tsv(as_tibble(as.data.frame(ego)), file.path(meta_out, paste0("concordant_", dir_lbl, "_go_bp.tsv")))
      message(sprintf("[Meta] GO BP (%s): %d enriched terms; top: %s", dir_lbl, nrow(as.data.frame(ego)),
                      paste(head(as.data.frame(ego)$Description, 5), collapse = " | ")))
    }
  }
}
message("[Meta] Results -> ", meta_out)
