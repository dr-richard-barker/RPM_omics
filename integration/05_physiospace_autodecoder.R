#!/usr/bin/env Rscript
# Plant PhysioSpace cross-platform stress autodecoder across:
#   - 9 CRA032965 scRNA-seq Arabidopsis root-tip cell types (Col_3D vs Col_CK)
#   - Intact bulk altered-gravity root studies (CRA028515, CRA028542, OSD-565 Root/Leaf,
#     OSD-120 CARA Col-0 & genotype-consolidated Light/Dark, OSD-193 4d/8d, OSD-251)
# Uses JRC-COMBINE/PhysioSpaceMethods + PlantPhysioSpace (Esfahani et al. 2021, Plant Physiol.)

suppressPackageStartupMessages({
  library(org.At.tair.db)
  library(AnnotationDbi)
  library(PhysioSpaceMethods)
  library(PlantPhysioSpace)
  library(Seurat)
  library(tidyverse)
  library(patchwork)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = FALSE)
script_path <- sub("--file=", "", args[grep("--file=", args)])
integ_dir <- normalizePath(dirname(script_path))
repo_root <- normalizePath(file.path(integ_dir, ".."))

out_dir <- file.path(integ_dir, "results", "physiospace")
fig_dir <- file.path(repo_root, "latex_scrnaseq", "figures")
tab_dir <- file.path(repo_root, "latex_scrnaseq", "tables")
docs_data_dir <- file.path(repo_root, "docs", "data")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(docs_data_dir, recursive = TRUE, showWarnings = FALSE)

# 1. Build unified TAIR log2FC vectors (scRNA-seq 9 cell types + intact bulk studies)
rds_path <- file.path(repo_root, "results", "downstream", "arabidopsis_root_integrated.rds")
message("[PhysioSpace] Loading Seurat object...")
seu <- readRDS(rds_path)
DefaultAssay(seu) <- "RNA"
if (inherits(seu[["RNA"]], "Assay5")) seu <- JoinLayers(seu, assay = "RNA")

counts_mat <- LayerData(seu, assay = "RNA", layer = "counts")
meta_df <- seu@meta.data %>% as_tibble(rownames = "cell_id")
cell_types <- sort(unique(meta_df$cell_type))

compute_ct_cpm <- function(cond_label) {
  sub_meta <- meta_df %>% filter(condition == cond_label)
  m <- sapply(cell_types, function(ct) {
    cids <- sub_meta %>% filter(cell_type == ct) %>% pull(cell_id)
    v <- Matrix::rowSums(counts_mat[, cids, drop = FALSE])
    1e6 * v / max(sum(v), 1)
  })
  rownames(m) <- rownames(counts_mat)
  m
}

cpm_ck <- compute_ct_cpm("control")
cpm_3d <- compute_ct_cpm("simulated_microgravity")
sc_lfc <- sapply(cell_types, function(ct) log2((cpm_3d[, ct] + 1) / (cpm_ck[, ct] + 1)))
rownames(sc_lfc) <- rownames(cpm_ck)

std_dir <- file.path(integ_dir, "results", "standardized")
cara_dir <- file.path(integ_dir, "results", "cara_deconvolution", "contrasts")
cara_st_path <- file.path(integ_dir, "results", "cara_deconvolution", "cara_consolidated_light_dark_stouffer.tsv")

bulk_files <- list(
  "CRA028515_Clino3D_Root"   = file.path(std_dir, "CRA028515__ROOT_clino3D_vs_1g.csv"),
  "CRA028542_Clino3D_Ribo"   = file.path(std_dir, "CRA028542__ROOT_clino3D_vs_1g.csv"),
  "OSD-565_Clino2D_Root"     = file.path(std_dir, "OSD-565__ROOT_clino4min_vs_static.csv"),
  "OSD-565_Clino2D_Leaf"     = file.path(std_dir, "OSD-565__LEAF_clino4min_vs_static.csv"),
  "OSD-120_CARA_Col0_Light"  = file.path(std_dir, "OSD-120__CARA_Col0_Light_FLT_vs_GC.csv"),
  "OSD-120_CARA_Col0_Dark"   = file.path(std_dir, "OSD-120__CARA_Col0_Dark_FLT_vs_GC.csv"),
  "OSD-193_ISS_Root_4d"      = file.path(cara_dir, "OSD-193__Col0_Root_4d_FLT_vs_GC.csv"),
  "OSD-193_ISS_Root_8d"      = file.path(std_dir, "OSD-193__Col0_Root_8d_FLT_vs_GC.csv"),
  "OSD-251_ISS_uG_vs_1G"     = file.path(std_dir, "OSD-251__FLT_uG_vs_FLT_1G.csv")
)

bulk_dfs <- lapply(names(bulk_files), function(lbl) {
  read_csv(bulk_files[[lbl]], show_col_types = FALSE) %>%
    dplyr::select(gene_id, !!lbl := log2FoldChange)
})
bulk_joined <- reduce(bulk_dfs, full_join, by = "gene_id")

# Add genotype-consolidated CARA Light & Dark mean log2FC
cara_st <- read_tsv(cara_st_path, show_col_types = FALSE)
cara_wide <- cara_st %>%
  mutate(col = recode(contrast_group,
                      "CARA_Consolidated_Light" = "OSD-120_CARA_Consol_Light",
                      "CARA_Consolidated_Dark"  = "OSD-120_CARA_Consol_Dark")) %>%
  dplyr::select(gene_id, col, mean_log2FC) %>%
  pivot_wider(names_from = col, values_from = mean_log2FC)

sc_df <- as_tibble(sc_lfc, rownames = "gene_id")
all_lfc_df <- full_join(sc_df, bulk_joined, by = "gene_id") %>%
  full_join(cara_wide, by = "gene_id")

# 2. Map TAIR IDs to NCBI ENTREZID and collapse duplicates by mean
message("[PhysioSpace] Mapping TAIR IDs to NCBI Entrez IDs...")
tair_ids <- unique(all_lfc_df$gene_id)
entrez_map <- AnnotationDbi::mapIds(org.At.tair.db, keys = tair_ids,
                                    column = "ENTREZID", keytype = "TAIR",
                                    multiVals = "first")
mapped_df <- all_lfc_df %>%
  mutate(entrez_id = unname(entrez_map[gene_id])) %>%
  filter(!is.na(entrez_id)) %>%
  dplyr::select(-gene_id) %>%
  group_by(entrez_id) %>%
  summarise(across(everything(), ~ if (all(is.na(.x))) NA_real_ else mean(.x, na.rm = TRUE)), .groups = "drop")

input_mat <- as.matrix(mapped_df %>% dplyr::select(-entrez_id))
rownames(input_mat) <- mapped_df$entrez_id
input_mat[is.na(input_mat)] <- 0
message(sprintf("  Mapped input matrix: %d Entrez genes x %d contexts", nrow(input_mat), ncol(input_mat)))

collapse_space <- function(sp) {
  sp <- as.matrix(sp)
  rn <- rownames(sp)
  if (!any(duplicated(rn))) return(sp)
  df <- as_tibble(sp) %>% mutate(entrez_id = rn) %>%
    group_by(entrez_id) %>%
    summarise(across(everything(), ~ mean(.x, na.rm = TRUE)), .groups = "drop")
  m <- as.matrix(df %>% dplyr::select(-entrez_id))
  rownames(m) <- df$entrez_id
  m
}

run_physio <- function(space_obj, space_name, num_gene = 0.05) {
  sp <- collapse_space(space_obj)
  shared <- intersect(rownames(input_mat), rownames(sp))
  message(sprintf("  Running PhysioSpace (%s): %d shared genes, %d stress axes", space_name, length(shared), ncol(sp)))
  scores <- PhysioSpaceMethods::calculatePhysioMap(
    InputData = input_mat[shared, , drop = FALSE],
    Space = sp[shared, , drop = FALSE],
    GenesRatio = num_gene
  )
  # Ensure rows = stresses, cols = contexts; cap IEEE-754 underflow Inf at +/-308
  if (nrow(scores) != ncol(sp) && ncol(scores) == ncol(sp)) {
    scores <- t(scores)
  }
  scores[is.infinite(scores) & scores > 0] <- 308
  scores[is.infinite(scores) & scores < 0] <- -308
  scores
}

data(AT_Stress_Space)
data(AT_Stress_Space_RNASeq)

ps_micro <- run_physio(AT_Stress_Space, "AT_Stress_Space")
ps_rna   <- run_physio(AT_Stress_Space_RNASeq, "AT_Stress_Space_RNASeq")

ps_micro_tbl <- as_tibble(ps_micro, rownames = "stress_axis")
ps_rna_tbl   <- as_tibble(ps_rna, rownames = "stress_axis")
write_tsv(ps_micro_tbl, file.path(out_dir, "physiospace_scores_at_microarray.tsv"))
write_tsv(ps_rna_tbl, file.path(out_dir, "physiospace_scores_at_rnaseq.tsv"))

# 3. Cross-platform summary (top positive & negative stress axis per context)
bulk_contexts <- setdiff(colnames(ps_micro), cell_types)
summary_tbl <- map_dfr(colnames(ps_micro), function(ctx) {
  v <- ps_micro[, ctx]
  top_pos <- which.max(v)
  top_neg <- which.min(v)
  tibble(
    context = ctx,
    platform = ifelse(ctx %in% cell_types, "scRNA-seq (CRA032965)", "Intact Bulk"),
    top_pos_stress = names(v)[top_pos],
    top_pos_score = round(unname(v[top_pos]), 2),
    top_neg_stress = names(v)[top_neg],
    top_neg_score = round(unname(v[top_neg]), 2),
    hypoxia_score = round(unname(v["Hypoxia"]), 2),
    heat_score = round(unname(v["Heat"]), 2),
    osmotic_score = round(unname(v["Osmotic"]), 2),
    wounding_score = round(unname(v["Wounding"]), 2)
  )
})
write_tsv(summary_tbl, file.path(out_dir, "physiospace_cross_platform_summary.tsv"))
print(summary_tbl)

# Cross-platform stress-vector Spearman correlation (9 scRNA-seq cell types vs bulk contexts)
cor_mat <- cor(ps_micro[, cell_types, drop = FALSE],
               ps_micro[, bulk_contexts, drop = FALSE],
               method = "spearman")
cor_tbl <- as_tibble(cor_mat, rownames = "cell_type")
write_tsv(cor_tbl, file.path(out_dir, "physiospace_sc_vs_bulk_correlations.tsv"))

# 4. Generate Figure 6: Cross-Platform PhysioSpace Stress Autodecoder
message("[PhysioSpace] Rendering Figure 6...")
ctx_order <- c(cell_types,
               "CRA028515_Clino3D_Root", "CRA028542_Clino3D_Ribo",
               "OSD-565_Clino2D_Root", "OSD-565_Clino2D_Leaf",
               "OSD-120_CARA_Col0_Light", "OSD-120_CARA_Col0_Dark",
               "OSD-120_CARA_Consol_Light", "OSD-120_CARA_Consol_Dark",
               "OSD-193_ISS_Root_4d", "OSD-193_ISS_Root_8d",
               "OSD-251_ISS_uG_vs_1G")
ctx_labels <- c(
  setNames(cell_types, cell_types),
  "CRA028515_Clino3D_Root"    = "CRA028515 Clino3D",
  "CRA028542_Clino3D_Ribo"    = "CRA028542 Ribo-seq",
  "OSD-565_Clino2D_Root"      = "OSD-565 Root 2D",
  "OSD-565_Clino2D_Leaf"      = "OSD-565 Leaf 2D",
  "OSD-120_CARA_Col0_Light"   = "CARA Col-0 Light",
  "OSD-120_CARA_Col0_Dark"    = "CARA Col-0 Dark",
  "OSD-120_CARA_Consol_Light" = "CARA Consol. Light",
  "OSD-120_CARA_Consol_Dark"  = "CARA Consol. Dark",
  "OSD-193_ISS_Root_4d"       = "OSD-193 ISS 4d",
  "OSD-193_ISS_Root_8d"       = "OSD-193 ISS 8d",
  "OSD-251_ISS_uG_vs_1G"      = "OSD-251 ISS uG/1g"
)

heat_df <- ps_micro_tbl %>%
  pivot_longer(-stress_axis, names_to = "context", values_to = "score") %>%
  mutate(
    platform = ifelse(context %in% cell_types, "scRNA-seq Root Lineages (CRA032965)", "Intact Bulk Studies (OSDR / Clinostat)"),
    context_lbl = factor(ctx_labels[context], levels = ctx_labels[ctx_order]),
    score_cap = pmax(pmin(score, 60), -60)
  )

# Order stress axes by mean absolute score
stress_ord <- heat_df %>%
  group_by(stress_axis) %>%
  summarise(ms = mean(score), .groups = "drop") %>%
  arrange(ms) %>%
  pull(stress_axis)
heat_df$stress_axis <- factor(heat_df$stress_axis, levels = stress_ord)

p6a <- ggplot(heat_df, aes(x = context_lbl, y = stress_axis, fill = score_cap)) +
  geom_tile(color = "white", linewidth = 0.25) +
  facet_grid(~ platform, scales = "free_x", space = "free_x") +
  scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", midpoint = 0,
                       limits = c(-60, 60), name = "PhysioScore") +
  labs(title = "A. Plant PhysioSpace Stress Autodecoder (AT_Stress_Space, 20 Reference Axes)",
       x = NULL, y = NULL) +
  theme_bw(base_size = 9.5) +
  theme(axis.text.x = element_text(angle = 38, hjust = 1),
        strip.text = element_text(face = "bold"),
        plot.title = element_text(face = "bold", size = 11))

cor_long <- cor_tbl %>%
  pivot_longer(-cell_type, names_to = "bulk_study", values_to = "rho") %>%
  mutate(bulk_lbl = factor(ctx_labels[bulk_study], levels = ctx_labels[bulk_contexts]))

p6b <- ggplot(cor_long, aes(x = bulk_lbl, y = cell_type, fill = rho)) +
  geom_tile(color = "white", linewidth = 0.3) +
  geom_text(aes(label = sprintf("%.2f", rho)), size = 2.6) +
  scale_fill_gradient2(low = "#4575b4", mid = "white", high = "#d73027", midpoint = 0,
                       limits = c(-1, 1), name = "Spearman rho") +
  labs(title = "B. Cross-Platform Stress-Vector Correlation (scRNA-seq Cell Type vs. Intact Bulk Root)",
       x = NULL, y = NULL) +
  theme_bw(base_size = 9.5) +
  theme(axis.text.x = element_text(angle = 35, hjust = 1),
        plot.title = element_text(face = "bold", size = 11))

fig6 <- p6a / p6b + plot_layout(heights = c(1.35, 0.9))
ggsave(file.path(fig_dir, "fig6_physiospace_autodecoder.pdf"), fig6, width = 12.8, height = 9.2)
ggsave(file.path(fig_dir, "fig6_physiospace_autodecoder.png"), fig6, width = 12.8, height = 9.2, dpi = 300)

# 5. Export LaTeX Table 4 (tab4_physiospace_summary.tex)
tex_escape <- function(x) gsub("_", "\\\\_", x)
tab_rows <- summary_tbl %>%
  mutate(ctx_tex = tex_escape(ctx_labels[context]),
         plat_tex = ifelse(grepl("scRNA", platform), "scRNA-seq", "Bulk")) %>%
  transmute(line = sprintf("%s & %s & %s (%+.1f) & %s (%+.1f) & %+.1f & %+.1f & %+.1f & %+.1f \\\\",
                           ctx_tex, plat_tex,
                           tex_escape(top_pos_stress), top_pos_score,
                           tex_escape(top_neg_stress), top_neg_score,
                           hypoxia_score, heat_score, osmotic_score, wounding_score))

tab4_lines <- c(
  "\\begin{table}[htbp]",
  "\\centering",
  "\\caption{\\textbf{Plant PhysioSpace (\\texttt{AT\\_Stress\\_Space}) decoded stress scores across the nine \\textit{CRA032965} root lineages and intact bulk altered-gravity studies.}}",
  "\\label{tab:physiospace}",
  "\\small",
  "\\resizebox{\\textwidth}{!}{%",
  "\\begin{tabular}{@{}llrrrrrr@{}}",
  "\\toprule",
  "\\textbf{Context} & \\textbf{Platform} & \\textbf{Top Positive Axis} & \\textbf{Top Negative Axis} & \\textbf{Hypoxia} & \\textbf{Heat} & \\textbf{Osmotic} & \\textbf{Wounding} \\\\",
  "\\midrule",
  tab_rows$line,
  "\\bottomrule",
  "\\end{tabular}%",
  "}",
  "\\end{table}"
)
writeLines(tab4_lines, file.path(tab_dir, "tab4_physiospace_summary.tex"))

# 6. Export docs/data/summary_metrics.json for interactive GitHub Pages showcase
prop_df <- read_csv(file.path(repo_root, "results", "downstream", "celltype_proportions_3D_vs_CK.csv"), show_col_types = FALSE)
conc_df <- read_tsv(file.path(integ_dir, "results", "scrnaseq_scoring", "bulk_vs_scrnaseq_global_concordance.tsv"), show_col_types = FALSE)
part_df <- read_tsv(file.path(integ_dir, "results", "cara_deconvolution", "bulk_variance_partition_summary.tsv"), show_col_types = FALSE)

json_payload <- list(
  generated = as.character(Sys.Date()),
  kpis = list(
    total_reads = 688263558,
    qc_cells = 27653,
    col_ck_cells = 13696,
    col_3d_cells = 13957,
    cell_types = 9,
    concordant_meta_genes = 138,
    cara_samples_deconvolved = 36,
    physiospace_axes = ncol(AT_Stress_Space)
  ),
  celltype_proportions = prop_df,
  osdr_concordance = conc_df,
  variance_partition = part_df,
  physiospace_summary = summary_tbl,
  physiospace_microarray = ps_micro_tbl,
  physiospace_rnaseq = ps_rna_tbl
)
write_json(json_payload, file.path(docs_data_dir, "summary_metrics.json"), auto_unbox = TRUE, pretty = TRUE)

message("[PhysioSpace] Complete. Saved tables, fig6, tab4, and docs/data/summary_metrics.json.")
