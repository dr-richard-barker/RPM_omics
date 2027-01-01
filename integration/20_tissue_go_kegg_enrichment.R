#!/usr/bin/env Rscript
# ==============================================================================
# 20_tissue_go_kegg_enrichment.R
# Tissue- and cell-type-specific Gene Ontology (BP/MF/CC) and KEGG pathway
# over-representation analysis (ORA) comparing:
#   (A) True Orbital Microgravity (ISS) bulk tissues (OSD-120 Dark/Light root tip,
#       OSD-193 8d root, OSD-251 whole seedling) vs. Ground RPM/Clinostat bulk
#       tissues (CRA028515 3D-clino root RNA, CRA028542 Ribo, OSD-565 2D-clino
#       Root & Leaf, DRA013338 3D-clino rice root tip 0h & 3h)
#   (B) Single-cell root-tip lineages (CRA032965: all 9 cell types, 3D vs. 1g)
#
# Outputs:
#   data/supplementary_tables/Table_S30_tissue_go_enrichment_rpm_vs_iss.csv
#   data/supplementary_tables/Table_S31_tissue_kegg_enrichment_rpm_vs_iss.csv
#   data/supplementary_tables/Table_S32_scrnaseq_9celltypes_go_kegg_enrichment.csv
#   latex_npj_microgravity/figures/fig_tissue_go_kegg_rpm_vs_iss.{pdf,svg,png}
#   latex_npj_microgravity/figures/fig_scrna_celltype_go_kegg_lollipop.{pdf,svg,png}
#   docs/assets/fig14_tissue_go_kegg_rpm_vs_iss.png
#   docs/assets/figS21_scrna_celltype_go_kegg_lollipop.png
# ==============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(clusterProfiler)
  library(org.At.tair.db)
  library(patchwork)
  library(scales)
  library(svglite)
})

select <- dplyr::select
filter <- dplyr::filter
rename <- dplyr::rename

args <- commandArgs(trailingOnly = FALSE)
script_path <- sub("--file=", "", args[grep("--file=", args)])
integ_dir <- normalizePath(dirname(script_path))
repo_root <- normalizePath(file.path(integ_dir, ".."))

out_res  <- file.path(integ_dir, "results", "tissue_go_kegg")
out_tbl  <- file.path(repo_root, "data", "supplementary_tables")
out_fig  <- file.path(repo_root, "latex_npj_microgravity", "figures")
out_docs <- file.path(repo_root, "docs", "assets")
dir.create(out_res,  recursive = TRUE, showWarnings = FALSE)
dir.create(out_tbl,  recursive = TRUE, showWarnings = FALSE)
dir.create(out_fig,  recursive = TRUE, showWarnings = FALSE)
dir.create(out_docs, recursive = TRUE, showWarnings = FALSE)

# Okabe-Ito palette
C_NAVY  <- "#0F172A"
C_VERM  <- "#D55E00"
C_BLUE  <- "#0072B2"
C_TEAL  <- "#0D9488"
C_GREEN <- "#009E73"
C_SLATE <- "#334155"
C_MUTED <- "#64748B"

# ------------------------------------------------------------------------------
# 1. Load cached official KEGG ath pathway table
# ------------------------------------------------------------------------------
kegg_file <- file.path(integ_dir, "resources", "kegg_ath_pathways.tsv")
if (!file.exists(kegg_file)) stop("Missing cached KEGG ath table: ", kegg_file)
kegg_raw <- read_tsv(kegg_file, show_col_types = FALSE) %>%
  filter(!is.na(gene_id), !is.na(pathway_id), !is.na(pathway_name))
kegg_t2g <- kegg_raw %>% select(pathway_id, gene_id) %>% distinct()
kegg_t2n <- kegg_raw %>% select(pathway_id, pathway_name) %>% distinct()
message(sprintf("[KEGG] Loaded %d pathways across %d TAIR10 genes.",
                nrow(kegg_t2n), n_distinct(kegg_t2g$gene_id)))

# Helper: run GO (BP/MF/CC) + KEGG for one gene vector
run_go_kegg_one <- function(genes, universe, label, regime, tissue, direction, thresh_note) {
  genes <- unique(intersect(genes, universe))
  if (length(genes) < 5) {
    return(list(go = tibble(), kegg = tibble()))
  }
  go_res <- tryCatch({
    ego <- enrichGO(
      gene          = genes,
      universe      = universe,
      OrgDb         = org.At.tair.db,
      keyType       = "TAIR",
      ont           = "ALL",
      pAdjustMethod = "BH",
      pvalueCutoff  = 0.05,
      qvalueCutoff  = 0.25,
      minGSSize     = 5,
      maxGSSize     = 500,
      readable      = FALSE
    )
    if (is.null(ego) || nrow(as.data.frame(ego)) == 0) tibble()
    else as_tibble(ego) %>%
      transmute(
        context       = label,
        regime        = regime,
        tissue        = tissue,
        direction     = direction,
        deg_threshold = thresh_note,
        n_input_degs  = length(genes),
        database      = paste0("GO:", ONTOLOGY),
        term_id       = ID,
        term_name     = Description,
        gene_ratio    = GeneRatio,
        bg_ratio      = BgRatio,
        count         = Count,
        pvalue        = pvalue,
        p_adjust      = p.adjust,
        qvalue        = qvalue,
        signed_mlog10 = ifelse(direction == "Induced", -log10(pmax(p.adjust, 1e-300)), log10(pmax(p.adjust, 1e-300))),
        gene_ids      = geneID
      )
  }, error = function(e) tibble())

  kegg_res <- tryCatch({
    ek <- enricher(
      gene          = genes,
      universe      = universe,
      TERM2GENE     = kegg_t2g,
      TERM2NAME     = kegg_t2n,
      pAdjustMethod = "BH",
      pvalueCutoff  = 0.05,
      qvalueCutoff  = 0.25,
      minGSSize     = 4,
      maxGSSize     = 500
    )
    if (is.null(ek) || nrow(as.data.frame(ek)) == 0) tibble()
    else as_tibble(ek) %>%
      transmute(
        context       = label,
        regime        = regime,
        tissue        = tissue,
        direction     = direction,
        deg_threshold = thresh_note,
        n_input_degs  = length(genes),
        database      = "KEGG",
        term_id       = ID,
        term_name     = Description,
        gene_ratio    = GeneRatio,
        bg_ratio      = BgRatio,
        count         = Count,
        pvalue        = pvalue,
        p_adjust      = p.adjust,
        qvalue        = qvalue,
        signed_mlog10 = ifelse(direction == "Induced", -log10(pmax(p.adjust, 1e-300)), log10(pmax(p.adjust, 1e-300))),
        gene_ids      = geneID
      )
  }, error = function(e) tibble())

  list(go = go_res, kegg = kegg_res)
}

# ------------------------------------------------------------------------------
# 2. Bulk Tissue-Specific Contrasts: True Microgravity (ISS) vs. RPM/Clinostat
# ------------------------------------------------------------------------------
std_dir <- file.path(integ_dir, "results", "standardized")

bulk_specs <- tribble(
  ~file,                                        ~label,                    ~regime,          ~tissue,        ~use_nom,
  "OSD-120__CARA_Col0_Dark_FLT_vs_GC.csv",      "ISS Root Tip (Dark)",     "ISS Flight",     "Root Tip",     FALSE,
  "OSD-120__CARA_Col0_Light_FLT_vs_GC.csv",     "ISS Root Tip (Light)",    "ISS Flight",     "Root Tip",     FALSE,
  "OSD-193__Col0_Root_8d_FLT_vs_GC.csv",        "ISS Seedling Root (8d)",  "ISS Flight",     "Whole Root",   FALSE,
  "OSD-251__FLT_uG_vs_FLT_1G.csv",              "ISS Seedling (uG vs 1g)", "ISS Flight",     "Seedling",     TRUE,
  "CRA028515__ROOT_clino3D_vs_1g.csv",          "3D-Clino Root (RNA)",     "RPM/Clinostat",  "Whole Root",   FALSE,
  "CRA028542__ROOT_clino3D_vs_1g.csv",          "3D-Clino Root (Ribo)",    "RPM/Clinostat",  "Whole Root",   FALSE,
  "OSD-565__ROOT_clino4min_vs_static.csv",      "2D-Clino Root",           "RPM/Clinostat",  "Whole Root",   FALSE,
  "OSD-565__LEAF_clino4min_vs_static.csv",      "2D-Clino Leaf",           "RPM/Clinostat",  "Leaf",         FALSE,
  "DRA013338__pooled_SMG0h_vs_1g.csv",          "3D-Clino Rice Tip (0h)",  "RPM/Clinostat",  "Rice Tip",     FALSE,
  "DRA013338__pooled_SMG3h_vs_1g.csv",          "3D-Clino Rice Tip (3h)",  "RPM/Clinostat",  "Rice Tip",     FALSE
)

bulk_go_list   <- list()
bulk_kegg_list <- list()
bulk_deg_summary <- list()

for (i in seq_len(nrow(bulk_specs))) {
  sp <- bulk_specs[i, ]
  df <- read_csv(file.path(std_dir, sp$file), show_col_types = FALSE) %>%
    filter(!is.na(gene_id), !is.na(log2FoldChange))
  univ <- unique(df$gene_id)

  if (isTRUE(sp$use_nom)) {
    up_g <- df %>% filter(!is.na(pvalue), pvalue < 0.05, log2FoldChange >= 0.5) %>% pull(gene_id)
    dn_g <- df %>% filter(!is.na(pvalue), pvalue < 0.05, log2FoldChange <= -0.5) %>% pull(gene_id)
    tnote <- "p < 0.05, |LFC| >= 0.5 (sensitivity)"
  } else {
    up_g <- df %>% filter(!is.na(padj), padj < 0.05, log2FoldChange > 0) %>% pull(gene_id)
    dn_g <- df %>% filter(!is.na(padj), padj < 0.05, log2FoldChange < 0) %>% pull(gene_id)
    tnote <- "BH padj < 0.05"
    # If very small DEG set (< 15), relax to |LFC| >= 0.5 & p < 0.01 transparently
    if (length(up_g) < 15) {
      up_g <- df %>% filter(!is.na(pvalue), pvalue < 0.01, log2FoldChange >= 0.5) %>% pull(gene_id)
      tnote <- "BH < 0.05 (or p < 0.01, |LFC| >= 0.5 when n < 15)"
    }
    if (length(dn_g) < 15) {
      dn_g <- df %>% filter(!is.na(pvalue), pvalue < 0.01, log2FoldChange <= -0.5) %>% pull(gene_id)
      tnote <- "BH < 0.05 (or p < 0.01, |LFC| >= 0.5 when n < 15)"
    }
  }

  message(sprintf("[Bulk ORA] %-26s | Up=%4d | Dn=%4d | Univ=%5d", sp$label, length(up_g), length(dn_g), length(univ)))
  bulk_deg_summary[[i]] <- tibble(
    context = sp$label, regime = sp$regime, tissue = sp$tissue,
    n_up = length(up_g), n_down = length(dn_g), n_universe = length(univ), deg_threshold = tnote
  )

  r_up <- run_go_kegg_one(up_g, univ, sp$label, sp$regime, sp$tissue, "Induced",   tnote)
  r_dn <- run_go_kegg_one(dn_g, univ, sp$label, sp$regime, sp$tissue, "Repressed", tnote)
  bulk_go_list[[length(bulk_go_list) + 1]]     <- bind_rows(r_up$go, r_dn$go)
  bulk_kegg_list[[length(bulk_kegg_list) + 1]] <- bind_rows(r_up$kegg, r_dn$kegg)
}

bulk_go_df   <- bind_rows(bulk_go_list)   %>% arrange(regime, context, direction, p_adjust)
bulk_kegg_df <- bind_rows(bulk_kegg_list) %>% arrange(regime, context, direction, p_adjust)
bulk_sum_df  <- bind_rows(bulk_deg_summary)

write_csv(bulk_go_df,   file.path(out_tbl, "Table_S30_tissue_go_enrichment_rpm_vs_iss.csv"))
write_csv(bulk_kegg_df, file.path(out_tbl, "Table_S31_tissue_kegg_enrichment_rpm_vs_iss.csv"))
write_tsv(bulk_sum_df,  file.path(out_res, "bulk_tissue_deg_counts.tsv"))
message(sprintf("[Bulk ORA] Saved Table_S30 (%d GO rows) and Table_S31 (%d KEGG rows).",
                nrow(bulk_go_df), nrow(bulk_kegg_df)))

# ------------------------------------------------------------------------------
# 3. Single-Cell 9-Cell-Type Root-Tip GO & KEGG (CRA032965, 3D vs. 1g)
# ------------------------------------------------------------------------------
s05 <- read_csv(file.path(out_tbl, "Table_S05_scrnaseq_celltype_degs_3D_vs_CK.csv"), show_col_types = FALSE)
sc_univ <- unique(s05$gene)
cell_types <- c("QC", "Columella", "LRC", "Atrichoblast", "Trichoblast",
                "Cortex", "Endodermis", "Pericycle", "Vascular")

sc_res_list <- list()
for (ct in cell_types) {
  sub <- s05 %>% filter(cell_type == ct, p_val_adj < 0.05)
  up_g <- sub %>% filter(avg_log2FC >=  0.25) %>% pull(gene)
  dn_g <- sub %>% filter(avg_log2FC <= -0.25) %>% pull(gene)
  message(sprintf("[scRNA ORA] %-14s | Up=%4d | Dn=%4d", ct, length(up_g), length(dn_g)))

  r_up <- run_go_kegg_one(up_g, sc_univ, ct, "3D-Clino scRNA-seq", ct, "Induced",   "p_val_adj < 0.05, avg_log2FC >= 0.25")
  r_dn <- run_go_kegg_one(dn_g, sc_univ, ct, "3D-Clino scRNA-seq", ct, "Repressed", "p_val_adj < 0.05, avg_log2FC <= -0.25")
  sc_res_list[[ct]] <- bind_rows(r_up$go, r_dn$go, r_up$kegg, r_dn$kegg)
}

sc_gokegg_df <- bind_rows(sc_res_list) %>% arrange(context, database, direction, p_adjust)
write_csv(sc_gokegg_df, file.path(out_tbl, "Table_S32_scrnaseq_9celltypes_go_kegg_enrichment.csv"))
message(sprintf("[scRNA ORA] Saved Table_S32 (%d total GO+KEGG rows across 9 cell types).", nrow(sc_gokegg_df)))

# ------------------------------------------------------------------------------
# 4. Figure 14: Tissue-Specific GO:BP & KEGG Diverging Lollipop Atlas (RPM vs ISS)
# ------------------------------------------------------------------------------
trunc_lbl <- function(x, w = 40) {
  ifelse(nchar(x) > w, paste0(substr(x, 1, w - 1), "..."), x)
}

ctx_order <- c(
  "ISS Root Tip (Dark)", "ISS Root Tip (Light)", "ISS Seedling Root (8d)", "ISS Seedling (uG vs 1g)",
  "3D-Clino Root (RNA)", "3D-Clino Root (Ribo)", "2D-Clino Root", "2D-Clino Leaf",
  "3D-Clino Rice Tip (0h)", "3D-Clino Rice Tip (3h)"
)

# Panel A: Top GO:BP terms per tissue (up to top 2 Up + top 2 Down per context)
go_bp_top <- bulk_go_df %>%
  filter(database == "GO:BP", p_adjust < 0.05) %>%
  group_by(context, direction) %>%
  slice_min(p_adjust, n = 2, with_ties = FALSE) %>%
  ungroup() %>%
  mutate(
    context = factor(context, levels = ctx_order),
    term_short = trunc_lbl(term_name, 38),
    plot_score = pmax(pmin(signed_mlog10, 20), -20),
    y_key = paste0(context, "___", term_short, "___", direction)
  ) %>%
  arrange(context, plot_score) %>%
  mutate(y_key = factor(y_key, levels = unique(y_key)))

y_lab_go <- setNames(go_bp_top$term_short, go_bp_top$y_key)

p_fig14a <- ggplot(go_bp_top, aes(x = plot_score, y = y_key, color = direction)) +
  geom_vline(xintercept = 0, color = "#64748B", linewidth = 0.45) +
  geom_segment(aes(x = 0, xend = plot_score, yend = y_key), linewidth = 0.85, alpha = 0.85) +
  geom_point(aes(size = count), alpha = 0.95) +
  facet_grid(context ~ ., scales = "free_y", space = "free_y", switch = "y") +
  scale_y_discrete(labels = y_lab_go) +
  scale_color_manual(values = c("Induced" = C_VERM, "Repressed" = C_BLUE), name = "DEG Direction") +
  scale_size_continuous(range = c(2.0, 5.2), name = "DEG Count") +
  scale_x_continuous(limits = c(-21, 21), breaks = c(-20, -10, 0, 10, 20)) +
  labs(
    title = "a. Tissue-Specific GO:BP Enrichment (ISS vs. RPM / Clinostat)",
    x = expression("Signed " * -log[10](p[adj]) * "  (Repressed < 0 < Induced; capped at 20)"),
    y = NULL
  ) +
  theme_minimal(base_family = "sans", base_size = 8.4) +
  theme(
    plot.title.position = "plot",
    plot.title = element_text(face = "bold", size = 10.0, color = C_NAVY, margin = margin(b = 5)),
    strip.placement = "outside",
    strip.text.y.left = element_text(angle = 0, face = "bold", size = 7.7, color = C_NAVY, hjust = 1),
    strip.background = element_rect(fill = "#F1F5F9", color = "#CBD5E1", linewidth = 0.4),
    axis.text.y = element_text(size = 7.2, color = C_SLATE),
    axis.text.x = element_text(size = 7.8, color = C_SLATE),
    axis.title.x = element_text(size = 8.4, face = "bold", color = C_NAVY, margin = margin(t = 4)),
    panel.grid.minor = element_blank(),
    panel.grid.major.y = element_line(color = "#F1F5F9", linewidth = 0.3),
    panel.spacing.y = unit(0.14, "lines"),
    legend.position = "bottom",
    legend.title = element_text(size = 8.0, face = "bold"),
    legend.text = element_text(size = 7.6)
  )

# Panel B: Top KEGG Pathways per tissue (up to top 3 Up + top 3 Down per context)
kegg_top <- bulk_kegg_df %>%
  filter(p_adjust < 0.05) %>%
  group_by(context, direction) %>%
  slice_min(p_adjust, n = 2, with_ties = FALSE) %>%
  ungroup() %>%
  mutate(
    context = factor(context, levels = ctx_order),
    term_short = paste0(trunc_lbl(term_name, 30), " (", term_id, ")"),
    plot_score = pmax(pmin(signed_mlog10, 15), -15),
    y_key = paste0(context, "___", term_short, "___", direction)
  ) %>%
  arrange(context, plot_score) %>%
  mutate(y_key = factor(y_key, levels = unique(y_key)))

y_lab_kegg <- setNames(kegg_top$term_short, kegg_top$y_key)

p_fig14b <- ggplot(kegg_top, aes(x = plot_score, y = y_key, fill = direction, color = direction)) +
  geom_vline(xintercept = 0, color = "#64748B", linewidth = 0.45) +
  geom_col(width = 0.62, alpha = 0.85, color = NA) +
  geom_point(aes(size = count), shape = 21, fill = "white", stroke = 1.0) +
  facet_grid(context ~ ., scales = "free_y", space = "free_y", switch = "y") +
  scale_y_discrete(labels = y_lab_kegg) +
  scale_fill_manual(values = c("Induced" = C_VERM, "Repressed" = C_BLUE), name = "DEG Direction") +
  scale_color_manual(values = c("Induced" = C_VERM, "Repressed" = C_BLUE), guide = "none") +
  scale_size_continuous(range = c(1.9, 4.8), name = "DEG Count") +
  scale_x_continuous(limits = c(-16, 16), breaks = c(-15, -10, -5, 0, 5, 10, 15)) +
  labs(
    title = "b. Tissue-Specific KEGG Pathways (ISS vs. RPM / Clinostat)",
    x = expression("Signed " * -log[10](p[adj]) * "  (Repressed < 0 < Induced; capped at 15)"),
    y = NULL
  ) +
  theme_minimal(base_family = "sans", base_size = 8.4) +
  theme(
    plot.title.position = "plot",
    plot.title = element_text(face = "bold", size = 10.0, color = C_NAVY, margin = margin(b = 5)),
    strip.placement = "outside",
    strip.text.y.left = element_text(angle = 0, face = "bold", size = 7.7, color = C_NAVY, hjust = 1),
    strip.background = element_rect(fill = "#F1F5F9", color = "#CBD5E1", linewidth = 0.4),
    axis.text.y = element_text(size = 7.2, color = C_SLATE),
    axis.text.x = element_text(size = 7.8, color = C_SLATE),
    axis.title.x = element_text(size = 8.4, face = "bold", color = C_NAVY, margin = margin(t = 4)),
    panel.grid.minor = element_blank(),
    panel.grid.major.y = element_line(color = "#F1F5F9", linewidth = 0.3),
    panel.spacing.y = unit(0.14, "lines"),
    legend.position = "bottom",
    legend.title = element_text(size = 8.0, face = "bold"),
    legend.text = element_text(size = 7.6)
  )

fig14 <- (p_fig14a | p_fig14b) +
  plot_layout(widths = c(1.05, 1.0), guides = "collect") &
  theme(legend.position = "bottom", plot.background = element_rect(fill = "white", color = NA))

out14_pdf <- file.path(out_fig, "fig_tissue_go_kegg_rpm_vs_iss.pdf")
out14_svg <- file.path(out_fig, "fig_tissue_go_kegg_rpm_vs_iss.svg")
out14_png <- file.path(out_fig, "fig_tissue_go_kegg_rpm_vs_iss.png")
grDevices::quartz(file = out14_pdf, type = "pdf", width = 14.2, height = 10.6)
print(fig14)
grDevices::dev.off()
ggsave(out14_svg, fig14, width = 14.2, height = 10.6, device = svglite)
ggsave(out14_png, fig14, width = 14.2, height = 10.6, dpi = 300, bg = "white")
file.copy(out14_png, file.path(out_docs, "fig14_tissue_go_kegg_rpm_vs_iss.png"), overwrite = TRUE)
message("[Fig 14] Exported fig_tissue_go_kegg_rpm_vs_iss.{pdf,svg,png}.")

# ------------------------------------------------------------------------------
# 5. Figure S21: 9-Cell-Type CRA032965 Root-Tip GO:BP & KEGG Lollipop Atlas
# ------------------------------------------------------------------------------
sc_go_top <- sc_gokegg_df %>%
  filter(database == "GO:BP", p_adjust < 0.05) %>%
  group_by(context, direction) %>%
  slice_min(p_adjust, n = 2, with_ties = FALSE) %>%
  ungroup() %>%
  mutate(
    context = factor(context, levels = cell_types),
    term_short = trunc_lbl(term_name, 36),
    plot_score = pmax(pmin(signed_mlog10, 25), -25),
    y_key = paste0(context, "___", term_short, "___", direction)
  ) %>%
  arrange(context, plot_score) %>%
  mutate(y_key = factor(y_key, levels = unique(y_key)))

y_lab_scgo <- setNames(sc_go_top$term_short, sc_go_top$y_key)

p_s21a <- ggplot(sc_go_top, aes(x = plot_score, y = y_key, color = direction)) +
  geom_vline(xintercept = 0, color = "#64748B", linewidth = 0.45) +
  geom_segment(aes(x = 0, xend = plot_score, yend = y_key), linewidth = 0.85, alpha = 0.85) +
  geom_point(aes(size = count), alpha = 0.95) +
  facet_grid(context ~ ., scales = "free_y", space = "free_y", switch = "y") +
  scale_y_discrete(labels = y_lab_scgo) +
  scale_color_manual(values = c("Induced" = C_VERM, "Repressed" = C_BLUE), name = "3D vs. 1g Direction") +
  scale_size_continuous(range = c(2.0, 5.2), name = "DEG Count") +
  scale_x_continuous(limits = c(-26, 26), breaks = c(-25, -15, -5, 0, 5, 15, 25)) +
  labs(
    title = "a. Single-Cell GO:BP Across 9 Root Cell Types (CRA032965)",
    x = expression("Signed " * -log[10](p[adj]) * "  (capped at 25)"),
    y = NULL
  ) +
  theme_minimal(base_family = "sans", base_size = 8.4) +
  theme(
    plot.title.position = "plot",
    plot.title = element_text(face = "bold", size = 10.0, color = C_NAVY, margin = margin(b = 5)),
    strip.placement = "outside",
    strip.text.y.left = element_text(angle = 0, face = "bold", size = 8.0, color = C_NAVY, hjust = 1),
    strip.background = element_rect(fill = "#F1F5F9", color = "#CBD5E1", linewidth = 0.4),
    axis.text.y = element_text(size = 7.3, color = C_SLATE),
    axis.title.x = element_text(size = 8.4, face = "bold", color = C_NAVY),
    panel.grid.minor = element_blank(),
    panel.spacing.y = unit(0.14, "lines")
  )

sc_kegg_top <- sc_gokegg_df %>%
  filter(database == "KEGG", p_adjust < 0.05) %>%
  group_by(context, direction) %>%
  slice_min(p_adjust, n = 2, with_ties = FALSE) %>%
  ungroup() %>%
  mutate(
    context = factor(context, levels = cell_types),
    term_short = paste0(trunc_lbl(term_name, 30), " (", term_id, ")"),
    plot_score = pmax(pmin(signed_mlog10, 20), -20),
    y_key = paste0(context, "___", term_short, "___", direction)
  ) %>%
  arrange(context, plot_score) %>%
  mutate(y_key = factor(y_key, levels = unique(y_key)))

y_lab_sck <- setNames(sc_kegg_top$term_short, sc_kegg_top$y_key)

p_s21b <- ggplot(sc_kegg_top, aes(x = plot_score, y = y_key, fill = direction, color = direction)) +
  geom_vline(xintercept = 0, color = "#64748B", linewidth = 0.45) +
  geom_col(width = 0.62, alpha = 0.85, color = NA) +
  geom_point(aes(size = count), shape = 21, fill = "white", stroke = 1.0) +
  facet_grid(context ~ ., scales = "free_y", space = "free_y", switch = "y") +
  scale_y_discrete(labels = y_lab_sck) +
  scale_fill_manual(values = c("Induced" = C_VERM, "Repressed" = C_BLUE), name = "3D vs. 1g Direction") +
  scale_color_manual(values = c("Induced" = C_VERM, "Repressed" = C_BLUE), guide = "none") +
  scale_size_continuous(range = c(1.9, 5.0), name = "DEG Count") +
  scale_x_continuous(limits = c(-21, 21), breaks = c(-20, -10, 0, 10, 20)) +
  labs(
    title = "b. Single-Cell KEGG Pathways Across 9 Root Cell Types (CRA032965)",
    x = expression("Signed " * -log[10](p[adj]) * "  (capped at 20)"),
    y = NULL
  ) +
  theme_minimal(base_family = "sans", base_size = 8.4) +
  theme(
    plot.title.position = "plot",
    plot.title = element_text(face = "bold", size = 10.0, color = C_NAVY, margin = margin(b = 5)),
    strip.placement = "outside",
    strip.text.y.left = element_text(angle = 0, face = "bold", size = 8.0, color = C_NAVY, hjust = 1),
    strip.background = element_rect(fill = "#F1F5F9", color = "#CBD5E1", linewidth = 0.4),
    axis.text.y = element_text(size = 7.3, color = C_SLATE),
    axis.title.x = element_text(size = 8.4, face = "bold", color = C_NAVY),
    panel.grid.minor = element_blank(),
    panel.spacing.y = unit(0.14, "lines")
  )

figS21 <- (p_s21a | p_s21b) +
  plot_layout(widths = c(1.05, 1.0), guides = "collect") &
  theme(legend.position = "bottom", plot.background = element_rect(fill = "white", color = NA))

outS21_pdf <- file.path(out_fig, "fig_scrna_celltype_go_kegg_lollipop.pdf")
outS21_svg <- file.path(out_fig, "fig_scrna_celltype_go_kegg_lollipop.svg")
outS21_png <- file.path(out_fig, "fig_scrna_celltype_go_kegg_lollipop.png")
grDevices::quartz(file = outS21_pdf, type = "pdf", width = 14.2, height = 11.0)
print(figS21)
grDevices::dev.off()
ggsave(outS21_svg, figS21, width = 14.2, height = 11.0, device = svglite)
ggsave(outS21_png, figS21, width = 14.2, height = 11.0, dpi = 300, bg = "white")
file.copy(outS21_png, file.path(out_docs, "figS21_scrna_celltype_go_kegg_lollipop.png"), overwrite = TRUE)
message("[Fig S21] Exported fig_scrna_celltype_go_kegg_lollipop.{pdf,svg,png}.")
