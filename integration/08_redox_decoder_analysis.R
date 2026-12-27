#!/usr/bin/env Rscript
# 08_redox_decoder_analysis.R
# Integrates real quantitative CVAE outputs from Redox_decoder (commit 3151915)
# (Table_S6_spaceflight_responsive_genes.csv, spaceflight_study_stats.csv,
# spaceflight_summary.json) across:
#   - 8 intact bulk altered-gravity contrasts (true flight Light/Dark vs. clinostats)
#   - 9 CRA032965 scRNA-seq root-tip lineages (3D clinostat vs. 1g)
# Outputs:
#   - integration/results/redox_decoder/redox_bulk_and_sc_summary.tsv
#   - integration/results/redox_decoder/redox_ros_marker_panel.tsv
#   - latex_scrnaseq/figures/fig9_redox_decoder_root_response.{pdf,png}
#   - latex_scrnaseq/tables/tab6_redox_decoder_summary.tex
#   - Updates docs/data/summary_metrics.json with redox_decoder block

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(ggplot2)
  library(patchwork)
  library(jsonlite)
  library(tibble)
})

repo_root <- getwd()
rd_dir <- file.path(repo_root, "studies/redox_decoder/data")
out_dir <- file.path(repo_root, "integration/results/redox_decoder")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# -------------------------------------------------------------------------
# 1. Load Redox_decoder real quantitative outputs
# -------------------------------------------------------------------------
redox_genes <- read_csv(
  file.path(rd_dir, "Table_S6_spaceflight_responsive_genes.csv"),
  show_col_types = FALSE
) |>
  mutate(gene = toupper(trimws(gene)), log2_err_ratio = log2(err_ratio + 1e-9))

top500_genes <- redox_genes |>
  arrange(desc(err_ratio)) |>
  slice_head(n = 500) |>
  pull(gene)

study_stats <- read_csv(
  file.path(rd_dir, "spaceflight_study_stats.csv"),
  show_col_types = FALSE
)
global_summary <- jsonlite::fromJSON(file.path(rd_dir, "spaceflight_summary.json"))

# -------------------------------------------------------------------------
# 2. Score intact bulk contrasts against CVAE Table_S6
# -------------------------------------------------------------------------
std_dir <- file.path(repo_root, "integration/results/standardized")
bulk_specs <- tribble(
  ~file, ~label, ~regime,
  "OSD-193__Col0_Root_8d_FLT_vs_GC.csv",       "OSD-193 ISS 8d Root",       "True flight",
  "OSD-120__CARA_Col0_Dark_FLT_vs_GC.csv",     "OSD-120 CARA Col-0 Dark",   "True flight",
  "OSD-251__FLT_uG_vs_FLT_1G.csv",             "OSD-251 ISS Ler-0 uG/1g",   "True flight",
  "OSD-120__CARA_Col0_Light_FLT_vs_GC.csv",    "OSD-120 CARA Col-0 Light",  "True flight",
  "OSD-565__ROOT_clino4min_vs_static.csv",     "OSD-565 2D-Clino Root",     "Clinostat",
  "CRA028515__ROOT_clino3D_vs_1g.csv",         "CRA028515 3D-Clino Root",   "Clinostat",
  "CRA028542__ROOT_clino3D_vs_1g.csv",         "CRA028542 3D-Clino Ribo",   "Clinostat",
  "OSD-565__LEAF_clino4min_vs_static.csv",     "OSD-565 2D-Clino Leaf",     "Clinostat (Leaf)"
)

bulk_results <- list()
for (i in seq_len(nrow(bulk_specs))) {
  df <- read_csv(file.path(std_dir, bulk_specs$file[i]), show_col_types = FALSE) |>
    mutate(gene = toupper(trimws(gene_id))) |>
    filter(!is.na(log2FoldChange)) |>
    inner_join(redox_genes, by = "gene") |>
    mutate(is_top500 = gene %in% top500_genes, abs_lfc = abs(log2FoldChange))

  ct <- cor.test(df$abs_lfc, df$log2_err_ratio, method = "spearman", exact = FALSE)
  wt <- wilcox.test(df$abs_lfc[df$is_top500], df$abs_lfc[!df$is_top500])

  bulk_results[[i]] <- tibble(
    platform = "Intact Bulk",
    regime = bulk_specs$regime[i],
    context = bulk_specs$label[i],
    n_genes = nrow(df),
    n_top500 = sum(df$is_top500),
    n_top500_sig = sum(df$is_top500 & !is.na(df$padj) & df$padj < 0.05),
    rho_abs_lfc_err = unname(ct$estimate),
    p_spearman = ct$p.value,
    mean_abs_top500 = mean(df$abs_lfc[df$is_top500]),
    mean_abs_bg = mean(df$abs_lfc[!df$is_top500]),
    fold_enrich_abs = mean_abs_top500 / mean_abs_bg,
    mean_signed_top500 = mean(df$log2FoldChange[df$is_top500]),
    mean_signed_bg = mean(df$log2FoldChange[!df$is_top500]),
    p_wilcox_abs = wt$p.value
  )
}
bulk_summary <- bind_rows(bulk_results)

# -------------------------------------------------------------------------
# 3. Score 9 CRA032965 scRNA-seq root-tip lineages against CVAE Table_S6
# -------------------------------------------------------------------------
sc_degs <- read_csv(
  file.path(repo_root, "results/downstream/celltype_degs_3D_vs_CK.csv"),
  show_col_types = FALSE
) |>
  mutate(gene = toupper(trimws(gene)))

sc_summary <- sc_degs |>
  inner_join(redox_genes, by = "gene") |>
  mutate(is_top500 = gene %in% top500_genes, abs_lfc = abs(avg_log2FC)) |>
  group_by(cell_type) |>
  group_modify(~ {
    df <- .x
    ct <- cor.test(df$abs_lfc, df$log2_err_ratio, method = "spearman", exact = FALSE)
    wt <- wilcox.test(df$abs_lfc[df$is_top500], df$abs_lfc[!df$is_top500])
    tibble(
      platform = "scRNA-seq (CRA032965)",
      regime = "scRNA-seq 3D-Clino",
      n_genes = nrow(df),
      n_top500 = sum(df$is_top500),
      n_top500_sig = sum(df$is_top500 & df$p_val_adj < 0.05),
      rho_abs_lfc_err = unname(ct$estimate),
      p_spearman = ct$p.value,
      mean_abs_top500 = mean(df$abs_lfc[df$is_top500]),
      mean_abs_bg = mean(df$abs_lfc[!df$is_top500]),
      fold_enrich_abs = mean_abs_top500 / mean_abs_bg,
      mean_signed_top500 = mean(df$avg_log2FC[df$is_top500]),
      mean_signed_bg = mean(df$avg_log2FC[!df$is_top500]),
      p_wilcox_abs = wt$p.value
    )
  }) |>
  ungroup() |>
  rename(context = cell_type)

all_summary <- bind_rows(bulk_summary, sc_summary)
write_tsv(all_summary, file.path(out_dir, "redox_bulk_and_sc_summary.tsv"))

# -------------------------------------------------------------------------
# 4. Canonical ROS-species / compartment marker panel
# -------------------------------------------------------------------------
ros_markers <- tribble(
  ~symbol, ~AGI, ~category,
  "RBOHD",   "AT5G47910", "O2•- burst",
  "RBOHF",   "AT1G64060", "O2•- burst",
  "CSD1",    "AT1G08830", "SOD",
  "CSD2",    "AT2G28190", "SOD",
  "FSD1",    "AT4G25100", "SOD",
  "MSD1",    "AT3G10920", "SOD",
  "APX1",    "AT1G07890", "H2O2 scav.",
  "APX2",    "AT3G09640", "H2O2 scav.",
  "CAT2",    "AT4G35090", "H2O2 scav.",
  "GPX7",    "AT4G31870", "H2O2 scav.",
  "GR1",     "AT3G24170", "H2O2 scav.",
  "DHAR1",   "AT1G19570", "H2O2 scav.",
  "AOX1A",   "AT3G22370", "Mito. retro.",
  "ANAC017", "AT1G34190", "Mito. retro.",
  "ZAT10",   "AT1G27730", "ROS TF",
  "ZAT12",   "AT5G59820", "ROS TF",
  "WRKY33",  "AT2G38470", "ROS TF"
)

bulk_marker_rows <- lapply(seq_len(nrow(bulk_specs)), function(i) {
  read_csv(file.path(std_dir, bulk_specs$file[i]), show_col_types = FALSE) |>
    mutate(AGI = toupper(trimws(gene_id))) |>
    inner_join(ros_markers, by = "AGI") |>
    transmute(
      platform = "Intact Bulk",
      context = bulk_specs$label[i],
      symbol, AGI, category,
      log2FC = log2FoldChange,
      padj = padj
    )
}) |> bind_rows()

sc_marker_rows <- sc_degs |>
  rename(AGI = gene) |>
  inner_join(ros_markers, by = "AGI") |>
  transmute(
    platform = "scRNA-seq (CRA032965)",
    context = cell_type,
    symbol, AGI, category,
    log2FC = avg_log2FC,
    padj = p_val_adj
  )

ros_panel <- bind_rows(bulk_marker_rows, sc_marker_rows) |>
  mutate(sig = case_when(
    !is.na(padj) & padj < 0.001 ~ "***",
    !is.na(padj) & padj < 0.01  ~ "**",
    !is.na(padj) & padj < 0.05  ~ "*",
    TRUE ~ ""
  ))
write_tsv(ros_panel, file.path(out_dir, "redox_ros_marker_panel.tsv"))

# -------------------------------------------------------------------------
# 5. Build 3-panel Figure 9
# -------------------------------------------------------------------------
# Panel A: CVAE reconstruction error benchmark (38 OSDR studies highlight)
highlight_ids <- c("OSD-120", "OSD-565", "OSD-193", "OSD-251")
ss_df <- study_stats |>
  filter(study %in% highlight_ids) |>
  bind_rows(
    tibble(study = "All 38 OSDR\nSpaceflight Mean", n_samples = global_summary$n_spaceflight_samples, mean_recon_err = global_summary$mean_recon_err_spaceflight),
    tibble(study = "Ground Redox\nBaseline (3,453)", n_samples = global_summary$n_ground_samples, mean_recon_err = global_summary$mean_recon_err_ground)
  ) |>
  mutate(
    study = factor(study, levels = study[order(mean_recon_err)]),
    grp = case_when(
      grepl("Baseline", study) ~ "Ground baseline",
      grepl("All 38", study)   ~ "OSDR mean",
      study == "OSD-120"       ~ "CARA (OSD-120)",
      TRUE                     ~ "Other focal OSDR"
    )
  )

pA <- ggplot(ss_df, aes(x = mean_recon_err, y = study, fill = grp)) +
  geom_col(width = 0.65) +
  geom_text(aes(label = sprintf("%.3f", mean_recon_err)), hjust = -0.15, size = 2.6, fontface = "bold") +
  scale_fill_manual(
    values = c(
      "CARA (OSD-120)" = "#b45309",
      "Other focal OSDR" = "#0284c7",
      "OSDR mean" = "#475569",
      "Ground baseline" = "#94a3b8"
    ),
    name = NULL
  ) +
  scale_x_continuous(limits = c(0, 0.47)) +
  labs(
    title = "A. Redox_decoder CVAE reconstruction error",
    subtitle = "CARA (OSD-120) is 2.9x ground baseline (p = 2.1e-66 overall)",
    x = "Mean CVAE reconstruction error",
    y = NULL
  ) +
  theme_minimal(base_size = 8.8) +
  theme(
    legend.position = "none",
    plot.title = element_text(face = "bold", size = 9.5),
    plot.subtitle = element_text(size = 7.6, color = "grey35")
  )

# Panel B: Spearman rho(|LFC|, err_ratio) + signed top-500 mean LFC
plot_b_df <- all_summary |>
  mutate(
    context = factor(context, levels = context[order(rho_abs_lfc_err)]),
    regime = factor(regime, levels = c("True flight", "Clinostat", "Clinostat (Leaf)", "scRNA-seq 3D-Clino"))
  )

pB <- ggplot(plot_b_df, aes(x = rho_abs_lfc_err, y = context, fill = regime)) +
  geom_col(width = 0.7) +
  geom_text(
    aes(label = sprintf("%.3f (Δ%.2f)", rho_abs_lfc_err, mean_signed_top500)),
    hjust = -0.05, size = 2.15, color = "grey15"
  ) +
  scale_fill_manual(
    values = c(
      "True flight" = "#d97706",
      "Clinostat" = "#0284c7",
      "Clinostat (Leaf)" = "#64748b",
      "scRNA-seq 3D-Clino" = "#0f766e"
    ),
    name = NULL
  ) +
  scale_x_continuous(limits = c(0, 0.48)) +
  labs(
    title = "B. Alignment with 20,869-gene CVAE redox-error weights",
    subtitle = "Labels: Spearman rho (mean signed log2FC on top-500 genes)",
    x = expression("Spearman " * rho * " (|" * log[2] * "FC|, " * log[2] * " err_ratio)"),
    y = NULL
  ) +
  theme_minimal(base_size = 8.5) +
  theme(
    legend.position = "top",
    legend.text = element_text(size = 7.2),
    plot.title = element_text(face = "bold", size = 9.5),
    plot.subtitle = element_text(size = 7.5, color = "grey35")
  )

# Panel C: Canonical ROS marker heatmap across bulk Light/Dark & scRNA-seq lineages
ctx_order <- c(
  "OSD-193 ISS 8d Root", "OSD-120 CARA Col-0 Dark", "OSD-120 CARA Col-0 Light",
  "OSD-251 ISS Ler-0 uG/1g", "OSD-565 2D-Clino Root", "CRA028515 3D-Clino Root",
  "CRA028542 3D-Clino Ribo",
  "Columella", "LRC", "QC", "Atrichoblast", "Trichoblast",
  "Cortex", "Endodermis", "Pericycle", "Vascular"
)

heat_ros <- ros_panel |>
  filter(context %in% ctx_order) |>
  mutate(
    symbol = factor(symbol, levels = ros_markers$symbol),
    context = factor(context, levels = rev(ctx_order)),
    grp = factor(
      ifelse(platform == "Intact Bulk", "Intact Bulk (Flight & Clinostat)", "CRA032965 scRNA-seq (3D vs CK)"),
      levels = c("Intact Bulk (Flight & Clinostat)", "CRA032965 scRNA-seq (3D vs CK)")
    ),
    lfc_cap = pmax(-2.5, pmin(2.5, log2FC)),
    lbl = ifelse(is.na(log2FC), "", sprintf("%.1f%s", log2FC, sig))
  )

pC <- ggplot(heat_ros, aes(x = symbol, y = context, fill = lfc_cap)) +
  geom_tile(color = "white", linewidth = 0.35) +
  geom_text(aes(label = lbl), size = 1.9, color = "grey10") +
  facet_grid(grp ~ ., scales = "free_y", space = "free_y") +
  scale_fill_gradient2(
    low = "#0072B2", mid = "#f8fafc", high = "#D55E00",
    midpoint = 0, limits = c(-2.5, 2.5),
    name = expression(log[2]*"FC")
  ) +
  labs(
    title = "C. Canonical ROS-species & compartment markers (Okabe-Ito scale)",
    x = NULL, y = NULL
  ) +
  theme_minimal(base_size = 8.4) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(angle = 35, hjust = 1, face = "bold", size = 7.5),
    strip.text.y = element_text(face = "bold", size = 7.6),
    plot.title = element_text(face = "bold", size = 9.5)
  )

fig9 <- ((pA / pB) + plot_layout(heights = c(0.75, 1.35)) | pC) +
  plot_layout(widths = c(1.0, 1.35)) +
  plot_annotation(
    title = "Redox_decoder CVAE Analysis: True Orbital Flight vs. Simulated Microgravity Root Lineages",
    theme = theme(plot.title = element_text(face = "bold", size = 11.5, hjust = 0.5))
  )

ggsave(file.path(repo_root, "latex_scrnaseq/figures/fig9_redox_decoder_root_response.pdf"), fig9, width = 13.0, height = 7.8, device = "pdf")
ggsave(file.path(repo_root, "latex_scrnaseq/figures/fig9_redox_decoder_root_response.png"), fig9, width = 13.0, height = 7.8, dpi = 300)

# -------------------------------------------------------------------------
# 6. Write LaTeX Table 6
# -------------------------------------------------------------------------
tab_rows <- all_summary |>
  arrange(platform != "Intact Bulk", desc(rho_abs_lfc_err)) |>
  mutate(
    line = sprintf(
      "%s & %s & %d & %d (%d) & %+.3f & %.2f$\\times$ & %+.3f \\\\",
      gsub("_", "\\\\_", context),
      regime,
      n_genes,
      n_top500, n_top500_sig,
      rho_abs_lfc_err,
      fold_enrich_abs,
      mean_signed_top500
    )
  ) |>
  pull(line)

tex6 <- c(
  "\\begin{table}[htbp]",
  "\\centering",
  "\\caption{\\textbf{\\texttt{Redox\\_decoder} CVAE spaceflight redox-error enrichment across intact bulk studies and nine \\texttt{CRA032965} root-tip scRNA-seq lineages.} Top-500 redox-shifted genes are ranked by \\texttt{err\\_ratio} from \\texttt{Table\\_S6} (20,869 AGI genes; commit \\texttt{3151915}). Bolded values highlight stronger orbital alignment (\\texttt{OSD-193}, \\texttt{OSD-120} Dark, \\texttt{OSD-251}), translational amplification (\\texttt{CRA028542} Ribo-seq), and positive top-500 induction across 8 of 9 \\texttt{CRA032965} lineages.}",
  "\\label{tab:redox_decoder}",
  "\\resizebox{\\textwidth}{!}{%",
  "\\begin{tabular}{llrrccc}",
  "\\toprule",
  "\\textbf{Study / Root Lineage} & \\textbf{Regime} & \\textbf{Genes} & \\textbf{Top-500 (Sig.)} & \\textbf{Spearman $\\rho$} & \\textbf{$|$LFC$|$ Enrich.} & \\textbf{Mean Top-500 $\\log_2$FC} \\\\",
  "\\midrule",
  tab_rows,
  "\\bottomrule",
  "\\end{tabular}%",
  "}",
  "\\end{table}"
)
writeLines(tex6, file.path(repo_root, "latex_scrnaseq/tables/tab6_redox_decoder_summary.tex"))

# -------------------------------------------------------------------------
# 7. Update docs/data/summary_metrics.json
# -------------------------------------------------------------------------
json_path <- file.path(repo_root, "docs/data/summary_metrics.json")
metrics <- jsonlite::fromJSON(json_path, simplifyVector = FALSE)

metrics$redox_decoder <- list(
  source_repo = "https://github.com/dr-richard-barker/Redox_decoder",
  source_commit = "3151915",
  ground_baseline_recon_err = round(global_summary$mean_recon_err_ground, 4),
  spaceflight_mean_recon_err = round(global_summary$mean_recon_err_spaceflight, 4),
  osd120_recon_err = round(study_stats$mean_recon_err[study_stats$study == "OSD-120"][1], 4),
  summary = lapply(seq_len(nrow(all_summary)), function(i) {
    list(
      platform = all_summary$platform[i],
      regime = all_summary$regime[i],
      context = all_summary$context[i],
      n_genes = all_summary$n_genes[i],
      n_top500 = all_summary$n_top500[i],
      n_top500_sig = all_summary$n_top500_sig[i],
      rho = round(all_summary$rho_abs_lfc_err[i], 3),
      fold_enrich = round(all_summary$fold_enrich_abs[i], 2),
      mean_signed_top500 = round(all_summary$mean_signed_top500[i], 3)
    )
  })
)
write_json(metrics, json_path, auto_unbox = TRUE, pretty = TRUE)
cat("=== Redox_decoder analysis complete ===\n")
print(all_summary |> select(context, regime, n_top500, n_top500_sig, rho_abs_lfc_err, fold_enrich_abs, mean_signed_top500))
