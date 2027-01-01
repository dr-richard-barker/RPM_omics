#!/usr/bin/env Rscript
# ==============================================================================
# 22_build_unified_main_montages.R
# Builds unified, Nature Portfolio-styled Main Figure 6 replacing mismatched
# legacy PNGs (old Figs 3 & 4):
#   a. Split UMAP of 27,653 Arabidopsis root-tip cells (1g Control vs. 3D Clinostat)
#   b. Canonical 9-lineage marker specificity dotplot
#   c. Conserved 143-gene meta-signature AddModuleScore shifts across 9 cell types
#   d. Crisp vector Cross-Platform Protoplasting Polarity Audit Heatmap
#      (HSP17 chaperones, hypoxia, auxin, cell wall: CRA032965 vs. intact CARA/OSD-193)
#
# Outputs:
#   latex_npj_microgravity/figures/fig_scrna_atlas_niche_audit.{pdf,svg,png}
#   docs/assets/fig06_scrna_atlas_niche_audit.png
# ==============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(tidyverse)
  library(patchwork)
  library(scales)
  library(svglite)
})

select <- dplyr::select
filter <- dplyr::filter

args <- commandArgs(trailingOnly = FALSE)
script_path <- sub("--file=", "", args[grep("--file=", args)])
integ_dir <- normalizePath(dirname(script_path))
repo_root <- normalizePath(file.path(integ_dir, ".."))

out_fig  <- file.path(repo_root, "latex_npj_microgravity", "figures")
out_docs <- file.path(repo_root, "docs", "assets")
dir.create(out_fig,  recursive = TRUE, showWarnings = FALSE)
dir.create(out_docs, recursive = TRUE, showWarnings = FALSE)

C_NAVY  <- "#0F172A"
C_VERM  <- "#D55E00"
C_BLUE  <- "#0072B2"
C_SLATE <- "#334155"

cell_order <- c("QC", "Columella", "LRC", "Atrichoblast", "Trichoblast",
                "Cortex", "Endodermis", "Pericycle", "Vascular")
ct_cols <- c(
  "QC"           = "#9B1B30",
  "Columella"    = "#E69F00",
  "LRC"          = "#D55E00",
  "Atrichoblast" = "#0072B2",
  "Trichoblast"  = "#56B4E9",
  "Cortex"       = "#009E73",
  "Endodermis"   = "#0D9488",
  "Pericycle"    = "#CC79A7",
  "Vascular"     = "#475569"
)

# ------------------------------------------------------------------------------
# 1. Load integrated Seurat atlas (27,653 cells) for Panels a & b
# ------------------------------------------------------------------------------
message("[Fig 6] Loading CRA032965 integrated Seurat object...")
seu <- readRDS(file.path(repo_root, "results/downstream/arabidopsis_root_integrated.rds"))
seu <- JoinLayers(seu)

umap_emb <- Embeddings(seu, "umap")
md <- seu@meta.data
cond_col <- intersect(c("condition", "orig.ident"), colnames(md))[1]
ct_col   <- intersect(c("cell_type", "celltype", "predicted.id"), colnames(md))[1]

umap_df <- tibble(
  UMAP1 = umap_emb[, 1],
  UMAP2 = umap_emb[, 2],
  cond_raw = as.character(md[[cond_col]]),
  cell_type = factor(as.character(md[[ct_col]]), levels = cell_order)
) %>%
  filter(!is.na(cell_type)) %>%
  mutate(
    condition = ifelse(str_detect(cond_raw, "3D|micro|SMG|sim"),
                       "3D Clinostat (n = 13,957)",
                       "1g Control (n = 13,696)"),
    condition = factor(condition, levels = c("1g Control (n = 13,696)", "3D Clinostat (n = 13,957)"))
  )

# Direct cluster centroids for clean labels
cent_df <- umap_df %>%
  group_by(condition, cell_type) %>%
  summarise(cx = median(UMAP1), cy = median(UMAP2), .groups = "drop")

p_a <- ggplot(umap_df, aes(x = UMAP1, y = UMAP2, color = cell_type)) +
  geom_point(size = 0.25, alpha = 0.55) +
  geom_label(
    data = cent_df,
    aes(x = cx, y = cy, label = cell_type),
    size = 2.45, fontface = "bold", color = C_NAVY,
    fill = alpha("white", 0.80), linewidth = 0.2,
    label.padding = unit(0.14, "lines"), show.legend = FALSE
  ) +
  facet_wrap(~ condition, ncol = 2) +
  scale_color_manual(values = ct_cols, name = "Root Cell Type") +
  guides(color = guide_legend(override.aes = list(size = 3.0, alpha = 1), nrow = 1)) +
  labs(
    title = "a. Integrated CRA032965 Root-Tip Single-Cell Atlas (27,653 Cells; 9 Lineages)",
    x = "UMAP 1", y = "UMAP 2"
  ) +
  theme_minimal(base_family = "sans", base_size = 8.6) +
  theme(
    plot.title.position = "plot",
    plot.title = element_text(face = "bold", size = 10.0, color = C_NAVY, margin = margin(b = 4)),
    strip.text = element_text(face = "bold", size = 8.8, color = C_NAVY),
    strip.background = element_rect(fill = "#F1F5F9", color = "#CBD5E1", linewidth = 0.4),
    panel.grid.minor = element_blank(),
    legend.position = "bottom",
    legend.title = element_text(size = 7.8, face = "bold"),
    legend.text = element_text(size = 7.4)
  )

# Panel b: Canonical Root-Lineage Marker Dotplot (9 markers x 9 cell types)
marker_tbl <- tribble(
  ~tair,       ~label,
  "AT3G20840", "PLT1 (QC)",
  "AT2G04025", "RGF3 (Colu)",
  "AT1G79580", "SMB (LRC)",
  "AT1G79840", "GL2 (Atri)",
  "AT1G12040", "LRX1 (Tric)",
  "AT5G15630", "COBL4 (Cort)",
  "AT2G36100", "CASP1 (Endo)",
  "AT3G58190", "LBD29 (Peri)",
  "AT4G35350", "XCP1 (Vasc)"
)
avail_m <- marker_tbl %>% filter(tair %in% rownames(seu))
expr_m  <- GetAssayData(seu, layer = "data")[avail_m$tair, , drop = FALSE]
ct_vec  <- as.character(md[[ct_col]])

dot_df <- map_dfr(seq_len(nrow(avail_m)), function(i) {
  g <- avail_m$tair[i]
  vals <- as.numeric(expr_m[g, ])
  tibble(cell_type = ct_vec, val = vals) %>%
    filter(cell_type %in% cell_order) %>%
    group_by(cell_type) %>%
    summarise(
      avg_expr = mean(val),
      pct_expr = 100 * mean(val > 0),
      .groups = "drop"
    ) %>%
    mutate(marker = avail_m$label[i])
}) %>%
  group_by(marker) %>%
  mutate(z_expr = as.numeric(scale(avg_expr))) %>%
  ungroup() %>%
  mutate(
    cell_type = factor(cell_type, levels = rev(cell_order)),
    marker    = factor(marker, levels = avail_m$label)
  )

p_b <- ggplot(dot_df, aes(x = marker, y = cell_type, size = pct_expr, fill = z_expr)) +
  geom_point(shape = 21, color = "#334155", stroke = 0.4) +
  scale_fill_gradient2(low = C_BLUE, mid = "#F8FAFC", high = C_VERM, midpoint = 0,
                       limits = c(-1.8, 2.2), oob = squish, name = "Scaled\nExpr (Z)") +
  scale_size_continuous(range = c(1.2, 5.4), breaks = c(10, 40, 70), name = "% Cells") +
  labs(title = "b. Canonical Lineage Marker Specificity", x = NULL, y = NULL) +
  theme_minimal(base_family = "sans", base_size = 8.4) +
  theme(
    plot.title.position = "plot",
    plot.title = element_text(face = "bold", size = 9.8, color = C_NAVY, margin = margin(b = 4)),
    axis.text.x = element_text(angle = 36, hjust = 1, size = 7.6, face = "bold", color = C_NAVY),
    axis.text.y = element_text(size = 8.0, face = "bold", color = C_SLATE),
    panel.grid.major = element_line(color = "#F1F5F9", linewidth = 0.35),
    legend.position = "right",
    legend.title = element_text(size = 7.6, face = "bold"),
    legend.text = element_text(size = 7.2)
  )

# ------------------------------------------------------------------------------
# 2. Panel c: Conserved 143-Gene Meta-Signature AddModuleScore Shifts
# ------------------------------------------------------------------------------
ms_df <- read_tsv(file.path(integ_dir, "results/scrnaseq_scoring/module_score_shifts_by_celltype.tsv"),
                  show_col_types = FALSE) %>%
  mutate(
    sig_clean = recode(signature,
                       "Conserved_RPM_Up1"   = "Conserved Core Induced",
                       "Conserved_RPM_Down1" = "Conserved Core Repressed"),
    cell_type = factor(cell_type, levels = rev(c("QC", "LRC", "Atrichoblast", "Columella",
                                                 "Endodermis", "Cortex", "Vascular", "Pericycle", "Trichoblast")))
  )

p_c <- ggplot(ms_df, aes(x = delta_3D_minus_CK, y = cell_type, fill = sig_clean)) +
  geom_vline(xintercept = 0, color = "#64748B", linewidth = 0.5) +
  geom_col(position = position_dodge(width = 0.72), width = 0.66) +
  scale_fill_manual(values = c("Conserved Core Induced" = C_VERM, "Conserved Core Repressed" = C_BLUE), name = NULL) +
  labs(
    title = "c. Conserved Core Niche Localization (3D vs. 1g)",
    x = expression("Mean AddModuleScore Shift " * Delta * " (3D \u2212 1g)"),
    y = NULL
  ) +
  theme_minimal(base_family = "sans", base_size = 8.4) +
  theme(
    plot.title.position = "plot",
    plot.title = element_text(face = "bold", size = 9.8, color = C_NAVY, margin = margin(b = 4)),
    axis.text.y = element_text(size = 8.0, face = "bold", color = C_SLATE),
    axis.title.x = element_text(size = 8.2, face = "bold", color = C_NAVY),
    panel.grid.minor = element_blank(),
    legend.position = "bottom",
    legend.text = element_text(size = 7.6)
  )

# ------------------------------------------------------------------------------
# 3. Panel d: Crisp Vector Cross-Platform Protoplasting Polarity Audit Heatmap
# ------------------------------------------------------------------------------
aud <- read_tsv(file.path(integ_dir, "results/cara_deconvolution/hsp17_hypoxia_auxin_cellwall_audit.tsv"),
                show_col_types = FALSE)

# Select diagnostic high-signal loci across HSP17, Hypoxia, Auxin, and Cell Wall
keep_mods <- c("HSP17 Chaperones", "Core Hypoxia", "Auxin Carriers / YUC", "Cell Wall")
# Inspect available module names cleanly
avail_mods <- unique(aud$module)
aud_clean <- aud %>%
  filter(!is.na(log2FC)) %>%
  mutate(
    is_intact = !str_detect(platform_group, "scRNA"),
    ctx_short = recode(context,
      "OSD-120 CARA Col-0 Dark"  = "ISS CARA Dark",
      "OSD-120 CARA Col-0 Light" = "ISS CARA Light",
      "OSD-193 ISS 8d Root"      = "ISS 8d Root",
      "CRA028515 3D-Clino Root"  = "3D-Clino Bulk",
      "OSD-565 2D-Clino Root"    = "2D-Clino Bulk"
    ),
    grp_facet = ifelse(is_intact, "Intact Bulk Roots", "Protoplasted scRNA-seq (CRA032965)")
  )

# Keep top representative genes per module (up to 4 per module so every gene label is razor-sharp!)
top_genes_aud <- aud_clean %>%
  group_by(module, symbol) %>%
  summarise(max_abs = max(abs(log2FC), na.rm = TRUE), .groups = "drop") %>%
  group_by(module) %>%
  slice_max(max_abs, n = 4, with_ties = FALSE) %>%
  ungroup()

aud_plot <- aud_clean %>%
  semi_join(top_genes_aud, by = c("module", "symbol")) %>%
  mutate(
    lfc_cap = pmax(pmin(log2FC, 2.5), -2.5),
    grp_facet = factor(grp_facet, levels = c("Protoplasted scRNA-seq (CRA032965)", "Intact Bulk Roots"))
  )

p_d <- ggplot(aud_plot, aes(x = ctx_short, y = symbol, fill = lfc_cap)) +
  geom_tile(color = "white", linewidth = 0.45) +
  geom_text(aes(label = sprintf("%+.1f", log2FC), color = abs(lfc_cap) > 1.35),
            size = 2.15, fontface = "bold", show.legend = FALSE) +
  facet_grid(module ~ grp_facet, scales = "free", space = "free") +
  scale_fill_gradient2(low = C_BLUE, mid = "#F8FAFC", high = C_VERM, midpoint = 0,
                       limits = c(-2.5, 2.5), oob = squish, name = expression(log[2] * "FC")) +
  scale_color_manual(values = c("FALSE" = C_NAVY, "TRUE" = "white")) +
  labs(
    title = "d. Cross-Platform Polarity Audit: Protoplasted scRNA-seq vs. Intact Snap-Frozen Bulk Roots",
    x = NULL, y = NULL
  ) +
  theme_minimal(base_family = "sans", base_size = 8.2) +
  theme(
    plot.title.position = "plot",
    plot.title = element_text(face = "bold", size = 9.8, color = C_NAVY, margin = margin(b = 4)),
    strip.text.x = element_text(face = "bold", size = 8.0, color = C_NAVY),
    strip.text.y = element_text(face = "bold", size = 7.4, color = C_NAVY, angle = 0),
    strip.background = element_rect(fill = "#F1F5F9", color = "#CBD5E1", linewidth = 0.4),
    axis.text.x = element_text(angle = 36, hjust = 1, size = 7.4, face = "bold", color = C_NAVY),
    axis.text.y = element_text(size = 7.4, face = "bold.italic", color = C_SLATE),
    panel.grid = element_blank(),
    legend.position = "right",
    legend.title = element_text(size = 7.6, face = "bold")
  )

# Assemble 4-panel unified Figure 6
fig6 <- (p_a / (p_b | p_c) / p_d) +
  plot_layout(heights = c(1.05, 0.92, 1.25)) &
  theme(plot.background = element_rect(fill = "white", color = NA))

out6_pdf <- file.path(out_fig, "fig_scrna_atlas_niche_audit.pdf")
out6_svg <- file.path(out_fig, "fig_scrna_atlas_niche_audit.svg")
out6_png <- file.path(out_fig, "fig_scrna_atlas_niche_audit.png")
grDevices::quartz(file = out6_pdf, type = "pdf", width = 13.8, height = 13.6)
print(fig6)
grDevices::dev.off()
ggsave(out6_svg, fig6, width = 13.8, height = 13.6, device = svglite)
ggsave(out6_png, fig6, width = 13.8, height = 13.6, dpi = 300, bg = "white")
file.copy(out6_png, file.path(out_docs, "fig06_scrna_atlas_niche_audit.png"), overwrite = TRUE)
message("[Unified Fig 6] Exported fig_scrna_atlas_niche_audit.{pdf,svg,png}.")
