#!/usr/bin/env Rscript
# ==============================================================================
# 13_ggplantmap_spatial_enrichment.R
# Statistically rigorous spatial mapping of Gene-Venn and Pathway-Venn clusters
# onto Arabidopsis thaliana root-tip (longitudinal + maturation cross-section)
# and whole-seedling vector maps via ggPlantmap.
# ==============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(AnnotationDbi)
  library(org.At.tair.db)
  library(GO.db)
  library(ggPlantmap)
  library(tidyverse)
  library(patchwork)
  library(scales)
})
select <- dplyr::select
filter <- dplyr::filter

out_dir <- "integration/results/spatial_ggplantmap"
fig_dir <- "latex_npj_microgravity/figures"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

message("=== [1/6] Loading CRA032965 scRNA-seq Seurat object ===")
seu <- readRDS("results/downstream/arabidopsis_root_integrated.rds")
DefaultAssay(seu) <- "RNA"
seu <- JoinLayers(seu)
avail_genes <- rownames(seu)
message(sprintf("Loaded %d cells x %d genes across %d cell types.",
                ncol(seu), nrow(seu), length(unique(seu$cell_type))))

ct_degs <- read_csv("results/downstream/celltype_degs_3D_vs_CK.csv", show_col_types = FALSE) %>%
  filter(p_val_adj < 0.05)

# ==============================================================================
# [2/6] Assemble Gene-Venn and Pathway-Venn Cluster Gene Sets
# ==============================================================================
message("=== [2/6] Assembling Gene-Venn and Pathway-Venn clusters ===")
gv3 <- read_tsv("integration/results/gene_venn/gene_venn_3way_genelist_collapsed.tsv",
                show_col_types = FALSE)
gv2 <- read_tsv("integration/results/gene_venn/gene_venn_2way_montage_genelists.tsv",
                show_col_types = FALSE)

gene_clusters <- list(
  "3-Way Conserved Up (111)"     = gv3 %>% filter(direction == "Induced",   region_code == "111") %>% pull(ath_gene_id) %>% unique(),
  "3-Way Conserved Down (111)"   = gv3 %>% filter(direction == "Repressed", region_code == "111") %>% pull(ath_gene_id) %>% unique(),
  "ISS-Only Up (100)"            = gv3 %>% filter(direction == "Induced",   region_code == "100") %>% pull(ath_gene_id) %>% unique(),
  "ISS-Only Down (100)"          = gv3 %>% filter(direction == "Repressed", region_code == "100") %>% pull(ath_gene_id) %>% unique(),
  "Ground RPM-Only Up (010)"     = gv3 %>% filter(direction == "Induced",   region_code == "010") %>% pull(ath_gene_id) %>% unique(),
  "Ground+ISS Shared Down (110)" = gv3 %>% filter(direction == "Repressed", region_code == "110") %>% pull(ath_gene_id) %>% unique(),
  "Ground+ISS Shared Up (110)"   = gv3 %>% filter(direction == "Induced",   region_code == "110") %>% pull(ath_gene_id) %>% unique(),
  "RNA-Only Buffered (Clino)"    = gv2 %>% filter(panel == "c", region == "Only_A") %>% pull(ath_gene_id) %>% unique(),
  "RNA+Ribo Shared (Clino)"      = gv2 %>% filter(panel == "c", region == "Shared") %>% pull(ath_gene_id) %>% unique()
)

get_go_genes <- function(go_ids) {
  res <- suppressMessages(
    AnnotationDbi::select(org.At.tair.db, keys = go_ids,
                          columns = c("TAIR"), keytype = "GOALL")
  )
  unique(na.omit(res$TAIR))
}

pathway_clusters <- list(
  "Ribosome & rRNA Biogenesis (3-Way Up)"     = get_go_genes(c("GO:0042254", "GO:0022613", "GO:0006364")),
  "Oxidative Stress & Immune (ISS-Only Up)"   = get_go_genes(c("GO:0006979", "GO:0006955", "GO:0045087")),
  "DNA Repair & Chromatin (ISS-Only Down)"    = get_go_genes(c("GO:0006281", "GO:0006325", "GO:0007049")),
  "Jasmonic Acid Biosynthesis (Ground Up)"    = get_go_genes(c("GO:0009695", "GO:0009694", "GO:0006633")),
  "Hypoxia & Anaerobic Response (Shared Dn)"  = get_go_genes(c("GO:0001666", "GO:0071456", "GO:0036293"))
)

# ==============================================================================
# [3/6] Module Scoring + Per-Cell-Type Wilcoxon, Effect Size & Fisher Enrichment
# ==============================================================================
score_cluster_family <- function(seu_obj, cluster_list, family_name, ct_degs_df) {
  message(sprintf("Scoring %d clusters in family '%s'...", length(cluster_list), family_name))
  clean_list <- lapply(cluster_list, function(g) intersect(unique(g), rownames(seu_obj)))
  lens <- vapply(clean_list, length, integer(1))
  message("  Genes detected in scRNA-seq: ", paste(names(lens), lens, sep = "=", collapse = "; "))

  score_names <- paste0("MOD_", family_name, "_", seq_along(clean_list))
  seu_tmp <- AddModuleScore(seu_obj, features = unname(clean_list),
                            name = paste0("MOD_", family_name, "_"),
                            ctrl = 100, seed = 42)
  meta <- seu_tmp@meta.data

  cell_types <- sort(unique(as.character(meta$cell_type)))
  all_rows <- list()

  for (i in seq_along(clean_list)) {
    cl_name <- names(clean_list)[i]
    cl_genes <- clean_list[[i]]
    col_nm <- score_names[i]

    eval_groups <- c(cell_types, "Epidermis_Pooled")
    for (ct in eval_groups) {
      if (ct == "Epidermis_Pooled") {
        sub_df <- meta %>% filter(cell_type %in% c("Atrichoblast", "Trichoblast"))
      } else {
        sub_df <- meta %>% filter(cell_type == ct)
      }
      s_ck <- sub_df %>% filter(condition == "control") %>% pull(!!sym(col_nm))
      s_3d <- sub_df %>% filter(condition == "simulated_microgravity") %>% pull(!!sym(col_nm))

      wt <- wilcox.test(s_3d, s_ck, exact = FALSE)
      n1 <- length(s_3d); n2 <- length(s_ck)
      u_stat <- as.numeric(wt$statistic)
      r_rb <- (2 * u_stat) / (n1 * n2) - 1
      m_ck <- mean(s_ck); m_3d <- mean(s_3d)
      delta <- m_3d - m_ck
      sd_pool <- sqrt(((n1 - 1) * var(s_3d) + (n2 - 1) * var(s_ck)) / (n1 + n2 - 2))
      cohens_d <- if (sd_pool > 0) delta / sd_pool else 0

      if (ct == "Epidermis_Pooled") {
        deg_set <- ct_degs_df %>% filter(cell_type %in% c("Atrichoblast", "Trichoblast")) %>% pull(gene) %>% unique()
      } else {
        deg_set <- ct_degs_df %>% filter(cell_type == ct) %>% pull(gene) %>% unique()
      }
      univ <- rownames(seu_obj)
      a <- length(intersect(cl_genes, deg_set))
      b <- length(setdiff(cl_genes, deg_set))
      c_val <- length(setdiff(deg_set, cl_genes))
      d_val <- length(setdiff(univ, union(cl_genes, deg_set)))
      ft <- fisher.test(matrix(c(a, c_val, b, d_val), nrow = 2), alternative = "greater")

      all_rows[[length(all_rows) + 1]] <- tibble(
        family = family_name,
        cluster = cl_name,
        n_genes_total = length(cluster_list[[i]]),
        n_genes_sc = length(cl_genes),
        cell_type = ct,
        n_cells_ck = n2,
        n_cells_3d = n1,
        mean_ck = m_ck,
        mean_3d = m_3d,
        delta = delta,
        cohens_d = cohens_d,
        rank_biserial_r = r_rb,
        wilcox_p = wt$p.value,
        fisher_overlap = a,
        fisher_or = unname(ft$estimate),
        fisher_p = ft$p.value
      )
    }
  }

  bind_rows(all_rows) %>%
    group_by(cluster) %>%
    mutate(
      baseline_z = ifelse(
        cell_type != "Epidermis_Pooled",
        (mean_ck - mean(mean_ck[cell_type != "Epidermis_Pooled"])) /
          sd(mean_ck[cell_type != "Epidermis_Pooled"]),
        NA_real_
      )
    ) %>%
    ungroup() %>%
    mutate(
      wilcox_padj = p.adjust(wilcox_p, method = "BH"),
      fisher_padj = p.adjust(fisher_p, method = "BH"),
      sig_star = case_when(
        wilcox_padj < 1e-3 ~ "***",
        wilcox_padj < 1e-2 ~ "**",
        wilcox_padj < 5e-2 ~ "*",
        TRUE ~ "ns"
      )
    )
}

message("=== [3/6] Computing statistically rigorous spatial enrichment ===")
gene_stats    <- score_cluster_family(seu, gene_clusters,    "GeneVenn",    ct_degs)
pathway_stats <- score_cluster_family(seu, pathway_clusters, "PathwayVenn", ct_degs)

write_tsv(gene_stats,    file.path(out_dir, "spatial_gene_clusters_stats.tsv"))
write_tsv(pathway_stats, file.path(out_dir, "spatial_pathway_clusters_stats.tsv"))

# ==============================================================================
# [4/6] ROI Mapping Lookup Tables (Explicit Anatomical Fidelity)
# ==============================================================================
message("=== [4/6] Building explicit ggPlantmap ROI lookup tables ===")
roi_longitudinal <- tribble(
  ~ROI.name,                             ~cell_type,          ~short_label,
  "Meristem.QC",                         "QC",                "QC",
  "Columella.Columella",                 "Columella",         "Col",
  "Meristem.Columella Initial",          "Columella",         "",
  "Lateral Root Cap.Lateral Root Cap",   "LRC",               "LRC",
  "Epidermis.Epidermis",                 "Epidermis_Pooled",  "Epi",
  "Meristem.Epidermis Initial",          "Epidermis_Pooled",  "",
  "Cortex.Cortex",                       "Cortex",            "Cor",
  "Endodermis.Endodermis",               "Endodermis",        "End",
  "Stele.Pericycle",                     "Pericycle",         "Per",
  "Stele.Vascular Tissue",               "Vascular",          "Vas",
  "Meristem.Stele Initial",              "Vascular",          "",
  "Meristem.Cortex-Endodermis Initial",  NA_character_,       ""
)

roi_crosssection <- tribble(
  ~ROI.name,      ~cell_type,     ~short_label,
  "Atrichoblast", "Atrichoblast", "Atr",
  "Trichoblast",  "Trichoblast",  "Tri",
  "Cortex",       "Cortex",       "Cor",
  "Endodermis",   "Endodermis",   "End",
  "Pericycle",    "Pericycle",    "Per",
  "Phloem",       "Vascular",     "Vas",
  "Xylem",        "Vascular",     "",
  "Procambium",   "Vascular",     ""
)

roi_lookup_all <- bind_rows(
  roi_longitudinal %>% mutate(map_name = "ggPm.At.roottip.longitudinal"),
  roi_crosssection %>% mutate(map_name = "ggPm.At.rootmatur.crosssection")
)
write_tsv(roi_lookup_all, file.path(out_dir, "roi_mapping_lookup.tsv"))

get_roi_centroids <- function(map_df, roi_tbl) {
  poly_sizes <- map_df %>% count(ROI.name, ROI.id) %>%
    group_by(ROI.name) %>% slice_max(n, n = 1, with_ties = FALSE) %>% ungroup()
  map_df %>%
    inner_join(poly_sizes %>% select(ROI.name, ROI.id), by = c("ROI.name", "ROI.id")) %>%
    group_by(ROI.name) %>%
    summarise(cx = mean(x), cy = mean(y), .groups = "drop") %>%
    inner_join(roi_tbl, by = "ROI.name") %>%
    filter(short_label != "")
}

cent_long  <- get_roi_centroids(ggPm.At.roottip.longitudinal,   roi_longitudinal)
cent_cross <- get_roi_centroids(ggPm.At.rootmatur.crosssection, roi_crosssection)

make_single_map_grob <- function(stats_df, cl_name, map_df, roi_tbl, cent_df, lim, subtitle_txt) {
  sub_st <- stats_df %>% filter(cluster == cl_name)
  df_val <- roi_tbl %>%
    left_join(sub_st %>% select(cell_type, delta, sig_star), by = "cell_type")
  merged <- ggPlantmap.merge(map_df, df_val, id.x = "ROI.name", id.y = "ROI.name")
  lab_df <- cent_df %>%
    left_join(sub_st %>% select(cell_type, delta, sig_star), by = "cell_type") %>%
    mutate(
      lbl = ifelse(is.na(sig_star) | sig_star == "ns", "", sig_star),
      txt_col = ifelse(!is.na(delta) & abs(delta) > 0.55 * lim, "white", "#1A1A1A")
    )
  ggplot(merged, aes(x = x, y = y, group = ROI.id)) +
    geom_polygon(aes(fill = delta), color = "#333333", linewidth = 0.22) +
    scale_fill_gradient2(
      low = "#0072B2", mid = "#F7F7F7", high = "#D55E00",
      midpoint = 0, limits = c(-lim, lim), oob = squish,
      na.value = "#E2E2E2",
      name = expression(Delta~"Module Score (3D - 1g)")
    ) +
    coord_fixed() +
    labs(subtitle = subtitle_txt) +
    theme_void(base_size = 9) +
    theme(
      plot.subtitle = element_text(size = 7.8, face = "plain", color = "#444444", hjust = 0.5, margin = margin(b = 2)),
      legend.position = "none"
    )
}

make_anatomy_key <- function() {
  pal_anat <- c(
    "QC" = "#CC79A7", "Columella" = "#E69F00", "LRC" = "#D55E00",
    "Epidermis_Pooled" = "#56B4E9", "Atrichoblast" = "#0072B2", "Trichoblast" = "#88CCEE",
    "Cortex" = "#009E73", "Endodermis" = "#F0E442",
    "Pericycle" = "#999999", "Vascular" = "#332288"
  )
  m_l <- ggPlantmap.merge(ggPm.At.roottip.longitudinal, roi_longitudinal,
                          id.x = "ROI.name", id.y = "ROI.name")
  m_c <- ggPlantmap.merge(ggPm.At.rootmatur.crosssection, roi_crosssection,
                          id.x = "ROI.name", id.y = "ROI.name")

  p1 <- ggplot(m_l, aes(x = x, y = y, group = ROI.id)) +
    geom_polygon(aes(fill = cell_type), color = "#2B2B2B", linewidth = 0.22) +
    scale_fill_manual(values = pal_anat, na.value = "#E2E2E2") +
    coord_fixed() + labs(subtitle = "Longitudinal Tip") +
    theme_void(base_size = 8.5) +
    theme(plot.subtitle = element_text(hjust = 0.5, size = 8.0, color = "#444444"),
          legend.position = "none")

  key_order <- c("QC", "Columella", "LRC", "Epidermis_Pooled", "Atrichoblast",
                 "Trichoblast", "Cortex", "Endodermis", "Pericycle", "Vascular")
  p2 <- ggplot(m_c, aes(x = x, y = y, group = ROI.id)) +
    geom_polygon(aes(fill = cell_type), color = "#2B2B2B", linewidth = 0.22, show.legend = TRUE) +
    scale_fill_manual(values = pal_anat, na.value = "#E2E2E2",
                      limits = key_order,
                      labels = c("QC", "Columella", "LRC", "Epidermis (pooled)", "Atrichoblast",
                                 "Trichoblast", "Cortex", "Endodermis", "Pericycle", "Vascular"),
                      drop = FALSE, name = "Root Cell Type") +
    guides(fill = guide_legend(override.aes = list(fill = unname(pal_anat[key_order])))) +
    coord_fixed() + labs(subtitle = "Maturation X-Sec") +
    theme_void(base_size = 8.5) +
    theme(plot.subtitle = element_text(hjust = 0.5, size = 8.0, color = "#444444"),
          legend.position = "right",
          legend.key.size = unit(0.32, "cm"),
          legend.text = element_text(size = 7.2),
          legend.title = element_text(size = 7.8, face = "bold"))
  (p1 | p2) + plot_layout(widths = c(1.0, 1.45))
}

# ==============================================================================
# [5/6] Figure 1: Spatial Mapping of Gene-Venn Clusters
# ==============================================================================
message("=== [5/6] Rendering Gene-Venn spatial figure ===")
target_gene_clusters <- c(
  "3-Way Conserved Up (111)",
  "3-Way Conserved Down (111)",
  "ISS-Only Up (100)",
  "ISS-Only Down (100)",
  "Ground RPM-Only Up (010)",
  "Ground+ISS Shared Down (110)"
)

sub_g <- gene_stats %>% filter(cluster %in% target_gene_clusters)
g_lim <- max(abs(sub_g$delta), na.rm = TRUE)
g_lim <- ceiling(g_lim * 20) / 20

n_by_cl <- gene_stats %>%
  distinct(cluster, n_genes_total) %>%
  deframe()

gene_panel_titles <- c(
  sprintf("a  3-Way Conserved Up (n=%s)", scales::comma(n_by_cl["3-Way Conserved Up (111)"])),
  sprintf("b  3-Way Conserved Down (n=%s)", scales::comma(n_by_cl["3-Way Conserved Down (111)"])),
  sprintf("c  ISS-Only Up (n=%s)", scales::comma(n_by_cl["ISS-Only Up (100)"])),
  sprintf("d  ISS-Only Down (n=%s)", scales::comma(n_by_cl["ISS-Only Down (100)"])),
  sprintf("e  Ground RPM-Only Up (n=%s)", scales::comma(n_by_cl["Ground RPM-Only Up (010)"])),
  sprintf("f  Ground+ISS Shared Down (n=%s)", scales::comma(n_by_cl["Ground+ISS Shared Down (110)"]))
)

g_pairs <- vector("list", length(target_gene_clusters))
for (k in seq_along(target_gene_clusters)) {
  cl <- target_gene_clusters[k]
  pL <- make_single_map_grob(gene_stats, cl, ggPm.At.roottip.longitudinal,
                             roi_longitudinal, cent_long, g_lim, "Longitudinal Tip")
  pC <- make_single_map_grob(gene_stats, cl, ggPm.At.rootmatur.crosssection,
                             roi_crosssection, cent_cross, g_lim, "Maturation X-Sec")
  g_pairs[[k]] <- wrap_elements(
    full = (pL | pC) +
      plot_layout(widths = c(1.15, 0.95)) +
      plot_annotation(
        title = gene_panel_titles[k],
        theme = theme(plot.title = element_text(size = 9.3, face = "bold", hjust = 0, margin = margin(b = 2)))
      )
  )
}

ct_order <- c("QC", "Columella", "LRC", "Atrichoblast", "Trichoblast",
              "Cortex", "Endodermis", "Pericycle", "Vascular")
cl_short_map <- c(
  "3-Way Conserved Up (111)"     = "3-Way Up (111)",
  "3-Way Conserved Down (111)"   = "3-Way Down (111)",
  "ISS-Only Up (100)"            = "ISS-Only Up (100)",
  "ISS-Only Down (100)"          = "ISS-Only Down (100)",
  "Ground RPM-Only Up (010)"     = "Ground-Only Up (010)",
  "Ground+ISS Shared Down (110)" = "Ground+ISS Dn (110)",
  "RNA-Only Buffered (Clino)"    = "RNA-Buffered (Clino)",
  "RNA+Ribo Shared (Clino)"      = "RNA+Ribo Shared"
)

dot_df <- gene_stats %>%
  filter(cluster %in% names(cl_short_map), cell_type %in% ct_order) %>%
  mutate(
    cl_short = factor(cl_short_map[cluster], levels = rev(unname(cl_short_map))),
    cell_type = factor(cell_type, levels = ct_order)
  )

p_dot_gene <- ggplot(dot_df, aes(x = cell_type, y = cl_short)) +
  geom_tile(aes(fill = delta), color = "white", linewidth = 0.4) +
  geom_point(data = dot_df %>% filter(fisher_padj < 0.05, fisher_or > 1.2),
             aes(size = pmin(fisher_or, 5)), shape = 21, fill = NA, color = "#111111", stroke = 0.85) +
  geom_text(aes(label = ifelse(sig_star == "ns", "", sig_star),
                color = I(ifelse(abs(delta) > 0.55 * g_lim, "white", "#1A1A1A"))),
            size = 2.6, fontface = "bold", vjust = 0.72) +
  scale_fill_gradient2(
    low = "#0072B2", mid = "#F7F7F7", high = "#D55E00",
    midpoint = 0, limits = c(-g_lim, g_lim), oob = squish,
    name = expression(Delta~"Module Score\n(3D Clino - 1g)")
  ) +
  scale_size_continuous(range = c(2.4, 5.2), name = "Fisher OR\n(DEG overlap)") +
  labs(title = "g  Cell-Type Perturbation Shift & DEG Over-Representation Matrix",
       x = NULL, y = NULL) +
  theme_minimal(base_size = 8.8) +
  theme(
    plot.title = element_text(size = 9.5, face = "bold", hjust = 0),
    axis.text.x = element_text(angle = 32, hjust = 1, size = 8.2, face = "bold", color = "#222222"),
    axis.text.y = element_text(size = 8.0, color = "#222222"),
    panel.grid = element_blank(),
    legend.position = "right",
    legend.title = element_text(size = 7.8, face = "bold"),
    legend.text = element_text(size = 7.3)
  )

p_anat_key <- wrap_elements(
  full = make_anatomy_key() +
    plot_annotation(title = "h  Anatomical ROI Key",
                    theme = theme(plot.title = element_text(size = 9.3, face = "bold", hjust = 0)))
)

fig_gene <- (g_pairs[[1]] | g_pairs[[2]] | g_pairs[[3]]) /
            (g_pairs[[4]] | g_pairs[[5]] | g_pairs[[6]]) /
            (p_dot_gene | p_anat_key) +
  plot_layout(heights = c(1.0, 1.0, 1.08)) +
  plot_annotation(
    title = "Spatial Root-Tip Mapping of Conserved and Regime-Specific Gene-Venn Clusters",
    subtitle = "CRA032965 Arabidopsis scRNA-seq (n = 27,653 cells; AddModuleScore Delta = 3D Clinostat - 1g Control; Wilcoxon BH FDR: * < 0.05, ** < 0.01, *** < 0.001)",
    theme = theme(
      plot.title = element_text(size = 12.5, face = "bold", hjust = 0),
      plot.subtitle = element_text(size = 8.8, color = "#4A4A4A", hjust = 0, margin = margin(b = 6))
    )
  )

ggsave(file.path(fig_dir, "fig_ggplantmap_gene_clusters.pdf"), fig_gene, width = 13.5, height = 11.4, device = cairo_pdf)
ggsave(file.path(fig_dir, "fig_ggplantmap_gene_clusters.svg"), fig_gene, width = 13.5, height = 11.4)
ggsave(file.path(fig_dir, "fig_ggplantmap_gene_clusters.png"), fig_gene, width = 13.5, height = 11.4, dpi = 300, bg = "white")

# ==============================================================================
# [6/6] Figure 2: Spatial Mapping of Pathway-Venn Clusters + Whole-Seedling OSD-565
# ==============================================================================
message("=== [6/6] Rendering Pathway-Venn + OSD-565 Whole-Seedling figure ===")
p_clusters_vec <- unique(pathway_stats$cluster)
p_lim <- max(abs(pathway_stats$delta), na.rm = TRUE)
p_lim <- ceiling(p_lim * 20) / 20

p_titles <- c(
  "a  Ribosome & rRNA Biogenesis (3-Way Up)",
  "b  Oxidative Stress & Immune (ISS-Only Up)",
  "c  DNA Repair & Chromatin (ISS-Only Down)",
  "d  Jasmonic Acid Biosynthesis (Ground Up)",
  "e  Hypoxia & Anaerobic Response (Shared Dn)"
)

p_pairs <- vector("list", length(p_clusters_vec))
for (k in seq_along(p_clusters_vec)) {
  cl <- p_clusters_vec[k]
  pL <- make_single_map_grob(pathway_stats, cl, ggPm.At.roottip.longitudinal,
                             roi_longitudinal, cent_long, p_lim, "Longitudinal Tip")
  pC <- make_single_map_grob(pathway_stats, cl, ggPm.At.rootmatur.crosssection,
                             roi_crosssection, cent_cross, p_lim, "Maturation X-Sec")
  p_pairs[[k]] <- wrap_elements(
    full = (pL | pC) +
      plot_layout(widths = c(1.15, 0.95)) +
      plot_annotation(
        title = p_titles[k],
        theme = theme(plot.title = element_text(size = 9.0, face = "bold", hjust = 0, margin = margin(b = 2)))
      )
  )
}

# OSD-565 Root vs Leaf organ comparison
osd565_root <- read_csv("integration/results/standardized/OSD-565__ROOT_clino4min_vs_static.csv", show_col_types = FALSE)
osd565_leaf <- read_csv("integration/results/standardized/OSD-565__LEAF_clino4min_vs_static.csv", show_col_types = FALSE)

# Normalize column names safely
id_col  <- intersect(c("gene_id", "ath_gene_id", "TAIR"), names(osd565_root))[1]
lfc_col <- intersect(c("log2fc", "log2FoldChange", "lfc"), names(osd565_root))[1]

organ_rows <- list()
for (i in seq_along(pathway_clusters)) {
  cl_nm <- names(pathway_clusters)[i]
  gset <- pathway_clusters[[i]]
  r_lfc <- osd565_root %>% filter(.data[[id_col]] %in% gset, !is.na(.data[[lfc_col]])) %>% pull(.data[[lfc_col]])
  l_lfc <- osd565_leaf %>% filter(.data[[id_col]] %in% gset, !is.na(.data[[lfc_col]])) %>% pull(.data[[lfc_col]])
  organ_rows[[length(organ_rows) + 1]] <- tibble(
    cluster = cl_nm,
    organ = c("Root", "Leaf/Cotyledon"),
    mean_lfc = c(mean(r_lfc), mean(l_lfc)),
    median_lfc = c(median(r_lfc), median(l_lfc)),
    n_genes = c(length(r_lfc), length(l_lfc)),
    wilcox_p = c(wilcox.test(r_lfc, mu = 0)$p.value, wilcox.test(l_lfc, mu = 0)$p.value)
  )
}
organ_stats <- bind_rows(organ_rows) %>%
  mutate(padj = p.adjust(wilcox_p, method = "BH"),
         sig = case_when(padj < 1e-3 ~ "***", padj < 1e-2 ~ "**", padj < 5e-2 ~ "*", TRUE ~ "ns"))
write_tsv(organ_stats, file.path(out_dir, "osd565_organ_pathway_stats.tsv"))

hyp_nm <- names(pathway_clusters)[5]
hyp_organ <- organ_stats %>% filter(cluster == hyp_nm)
seedling_ctrl <- ggPm.At.seedling.saltdrought %>%
  filter(grepl("_control$", ROI.name))
seedling_vals <- tibble(
  ROI.name = c("Cotyledon_control", "Hook_control", "Hypocotyl_control", "Root_control"),
  mean_lfc = c(
    hyp_organ$mean_lfc[hyp_organ$organ == "Leaf/Cotyledon"],
    NA_real_,
    NA_real_,
    hyp_organ$mean_lfc[hyp_organ$organ == "Root"]
  )
)
m_seed <- left_join(seedling_ctrl, seedling_vals, by = "ROI.name")
seed_lim <- max(abs(seedling_vals$mean_lfc), na.rm = TRUE) * 1.15
seed_lim <- max(seed_lim, 0.20)

p_seedling <- ggplot(m_seed, aes(x = x, y = y, group = ROI.id)) +
  geom_polygon(aes(fill = mean_lfc), color = "#333333", linewidth = 0.28) +
  scale_fill_gradient2(low = "#0072B2", mid = "#F7F7F7", high = "#D55E00",
                       midpoint = 0, limits = c(-seed_lim, seed_lim), oob = squish,
                       na.value = "#E2E2E2", name = "Mean log2FC\n(OSD-565)") +
  coord_fixed() +
  labs(title = "f  OSD-565 Organ Map: Hypoxia Response",
       subtitle = sprintf("Leaf LFC = %+.2f (%s) | Root LFC = %+.2f (%s)",
                          hyp_organ$mean_lfc[hyp_organ$organ == "Leaf/Cotyledon"],
                          hyp_organ$sig[hyp_organ$organ == "Leaf/Cotyledon"],
                          hyp_organ$mean_lfc[hyp_organ$organ == "Root"],
                          hyp_organ$sig[hyp_organ$organ == "Root"])) +
  theme_void(base_size = 8.5) +
  theme(
    plot.title = element_text(size = 9.0, face = "bold", hjust = 0),
    plot.subtitle = element_text(size = 7.6, color = "#444444", hjust = 0, margin = margin(b = 2)),
    legend.position = "right",
    legend.key.height = unit(0.45, "cm"),
    legend.key.width = unit(0.25, "cm"),
    legend.title = element_text(size = 7.5, face = "bold"),
    legend.text = element_text(size = 7.0)
  )

p_short_map <- setNames(
  c("Ribosome/rRNA (3-Way Up)", "Oxidative/Immune (ISS Up)",
    "DNA Repair/Chrom. (ISS Dn)", "JA Biosynthesis (Ground Up)",
    "Hypoxia Response (Shared Dn)"),
  p_clusters_vec
)
pdot_df <- pathway_stats %>%
  filter(cell_type %in% ct_order) %>%
  mutate(
    cl_short = factor(p_short_map[cluster], levels = rev(unname(p_short_map))),
    cell_type = factor(cell_type, levels = ct_order)
  )

p_dot_path <- ggplot(pdot_df, aes(x = cell_type, y = cl_short)) +
  geom_tile(aes(fill = delta), color = "white", linewidth = 0.45) +
  geom_text(aes(label = ifelse(sig_star == "ns", "", sig_star),
                color = I(ifelse(abs(delta) > 0.55 * p_lim, "white", "#1A1A1A"))),
            size = 2.8, fontface = "bold") +
  scale_fill_gradient2(low = "#0072B2", mid = "#F7F7F7", high = "#D55E00",
                       midpoint = 0, limits = c(-p_lim, p_lim), oob = squish,
                       name = expression(Delta~"Module Score\n(3D Clino - 1g)")) +
  labs(title = "g  Pathway-Venn Cell-Type Shift Matrix (scRNA-seq)", x = NULL, y = NULL) +
  theme_minimal(base_size = 8.8) +
  theme(
    plot.title = element_text(size = 9.3, face = "bold", hjust = 0),
    axis.text.x = element_text(angle = 30, hjust = 1, size = 8.2, face = "bold", color = "#222222"),
    axis.text.y = element_text(size = 8.0, color = "#222222"),
    panel.grid = element_blank(),
    legend.position = "right",
    legend.title = element_text(size = 7.8, face = "bold"),
    legend.text = element_text(size = 7.3)
  )

p_organ_bar <- organ_stats %>%
  mutate(cl_short = factor(p_short_map[cluster], levels = rev(unname(p_short_map)))) %>%
  ggplot(aes(x = mean_lfc, y = cl_short, fill = organ)) +
  geom_col(position = position_dodge(width = 0.72), width = 0.65, color = "#222222", linewidth = 0.2) +
  geom_vline(xintercept = 0, linewidth = 0.35, color = "#333333") +
  scale_fill_manual(values = c("Root" = "#D55E00", "Leaf/Cotyledon" = "#009E73"), name = "OSD-565 Organ") +
  labs(title = "h  Whole-Seedling Organ Contrast (OSD-565)",
       x = "Mean log2FC (4-min Clinorotation vs. Static)", y = NULL) +
  theme_minimal(base_size = 8.5) +
  theme(
    plot.title = element_text(size = 9.3, face = "bold", hjust = 0),
    axis.text.y = element_text(size = 7.8, color = "#222222"),
    legend.position = "bottom",
    legend.title = element_text(size = 7.8, face = "bold"),
    legend.text = element_text(size = 7.5),
    panel.grid.major.y = element_blank()
  )

fig_path <- (p_pairs[[1]] | p_pairs[[2]] | p_pairs[[3]]) /
            (p_pairs[[4]] | p_pairs[[5]] | wrap_elements(p_seedling)) /
            (p_dot_path | p_organ_bar) +
  plot_layout(heights = c(1.0, 1.0, 0.98)) +
  plot_annotation(
    title = "Spatial Root-Tip and Whole-Seedling Mapping of Hallmark GO:BP Pathway-Venn Clusters",
    subtitle = "Root-tip panels a-e: CRA032965 AddModuleScore Delta (3D Clinostat - 1g Control; Wilcoxon BH FDR: * < 0.05, ** < 0.01, *** < 0.001). Panels f, h: OSD-565 Root vs. Leaf.",
    theme = theme(
      plot.title = element_text(size = 12.2, face = "bold", hjust = 0),
      plot.subtitle = element_text(size = 8.6, color = "#4A4A4A", hjust = 0, margin = margin(b = 6))
    )
  )

ggsave(file.path(fig_dir, "fig_ggplantmap_pathway_clusters.pdf"), fig_path, width = 13.5, height = 11.4, device = cairo_pdf)
ggsave(file.path(fig_dir, "fig_ggplantmap_pathway_clusters.svg"), fig_path, width = 13.5, height = 11.4)
ggsave(file.path(fig_dir, "fig_ggplantmap_pathway_clusters.png"), fig_path, width = 13.5, height = 11.4, dpi = 300, bg = "white")

message("=== DONE: ggPlantmap spatial mapping complete! ===")
