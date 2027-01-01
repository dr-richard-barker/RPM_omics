#!/usr/bin/env Rscript
# ==============================================================================
# 10b_build_ggplantmap_graphical_abstract.R
# High-density full-page (11.4 x 10.6 in, matched 1:1 to npj Microgravity
# textwidth = 7.34 in) Graphical Abstract built natively in R with:
#   - ggPlantmap (ggPm.At.roottip.longitudinal + ggPm.At.rootmatur.crosssection)
#     colored by empirical 3-Way Conserved Up (n = 194) CRA032965 module shifts
#   - 7 bespoke, data-driven mini-vector illustrations / statistical micro-charts
#     embedded directly inside Cards 1-7
#   - Enlarged typography (~2x printed legibility) and zero wasted whitespace
#
# Outputs:
#   latex_npj_microgravity/figures/graphical_abstract.{pdf,svg,png}
#   docs/assets/graphical_abstract_npj.png
# ==============================================================================

suppressPackageStartupMessages({
  library(ggPlantmap)
  library(tidyverse)
  library(cowplot)
  library(grid)
  library(scales)
  library(svglite)
})

args <- commandArgs(trailingOnly = FALSE)
script_path <- sub("--file=", "", args[grep("--file=", args)])
integ_dir <- normalizePath(dirname(script_path))
repo_root <- normalizePath(file.path(integ_dir, ".."))

# Okabe-Ito colorblind-safe + npj Microgravity navy/crimson palette
C_NAVY    <- "#0F172A"
C_CRIMSON <- "#9B1B30"
C_BLUE    <- "#0072B2"
C_SKY     <- "#56B4E9"
C_VERM    <- "#D55E00"
C_AMBER   <- "#E69F00"
C_GREEN   <- "#009E73"
C_TEAL    <- "#0D9488"
C_MAGENTA <- "#B04E85"
C_SLATE   <- "#334155"
C_MUTED   <- "#475569"
C_BORDER  <- "#CBD5E1"
C_BG_HERO <- "#F8FAFC"

# ------------------------------------------------------------------------------
# 1. Load empirical datasets powering ggPlantmap + mini-vector micro-charts
# ------------------------------------------------------------------------------
s17 <- read_csv(
  file.path(repo_root, "data/supplementary_tables/Table_S17_ggplantmap_spatial_gene_clusters_stats.csv"),
  show_col_types = FALSE
)
t3 <- read_csv(
  file.path(repo_root, "data/main_tables/Table_3_cross_species_concordance_20_contrasts.csv"),
  show_col_types = FALSE
)
s21 <- read_csv(
  file.path(repo_root, "data/supplementary_tables/Table_S21_cellchat_pathway_information_flow.csv"),
  show_col_types = FALSE
)

sub_up <- s17 %>%
  filter(cluster == "3-Way Conserved Up (111)") %>%
  select(cell_type, delta, cohens_d, fisher_or, sig_star)

lim_val <- 0.145

roi_long <- tibble(
  ROI.name = c(
    "Columella.Columella", "Meristem.Columella Initial",
    "Cortex.Cortex", "Endodermis.Endodermis",
    "Epidermis.Epidermis", "Meristem.Epidermis Initial",
    "Lateral Root Cap.Lateral Root Cap",
    "Meristem.QC", "Stele.Pericycle",
    "Stele.Vascular Tissue", "Meristem.Stele Initial",
    "Meristem.Cortex-Endodermis Initial"
  ),
  cell_type = c(
    "Columella", "Columella",
    "Cortex", "Endodermis",
    "Epidermis_Pooled", "Epidermis_Pooled",
    "LRC", "QC", "Pericycle",
    "Vascular", "Vascular", NA_character_
  )
) %>% left_join(sub_up, by = "cell_type")

roi_cross <- tibble(
  ROI.name = c("Atrichoblast", "Trichoblast", "Cortex", "Endodermis",
               "Pericycle", "Phloem", "Procambium", "Xylem"),
  cell_type = c("Atrichoblast", "Trichoblast", "Cortex", "Endodermis",
                "Pericycle", "Vascular", "Vascular", "Vascular")
) %>% left_join(sub_up, by = "cell_type")

merged_long  <- ggPlantmap.merge(ggPm.At.roottip.longitudinal,   roi_long,  id.x = "ROI.name", id.y = "ROI.name")
merged_cross <- ggPlantmap.merge(ggPm.At.rootmatur.crosssection, roi_cross, id.x = "ROI.name", id.y = "ROI.name")

# ------------------------------------------------------------------------------
# 2. Center Hero Stage: Tightened, Enlarged ggPlantmap Longitudinal + Cross-Section
# ------------------------------------------------------------------------------
long_callouts <- tibble(
  tx    = c( 29.1,   12.6,   64.1,  136.0,  144.0,  150.0,  202.0,  213.0),
  ty    = c(-102.0, -162.0, -210.0, -321.0, -445.0, -100.0, -155.0, -215.0),
  lx    = c( -8.0,   -8.0,   -8.0,   -8.0,   -8.0,  308.0,  308.0,  308.0),
  ly    = c( -62.0, -156.0, -264.0, -364.0, -478.0,  -68.0, -158.0, -256.0),
  hjust = c(  1.0,    1.0,    1.0,    1.0,    1.0,    0.0,    0.0,    0.0),
  title = c(
    "Epidermis",
    "Lateral Root Cap",
    "Cortex",
    "Quiescent Center",
    "Columella Statocytes",
    "Vascular Stele",
    "Pericycle",
    "Endodermis"
  ),
  sub = c(
    "Atricho vs. Tricho split",
    "19.7 -> 32.8% (+0.094***)\nIDA\u2013HAE slough \u22121.06",
    "Outer ground buffer",
    "143-core peak (+0.136***)\nWOX5/ERF115 + ribo",
    "3.0 -> 7.6% | PIN3/7 dn\npin37=0.52 | RBOHF +2.2",
    "Core insulated (\u22120.002)",
    "Stele coupling down\n(Peri -> Endo \u22120.007)",
    "Radial barrier layer"
  ),
  col   = c(C_BLUE, C_VERM, C_MUTED, C_CRIMSON, C_VERM, C_SLATE, C_SLATE, C_MUTED)
)

p_long <- ggplot() +
  geom_polygon(data = merged_long, aes(x = x, y = y, group = ROI.id, fill = delta),
               color = "#263238", linewidth = 0.30) +
  geom_curve(
    aes(x = 290, y = -450, xend = 292, yend = -318),
    curvature = 0.34, color = C_TEAL, linewidth = 1.6,
    arrow = arrow(ends = "both", length = unit(0.17, "cm"), type = "closed")
  ) +
  annotate("label", x = 312, y = -418, hjust = 0, vjust = 0.5,
           label = "CellChat Hotspot\nLRC <-> Atrichoblast\n+52% L\u2013R (4.1\u201310.7\u00d7)\nPIN2\u2013AUX1 | BR 23.8\u00d7\nDORN1/HPCA1 | PEP",
           size = 2.80, lineheight = 1.07, fontface = "bold", color = "#0F766E",
           fill = "#F0FDFA", linewidth = 0.48, label.padding = unit(0.25, "lines")) +
  geom_segment(data = long_callouts, aes(x = tx, y = ty, xend = lx, yend = ly),
               color = "#475569", linewidth = 0.48) +
  geom_point(data = long_callouts, aes(x = tx, y = ty),
             size = 2.1, shape = 21, fill = "white", color = "#0F172A", stroke = 0.72) +
  geom_text(data = long_callouts, aes(x = lx + ifelse(hjust == 1, -6, 6), y = ly + 11,
                                      label = title, hjust = hjust, color = col),
            size = 3.15, fontface = "bold", vjust = 0.5) +
  geom_text(data = long_callouts, aes(x = lx + ifelse(hjust == 1, -6, 6), y = ly - 10,
                                      label = sub, hjust = hjust),
            size = 2.58, color = "#334155", lineheight = 1.03, vjust = 1) +
  scale_color_identity() +
  scale_fill_gradient2(
    low = C_BLUE, mid = "#F8FAFC", high = C_VERM,
    midpoint = 0, limits = c(-lim_val, lim_val), oob = squish,
    na.value = "#E2E8F0",
    name = expression("3-Way Up " * Delta * " (3D \u2212 1g)")
  ) +
  coord_fixed(xlim = c(-265, 575), ylim = c(-562, -32), clip = "off") +
  labs(title = "Longitudinal Root Apex (ggPm.At.roottip.longitudinal)") +
  theme_void(base_family = "sans") +
  theme(
    plot.title = element_text(face = "bold", size = 9.8, color = C_NAVY, hjust = 0.5, margin = margin(t = 1, b = 3)),
    legend.position = "bottom",
    legend.title = element_text(size = 8.0, face = "bold", color = C_NAVY),
    legend.text = element_text(size = 7.4, color = C_SLATE),
    legend.key.width = unit(0.95, "cm"),
    legend.key.height = unit(0.24, "cm"),
    legend.margin = margin(t = 2, b = 1),
    plot.margin = margin(1, 3, 1, 3)
  )

cross_callouts <- tibble(
  tx    = c( 650,   586,   733,  1050,  1015,   943),
  ty    = c(-479,  -557,  -619,  -571,  -546,  -566),
  lx    = c( 425,   425,   425,  1345,  1345,  1345),
  ly    = c(-235,  -585,  -900,  -285,  -575,  -850),
  hjust = c( 1.0,   1.0,   1.0,   0.0,   0.0,   0.0),
  title = c(
    "Atrichoblast",
    "Trichoblast",
    "Cortex",
    "Endodermis",
    "Pericycle",
    "Vascular (Stele)"
  ),
  sub = c(
    "8.3 -> 16.9% (+0.128***)\nPDCB +0.39 | RALF \u22120.91",
    "19.5 -> 3.8% (5\u00d7 loss)\nATEXP7 dn | PPA-12 TIP",
    "Ground tissue ring",
    "Casparian barrier",
    "Lateral root founder",
    "Xylem & phloem core"
  ),
  col   = c(C_VERM, C_BLUE, C_MUTED, C_MUTED, C_SLATE, C_SLATE)
)

p_cross <- ggplot() +
  geom_polygon(data = merged_cross, aes(x = x, y = y, group = ROI.id, fill = delta),
               color = "#263238", linewidth = 0.30) +
  geom_segment(data = cross_callouts, aes(x = tx, y = ty, xend = lx, yend = ly),
               color = "#475569", linewidth = 0.48) +
  geom_point(data = cross_callouts, aes(x = tx, y = ty),
             size = 2.1, shape = 21, fill = "white", color = "#0F172A", stroke = 0.72) +
  geom_text(data = cross_callouts, aes(x = lx + ifelse(hjust == 1, -18, 18), y = ly + 42,
                                       label = title, hjust = hjust, color = col),
            size = 3.15, fontface = "bold", vjust = 0.5) +
  geom_text(data = cross_callouts, aes(x = lx + ifelse(hjust == 1, -18, 18), y = ly - 18,
                                       label = sub, hjust = hjust),
            size = 2.55, color = "#334155", lineheight = 1.04, vjust = 1) +
  scale_color_identity() +
  scale_fill_gradient2(
    low = C_BLUE, mid = "#F8FAFC", high = C_VERM,
    midpoint = 0, limits = c(-lim_val, lim_val), oob = squish,
    na.value = "#E2E8F0", guide = "none"
  ) +
  coord_fixed(xlim = c(-315, 2060), ylim = c(-995, -165), clip = "off") +
  labs(title = "Maturation Cross-Section: Atrichoblast vs. Trichoblast") +
  theme_void(base_family = "sans") +
  theme(
    plot.title = element_text(face = "bold", size = 9.5, color = C_NAVY, hjust = 0.5, margin = margin(t = 2, b = 2)),
    plot.margin = margin(1, 3, 1, 3)
  )

# ------------------------------------------------------------------------------
# 3. Seven Bespoke Data-Driven Mini-Vector Illustrations / Micro-Charts
# ------------------------------------------------------------------------------

# Mini 1: Vector 1g Statolith + Polarized PIN3/7 Auxin Schematic
build_mini_1g_schematic <- function() {
  theta <- seq(pi, 2 * pi, length.out = 40)
  root_poly <- tibble(
    x = c(0.20, 0.20 + 0.27 * (1 + cos(theta)), 0.74),
    y = c(0.92, 0.34 + 0.25 * sin(theta), 0.92)
  )
  statoliths <- tibble(
    x = c(0.39, 0.44, 0.50, 0.55, 0.42, 0.47, 0.52),
    y = c(0.24, 0.23, 0.24, 0.25, 0.30, 0.29, 0.30)
  )
  ggplot() +
    geom_polygon(data = root_poly, aes(x = x, y = y), fill = "#DCFCE7", color = C_GREEN, linewidth = 0.8) +
    annotate("rect", xmin = 0.31, xmax = 0.63, ymin = 0.18, ymax = 0.55,
             fill = "#FEF9C3", color = C_SLATE, linewidth = 0.55) +
    geom_point(data = statoliths, aes(x = x, y = y), size = 2.4, shape = 21,
               fill = "#B45309", color = "#78350F", stroke = 0.45) +
    annotate("segment", x = 0.08, xend = 0.08, y = 0.86, yend = 0.22,
             color = C_NAVY, linewidth = 1.2,
             arrow = arrow(length = unit(0.15, "cm"), type = "closed")) +
    annotate("text", x = 0.08, y = 0.94, label = "1g", size = 3.0, fontface = "bold", color = C_NAVY) +
    annotate("segment", x = 0.47, xend = 0.47, y = 0.88, yend = 0.59,
             color = C_GREEN, linewidth = 1.05,
             arrow = arrow(length = unit(0.12, "cm"), type = "closed")) +
    annotate("curve", x = 0.53, y = 0.16, xend = 0.72, yend = 0.67, curvature = 0.36,
             color = C_VERM, linewidth = 1.0,
             arrow = arrow(length = unit(0.12, "cm"), type = "closed")) +
    annotate("curve", x = 0.41, y = 0.16, xend = 0.22, yend = 0.67, curvature = -0.36,
             color = C_GREEN, linewidth = 0.75, linetype = "22",
             arrow = arrow(length = unit(0.11, "cm"), type = "closed")) +
    annotate("text", x = 0.47, y = 0.46, label = "Statoliths", size = 2.05, fontface = "bold", color = "#78350F") +
    annotate("text", x = 0.80, y = 0.44, hjust = 0, label = "PIN3/7\n36%", size = 2.45, fontface = "bold", color = C_VERM, lineheight = 0.95) +
    annotate("text", x = 0.47, y = 0.03, label = "45.3\u00b0 straight tip", size = 2.35, fontface = "bold", color = C_GREEN) +
    coord_cartesian(xlim = c(0.00, 1.08), ylim = c(-0.04, 1.02), clip = "off") +
    theme_void(base_family = "sans") +
    theme(
      plot.background = element_rect(fill = "white", color = "#A7F3D0", linewidth = 0.5),
      plot.margin = margin(2, 3, 2, 2)
    )
}

# Mini 2: Live Empirical Rice DRA013338 0 h -> 3 h Recovery Flip Sparkline
build_mini_rice_flip <- function() {
  rice_df <- t3 %>%
    filter(str_starts(bulk_study, "DRA013338\\|")) %>%
    mutate(
      geno = case_when(
        str_detect(bulk_study, "qsor1_NIL") ~ "qsor1-NIL",
        str_detect(bulk_study, "Sasanishiki") ~ "Sasanishiki",
        str_detect(bulk_study, "pooled") ~ "Pooled",
        TRUE ~ NA_character_
      ),
      time_h = as.numeric(str_extract(bulk_study, "(?<=SMG)[0-9.]+(?=h)"))
    ) %>%
    filter(!is.na(geno), !is.na(time_h))

  end_pts <- rice_df %>% filter(time_h == 3, geno != "Pooled")

  ggplot(rice_df, aes(x = time_h, y = spearman_rho, color = geno, linetype = geno)) +
    geom_hline(yintercept = 0, color = "#94A3B8", linetype = "dashed", linewidth = 0.45) +
    geom_line(linewidth = 1.05) +
    geom_point(size = 2.1) +
    geom_text(
      data = end_pts,
      aes(x = time_h + 0.12, y = spearman_rho + ifelse(geno == "qsor1-NIL", 0.015, -0.02),
          label = paste0(ifelse(geno == "qsor1-NIL", "qsor1 ", "WT "), sprintf("%+.2f", spearman_rho))),
      hjust = 0, size = 2.60, fontface = "bold", show.legend = FALSE
    ) +
    scale_color_manual(values = c("qsor1-NIL" = C_VERM, "Sasanishiki" = C_BLUE, "Pooled" = "#64748B")) +
    scale_linetype_manual(values = c("qsor1-NIL" = "solid", "Sasanishiki" = "solid", "Pooled" = "22")) +
    scale_x_continuous(breaks = c(0, 0.5, 1.5, 3), labels = c("0h", "0.5h", "1.5h", "3h"), limits = c(-0.1, 4.35)) +
    scale_y_continuous(breaks = c(-0.2, 0, 0.2), limits = c(-0.26, 0.27)) +
    labs(title = "Rice DRA013338 0 h -> 3 h Recovery Flip (Spearman \u03c1)", x = NULL, y = "\u03c1") +
    theme_minimal(base_family = "sans", base_size = 7.8) +
    theme(
      legend.position = "none",
      plot.title = element_text(size = 7.7, face = "bold", color = C_NAVY, hjust = 0.5, margin = margin(b = 2)),
      axis.title.y = element_text(size = 7.6, face = "bold", color = C_SLATE, angle = 0, vjust = 0.5),
      axis.text = element_text(size = 7.2, color = C_SLATE),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(color = "#E2E8F0", linewidth = 0.3),
      plot.background = element_rect(fill = "white", color = "#BAE6FD", linewidth = 0.5),
      plot.margin = margin(3, 5, 2, 4)
    )
}

# Mini 3: Empirical Dual Mini-Bar Panel (2.9x Redox Burden + Light-Gated APX2 Flip)
build_mini_iss_redox_apx2 <- function() {
  redox_df <- tibble(
    cond = factor(c("1g", "ISS"), levels = c("1g", "ISS")),
    err  = c(0.131, 0.385),
    col  = c(C_GREEN, C_VERM)
  )
  p_r <- ggplot(redox_df, aes(x = cond, y = err, fill = col)) +
    geom_col(width = 0.58) +
    geom_text(aes(label = sprintf("%.3f", err)), vjust = -0.35, size = 2.55, fontface = "bold", color = C_NAVY) +
    annotate("text", x = 1.5, y = 0.51, label = "2.9\u00d7 burden", size = 2.60, fontface = "bold", color = C_VERM) +
    scale_fill_identity() +
    scale_y_continuous(limits = c(0, 0.57), breaks = c(0, 0.2, 0.4)) +
    labs(title = "Redox CVAE Err", x = NULL, y = NULL) +
    theme_minimal(base_family = "sans", base_size = 7.5) +
    theme(
      plot.title = element_text(size = 7.6, face = "bold", color = C_NAVY, hjust = 0.5, margin = margin(b = 1)),
      axis.text.x = element_text(size = 7.4, face = "bold", color = C_NAVY),
      axis.text.y = element_text(size = 6.8, color = C_MUTED),
      panel.grid.minor = element_blank(),
      panel.grid.major.x = element_blank(),
      plot.background = element_rect(fill = "white", color = "#FED7AA", linewidth = 0.5),
      plot.margin = margin(3, 4, 2, 4)
    )

  apx_df <- tibble(
    cond = factor(c("CARA\nLight", "CARA\nDark"), levels = c("CARA\nLight", "CARA\nDark")),
    lfc  = c(-2.6, 4.8),
    col  = c(C_BLUE, C_CRIMSON)
  )
  p_a <- ggplot(apx_df, aes(x = lfc, y = cond, fill = col)) +
    geom_vline(xintercept = 0, color = "#64748B", linewidth = 0.45) +
    geom_col(width = 0.58) +
    geom_text(aes(label = sprintf("%+.1f", lfc),
                  hjust = ifelse(lfc > 0, -0.15, 1.15)),
              size = 2.65, fontface = "bold", color = C_NAVY) +
    scale_fill_identity() +
    scale_x_continuous(limits = c(-4.8, 7.2), breaks = c(-3, 0, 3, 6)) +
    labs(title = "APX2 Polarity (log2FC)", x = NULL, y = NULL) +
    theme_minimal(base_family = "sans", base_size = 7.5) +
    theme(
      plot.title = element_text(size = 7.6, face = "bold", color = C_NAVY, hjust = 0.5, margin = margin(b = 1)),
      axis.text.y = element_text(size = 7.1, face = "bold", color = C_NAVY, lineheight = 0.9),
      axis.text.x = element_text(size = 6.8, color = C_MUTED),
      panel.grid.minor = element_blank(),
      panel.grid.major.y = element_blank(),
      plot.background = element_rect(fill = "white", color = "#FED7AA", linewidth = 0.5),
      plot.margin = margin(3, 4, 2, 3)
    )

  plot_grid(p_r, p_a, ncol = 2, rel_widths = c(0.44, 0.56))
}

# Mini 4: Vector 3-Way Monocot-Eudicot Mini-Venn + 194 Up / 160 Down Pill Bar
build_mini_core_venn <- function() {
  circle_df <- function(cx, cy, r, grp) {
    ang <- seq(0, 2 * pi, length.out = 60)
    tibble(x = cx + r * cos(ang), y = cy + r * sin(ang), grp = grp)
  }
  vdf <- bind_rows(
    circle_df(0.36, 0.64, 0.27, "ISS"),
    circle_df(0.64, 0.64, 0.27, "RPM"),
    circle_df(0.50, 0.40, 0.27, "Rice")
  )
  ggplot() +
    geom_polygon(data = vdf, aes(x = x, y = y, fill = grp, color = grp), alpha = 0.22, linewidth = 0.75) +
    scale_fill_manual(values = c("ISS" = C_VERM, "RPM" = C_BLUE, "Rice" = C_GREEN)) +
    scale_color_manual(values = c("ISS" = C_VERM, "RPM" = C_BLUE, "Rice" = C_GREEN)) +
    annotate("text", x = 0.24, y = 0.78, label = "ISS", size = 2.65, fontface = "bold", color = C_VERM) +
    annotate("text", x = 0.76, y = 0.78, label = "RPM", size = 2.65, fontface = "bold", color = C_BLUE) +
    annotate("text", x = 0.50, y = 0.21, label = "Rice", size = 2.65, fontface = "bold", color = C_GREEN) +
    annotate("label", x = 0.50, y = 0.55, label = "143\ncore", size = 2.75, fontface = "bold",
             color = "white", fill = C_NAVY, linewidth = 0, lineheight = 0.92,
             label.padding = unit(0.18, "lines")) +
    # Bottom 194 Up / 160 Down stacked proportional bar
    annotate("rect", xmin = 0.05, xmax = 0.54, ymin = -0.02, ymax = 0.10, fill = C_VERM, color = NA) +
    annotate("rect", xmin = 0.54, xmax = 0.95, ymin = -0.02, ymax = 0.10, fill = C_BLUE, color = NA) +
    annotate("text", x = 0.295, y = 0.04, label = "194 Up", size = 2.45, fontface = "bold", color = "white") +
    annotate("text", x = 0.745, y = 0.04, label = "160 Dn", size = 2.45, fontface = "bold", color = "white") +
    coord_fixed(xlim = c(0.02, 0.98), ylim = c(-0.05, 0.95), clip = "off") +
    theme_void(base_family = "sans") +
    theme(legend.position = "none", plot.margin = margin(1, 2, 1, 1))
}

# Mini 5: Empirical DeltaTE Stacked Composition Bar + RNA -> Ribo Attenuation
build_mini_deltate_filter <- function() {
  # Stacked bar of 1,502 regulated loci (586 buffered, 613 forwarded, 208 exclusive, 95 intensified)
  comp <- tibble(
    cls = factor(c("Buffered\n586", "Forwarded\n613", "Excl.\n208", "Int.\n95"),
                 levels = c("Buffered\n586", "Forwarded\n613", "Excl.\n208", "Int.\n95")),
    n   = c(586, 613, 208, 95),
    col = c(C_MAGENTA, C_BLUE, C_TEAL, C_AMBER)
  ) %>%
    mutate(xmax = cumsum(n), xmin = lag(xmax, default = 0), xmid = (xmin + xmax) / 2)

  p_bar <- ggplot(comp) +
    geom_rect(aes(xmin = xmin, xmax = xmax, ymin = 0.22, ymax = 0.78, fill = col), color = "white", linewidth = 0.4) +
    geom_text(aes(x = xmid, y = 0.50, label = ifelse(n >= 200, as.character(n), "")),
              size = 2.55, fontface = "bold", color = "white") +
    annotate("text", x = 293,  y = 0.90, label = "Buffered", size = 2.35, fontface = "bold", color = C_MAGENTA) +
    annotate("text", x = 892,  y = 0.90, label = "Forwarded", size = 2.35, fontface = "bold", color = C_BLUE) +
    annotate("text", x = 1350, y = 0.90, label = "Excl/Int", size = 2.30, fontface = "bold", color = C_TEAL) +
    annotate("text", x = 751,  y = 0.08, label = "86.6% of RNA DEGs buffered at ribosome",
             size = 2.45, fontface = "bold", color = C_MAGENTA) +
    scale_fill_identity() +
    coord_cartesian(xlim = c(0, 1502), ylim = c(0, 1.02), clip = "off") +
    theme_void(base_family = "sans") +
    theme(
      plot.background = element_rect(fill = "white", color = "#FBCFE8", linewidth = 0.5),
      plot.margin = margin(2, 4, 2, 4)
    )

  # Right mini concordance drop bar: RNA +0.320 vs Ribo +0.087
  rho_df <- tibble(
    layer = factor(c("RNA", "Ribo"), levels = c("RNA", "Ribo")),
    rho   = c(0.320, 0.087),
    col   = c(C_BLUE, C_MAGENTA)
  )
  p_rho <- ggplot(rho_df, aes(x = layer, y = rho, fill = col)) +
    geom_col(width = 0.58) +
    geom_text(aes(label = sprintf("+.2f", rho)), vjust = -0.35, size = 2.45, fontface = "bold", color = C_NAVY) +
    scale_fill_identity() +
    scale_y_continuous(limits = c(0, 0.43), breaks = NULL) +
    labs(title = "scRNA \u03c1", x = NULL, y = NULL) +
    theme_minimal(base_family = "sans", base_size = 7.2) +
    theme(
      plot.title = element_text(size = 7.2, face = "bold", color = C_NAVY, hjust = 0.5, margin = margin(b = 1)),
      axis.text.x = element_text(size = 7.2, face = "bold", color = C_NAVY),
      panel.grid = element_blank(),
      plot.background = element_rect(fill = "white", color = "#FBCFE8", linewidth = 0.5),
      plot.margin = margin(2, 3, 2, 3)
    )
  # Fix label format cleanly
  p_rho <- ggplot(rho_df, aes(x = layer, y = rho, fill = col)) +
    geom_col(width = 0.58) +
    geom_text(aes(label = sprintf("+%.2f", rho)), vjust = -0.3, size = 2.55, fontface = "bold", color = C_NAVY) +
    scale_fill_identity() +
    scale_y_continuous(limits = c(0, 0.44), breaks = NULL) +
    labs(title = "scRNA \u03c1", x = NULL, y = NULL) +
    theme_minimal(base_family = "sans", base_size = 7.2) +
    theme(
      plot.title = element_text(size = 7.2, face = "bold", color = C_NAVY, hjust = 0.5, margin = margin(b = 1)),
      axis.text.x = element_text(size = 7.2, face = "bold", color = C_NAVY),
      panel.grid = element_blank(),
      plot.background = element_rect(fill = "white", color = "#FBCFE8", linewidth = 0.5),
      plot.margin = margin(2, 3, 2, 3)
    )

  plot_grid(p_bar, p_rho, ncol = 2, rel_widths = c(0.68, 0.32))
}

# Mini 6: Live Empirical CellChat Diverging Relative Information-Flow Lollipop
build_mini_cellchat_flow <- function() {
  keep <- c("ROS_eATP", "BR_Signaling", "AUXIN_Transport", "PEP_DAMP", "RALF", "PIP_Immune")
  cc <- s21 %>%
    filter(pathway_name %in% keep) %>%
    mutate(
      lbl = recode(pathway_name,
        "ROS_eATP"        = "ROS/eATP",
        "BR_Signaling"    = "BR 23.8\u00d7",
        "AUXIN_Transport" = "AUXIN",
        "PEP_DAMP"        = "PEP/DAMP",
        "RALF"            = "RALF\u2013FER",
        "PIP_Immune"      = "PIP\u2013RLK7"
      ),
      pct_3d = rel_3d * 100,
      dir_col = ifelse(pct_3d >= 50, C_TEAL, "#64748B")
    ) %>%
    arrange(pct_3d) %>%
    mutate(lbl = factor(lbl, levels = lbl))

  ggplot(cc, aes(y = lbl)) +
    geom_vline(xintercept = 50, linetype = "dashed", color = "#94A3B8", linewidth = 0.45) +
    geom_segment(aes(x = 50, xend = pct_3d, yend = lbl, color = dir_col), linewidth = 1.15) +
    geom_point(aes(x = pct_3d, color = dir_col), size = 2.3) +
    geom_text(aes(x = ifelse(pct_3d >= 50, pct_3d + 4, pct_3d - 4),
                  label = sprintf("%.0f%%", pct_3d),
                  hjust = ifelse(pct_3d >= 50, 0, 1),
                  color = dir_col),
              size = 2.32, fontface = "bold") +
    scale_color_identity() +
    scale_x_continuous(limits = c(8, 128), breaks = c(25, 50, 75, 100)) +
    labs(title = "3D Rel. Flow (50% = eq.)", x = NULL, y = NULL) +
    theme_minimal(base_family = "sans", base_size = 7.1) +
    theme(
      plot.title = element_text(size = 7.2, face = "bold", color = C_NAVY, hjust = 0.5, margin = margin(b = 1)),
      axis.text.y = element_text(size = 6.7, face = "bold", color = C_NAVY),
      axis.text.x = element_text(size = 6.4, color = C_MUTED),
      panel.grid.minor = element_blank(),
      panel.grid.major.y = element_blank(),
      plot.background = element_rect(fill = "white", color = "#99F6E4", linewidth = 0.5),
      plot.margin = margin(2, 3, 2, 2)
    )
}

# Mini 7: Empirical Partial-Gravity Auxin Asymmetry Gradient Bar Chart
build_mini_partial_g <- function() {
  pg <- tibble(
    env  = factor(c("0g", "Moon", "Mars", "1g"), levels = c("0g", "Moon", "Mars", "1g")),
    asym = c(0.8, 10, 21, 36),
    lbl  = c("0%", "10%", "21%", "36%"),
    col  = c("#94A3B8", C_SKY, C_BLUE, C_GREEN)
  )
  ggplot(pg, aes(x = env, y = asym, fill = col)) +
    geom_col(width = 0.62) +
    geom_text(aes(label = lbl), vjust = -0.32, size = 2.65, fontface = "bold", color = C_NAVY) +
    scale_fill_identity() +
    scale_y_continuous(limits = c(0, 46), breaks = c(0, 20, 40)) +
    labs(title = "Virtual Root Auxin Asym.", x = NULL, y = NULL) +
    theme_minimal(base_family = "sans", base_size = 7.3) +
    theme(
      plot.title = element_text(size = 7.3, face = "bold", color = C_NAVY, hjust = 0.5, margin = margin(b = 1)),
      axis.text.x = element_text(size = 7.2, face = "bold", color = C_NAVY),
      axis.text.y = element_text(size = 6.6, color = C_MUTED),
      panel.grid.minor = element_blank(),
      panel.grid.major.x = element_blank(),
      plot.background = element_rect(fill = "white", color = "#A7F3D0", linewidth = 0.5),
      plot.margin = margin(2, 4, 2, 4)
    )
}

# Build all 7 mini-vector ggplot objects
m1 <- build_mini_1g_schematic()
m2 <- build_mini_rice_flip()
m3 <- build_mini_iss_redox_apx2()
m4 <- build_mini_core_venn()
m5 <- build_mini_deltate_filter()
m6 <- build_mini_cellchat_flow()
m7 <- build_mini_partial_g()

# ------------------------------------------------------------------------------
# 4. High-Legibility Hybrid Card Builder (Enlarged Text + Embedded Mini-Vector)
# ------------------------------------------------------------------------------
make_visual_card <- function(title, hdr_fill, border_col, bg_fill, bullets,
                             mini_plot, layout = c("bottom", "right"),
                             hdr_h = 0.150, split_frac = 0.48,
                             font_body = 9.3, y_bot = 0.50) {
  layout <- match.arg(layout)
  bg <- gTree(children = gList(
    roundrectGrob(
      x = 0.5, y = 0.5, width = 0.992, height = 0.992, r = unit(0.030, "snpc"),
      gp = gpar(fill = bg_fill, col = border_col, lwd = 1.6)
    ),
    roundrectGrob(
      x = 0.5, y = 1 - hdr_h / 2 - 0.004, width = 0.986, height = hdr_h, r = unit(0.026, "snpc"),
      gp = gpar(fill = hdr_fill, col = hdr_fill, lwd = 0.5)
    ),
    rectGrob(
      x = 0.5, y = 1 - hdr_h + 0.014, width = 0.986, height = 0.034,
      gp = gpar(fill = hdr_fill, col = NA)
    ),
    textGrob(
      title, x = 0.5, y = 1 - hdr_h / 2 - 0.004,
      gp = gpar(col = "white", fontsize = 10.6, fontface = "bold", fontfamily = "sans")
    )
  ))

  # Bullet grobs
  n_b <- length(bullets)
  y_top <- 1 - hdr_h - 0.036
  ys <- if (n_b == 1) (y_top + y_bot) / 2 else seq(y_top, y_bot, length.out = n_b)
  b_kids <- gList()
  for (i in seq_len(n_b)) {
    b <- bullets[[i]]
    b_kids <- gList(b_kids, textGrob(
      b$text, x = 0.032, y = ys[i], just = c("left", "top"),
      gp = gpar(
        col = b$col,
        fontsize = ifelse(is.null(b$size), font_body, b$size),
        fontface = ifelse(isTRUE(b$bold), "bold", "plain"),
        fontfamily = "sans",
        lineheight = 1.12
      )
    ))
  }
  bullets_grob <- gTree(children = b_kids)

  p <- ggdraw(xlim = c(0, 1), ylim = c(0, 1)) +
    draw_grob(bg, 0, 0, 1, 1) +
    draw_grob(bullets_grob, 0, 0, 1, 1)

  if (layout == "bottom") {
    p <- p + draw_plot(mini_plot, x = 0.025, y = 0.024, width = 0.950, height = split_frac)
  } else {
    # Right side panel below header
    avail_h <- 1 - hdr_h - 0.048
    p <- p + draw_plot(mini_plot, x = 1 - split_frac - 0.020, y = 0.024, width = split_frac, height = avail_h)
  }
  p
}

# ------------------------------------------------------------------------------
# 5. Construct All 7 Enlarged Visual Cards (Left 1-3, Right 4-7)
# ------------------------------------------------------------------------------
card1 <- make_visual_card(
  "1. 1g Reference Control", C_GREEN, C_GREEN, "#F0FDF9",
  bullets = list(
    list(text = "\u2022 Directional 1g statolith\n  polarity & LZY\u2013RLD", col = C_NAVY, bold = TRUE),
    list(text = "\u2022 Lateral PIN3/7 auxin\n  gradient (36% asym.)", col = C_SLATE, bold = FALSE),
    list(text = "\u2022 Straight root tip (45.3\u00b0)\n  & balanced epidermis", col = C_SLATE, bold = FALSE),
    list(text = "\u2022 Baseline redox\n  (CVAE error = 0.131)", col = C_GREEN, bold = TRUE)
  ),
  mini_plot = m1, layout = "right", hdr_h = 0.148, split_frac = 0.43,
  font_body = 9.0, y_bot = 0.175
)

card2 <- make_visual_card(
  "2. Ground RPM / 3D Clinostat (< 10\u207b\u00b3 g)", C_BLUE, C_BLUE, "#F0F9FF",
  bullets = list(
    list(text = "\u2022 Convective gas intact; sweeps g-vector", col = C_SLATE, bold = FALSE),
    list(text = "\u2022 Root core match: CRA028515 \u03c1 = +0.320\n  & OSD-565 +0.316; qsor1 76.1% same-dir", col = C_BLUE, bold = TRUE),
    list(text = "\u2022 Analogue thigmo: 71\u201374 JA sets (LOX3/4)", col = C_SLATE, bold = FALSE)
  ),
  mini_plot = m2, layout = "bottom", hdr_h = 0.128, split_frac = 0.455,
  font_body = 9.0, y_bot = 0.560
)

card3 <- make_visual_card(
  "3. Orbital Spaceflight (ISS)", C_VERM, C_VERM, "#FFF7ED",
  bullets = list(
    list(text = "\u2022 True \u03bcg + low convection + radiation", col = C_SLATE, bold = FALSE),
    list(text = "\u2022 Best match: OSD-193 \u03c1 = +0.347 (26/40\n  rice sets); 192\u2013199 ROS/immune sets up", col = C_VERM, bold = TRUE),
    list(text = "\u2022 389\u2013393 ISS-only DNA-repair (RECA3) dn", col = C_SLATE, bold = FALSE)
  ),
  mini_plot = m3, layout = "bottom", hdr_h = 0.128, split_frac = 0.455,
  font_body = 9.0, y_bot = 0.560
)

card4 <- make_visual_card(
  "4. Conserved 143-Gene Root Core", C_NAVY, C_NAVY, "#F8FAFC",
  bullets = list(
    list(text = "\u2022 Clock down: CIR1/RVE2,\n  CCA1, RVE1 (auxin gate)", col = C_NAVY, bold = TRUE),
    list(text = "\u2022 Wall: XTH31 (\u22122.44) dn,\n  EXO & AtPMEI11 up", col = C_SLATE, bold = FALSE),
    list(text = "\u2022 RNA/chaperones: GRP7,\n  ECT8 (m\u2076A) dn, HSP70-9", col = C_VERM, bold = TRUE)
  ),
  mini_plot = m4, layout = "right", hdr_h = 0.172, split_frac = 0.41,
  font_body = 8.9, y_bot = 0.175
)

card5 <- make_visual_card(
  "5. Translational Filter (STAR + DeltaTE)", C_MAGENTA, C_MAGENTA, "#FDF2F8",
  bullets = list(
    list(text = "\u2022 Raw-FASTQ CRA028515/42 (\u03c1 = 0.93\u20130.96)", col = C_NAVY, bold = TRUE),
    list(text = "\u2022 Buffered: CCA1, RVE1, XTH31, SAMDC2 uORF", col = C_SLATE, bold = FALSE)
  ),
  mini_plot = m5, layout = "bottom", hdr_h = 0.172, split_frac = 0.475,
  font_body = 8.9, y_bot = 0.610
)

card6 <- make_visual_card(
  "6. CellChat_4_plants & PPA-16/17", C_TEAL, C_TEAL, "#F0FDFA",
  bullets = list(
    list(text = "\u2022 +52% L\u2013R (1,724->2,621)\n  LRC <-> Atricho hub", col = C_TEAL, bold = TRUE),
    list(text = "\u2022 Up: PIN2\u2013AUX1 (4.3\u00d7),\n  BR, DORN1/HPCA1, PEP", col = C_NAVY, bold = TRUE),
    list(text = "\u2022 PPA-16: CLV3/CLV1 +0.61\n  & PDCB callose +0.39", col = C_SLATE, bold = FALSE)
  ),
  mini_plot = m6, layout = "right", hdr_h = 0.172, split_frac = 0.515,
  font_body = 8.5, y_bot = 0.175
)

card7 <- make_visual_card(
  "7. Phenomics & BLSS Space Agronomy", C_GREEN, C_GREEN, "#ECFDF5",
  bullets = list(
    list(text = "\u2022 Lost angle (51.2\u00b0 vs 45.3\u00b0)\n  NO swelling (4/6 thinner)", col = C_GREEN, bold = TRUE),
    list(text = "\u2022 Crop levers: DRO1/qSOR1,\n  LEDs, HSP70-9 & airflow", col = C_NAVY, bold = TRUE),
    list(text = "\u2022 <2 min freeze | SPOKE\n  MCP graph (67N / 87E)", col = C_SLATE, bold = FALSE)
  ),
  mini_plot = m7, layout = "right", hdr_h = 0.172, split_frac = 0.44,
  font_body = 8.8, y_bot = 0.175
)

# ------------------------------------------------------------------------------
# 6. Center Container, Compact Footer Audit Strip, Banner, & Connector Arrows
# ------------------------------------------------------------------------------
hero_bg <- gTree(children = gList(
  roundrectGrob(x = 0.5, y = 0.5, width = 0.994, height = 0.994, r = unit(0.018, "snpc"),
                gp = gpar(fill = C_BG_HERO, col = C_BORDER, lwd = 1.6)),
  roundrectGrob(x = 0.5, y = 0.976, width = 0.988, height = 0.044, r = unit(0.016, "snpc"),
                gp = gpar(fill = "#E2E8F0", col = "#CBD5E1", lwd = 0.8)),
  textGrob("Tissue-Specific Root Anatomy (ggPlantmap + 27,653 Cells)",
           x = 0.5, y = 0.976,
           gp = gpar(col = C_NAVY, fontsize = 10.2, fontface = "bold", fontfamily = "sans"))
))

footer_strip <- gTree(children = gList(
  roundrectGrob(x = 0.5, y = 0.75, width = 0.965, height = 0.46, r = unit(0.08, "snpc"),
                gp = gpar(fill = "white", col = C_BLUE, lwd = 1.2)),
  textGrob("75\u201383% Cell-Intrinsic  |  17\u201325% Lineage Plasticity",
           x = 0.5, y = 0.845, gp = gpar(col = C_BLUE, fontsize = 9.0, fontface = "bold", fontfamily = "sans")),
  textGrob("Validated on OSD-208 microdissected apex (Zone I 10.5% vs. Zone II 0.0%)",
           x = 0.5, y = 0.635, gp = gpar(col = C_MUTED, fontsize = 7.8, fontfamily = "sans")),
  roundrectGrob(x = 0.5, y = 0.24, width = 0.965, height = 0.46, r = unit(0.08, "snpc"),
                gp = gpar(fill = "#FFFBEB", col = "#D97706", lwd = 1.1, lty = "dashed")),
  textGrob("Protoplasting Audit: HSP17/Hypoxia inverted vs. intact CARA & OSD-193\nOSD-565 Whole-Seedling Hypoxia Flip: Leaf +0.16 vs. Root \u22120.10",
           x = 0.5, y = 0.24, gp = gpar(col = "#92400E", fontsize = 7.3, fontface = "bold", fontfamily = "sans", lineheight = 1.16))
))

banner <- gTree(children = gList(
  roundrectGrob(x = 0.5, y = 0.52, width = 0.996, height = 0.92, r = unit(0.08, "snpc"),
                gp = gpar(fill = C_NAVY, col = C_NAVY)),
  rectGrob(x = 0.5, y = 0.06, width = 0.996, height = 0.08,
           gp = gpar(fill = C_CRIMSON, col = NA)),
  textGrob("Tissue-Specific Multi-Scale Adaptation of Plant Roots to Simulated & Orbital Microgravity",
           x = 0.5, y = 0.68, gp = gpar(col = "white", fontsize = 15.6, fontface = "bold", fontfamily = "sans")),
  textGrob("Rice DRA013338 (25 runs)  \u00b7  Arabidopsis CRA028515/42 (STAR+DESeq2/DeltaTE)  \u00b7  CRA032965 scRNA-seq (27,653 cells)  \u00b7  NASA OSDR (6 studies)  \u00b7  CellChat_4_plants  \u00b7  PPA-01\u201317  \u00b7  SPOKE MCP",
           x = 0.5, y = 0.29, gp = gpar(col = "#CBD5E1", fontsize = 8.4, fontfamily = "sans"))
))

arrows_grob <- gTree(children = gList(
  segmentsGrob(x0 = 0.311, x1 = 0.323, y0 = 0.780, y1 = 0.780,
               arrow = arrow(length = unit(0.15, "cm"), type = "closed"), gp = gpar(col = C_GREEN, lwd = 1.9, fill = C_GREEN)),
  segmentsGrob(x0 = 0.311, x1 = 0.323, y0 = 0.483, y1 = 0.483,
               arrow = arrow(length = unit(0.15, "cm"), type = "closed"), gp = gpar(col = C_BLUE, lwd = 1.9, fill = C_BLUE)),
  segmentsGrob(x0 = 0.311, x1 = 0.323, y0 = 0.163, y1 = 0.163,
               arrow = arrow(length = unit(0.15, "cm"), type = "closed"), gp = gpar(col = C_VERM, lwd = 1.9, fill = C_VERM)),
  segmentsGrob(x0 = 0.677, x1 = 0.689, y0 = 0.804, y1 = 0.804,
               arrow = arrow(length = unit(0.15, "cm"), type = "closed"), gp = gpar(col = C_NAVY, lwd = 1.9, fill = C_NAVY)),
  segmentsGrob(x0 = 0.677, x1 = 0.689, y0 = 0.576, y1 = 0.576,
               arrow = arrow(length = unit(0.15, "cm"), type = "closed"), gp = gpar(col = C_MAGENTA, lwd = 1.9, fill = C_MAGENTA)),
  segmentsGrob(x0 = 0.677, x1 = 0.689, y0 = 0.347, y1 = 0.347,
               arrow = arrow(length = unit(0.15, "cm"), type = "closed"), gp = gpar(col = C_TEAL, lwd = 1.9, fill = C_TEAL)),
  segmentsGrob(x0 = 0.677, x1 = 0.689, y0 = 0.118, y1 = 0.118,
               arrow = arrow(length = unit(0.15, "cm"), type = "closed"), gp = gpar(col = C_GREEN, lwd = 1.9, fill = C_GREEN))
))

# ------------------------------------------------------------------------------
# 7. Assemble Edge-to-Edge Full-Page Canvas (11.4 x 10.6 in)
# ------------------------------------------------------------------------------
ga <- ggdraw(xlim = c(0, 1), ylim = c(0, 1)) +
  theme(plot.background = element_rect(fill = "white", color = NA)) +
  draw_grob(banner, x = 0.006, y = 0.922, width = 0.988, height = 0.072) +
  # Left column (3 gravity regime visual cards)
  draw_plot(card1, x = 0.006, y = 0.648, width = 0.304, height = 0.266) +
  draw_plot(card2, x = 0.006, y = 0.328, width = 0.304, height = 0.310) +
  draw_plot(card3, x = 0.006, y = 0.008, width = 0.304, height = 0.310) +
  # Center Hero Stage (tightened ggPlantmap + audit footer)
  draw_grob(hero_bg, x = 0.324, y = 0.008, width = 0.352, height = 0.906) +
  draw_plot(p_long,  x = 0.326, y = 0.434, width = 0.348, height = 0.436) +
  draw_plot(p_cross, x = 0.326, y = 0.138, width = 0.348, height = 0.296) +
  draw_grob(footer_strip, x = 0.328, y = 0.012, width = 0.344, height = 0.122) +
  # Right column (4 mechanistic & agronomy visual cards)
  draw_plot(card4, x = 0.690, y = 0.694, width = 0.304, height = 0.220) +
  draw_plot(card5, x = 0.690, y = 0.466, width = 0.304, height = 0.219) +
  draw_plot(card6, x = 0.690, y = 0.237, width = 0.304, height = 0.220) +
  draw_plot(card7, x = 0.690, y = 0.008, width = 0.304, height = 0.220) +
  draw_grob(arrows_grob, x = 0, y = 0, width = 1, height = 1)

# ------------------------------------------------------------------------------
# 8. Export PDF (Quartz), SVG, and 300-DPI PNG
# ------------------------------------------------------------------------------
out_dir <- file.path(repo_root, "latex_npj_microgravity/figures")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

out_pdf <- file.path(out_dir, "graphical_abstract.pdf")
out_svg <- file.path(out_dir, "graphical_abstract.svg")
out_png <- file.path(out_dir, "graphical_abstract.png")
doc_png <- file.path(repo_root, "docs/assets/graphical_abstract_npj.png")

grDevices::quartz(file = out_pdf, type = "pdf", width = 11.4, height = 10.6)
print(ga)
grDevices::dev.off()
ggsave(out_svg, ga, width = 11.4, height = 10.6, device = svglite)
ggsave(out_png, ga, width = 11.4, height = 10.6, dpi = 300, bg = "white")
file.copy(out_png, doc_png, overwrite = TRUE)

message("[Graphical Abstract] Exported high-density 11.4 x 10.6 in ggPlantmap + 7 mini-vector figure.")
