#!/usr/bin/env Rscript
# Unified Full-Page Figure 5 (a-g) for npj Microgravity:
#   Orbital Redox Divergence, Auxin-Transport Modeling, and Calibrated Root Phenomics
#
# Replaces the legacy side-by-side placement of two multi-panel PNGs (fig9 + fig7)
# with a single publication-grade vector montage featuring unified lowercase bold
# panel tags (a-g), harmonized Okabe-Ito colorblind-safe palettes, tight facet strips,
# and non-overlapping annotations sized to fill a full two-column npj Microgravity page.

suppressPackageStartupMessages({
  library(tidyverse)
  library(patchwork)
  library(jsonlite)
  library(svglite)
})

args <- commandArgs(trailingOnly = FALSE)
script_path <- sub("--file=", "", args[grep("--file=", args)])
integ_dir <- normalizePath(dirname(script_path))
repo_root <- normalizePath(file.path(integ_dir, ".."))

# -------------------------------------------------------------------------
# 1. Load precomputed verified tables
# -------------------------------------------------------------------------
rd_dir       <- file.path(repo_root, "studies/redox_decoder/data")
rd_res_dir   <- file.path(integ_dir, "results/redox_decoder")
cara_res_dir <- file.path(integ_dir, "results/cara_modelling")

study_stats  <- read_csv(file.path(rd_dir, "spaceflight_study_stats.csv"), show_col_types = FALSE)
all_summary  <- read_tsv(file.path(rd_res_dir, "redox_bulk_and_sc_summary.tsv"), show_col_types = FALSE)
ros_panel    <- read_tsv(file.path(rd_res_dir, "redox_ros_marker_panel.tsv"), show_col_types = FALSE)
carriers     <- read_tsv(file.path(cara_res_dir, "auxin_carriers_sc_vs_cara.tsv"), show_col_types = FALSE)
morph        <- read_tsv(file.path(cara_res_dir, "cara_morphometrics_validation.tsv"), show_col_types = FALSE)

# Global summary metrics from Redox_decoder study_stats / summary_metrics.json
sm_json <- fromJSON(file.path(repo_root, "docs/data/summary_metrics.json"))
mean_sf_err <- if (!is.null(sm_json$redox_decoder$mean_recon_err_spaceflight)) {
  sm_json$redox_decoder$mean_recon_err_spaceflight
} else {
  0.274
}
mean_gc_err <- if (!is.null(sm_json$redox_decoder$mean_recon_err_ground)) {
  sm_json$redox_decoder$mean_recon_err_ground
} else {
  0.131
}

# Shared npj Microgravity typography & palette
base_theme <- theme_minimal(base_size = 9.2, base_family = "sans") +
  theme(
    plot.title       = element_text(face = "bold", size = 10.2, color = "#0f172a", margin = margin(b = 2)),
    plot.subtitle    = element_text(size = 8.1, color = "#475569", margin = margin(b = 5)),
    axis.title       = element_text(size = 8.6, color = "#1e293b"),
    axis.text        = element_text(size = 8.0, color = "#1e293b"),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(color = "#e2e8f0", linewidth = 0.35),
    plot.margin      = margin(6, 8, 6, 6)
  )

# -------------------------------------------------------------------------
# Panel a: Redox_decoder CVAE reconstruction error
# -------------------------------------------------------------------------
highlight_ids <- c("OSD-120", "OSD-565", "OSD-193", "OSD-251")
ss_df <- study_stats |>
  filter(study %in% highlight_ids) |>
  select(study, mean_recon_err) |>
  bind_rows(
    tibble(study = "All 38 OSDR\nSpaceflight Mean", mean_recon_err = mean_sf_err),
    tibble(study = "Ground Redox\nBaseline (3,453)", mean_recon_err = mean_gc_err)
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

p_a <- ggplot(ss_df, aes(x = mean_recon_err, y = study, fill = grp)) +
  geom_col(width = 0.64) +
  geom_text(aes(label = sprintf("%.3f", mean_recon_err)),
            hjust = -0.14, size = 3.0, fontface = "bold", color = "#0f172a") +
  scale_fill_manual(
    values = c(
      "CARA (OSD-120)"   = "#D55E00",
      "Other focal OSDR" = "#0072B2",
      "OSDR mean"        = "#334155",
      "Ground baseline"  = "#94a3b8"
    ),
    guide = "none"
  ) +
  scale_x_continuous(limits = c(0, 0.46), expand = c(0, 0)) +
  labs(
    title = "Redox_decoder CVAE reconstruction error",
    subtitle = "CARA (OSD-120) = 2.9x ground baseline (p = 2.1e-66)",
    x = "Mean CVAE reconstruction error",
    y = NULL
  ) +
  base_theme +
  theme(axis.text.y = element_text(size = 8.4, face = "bold"))

# -------------------------------------------------------------------------
# Panel b: Spearman rho alignment with 20,869-gene CVAE redox-error weights
# -------------------------------------------------------------------------
plot_b_df <- all_summary |>
  mutate(
    context = factor(context, levels = context[order(rho_abs_lfc_err)]),
    regime  = factor(regime, levels = c("True flight", "Clinostat", "Clinostat (Leaf)", "scRNA-seq 3D-Clino"))
  )

p_b <- ggplot(plot_b_df, aes(x = rho_abs_lfc_err, y = context, fill = regime)) +
  geom_col(width = 0.72) +
  geom_text(
    aes(label = sprintf("%.3f (\u0394%.2f)", rho_abs_lfc_err, mean_signed_top500)),
    hjust = -0.06, size = 2.55, color = "#1e293b"
  ) +
  scale_fill_manual(
    values = c(
      "True flight"        = "#D55E00",
      "Clinostat"          = "#0072B2",
      "Clinostat (Leaf)"   = "#64748b",
      "scRNA-seq 3D-Clino" = "#009E73"
    ),
    name = NULL
  ) +
  scale_x_continuous(limits = c(0, 0.48), expand = c(0, 0)) +
  labs(
    title = "Alignment with 20,869-gene CVAE redox-error weights",
    subtitle = "Labels: Spearman \u03c1 (mean signed log2FC across top-500 error genes)",
    x = expression("Spearman " * rho * " (|" * log[2] * "FC|, " * log[2] * " err_ratio)"),
    y = NULL
  ) +
  base_theme +
  theme(
    legend.position   = "top",
    legend.text       = element_text(size = 7.8),
    legend.key.size   = unit(0.32, "cm"),
    legend.margin     = margin(0, 0, 2, 0),
    axis.text.y       = element_text(size = 7.6)
  ) +
  guides(fill = guide_legend(nrow = 1))

# -------------------------------------------------------------------------
# Panel c: Full-width canonical ROS-species & compartment marker heatmap
# -------------------------------------------------------------------------
ros_order <- c(
  "RBOHD", "RBOHF", "CSD1", "CSD2", "FSD1", "MSD1", "APX1", "APX2",
  "CAT2", "GPX7", "GR1", "DHAR1", "AOX1A", "ANAC017", "ZAT10", "ZAT12", "WRKY33"
)
ros_order <- ros_order[ros_order %in% unique(ros_panel$symbol)]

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
    symbol  = factor(symbol, levels = ros_order),
    context = factor(context, levels = rev(ctx_order)),
    grp = factor(
      ifelse(platform == "Intact Bulk", "Intact Bulk\n(Flight & Clinostat)", "CRA032965 scRNA-seq\n(3D vs. CK)"),
      levels = c("Intact Bulk\n(Flight & Clinostat)", "CRA032965 scRNA-seq\n(3D vs. CK)")
    ),
    lfc_cap = pmax(-2.5, pmin(2.5, log2FC)),
    lbl = ifelse(is.na(log2FC), "", sprintf("%.1f%s", log2FC, replace_na(sig, ""))),
    txt_col = ifelse(!is.na(lfc_cap) & abs(lfc_cap) >= 1.65, "white", "#0f172a")
  )

p_c <- ggplot(heat_ros, aes(x = symbol, y = context, fill = lfc_cap)) +
  geom_tile(color = "white", linewidth = 0.45) +
  geom_text(aes(label = lbl, color = txt_col), size = 2.45, fontface = "plain") +
  scale_color_identity() +
  facet_grid(grp ~ ., scales = "free_y", space = "free_y") +
  scale_fill_gradient2(
    low = "#0072B2", mid = "#f8fafc", high = "#D55E00",
    midpoint = 0, limits = c(-2.5, 2.5),
    name = expression(log[2]*"FC")
  ) +
  scale_x_discrete(expand = c(0, 0)) +
  scale_y_discrete(expand = c(0, 0)) +
  labs(
    title = "Canonical ROS-species, scavenging, and retrograde stress markers across bulk and single-cell root contexts",
    subtitle = "Okabe-Ito diverging scale capped at \u00b12.5 log2FC; stars denote BH-adjusted significance (* p<0.05, ** p<0.01, *** p<0.001)",
    x = NULL, y = NULL
  ) +
  base_theme +
  theme(
    panel.grid       = element_blank(),
    axis.text.x      = element_text(angle = 30, hjust = 1, face = "bold.italic", size = 8.4),
    axis.text.y      = element_text(size = 7.9),
    strip.background = element_rect(fill = "#f1f5f9", color = "#cbd5e1", linewidth = 0.4),
    strip.text.y     = element_text(face = "bold", size = 8.0, color = "#0f172a", margin = margin(4, 4, 4, 4)),
    legend.key.height = unit(1.0, "cm"),
    legend.key.width  = unit(0.35, "cm"),
    panel.spacing.y  = unit(0.22, "cm")
  )

# -------------------------------------------------------------------------
# Panel d: Auxin efflux/influx carrier log2FC heatmap (unified Okabe-Ito)
# -------------------------------------------------------------------------
gene_order <- c("PIN1", "PIN2", "PIN3", "PIN4", "PIN7", "AUX1", "LAX1", "LAX2", "LAX3")
aux_ctx_order <- c(
  "Col-0 · Dark", "Col-0 · Light",
  "Col-0 PhyD · Dark", "Col-0 PhyD · Light",
  "WS · Dark", "WS · Light",
  "Global (3D vs CK)",
  "Columella", "LRC", "QC", "Atrichoblast", "Trichoblast",
  "Cortex", "Endodermis", "Pericycle", "Vascular"
)

heat_aux <- carriers |>
  filter(context %in% aux_ctx_order) |>
  mutate(
    gene    = factor(gene, levels = gene_order[gene_order %in% unique(gene)]),
    context = factor(context, levels = rev(aux_ctx_order)),
    group = factor(
      ifelse(platform == "CARA OSD-120 Bulk", "CARA (OSD-120)\nBulk Flight", "CRA032965\n(3D vs. CK)"),
      levels = c("CARA (OSD-120)\nBulk Flight", "CRA032965\n(3D vs. CK)")
    ),
    lfc_cap = pmax(-2.0, pmin(2.0, log2FC)),
    label   = ifelse(is.na(log2FC), "", sprintf("%.2f%s", log2FC, replace_na(sig_flag, ""))),
    txt_col = ifelse(!is.na(lfc_cap) & abs(lfc_cap) >= 1.35, "white", "#0f172a")
  )

p_d <- ggplot(heat_aux, aes(x = gene, y = context, fill = lfc_cap)) +
  geom_tile(color = "white", linewidth = 0.45) +
  geom_text(aes(label = label, color = txt_col), size = 2.45) +
  scale_color_identity() +
  facet_grid(group ~ ., scales = "free_y", space = "free_y") +
  scale_fill_gradient2(
    low = "#0072B2", mid = "#f8fafc", high = "#D55E00",
    midpoint = 0, limits = c(-2.0, 2.0),
    name = expression(log[2]*"FC")
  ) +
  scale_x_discrete(expand = c(0, 0), drop = TRUE) +
  scale_y_discrete(expand = c(0, 0)) +
  labs(
    title = "Auxin efflux & influx carriers: CARA vs. CRA032965",
    subtitle = "Concordant PIN3/PIN7 repression in Columella & CARA Dark; PIN2/AUX1 up in LRC",
    x = NULL, y = NULL
  ) +
  base_theme +
  theme(
    panel.grid        = element_blank(),
    axis.text.x       = element_text(face = "bold.italic", angle = 30, hjust = 1, size = 8.4),
    axis.text.y       = element_text(size = 8.0),
    strip.background  = element_rect(fill = "#f1f5f9", color = "#cbd5e1", linewidth = 0.4),
    strip.text.y      = element_text(face = "bold", size = 7.8, color = "#0f172a", margin = margin(4, 4, 4, 4)),
    legend.key.height = unit(0.95, "cm"),
    legend.key.width  = unit(0.32, "cm"),
    panel.spacing.y   = unit(0.22, "cm")
  )

# -------------------------------------------------------------------------
# Panel e: Virtual Root gravity dose-response asymmetry curve
# -------------------------------------------------------------------------
grav_df <- tibble(
  regime        = c("\u03bcg (0 g)\n0%", "Moon (0.16 g)\n10%", "Mars (0.38 g)\n21%", "Earth (1.0 g)\n36%", "Hyper-g (2.0 g)\n41%"),
  g_val         = c(0, 0.16, 0.38, 1.0, 2.0),
  asymmetry_pct = c(0, 10, 21, 36, 41),
  lx            = c(0.42, 0.04, 0.42, 1.05, 1.88),
  ly            = c(2.0,  26.5, 42.0, 52.0, 56.5)
)

p_e <- ggplot(grav_df, aes(x = g_val, y = asymmetry_pct)) +
  geom_area(fill = "#009E73", alpha = 0.09) +
  geom_line(color = "#009E73", linewidth = 1.15) +
  geom_segment(aes(xend = lx, yend = ly - 4.2), color = "#94a3b8", linewidth = 0.35) +
  geom_point(size = 3.2, color = "#009E73", fill = "white", shape = 21, stroke = 1.3) +
  geom_text(
    aes(x = lx, y = ly, label = regime),
    size = 2.6, lineheight = 0.90, color = "#0f172a", fontface = "bold"
  ) +
  scale_x_continuous(limits = c(-0.24, 2.25), breaks = c(0, 0.5, 1.0, 1.5, 2.0)) +
  scale_y_continuous(limits = c(-2, 66), breaks = seq(0, 60, 15)) +
  labs(
    title = "Virtual Root gravity asymmetry curve",
    subtitle = "Predicted lateral auxin bias across partial- and hyper-g",
    x = "Gravity level (g)",
    y = "Auxin asymmetry (%)"
  ) +
  base_theme

# -------------------------------------------------------------------------
# Panel f: Directional disorganization (OSD-121 & ABRS angle dispersion)
# -------------------------------------------------------------------------
disp_df <- tibble(
  study = factor(
    c("OSD-121\n(p < 1e-4)", "OSD-121\n(p < 1e-4)",
      "ABRS Dispersion\n(descriptive)", "ABRS Dispersion\n(descriptive)",
      "ABRS |Angle|\n(descriptive)", "ABRS |Angle|\n(descriptive)"),
    levels = c("OSD-121\n(p < 1e-4)", "ABRS Dispersion\n(descriptive)", "ABRS |Angle|\n(descriptive)")
  ),
  condition = factor(rep(c("Ground (1g)", "Flight (\u03bcg)"), 3), levels = c("Ground (1g)", "Flight (\u03bcg)")),
  degrees   = c(45.3, 51.2, 57.7, 59.1, 48.7, 51.7)
)

p_f <- ggplot(disp_df, aes(x = study, y = degrees, fill = condition)) +
  geom_col(position = position_dodge(width = 0.68), width = 0.60) +
  geom_text(
    aes(label = sprintf("%.1f\u00b0", degrees)),
    position = position_dodge(width = 0.68), vjust = -0.35, size = 2.8, fontface = "bold", color = "#0f172a"
  ) +
  scale_fill_manual(values = c("Ground (1g)" = "#64748b", "Flight (\u03bcg)" = "#D55E00"), name = NULL) +
  scale_y_continuous(limits = c(0, 72), expand = c(0, 0)) +
  labs(
    title = "Directional disorganization confirmed",
    subtitle = "Root-angle dispersion increases in orbital flight",
    x = NULL, y = "Angle (degrees)"
  ) +
  base_theme +
  theme(
    legend.position = "top",
    legend.key.size = unit(0.32, "cm"),
    legend.margin   = margin(0, 0, 2, 0),
    axis.text.x     = element_text(size = 8.0, face = "bold")
  )

# -------------------------------------------------------------------------
# Panel g: CARA RootNav Length vs. Diameter (% change)
# -------------------------------------------------------------------------
rn_df <- morph |>
  filter(dataset == "RootNav (CARA)") |>
  select(metric, genotype, light, delta_pct) |>
  mutate(
    cond   = paste0(genotype, " \u00b7 ", light),
    metric = recode(metric, "Root length" = "dLength", "Root diameter" = "dDiam")
  ) |>
  pivot_wider(names_from = metric, values_from = delta_pct) |>
  mutate(
    # Explicit non-overlapping label coordinates (zero dashed-line or point collisions)
    lx = case_when(
      cond == "PhyD \u00b7 Light"  ~ -8.2,
      cond == "Col-0 \u00b7 Light" ~ -21.8,
      cond == "WS \u00b7 Dark"     ~ -17.5,
      cond == "WS \u00b7 Light"    ~ -2.2,
      cond == "Col-0 \u00b7 Dark"  ~ -3.0,
      cond == "PhyD \u00b7 Dark"   ~ -17.2,
      TRUE ~ dLength
    ),
    ly = case_when(
      cond == "PhyD \u00b7 Light"  ~  24.5,
      cond == "Col-0 \u00b7 Light" ~  11.5,
      cond == "WS \u00b7 Dark"     ~ -10.0,
      cond == "WS \u00b7 Light"    ~  -4.2,
      cond == "Col-0 \u00b7 Dark"  ~ -23.5,
      cond == "PhyD \u00b7 Dark"   ~ -24.0,
      TRUE ~ dDiam + 5
    )
  )

p_g <- ggplot(rn_df, aes(x = dLength, y = dDiam)) +
  annotate("rect", xmin = -28, xmax = 0, ymin = 0, ymax = 36,
           fill = "#fee2e2", alpha = 0.40) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "#64748b", linewidth = 0.45) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "#64748b", linewidth = 0.45) +
  annotate("text", x = -14.5, y = 32.8, label = "Shorter / Wider (canonical 'short-fat')",
           size = 2.65, color = "#991b1b", fontface = "italic") +
  geom_segment(aes(xend = lx, yend = ly), color = "#94a3b8", linewidth = 0.35) +
  geom_point(aes(color = light), size = 3.4) +
  geom_label(aes(x = lx, y = ly, label = cond),
             size = 2.55, fontface = "bold", color = "#0f172a",
             fill = alpha("white", 0.88), linewidth = 0, label.padding = unit(0.12, "lines")) +
  scale_color_manual(values = c("Light" = "#0072B2", "Dark" = "#334155"), name = NULL) +
  scale_x_continuous(limits = c(-28, 4.5), breaks = seq(-25, 0, 5)) +
  scale_y_continuous(limits = c(-28, 37), breaks = seq(-20, 30, 10)) +
  labs(
    title = "CARA RootNav: Length vs. Diameter",
    subtitle = "Shorter in 6/6; narrower in 4/6 (refuting radial swelling)",
    x = expression("Flight vs. Ground " * Delta * " Length (%)"),
    y = expression("Flight vs. Ground " * Delta * " Diameter (%)")
  ) +
  base_theme +
  theme(
    legend.position = "top",
    legend.key.size = unit(0.32, "cm"),
    legend.margin   = margin(0, 0, 2, 0)
  )

# -------------------------------------------------------------------------
# 2. Assemble full-page 7-panel (a-g) montage with clean npj tag styling
# -------------------------------------------------------------------------
row1 <- (p_a | p_b) + plot_layout(widths = c(0.44, 0.56))
row3 <- (p_d | (p_e / p_f / p_g)) + plot_layout(widths = c(0.54, 0.46))

fig5 <- (row1 / p_c / row3) +
  plot_layout(heights = c(1.00, 1.18, 1.56)) +
  plot_annotation(
    tag_levels = "a",
    theme = theme(
      plot.margin = margin(4, 6, 4, 4)
    )
  ) &
  theme(
    plot.tag = element_text(face = "bold", size = 13.5, family = "sans", color = "#0f172a"),
    plot.tag.position = c(0.005, 0.995)
  )

# -------------------------------------------------------------------------
# 3. Export PDF, SVG, and 300-DPI PNG
# -------------------------------------------------------------------------
out_dir <- file.path(repo_root, "latex_npj_microgravity/figures")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

out_pdf <- file.path(out_dir, "fig_redox_auxin_phenomics.pdf")
out_svg <- file.path(out_dir, "fig_redox_auxin_phenomics.svg")
out_png <- file.path(out_dir, "fig_redox_auxin_phenomics.png")
doc_png <- file.path(repo_root, "docs/assets/fig_redox_auxin_phenomics.png")

ggsave(out_pdf, fig5, width = 13.0, height = 16.2, device = cairo_pdf)
ggsave(out_svg, fig5, width = 13.0, height = 16.2, device = svglite)
ggsave(out_png, fig5, width = 13.0, height = 16.2, dpi = 300, bg = "white")
file.copy(out_png, doc_png, overwrite = TRUE)

message("[Figure 5] Exported unified 7-panel (a-g) montage:")
message("  - ", out_pdf)
message("  - ", out_svg)
message("  - ", out_png)
message("  - ", doc_png)
