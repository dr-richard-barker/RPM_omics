#!/usr/bin/env Rscript
# 06_cara_auxin_and_phenomics.R
# Cross-platform comparison of auxin-transport carriers (PIN1/2/3/4/7, AUX1, LAX1-3)
# across CRA032965 scRNA-seq root-tip lineages vs. CARA (OSD-120) bulk spaceflight
# contrasts, integrated with Virtual Root gravity dose-response predictions and
# calibrated root morphometrics validation (OSD-121, ABRS, RootNav RSML, 18-way skew).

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
out_dir <- file.path(repo_root, "integration/results/cara_modelling")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# -------------------------------------------------------------------------
# 1. Load data
# -------------------------------------------------------------------------
sc_degs <- read_csv(
  file.path(repo_root, "results/downstream/celltype_degs_3D_vs_CK.csv"),
  show_col_types = FALSE
)
sc_global <- read_csv(
  file.path(repo_root, "results/downstream/global_degs_3D_vs_CK.csv"),
  show_col_types = FALSE
)
cara_aux <- read_csv(
  file.path(repo_root, "studies/cara_modelling/data/OSD120_auxin_machinery_flight_vs_ground.csv"),
  show_col_types = FALSE
)
morph <- read_csv(
  file.path(repo_root, "studies/cara_modelling/data/cara_root_morphometrics_summary.csv"),
  show_col_types = FALSE
)

# -------------------------------------------------------------------------
# 2. Extract auxin carrier log2FC across CRA032965 lineages & CARA bulk
# -------------------------------------------------------------------------
carrier_map <- tibble(
  gene = c("PIN1", "PIN2", "PIN3", "PIN4", "PIN7", "AUX1", "LAX1", "LAX2", "LAX3"),
  AGI  = c(
    "AT1G73590", "AT5G57090", "AT1G70940", "AT2G01420",
    "AT1G23080", "AT2G38120", "AT5G01240", "AT2G21050", "AT1G77690"
  )
)

sc_carriers <- sc_degs |>
  inner_join(carrier_map, by = c("gene" = "AGI")) |>
  transmute(
    platform = "CRA032965 scRNA-seq",
    context  = cell_type,
    gene     = gene.y,
    AGI      = gene,
    log2FC   = avg_log2FC,
    p_val_adj = p_val_adj,
    sig_flag = case_when(
      p_val_adj < 0.001 ~ "***",
      p_val_adj < 0.01  ~ "**",
      p_val_adj < 0.05  ~ "*",
      TRUE              ~ ""
    )
  )

sc_global_carriers <- sc_global |>
  inner_join(carrier_map, by = c("gene" = "AGI")) |>
  transmute(
    platform = "CRA032965 Global",
    context  = "Global (3D vs CK)",
    gene     = gene.y,
    AGI      = gene,
    log2FC   = avg_log2FC,
    p_val_adj = p_val_adj,
    sig_flag = case_when(
      p_val_adj < 0.001 ~ "***",
      p_val_adj < 0.01  ~ "**",
      p_val_adj < 0.05  ~ "*",
      TRUE              ~ ""
    )
  )

cara_carriers <- cara_aux |>
  transmute(
    platform = "CARA OSD-120 Bulk",
    context  = paste0(ecotype, " · ", treatment),
    gene     = gene,
    AGI      = AGI,
    log2FC   = log2FC_flight_vs_ground,
    p_val_adj = NA_real_,
    sig_flag = ""
  )

combined_carriers <- bind_rows(cara_carriers, sc_global_carriers, sc_carriers)
write_tsv(combined_carriers, file.path(out_dir, "auxin_carriers_sc_vs_cara.tsv"))

# Compute Virtual Root pin37 parameter for CARA conditions & CRA032965 Columella
pin37_cara <- cara_aux |>
  filter(gene %in% c("PIN3", "PIN7")) |>
  group_by(ecotype, treatment) |>
  summarise(
    PIN3_log2FC = log2FC_flight_vs_ground[gene == "PIN3"][1],
    PIN7_log2FC = log2FC_flight_vs_ground[gene == "PIN7"][1],
    mean_linear_FC = mean(2^log2FC_flight_vs_ground, na.rm = TRUE),
    pin37_model = pmin(1, pmax(0, round(mean_linear_FC, 2))),
    .groups = "drop"
  ) |>
  mutate(source = "CARA OSD-120 Bulk", context = paste0(ecotype, " · ", treatment)) |>
  select(source, context, PIN3_log2FC, PIN7_log2FC, mean_linear_FC, pin37_model)

pin37_sc_col <- sc_carriers |>
  filter(context == "Columella", gene %in% c("PIN3", "PIN7")) |>
  summarise(
    PIN3_log2FC = log2FC[gene == "PIN3"][1],
    PIN7_log2FC = log2FC[gene == "PIN7"][1],
    mean_linear_FC = mean(2^log2FC, na.rm = TRUE),
    pin37_model = pmin(1, pmax(0, round(mean_linear_FC, 2)))
  ) |>
  mutate(source = "CRA032965 scRNA-seq", context = "Columella (3D vs CK)") |>
  select(source, context, PIN3_log2FC, PIN7_log2FC, mean_linear_FC, pin37_model)

pin37_summary <- bind_rows(pin37_cara, pin37_sc_col)
write_tsv(pin37_summary, file.path(out_dir, "pin37_parameter_summary.tsv"))
write_tsv(morph, file.path(out_dir, "cara_morphometrics_validation.tsv"))

# -------------------------------------------------------------------------
# 3. Build multi-panel Figure 7 (Auxin PIN3/7 + Gravity Series + Phenomics)
# -------------------------------------------------------------------------
# Panel A: Cross-platform auxin carrier heatmap
gene_order <- c("PIN1", "PIN2", "PIN3", "PIN4", "PIN7", "AUX1", "LAX1", "LAX2", "LAX3")
context_order <- c(
  "Col-0 · Dark", "Col-0 · Light",
  "Col-0 PhyD · Dark", "Col-0 PhyD · Light",
  "WS · Dark", "WS · Light",
  "Global (3D vs CK)",
  "Columella", "LRC", "QC", "Atrichoblast", "Trichoblast",
  "Cortex", "Endodermis", "Pericycle", "Vascular"
)

heat_df <- combined_carriers |>
  filter(context %in% context_order) |>
  mutate(
    gene = factor(gene, levels = gene_order),
    context = factor(context, levels = rev(context_order)),
    group = factor(
      ifelse(platform == "CARA OSD-120 Bulk", "CARA (OSD-120)", "CRA032965 (3D vs CK)"),
      levels = c("CARA (OSD-120)", "CRA032965 (3D vs CK)")
    ),
    lfc_cap = pmax(-2.0, pmin(2.0, log2FC)),
    label = ifelse(is.na(log2FC), "", sprintf("%.2f%s", log2FC, sig_flag))
  )

pA <- ggplot(heat_df, aes(x = gene, y = context, fill = lfc_cap)) +
  geom_tile(color = "white", linewidth = 0.4) +
  geom_text(aes(label = label), size = 2.4, color = "grey10") +
  facet_grid(group ~ ., scales = "free_y", space = "free_y") +
  scale_fill_gradient2(
    low = "#2166ac", mid = "#f7f7f7", high = "#b2182b",
    midpoint = 0, limits = c(-2, 2),
    name = expression(log[2]*"FC")
  ) +
  labs(
    title = "A. Auxin carrier log2FC: CARA (OSD-120) vs. CRA032965",
    x = NULL, y = NULL
  ) +
  theme_minimal(base_size = 9) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(face = "bold", angle = 30, hjust = 1),
    strip.text.y = element_text(face = "bold", size = 8),
    legend.position = "right",
    plot.title = element_text(face = "bold", size = 10)
  )

# Panel B: Virtual Root gravity dose-response asymmetry curve
grav_df <- tibble(
  regime = c("uG\n(0 g)", "Moon\n(0.16 g)", "Mars\n(0.38 g)", "Earth\n(1.0 g)", "Hyper-g\n(2.0 g)"),
  g_val  = c(0, 0.16, 0.38, 1.0, 2.0),
  asymmetry_pct = c(0, 10, 21, 36, 41)
)

pB <- ggplot(grav_df, aes(x = g_val, y = asymmetry_pct)) +
  geom_line(color = "#0f766e", linewidth = 1.1) +
  geom_point(size = 3.2, color = "#0f766e", fill = "white", shape = 21, stroke = 1.2) +
  geom_text(
    aes(label = paste0(regime, "\n", asymmetry_pct, "%")),
    vjust = -0.55, size = 2.4, lineheight = 0.88, color = "grey15"
  ) +
  scale_x_continuous(limits = c(-0.2, 2.25), breaks = c(0, 0.5, 1.0, 1.5, 2.0)) +
  scale_y_continuous(limits = c(0, 58), breaks = seq(0, 50, 10)) +
  labs(
    title = "B. Virtual Root gravity asymmetry curve",
    subtitle = "Predicted lateral auxin bias across gravity regimes",
    x = "Gravity level (g)",
    y = "Auxin asymmetry (%)"
  ) +
  theme_minimal(base_size = 9) +
  theme(
    plot.title = element_text(face = "bold", size = 10),
    plot.subtitle = element_text(size = 8, color = "grey35")
  )

# Panel C: Directional disorganisation (OSD-121 & ABRS angle dispersion)
disp_df <- tibble(
  study = factor(
    c("OSD-121\n(p < 1e-4)", "OSD-121\n(p < 1e-4)",
      "ABRS Dispersion\n(descriptive)", "ABRS Dispersion\n(descriptive)",
      "ABRS |Angle|\n(descriptive)", "ABRS |Angle|\n(descriptive)"),
    levels = c("OSD-121\n(p < 1e-4)", "ABRS Dispersion\n(descriptive)", "ABRS |Angle|\n(descriptive)")
  ),
  condition = factor(rep(c("Ground (1g)", "Flight (uG)"), 3), levels = c("Ground (1g)", "Flight (uG)")),
  degrees = c(45.3, 51.2, 57.7, 59.1, 48.7, 51.7)
)

pC <- ggplot(disp_df, aes(x = study, y = degrees, fill = condition)) +
  geom_col(position = position_dodge(width = 0.7), width = 0.62) +
  geom_text(
    aes(label = sprintf("%.1f°", degrees)),
    position = position_dodge(width = 0.7), vjust = -0.35, size = 2.6
  ) +
  scale_fill_manual(values = c("Ground (1g)" = "#64748b", "Flight (uG)" = "#d97706"), name = NULL) +
  scale_y_continuous(limits = c(0, 72)) +
  labs(
    title = "C. Directional disorganisation confirmed",
    subtitle = "Root-angle dispersion rises in orbital flight",
    x = NULL, y = "Angle (degrees)"
  ) +
  theme_minimal(base_size = 9) +
  theme(
    legend.position = "top",
    plot.title = element_text(face = "bold", size = 10),
    plot.subtitle = element_text(size = 8, color = "grey35")
  )

# Panel D: RootNav length vs diameter % change (testing short-fat hypothesis)
rn_df <- morph |>
  filter(dataset == "RootNav (CARA)") |>
  select(metric, genotype, light, delta_pct) |>
  mutate(
    cond = paste0(genotype, " · ", light),
    metric = recode(metric, "Root length" = "Δ Length (%)", "Root diameter" = "Δ Diameter (%)")
  ) |>
  pivot_wider(names_from = metric, values_from = delta_pct)

pD <- ggplot(rn_df, aes(x = `Δ Length (%)`, y = `Δ Diameter (%)`, label = cond)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50", linewidth = 0.5) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50", linewidth = 0.5) +
  annotate("rect", xmin = -28, xmax = 0, ymin = 0, ymax = 36,
           fill = "#fee2e2", alpha = 0.35) +
  annotate("text", x = -14, y = 33, label = "Shorter / Wider",
           size = 2.5, color = "#64748b", fontface = "italic") +
  geom_point(aes(color = light), size = 3.2) +
  geom_text(
    aes(
      vjust = ifelse(cond == "PhyD · Dark", 1.75, ifelse(cond == "Col-0 · Dark", 1.65, -0.85)),
      hjust = ifelse(cond == "PhyD · Light", 0.78, ifelse(cond == "Col-0 · Dark", 0.25, 0.5))
    ),
    size = 2.4, color = "grey15"
  ) +
  scale_color_manual(values = c("Light" = "#0284c7", "Dark" = "#475569"), name = NULL) +
  scale_x_continuous(limits = c(-28, 4)) +
  scale_y_continuous(limits = c(-27, 37)) +
  labs(
    title = "D. CARA RootNav: Length vs. Diameter",
    subtitle = "Shorter in 6/6; narrower in 4/6 (wider only in PhyD·Light)",
    x = expression("Flight vs. Ground " * Delta * " Length (%)"),
    y = expression("Flight vs. Ground " * Delta * " Diameter (%)")
  ) +
  theme_minimal(base_size = 9) +
  theme(
    legend.position = "top",
    plot.title = element_text(face = "bold", size = 10),
    plot.subtitle = element_text(size = 8, color = "grey35")
  )

fig7 <- (pA | (pB / pC / pD)) +
  plot_layout(widths = c(1.22, 1.0)) +
  plot_annotation(
    title = "Auxin-Transport Modelling (PIN3/PIN7 → Virtual Root) & Root Phenomics Validation",
    theme = theme(plot.title = element_text(face = "bold", size = 12, hjust = 0.5))
  )

fig_pdf <- file.path(repo_root, "latex_scrnaseq/figures/fig7_auxin_pin37_and_phenomics.pdf")
fig_png <- file.path(repo_root, "latex_scrnaseq/figures/fig7_auxin_pin37_and_phenomics.png")
ggsave(fig_pdf, fig7, width = 12.2, height = 8.4, device = "pdf")
ggsave(fig_png, fig7, width = 12.2, height = 8.4, dpi = 300)

# -------------------------------------------------------------------------
# 4. Write LaTeX Table 5 (Validation Scorecard & pin37 Parameterisation)
# -------------------------------------------------------------------------
tex_lines <- c(
  "\\begin{table}[htbp]",
  "\\centering",
  "\\caption{\\textbf{Integration of \\texttt{CARA\\_GeneLab\\_AWG} \\textit{PIN3/PIN7} parameterisation, Virtual Root predictions, and calibrated root morphometrics validation.} Single-cell \\texttt{CRA032965} Columella measurements independently corroborate bulk \\texttt{OSD-120} Col-0 Dark repression of the columella efflux module ($\\textit{PIN3}=-0.46, p_{\\text{adj}}=0.024$; $\\textit{PIN7}=-1.63, p_{\\text{adj}}=4.77\\times10^{-10}$; $\\texttt{pin37}=0.52$).}",
  "\\label{tab:auxin_phenomics}",
  "\\resizebox{\\textwidth}{!}{%",
  "\\begin{tabular}{lllrll}",
  "\\toprule",
  "\\textbf{Model / Hypothesis} & \\textbf{Dataset / Readout} & \\textbf{Comparison} & \\textbf{Value} & \\textbf{Stats} & \\textbf{Verdict} \\\\",
  "\\midrule",
  "$\\mu$G symmetric auxin $\\rightarrow$ lost direction & \\texttt{OSD-121} angle dispersion & Flight vs.\\ Ground & $51.2^\\circ$ vs.\\ $45.3^\\circ$ & Welch $t=7.6$, $p<10^{-4}$ & \\textbf{Confirmed} \\\\",
  "$\\mu$G symmetric auxin $\\rightarrow$ lost direction & ABRS time-lapse dispersion & Flight vs.\\ Ground & $59.1^\\circ$ vs.\\ $57.7^\\circ$ & Descriptive ($n=1$/cond.) & \\textbf{Consistent} \\\\",
  "Organising vector removal baseline & 18-way skew (RSML) & Agar vs.\\ Phytogel & $7.2^\\circ$ vs.\\ $5.7^\\circ$ & $p=0.003$; handedness $p<10^{-4}$ & \\textbf{Baseline} \\\\",
  "Columella \\textit{PIN3/PIN7} $\\rightarrow$ QC confinement & \\texttt{OSD-120} Col-0 Dark & Flight / Ground & \\texttt{pin37 = 0.59} & \\textit{PIN3} $-0.65$; \\textit{PIN7} $-0.86$ & \\textbf{Supported (bulk)} \\\\",
  "Columella \\textit{PIN3/PIN7} $\\rightarrow$ QC confinement & \\texttt{CRA032965} Columella & \\texttt{Col\\_3D} / \\texttt{Col\\_CK} & \\texttt{pin37 = 0.52} & \\textit{PIN3} $p_{\\text{adj}}=0.024$; \\textit{PIN7} $p_{\\text{adj}}=4.8\\times10^{-10}$ & \\textbf{Supported (scRNA)} \\\\",
  "Spaceflight root shorter & CARA RootNav (6 cond.) & Flight vs.\\ Ground & $-1.2\\%$ to $-22.9\\%$ & Means only; area $p=0.30$ & Weak / calib.-sens. \\\\",
  "Spaceflight root fatter (short-fat) & CARA RootNav diameter & Flight vs.\\ Ground & Thinner 4/6 cond. & Wider only \\textit{phyD}\\,Light ($+29.1\\%$) & \\textbf{Not supported} \\\\",
  "Gravity dose--response asymmetry & Virtual Root model & $\\mu$G/Moon/Mars/1g/2g & $0/10/21/36/41\\%$ & Theoretical prediction & Untested (needs partial-$g$) \\\\",
  "\\bottomrule",
  "\\end{tabular}%",
  "}",
  "\\end{table}"
)
writeLines(tex_lines, file.path(repo_root, "latex_scrnaseq/tables/tab5_auxin_and_phenomics_validation.tex"))

# -------------------------------------------------------------------------
# 5. Update docs/data/summary_metrics.json with auxin_and_phenomics block
# -------------------------------------------------------------------------
json_path <- file.path(repo_root, "docs/data/summary_metrics.json")
metrics <- jsonlite::fromJSON(json_path, simplifyVector = FALSE)

metrics$auxin_and_phenomics <- list(
  source_repo = "https://github.com/dr-richard-barker/CARA_GeneLab_AWG",
  source_commit = "21de323",
  virtual_root_links = list(
    col0_dark_ug = "https://dr-richard-barker.github.io/virtual-root/#p=16&a=42&q=0.025&k=0.0012&c=0.59&g=0&m2=0&m1=0&d=0",
    earth_1g_ref = "https://dr-richard-barker.github.io/virtual-root/#p=16&a=42&q=0.025&k=0.0012&c=1&g=0&m2=0&m1=0&d=0"
  ),
  pin37_parameters = lapply(seq_len(nrow(pin37_summary)), function(i) {
    list(
      source = pin37_summary$source[i],
      context = pin37_summary$context[i],
      PIN3_log2FC = round(pin37_summary$PIN3_log2FC[i], 3),
      PIN7_log2FC = round(pin37_summary$PIN7_log2FC[i], 3),
      mean_linear_FC = round(pin37_summary$mean_linear_FC[i], 3),
      pin37_model = pin37_summary$pin37_model[i]
    )
  }),
  gravity_series = lapply(seq_len(nrow(grav_df)), function(i) {
    list(regime = gsub("\n", " ", grav_df$regime[i]), g = grav_df$g_val[i], asymmetry_pct = grav_df$asymmetry_pct[i])
  }),
  scorecard = list(
    list(prediction = "uG symmetric auxin -> loss of directional alignment", evidence = "OSD-121 angle dispersion 51.2 deg vs 45.3 deg (Welch t=7.6, p<1e-4); ABRS same direction; 18-way skew baseline", verdict = "Confirmed"),
    list(prediction = "Columella PIN3/PIN7 suppression -> auxin confined to QC", evidence = "OSD-120 Col-0 Dark (pin37=0.59); corroborated by CRA032965 Columella scRNA-seq (PIN3 -0.46, p_adj=0.024; PIN7 -1.63, p_adj=4.8e-10; pin37=0.52)", verdict = "Supported"),
    list(prediction = "Root length (CARA RootNav, 6 genotype x light cond.)", evidence = "Flight means 1.2% to 22.9% shorter across all 6 conditions; OSD-121 calibrated plant area p=0.30 (404 vs 393 mm2)", verdict = "Consistent modest trend"),
    list(prediction = "Root diameter (CARA RootNav, 6 genotype x light cond.)", evidence = "Narrower in 4/6 conditions (Col-0 Dark -14.5%, phyD Dark -18.6%, WS Light -9.4%, WS Dark -4.1%), unchanged in Col-0 Light (+2.0%), wider only in phyD Light (+29.1%)", verdict = "Genotype x light dependent"),
    list(prediction = "Gravity dose-response (0 / 10 / 21 / 36 / 41% asymmetry)", evidence = "Only 1 g vs uG flown; requires lunar/Martian partial-gravity centrifuge", verdict = "Untested")
  )
)

write_json(metrics, json_path, auto_unbox = TRUE, pretty = TRUE)

cat("=== pin37 Summary ===\n")
print(pin37_summary)
cat("\n=== Saved Figure 7 & Table 5 & summary_metrics.json ===\n")
