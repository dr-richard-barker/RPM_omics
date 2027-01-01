#!/usr/bin/env Rscript
# ==============================================================================
# 10b_build_ggplantmap_graphical_abstract.R
# Full-page (13.5 x 16.0 in) portrait Graphical Abstract for npj Microgravity
# built natively in R with the ggPlantmap package (ggPm.At.roottip.longitudinal
# + ggPm.At.rootmatur.crosssection), colored by empirical 3-Way Conserved Up
# (n = 194) CRA032965 scRNA-seq module score shifts (Delta = 3D - 1g), and
# updated with all reprocessed STAR+DESeq2/DeltaTE, CellChat_4_plants,
# plant-pathway-atlas (PPA-12/16/17), and SPOKE-Plant-GeneLab MCP findings.
#
# Outputs:
#   latex_npj_microgravity/figures/graphical_abstract.{pdf,svg,png}
#   docs/assets/graphical_abstract.png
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

# Palette (Okabe-Ito colorblind-safe + npj Microgravity navy/crimson)
C_NAVY    <- "#0F172A"
C_CRIMSON <- "#9B1B30"
C_BLUE    <- "#0072B2"
C_VERM    <- "#D55E00"
C_GREEN   <- "#009E73"
C_TEAL    <- "#0D9488"
C_MAGENTA <- "#B04E85"
C_SLATE   <- "#334155"
C_MUTED   <- "#475569"
C_BORDER  <- "#CBD5E1"
C_BG_HERO <- "#F8FAFC"

# ------------------------------------------------------------------------------
# 1. Load empirical ggPlantmap 3-Way Conserved Up (n = 194) module shifts
# ------------------------------------------------------------------------------
s17 <- read_csv(file.path(repo_root, "data/supplementary_tables/Table_S17_ggplantmap_spatial_gene_clusters_stats.csv"),
                show_col_types = FALSE)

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
# 2. Build Upper-Center ggPlantmap Longitudinal Root-Tip Plot (larger + crisp)
# ------------------------------------------------------------------------------
long_callouts <- tibble(
  tx    = c( 29.1,   12.6,   64.1,  136.0,  144.0,  150.0,  202.0,  213.0),
  ty    = c(-102.0, -162.0, -210.0, -321.0, -445.0, -100.0, -155.0, -215.0),
  lx    = c(-16.0,  -16.0,  -16.0,  -16.0,  -16.0,  312.0,  312.0,  312.0),
  ly    = c( -72.0, -162.0, -252.0, -346.0, -472.0,  -75.0, -155.0, -238.0),
  hjust = c(  1.0,    1.0,    1.0,    1.0,    1.0,    0.0,    0.0,    0.0),
  title = c(
    "Epidermis",
    "Lateral Root Cap (LRC)",
    "Cortex",
    "Quiescent Center (QC)",
    "Columella Statocytes",
    "Vascular Stele",
    "Pericycle",
    "Endodermis"
  ),
  sub = c(
    "Atricho vs. Tricho split",
    "19.7 -> 32.8% (+0.094***)\nIDA\u2013HAE sloughing \u22121.06",
    "Outer ground buffer",
    "143-core peak (+0.136***)\nWOX5/ERF115 + ribosomes",
    "3.0 -> 7.6% | PIN3/7 down\n(pin37=0.52) | RBOHF +2.2",
    "Core insulated (\u22120.002)",
    "Stele coupling reduced\n(Peri -> Endo \u22120.007)",
    "Radial barrier layer"
  ),
  col   = c(C_BLUE, C_VERM, C_MUTED, C_CRIMSON, C_VERM, C_SLATE, C_SLATE, C_MUTED)
)

p_long <- ggplot() +
  geom_polygon(data = merged_long, aes(x = x, y = y, group = ROI.id, fill = delta),
               color = "#263238", linewidth = 0.28) +
  # Curved CellChat LRC <-> Atrichoblast signaling arc along outer right root-tip margin
  geom_curve(
    aes(x = 290, y = -442, xend = 292, yend = -295),
    curvature = 0.34, color = C_TEAL, linewidth = 1.6,
    arrow = arrow(ends = "both", length = unit(0.18, "cm"), type = "closed")
  ) +
  annotate("label", x = 318, y = -395, hjust = 0, vjust = 0.5,
           label = "CellChat Hotspot\nLRC <-> Atrichoblast\n+52% L\u2013R | 4.1\u201310.7\u00d7\nPIN2\u2013AUX1 | BR 23.8\u00d7\nDORN1/HPCA1 | PEP",
           size = 2.75, lineheight = 1.10, fontface = "bold", color = "#0F766E",
           fill = "#F0FDFA", linewidth = 0.45, label.padding = unit(0.30, "lines")) +
  geom_segment(data = long_callouts, aes(x = tx, y = ty, xend = lx, yend = ly),
               color = "#475569", linewidth = 0.45) +
  geom_point(data = long_callouts, aes(x = tx, y = ty),
             size = 2.0, shape = 21, fill = "white", color = "#0F172A", stroke = 0.68) +
  geom_text(data = long_callouts, aes(x = lx + ifelse(hjust == 1, -6, 6), y = ly + 10,
                                      label = title, hjust = hjust, color = col),
            size = 3.05, fontface = "bold", vjust = 0.5) +
  geom_text(data = long_callouts, aes(x = lx + ifelse(hjust == 1, -6, 6), y = ly - 9,
                                      label = sub, hjust = hjust),
            size = 2.45, color = "#334155", lineheight = 1.04, vjust = 1) +
  scale_color_identity() +
  scale_fill_gradient2(
    low = C_BLUE, mid = "#F8FAFC", high = C_VERM,
    midpoint = 0, limits = c(-lim_val, lim_val), oob = squish,
    na.value = "#E2E8F0",
    name = expression("3-Way Conserved Up " * Delta * " (3D \u2212 1g)")
  ) +
  coord_fixed(xlim = c(-260, 565), ylim = c(-565, -24), clip = "off") +
  labs(title = "Longitudinal Root Apex (ggPm.At.roottip.longitudinal)") +
  theme_void(base_family = "sans") +
  theme(
    plot.title = element_text(face = "bold", size = 9.4, color = C_NAVY, hjust = 0.5, margin = margin(t = 2, b = 3)),
    legend.position = "bottom",
    legend.title = element_text(size = 8.1, face = "bold", color = C_NAVY),
    legend.text = element_text(size = 7.3, color = C_SLATE),
    legend.key.width = unit(1.30, "cm"),
    legend.key.height = unit(0.26, "cm"),
    legend.margin = margin(t = 2, b = 2),
    plot.margin = margin(2, 2, 2, 2)
  )

# ------------------------------------------------------------------------------
# 3. Build Lower-Center ggPlantmap Maturation Cross-Section Plot (generous spacing)
# ------------------------------------------------------------------------------
cross_callouts <- tibble(
  tx    = c( 650,   586,   733,  1050,  1015,   943),
  ty    = c(-479,  -557,  -619,  -571,  -546,  -566),
  lx    = c( 410,   410,   410,  1355,  1355,  1355),
  ly    = c(-260,  -585,  -880,  -310,  -575,  -830),
  hjust = c( 1.0,   1.0,   1.0,   0.0,   0.0,   0.0),
  title = c(
    "Atrichoblast (Non-Hair)",
    "Trichoblast (Root Hair)",
    "Cortex",
    "Endodermis",
    "Pericycle",
    "Vascular (Stele)"
  ),
  sub = c(
    "8.3 -> 16.9% | +0.128***\nJA/Hormone | PDCB +0.39\nRALF\u2013FER repressed \u22120.91",
    "19.5 -> 3.8% (5\u00d7 loss)\nATEXP7 down | preserves\nTIP/PIP/AHA (PPA-12)",
    "Ground tissue ring",
    "Casparian barrier",
    "Lateral root founder",
    "Xylem & phloem cylinder"
  ),
  col   = c(C_VERM, C_BLUE, C_MUTED, C_MUTED, C_SLATE, C_SLATE)
)

p_cross <- ggplot() +
  geom_polygon(data = merged_cross, aes(x = x, y = y, group = ROI.id, fill = delta),
               color = "#263238", linewidth = 0.28) +
  geom_segment(data = cross_callouts, aes(x = tx, y = ty, xend = lx, yend = ly),
               color = "#475569", linewidth = 0.45) +
  geom_point(data = cross_callouts, aes(x = tx, y = ty),
             size = 2.0, shape = 21, fill = "white", color = "#0F172A", stroke = 0.68) +
  geom_text(data = cross_callouts, aes(x = lx + ifelse(hjust == 1, -18, 18), y = ly + 36,
                                       label = title, hjust = hjust, color = col),
            size = 3.0, fontface = "bold", vjust = 0.5) +
  geom_text(data = cross_callouts, aes(x = lx + ifelse(hjust == 1, -18, 18), y = ly - 16,
                                       label = sub, hjust = hjust),
            size = 2.42, color = "#334155", lineheight = 1.05, vjust = 1) +
  scale_color_identity() +
  scale_fill_gradient2(
    low = C_BLUE, mid = "#F8FAFC", high = C_VERM,
    midpoint = 0, limits = c(-lim_val, lim_val), oob = squish,
    na.value = "#E2E8F0", guide = "none"
  ) +
  coord_fixed(xlim = c(-140, 1900), ylim = c(-1005, -150), clip = "off") +
  labs(title = "Maturation Cross-Section (ggPm.At.rootmatur.crosssection)\nEpidermal Dichotomy: Atrichoblast vs. Trichoblast") +
  theme_void(base_family = "sans") +
  theme(
    plot.title = element_text(face = "bold", size = 8.9, color = C_NAVY, hjust = 0.5, lineheight = 1.08, margin = margin(t = 2, b = 3)),
    plot.margin = margin(2, 2, 2, 2)
  )

# ------------------------------------------------------------------------------
# 4. Helper for vector rounded cards (zero bottom clipping!)
# ------------------------------------------------------------------------------
make_card_grob <- function(title, hdr_fill, border_col, bg_fill, bullets, y_bot = 0.165) {
  kids <- gList()
  kids <- gList(kids, roundrectGrob(
    x = 0.5, y = 0.5, width = 0.99, height = 0.99, r = unit(0.032, "snpc"),
    gp = gpar(fill = bg_fill, col = border_col, lwd = 1.6)
  ))
  hdr_h <- 0.145
  kids <- gList(kids, roundrectGrob(
    x = 0.5, y = 1 - hdr_h / 2 - 0.005, width = 0.985, height = hdr_h, r = unit(0.028, "snpc"),
    gp = gpar(fill = hdr_fill, col = hdr_fill, lwd = 0.5)
  ))
  kids <- gList(kids, rectGrob(
    x = 0.5, y = 1 - hdr_h + 0.012, width = 0.985, height = 0.035,
    gp = gpar(fill = hdr_fill, col = NA)
  ))
  kids <- gList(kids, textGrob(
    title, x = 0.5, y = 1 - hdr_h / 2 - 0.005,
    gp = gpar(col = "white", fontsize = 9.8, fontface = "bold", fontfamily = "sans")
  ))
  n_b <- length(bullets)
  y_top <- 1 - hdr_h - 0.055
  ys <- if (n_b == 1) (y_top + y_bot) / 2 else seq(y_top, y_bot, length.out = n_b)
  for (i in seq_len(n_b)) {
    b <- bullets[[i]]
    kids <- gList(kids, textGrob(
      b$text, x = 0.038, y = ys[i], just = c("left", "top"),
      gp = gpar(
        col = b$col,
        fontsize = ifelse(is.null(b$size), 8.2, b$size),
        fontface = ifelse(isTRUE(b$bold), "bold", "plain"),
        fontfamily = "sans",
        lineheight = 1.15
      )
    ))
  }
  gTree(children = kids)
}

# ------------------------------------------------------------------------------
# 5. Upgraded conceptual cards across Left (1-3) and Right (4-7) columns
# ------------------------------------------------------------------------------
card1 <- make_card_grob(
  "1. 1g Reference Control", C_GREEN, C_GREEN, "#F0FDF9",
  list(
    list(text = "\u2022 Directional 1g vector & statolith sedimentation", col = C_NAVY, bold = TRUE),
    list(text = "\u2022 Polarized LZY\u2013RLD\u2013PIN3/PIN7 lateral auxin\n  gradient (36% Virtual Root asymmetry)", col = C_SLATE, bold = FALSE),
    list(text = "\u2022 Straight downward foraging (45.3\u00b0 dispersion)\n  with balanced hair/non-hair epidermis", col = C_SLATE, bold = FALSE),
    list(text = "\u2022 Baseline redox state (CVAE error = 0.131)", col = C_GREEN, bold = TRUE)
  ),
  y_bot = 0.145
)

card2 <- make_card_grob(
  "2. Ground RPM / 3D Clinostat (< 10\u207b\u00b3 g)", C_BLUE, C_BLUE, "#F0F9FF",
  list(
    list(text = "\u2022 Convective gas exchange preserved;\n  continuous gravity-vector sweeping", col = C_SLATE, bold = FALSE),
    list(text = "\u2022 Faithful root core vs. scRNA-seq:\n  CRA028515 \u03c1 = +0.320 | OSD-565 \u03c1 = +0.316", col = C_BLUE, bold = TRUE),
    list(text = "\u2022 Rice DRA013338 0 h -> 3 h recovery flip:\n  0 h (\u22120.205) -> 1.5 h (+0.076) -> 3 h (+0.159)", col = C_NAVY, bold = TRUE),
    list(text = "\u2022 qsor1-NIL accelerates 3 h match (+0.204,\n  76.1% same-dir) vs. Sasanishiki (+0.062)", col = C_VERM, bold = TRUE),
    list(text = "\u2022 Analogue-specific thigmomorphogenesis:\n  71\u201374 JA / fatty-acid pathways (LOX3/4)", col = C_SLATE, bold = FALSE)
  ),
  y_bot = 0.140
)

card3 <- make_card_grob(
  "3. Orbital Spaceflight (ISS)", C_VERM, C_VERM, "#FFF7ED",
  list(
    list(text = "\u2022 True \u03bcg + reduced buoyant convection +\n  ionizing space radiation", col = C_SLATE, bold = FALSE),
    list(text = "\u2022 Strongest root match: OSD-193 \u03c1 = +0.347\n  (26/40 = 65% rice pathways conserved 3-way)", col = C_NAVY, bold = TRUE),
    list(text = "\u2022 2.9\u00d7 orbital redox burden (OSD-120 error\n  0.385 vs. 0.131; 192\u2013199 ROS/immune sets)", col = C_VERM, bold = TRUE),
    list(text = "\u2022 Light-gated APX2 polarity flip (7.4 log2FC):\n  +4.8 CARA Dark vs. \u22122.6 CARA Light", col = C_CRIMSON, bold = TRUE),
    list(text = "\u2022 389\u2013393 ISS-only repressed DNA-repair\n  (RECA3), chromatin & mitotic cell-cycle sets", col = C_SLATE, bold = FALSE)
  ),
  y_bot = 0.140
)

card4 <- make_card_grob(
  "4. Conserved 143-Gene Root Core", C_NAVY, C_NAVY, "#F8FAFC",
  list(
    list(text = "\u2022 Monocot (rice) <-> Eudicot (Arabidopsis):\n  194 Up / 160 Down 3-way ortholog DEGs", col = C_NAVY, bold = TRUE),
    list(text = "\u2022 Circadian clock down: CIR1/RVE2, CCA1, RVE1\n  (uncoupled auxin & H\u207a growth gate)", col = C_SLATE, bold = FALSE),
    list(text = "\u2022 Cell-wall anisotropy: XTH31 (\u22122.44) down,\n  EXO & AtPMEI11 up (recalibrated wall)", col = C_SLATE, bold = FALSE),
    list(text = "\u2022 RNA & proteostasis: GRP7 up, ECT8 (m\u2076A) down,\n  HSP70-9/mtHsc70-1 up (ROS\u2013auxin control)", col = C_VERM, bold = TRUE)
  ),
  y_bot = 0.185
)

card5 <- make_card_grob(
  "5. Translational Filter (STAR + DeltaTE)", C_MAGENTA, C_MAGENTA, "#FDF2F8",
  list(
    list(text = "\u2022 Uniform raw-FASTQ CRA028515/42 reanalysis\n  (\u03c1 = 0.929 RNA, 0.958 Ribo, 0.917 TE vs. ref)", col = C_NAVY, bold = TRUE),
    list(text = "\u2022 86.6% RNA DEGs buffered (586 sig. DeltaTE;\n  scRNA concordance drops +0.320 -> +0.087)", col = C_MAGENTA, bold = TRUE),
    list(text = "\u2022 Buffered mRNAs: CCA1, RVE1, XTH31,\n  SAMDC2 (dual-uORF polyamine circuit)", col = C_SLATE, bold = FALSE),
    list(text = "\u2022 208 translation-exclusive & 95 intensified\n  loci (AT2G25735 +1.43, AT1G50740 +0.75)", col = C_SLATE, bold = FALSE)
  ),
  y_bot = 0.185
)

card6 <- make_card_grob(
  "6. CellChat_4_plants & PPA-16/17 Network", C_TEAL, C_TEAL, "#F0FDFA",
  list(
    list(text = "\u2022 +52.0% L\u2013R surge (1,724 -> 2,621) centered\n  on reciprocal LRC <-> Atrichoblast hub", col = C_TEAL, bold = TRUE),
    list(text = "\u2022 Amplified: PIN2\u2013AUX1/YUC8\u20139/AFB1 (4.28\u00d7),\n  BR (23.8\u00d7), PEP_DAMP (2.79\u00d7), ROS_eATP", col = C_NAVY, bold = TRUE),
    list(text = "\u2022 Attenuated: RALF\u2013FER (\u221211.8%), PIP\u2013RLK7\n  (\u221242.6%), IDA\u2013HAE sloughing (\u22121.06)", col = C_SLATE, bold = FALSE),
    list(text = "\u2022 Symplastic gating (PPA-16): CLV3/CLV1\n  (+0.61) + PDCB callose dilation (+0.39)", col = C_SLATE, bold = FALSE)
  ),
  y_bot = 0.185
)

card7 <- make_card_grob(
  "7. Phenomics & BLSS Space Agronomy", C_GREEN, C_GREEN, "#ECFDF5",
  list(
    list(text = "\u2022 Virtual Root: 0g (0%) -> Moon (10%) -> \n  Mars (21%) -> Earth (36%) auxin asymmetry", col = C_NAVY, bold = TRUE),
    list(text = "\u2022 Lost direction (51.2\u00b0 vs. 45.3\u00b0, p < 1e\u22124),\n  NO radial swelling (thinner in 4/6 RootNav)", col = C_GREEN, bold = TRUE),
    list(text = "\u2022 Crop levers: DRO1/qSOR1 alleles, directional\n  LEDs, HSP70-9/redox & forced-air priming", col = C_SLATE, bold = FALSE),
    list(text = "\u2022 Design rules: < 2 min freeze, root-tip zones,\n  SPOKE-Plant-GeneLab MCP (67N / 87E)", col = C_SLATE, bold = FALSE)
  ),
  y_bot = 0.185
)

# Center container background + clean 2-line bottom audit strip
hero_bg <- gTree(children = gList(
  roundrectGrob(x = 0.5, y = 0.5, width = 0.995, height = 0.995, r = unit(0.02, "snpc"),
                gp = gpar(fill = C_BG_HERO, col = C_BORDER, lwd = 1.6)),
  roundrectGrob(x = 0.5, y = 0.974, width = 0.99, height = 0.048, r = unit(0.018, "snpc"),
                gp = gpar(fill = "#E2E8F0", col = "#CBD5E1", lwd = 0.8)),
  textGrob("Tissue-Specific Root Anatomy (ggPlantmap + CRA032965: 27,653 Cells)",
           x = 0.5, y = 0.974,
           gp = gpar(col = C_NAVY, fontsize = 9.3, fontface = "bold", fontfamily = "sans"))
))

footer_strip <- gTree(children = gList(
  roundrectGrob(x = 0.5, y = 0.74, width = 0.96, height = 0.45, r = unit(0.08, "snpc"),
                gp = gpar(fill = "white", col = C_BLUE, lwd = 1.2)),
  textGrob("75\u201383% Cell-Intrinsic Reprogramming  |  17\u201325% Lineage Plasticity",
           x = 0.5, y = 0.83, gp = gpar(col = C_BLUE, fontsize = 8.4, fontface = "bold", fontfamily = "sans")),
  textGrob("Validated on OSD-208 microdissected apex (Zone I 10.5% vs. Zone II 0.0%)",
           x = 0.5, y = 0.63, gp = gpar(col = C_MUTED, fontsize = 7.4, fontfamily = "sans")),
  roundrectGrob(x = 0.5, y = 0.23, width = 0.96, height = 0.46, r = unit(0.08, "snpc"),
                gp = gpar(fill = "#FFFBEB", col = "#D97706", lwd = 1.0, lty = "dashed")),
  textGrob("Protoplasting Audit: HSP17 / Hypoxia inverted vs. intact CARA & OSD-193\nOSD-565 Whole-Seedling Hypoxia Polarity Flip: Leaf +0.16 vs. Root \u22120.10",
           x = 0.5, y = 0.23, gp = gpar(col = "#92400E", fontsize = 7.3, fontface = "bold", fontfamily = "sans", lineheight = 1.18))
))

# Top banner
banner <- gTree(children = gList(
  roundrectGrob(x = 0.5, y = 0.52, width = 0.996, height = 0.92, r = unit(0.08, "snpc"),
                gp = gpar(fill = C_NAVY, col = C_NAVY)),
  rectGrob(x = 0.5, y = 0.06, width = 0.996, height = 0.075,
           gp = gpar(fill = C_CRIMSON, col = NA)),
  textGrob("Tissue-Specific Multi-Scale Adaptation of Plant Roots to Simulated & Orbital Microgravity",
           x = 0.5, y = 0.68, gp = gpar(col = "white", fontsize = 15.8, fontface = "bold", fontfamily = "sans")),
  textGrob("Rice DRA013338 (25 runs)  \u00b7  Arabidopsis CRA028515/42 (STAR+DESeq2/DeltaTE)  \u00b7  CRA032965 scRNA-seq (27,653 cells)  \u00b7  NASA OSDR (6 studies)  \u00b7  CellChat_4_plants  \u00b7  PPA-01\u201317  \u00b7  SPOKE-Plant-GeneLab",
           x = 0.5, y = 0.30, gp = gpar(col = "#CBD5E1", fontsize = 8.4, fontfamily = "sans"))
))

# Connector arrows between columns
arrows_grob <- gTree(children = gList(
  segmentsGrob(x0 = 0.289, x1 = 0.305, y0 = 0.795, y1 = 0.795,
               arrow = arrow(length = unit(0.16, "cm"), type = "closed"), gp = gpar(col = C_GREEN, lwd = 1.8, fill = C_GREEN)),
  segmentsGrob(x0 = 0.289, x1 = 0.305, y0 = 0.505, y1 = 0.505,
               arrow = arrow(length = unit(0.16, "cm"), type = "closed"), gp = gpar(col = C_BLUE, lwd = 1.8, fill = C_BLUE)),
  segmentsGrob(x0 = 0.289, x1 = 0.305, y0 = 0.175, y1 = 0.175,
               arrow = arrow(length = unit(0.16, "cm"), type = "closed"), gp = gpar(col = C_VERM, lwd = 1.8, fill = C_VERM)),
  segmentsGrob(x0 = 0.695, x1 = 0.711, y0 = 0.802, y1 = 0.802,
               arrow = arrow(length = unit(0.16, "cm"), type = "closed"), gp = gpar(col = C_NAVY, lwd = 1.8, fill = C_NAVY)),
  segmentsGrob(x0 = 0.695, x1 = 0.711, y0 = 0.573, y1 = 0.573,
               arrow = arrow(length = unit(0.16, "cm"), type = "closed"), gp = gpar(col = C_MAGENTA, lwd = 1.8, fill = C_MAGENTA)),
  segmentsGrob(x0 = 0.695, x1 = 0.711, y0 = 0.344, y1 = 0.344,
               arrow = arrow(length = unit(0.16, "cm"), type = "closed"), gp = gpar(col = C_TEAL, lwd = 1.8, fill = C_TEAL)),
  segmentsGrob(x0 = 0.695, x1 = 0.711, y0 = 0.118, y1 = 0.118,
               arrow = arrow(length = unit(0.16, "cm"), type = "closed"), gp = gpar(col = C_GREEN, lwd = 1.8, fill = C_GREEN))
))

# ------------------------------------------------------------------------------
# 6. Assemble Full-Page Portrait Canvas (13.5 x 16.0 in)
# ------------------------------------------------------------------------------
ga <- ggdraw(xlim = c(0, 1), ylim = c(0, 1)) +
  theme(plot.background = element_rect(fill = "white", color = NA)) +
  draw_grob(banner, x = 0.008, y = 0.922, width = 0.984, height = 0.072) +
  # Left column (3 regime cards)
  draw_grob(card1, x = 0.008, y = 0.680, width = 0.280, height = 0.232) +
  draw_grob(card2, x = 0.008, y = 0.346, width = 0.280, height = 0.320) +
  draw_grob(card3, x = 0.008, y = 0.012, width = 0.280, height = 0.320) +
  # Center Hero Stage (enlarged ggPlantmap longitudinal + cross-section + footer)
  draw_grob(hero_bg, x = 0.305, y = 0.012, width = 0.390, height = 0.900) +
  draw_plot(p_long,  x = 0.308, y = 0.450, width = 0.384, height = 0.420) +
  draw_plot(p_cross, x = 0.308, y = 0.130, width = 0.384, height = 0.316) +
  draw_grob(footer_strip, x = 0.310, y = 0.016, width = 0.380, height = 0.114) +
  # Right column (4 mechanistic & agronomy cards)
  draw_grob(card4, x = 0.712, y = 0.692, width = 0.280, height = 0.220) +
  draw_grob(card5, x = 0.712, y = 0.464, width = 0.280, height = 0.216) +
  draw_grob(card6, x = 0.712, y = 0.236, width = 0.280, height = 0.216) +
  draw_grob(card7, x = 0.712, y = 0.012, width = 0.280, height = 0.212) +
  draw_grob(arrows_grob, x = 0, y = 0, width = 1, height = 1)

# ------------------------------------------------------------------------------
# 7. Export PDF, SVG, and 300-DPI PNG
# ------------------------------------------------------------------------------
out_dir <- file.path(repo_root, "latex_npj_microgravity/figures")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

out_pdf <- file.path(out_dir, "graphical_abstract.pdf")
out_svg <- file.path(out_dir, "graphical_abstract.svg")
out_png <- file.path(out_dir, "graphical_abstract.png")
doc_png <- file.path(repo_root, "docs/assets/graphical_abstract_npj.png")

# Use macOS Quartz PDF device so CoreText embeds Helvetica/sans bold + all Unicode arrows/Greek natively
grDevices::quartz(file = out_pdf, type = "pdf", width = 13.5, height = 16.0)
print(ga)
grDevices::dev.off()
ggsave(out_svg, ga, width = 13.5, height = 16.0, device = svglite)
ggsave(out_png, ga, width = 13.5, height = 16.0, dpi = 300, bg = "white")
file.copy(out_png, doc_png, overwrite = TRUE)

message("[Graphical Abstract] Exported polished full-page ggPlantmap vector figure.")
