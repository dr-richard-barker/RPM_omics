#!/usr/bin/env Rscript
# Generate two-panel synthesis figure for the npj Microgravity manuscript:
#   Panel A: Monotonic rice DRA013338 0h -> 3h recovery flip vs. CRA032965 scRNA-seq
#   Panel B: CRA028515 RNA-seq vs. CRA028542 Ribo-seq translational buffering of 127 meta-genes

suppressPackageStartupMessages({
  library(tidyverse)
  library(ggrepel)
  library(patchwork)
})

args <- commandArgs(trailingOnly = FALSE)
script_path <- sub("--file=", "", args[grep("--file=", args)])
integ_dir <- normalizePath(dirname(script_path))
repo_root <- normalizePath(file.path(integ_dir, ".."))

out_dir <- file.path(repo_root, "latex_npj_microgravity", "figures")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ---- Panel A: Rice 0h -> 3h monotonic recovery flip ----
conc_df <- read_tsv(
  file.path(integ_dir, "results", "scrnaseq_scoring", "bulk_vs_scrnaseq_global_concordance.tsv"),
  show_col_types = FALSE
)

rice_traj <- conc_df %>%
  filter(str_starts(bulk_study, "DRA013338\\|")) %>%
  mutate(
    line = case_when(
      str_detect(bulk_study, "pooled_") ~ "Pooled (additive model)",
      str_detect(bulk_study, "qsor1_NIL_") ~ "qsor1-NIL (root-angle allele)",
      str_detect(bulk_study, "Sasanishiki_") ~ "Sasanishiki (parent)"
    ),
    time_h = as.numeric(str_extract(bulk_study, "(?<=SMG)[0-9.]+(?=h)"))
  ) %>%
  filter(!is.na(time_h), !is.na(line))

ref_lines <- tibble(
  label = c(
    "OSD-193 ISS 8d Root (+0.347)",
    "CRA028515 (+0.320) & OSD-565 Root (+0.316)",
    "OSD-565 Leaf Negative Control (-0.044)"
  ),
  y = c(0.3472, 0.3199, -0.0436)
)

okabe_ito <- c(
  "Pooled (additive model)" = "#0072B2",
  "qsor1-NIL (root-angle allele)" = "#D55E00",
  "Sasanishiki (parent)" = "#009E73"
)

p_a <- ggplot(rice_traj, aes(x = time_h, y = spearman_rho, colour = line, shape = line)) +
  geom_hline(yintercept = 0, colour = "grey30", linewidth = 0.45) +
  geom_hline(data = ref_lines, aes(yintercept = y), linetype = "dashed", colour = "grey55", linewidth = 0.4) +
  annotate("text", x = 3.05, y = 0.365, label = "OSD-193 ISS Root (+0.347)", hjust = 1, size = 2.9, colour = "grey25") +
  annotate("text", x = 3.05, y = 0.288, label = "CRA028515 (+0.320) & OSD-565 Root (+0.316)", hjust = 1, size = 2.9, colour = "grey25") +
  annotate("text", x = 3.05, y = -0.068, label = "OSD-565 Leaf (-0.044)", hjust = 1, size = 2.9, colour = "grey35") +
  geom_line(linewidth = 1.0) +
  geom_point(size = 3.0) +
  scale_colour_manual(values = okabe_ito, name = NULL) +
  scale_shape_manual(values = c(16, 17, 15), name = NULL) +
  scale_x_continuous(breaks = c(0, 0.5, 1.5, 3.0), limits = c(-0.1, 3.15)) +
  scale_y_continuous(limits = c(-0.27, 0.40), breaks = seq(-0.2, 0.4, by = 0.1)) +
  labs(
    title = "a. Rice 0 h -> 3 h Recovery Flip vs. CRA032965",
    x = "Time after 3D-clinostat simulated microgravity (h under 1g)",
    y = expression("Spearman " * rho * " vs. CRA032965 scRNA-seq (3D vs. CK)")
  ) +
  theme_bw(base_size = 10) +
  theme(
    legend.position = "bottom",
    panel.grid.minor = element_blank(),
    plot.title.position = "plot",
    plot.title = element_text(face = "bold", size = 10.6, colour = "#0F172A")
  )

# ---- Panel B: Uniformly Reprocessed STAR+DeltaTE RNA vs. Ribo-seq Buffering ----
gw <- read_csv(
  file.path(repo_root, "studies", "CRA028515_arabidopsis_rpm", "results", "de",
            "CRA028515_CRA028542_deltate_CLINO3D_vs_CK.csv"),
  show_col_types = FALSE
)
meta <- read_tsv(
  file.path(integ_dir, "results", "meta_analysis", "concordant_meta_genes.tsv"),
  show_col_types = FALSE
)

label_map <- c(
  "AT5G37260" = "CIR1/RVE2",
  "AT2G46830" = "CCA1",
  "AT5G17300" = "RVE1",
  "AT3G44990" = "XTH31",
  "AT2G21660" = "GRP7",
  "AT1G79270" = "ECT8",
  "AT4G37910" = "HSP70-9",
  "AT4G08950" = "EXO",
  "AT5G15950" = "SAMDC2",
  "AT2G25735" = "AT2G25735",
  "AT1G50740" = "AT1G50740"
)

plot_df <- gw %>%
  mutate(
    is_meta = gene_id %in% meta$gene_id,
    label = if_else(gene_id %in% names(label_map), unname(label_map[gene_id]), NA_character_)
  ) %>%
  filter(!is.na(log2FC_RNA), !is.na(log2FC_RIBO))

p_b <- ggplot(plot_df, aes(x = log2FC_RNA, y = log2FC_RIBO)) +
  geom_hline(yintercept = 0, colour = "grey80", linewidth = 0.35) +
  geom_vline(xintercept = 0, colour = "grey80", linewidth = 0.35) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "#56B4E9", linewidth = 0.65) +
  geom_point(data = filter(plot_df, !is_meta), colour = "grey78", alpha = 0.35, size = 0.65) +
  geom_point(data = filter(plot_df, is_meta), colour = "#D55E00", alpha = 0.92, size = 1.9) +
  geom_text_repel(
    data = filter(plot_df, !is.na(label)),
    aes(label = label),
    size = 2.9,
    fontface = "italic",
    box.padding = 0.35,
    max.overlaps = 20,
    seed = 42,
    colour = "#0F172A"
  ) +
  annotate("label", x = -4.3, y = 4.1, hjust = 0, vjust = 1,
           label = "STAR+DeltaTE (21,797 loci):\n586 buffered | 613 forwarded\n208 exclusive | 95 intensified",
           size = 2.65, fontface = "bold", colour = "#0F172A", fill = "#F8FAFC", linewidth = 0.35) +
  coord_cartesian(xlim = c(-4.5, 4.5), ylim = c(-4.5, 4.5)) +
  labs(
    title = "b. Translational Buffering of 143 Conserved Meta-Genes (STAR+DeltaTE)",
    x = expression("RNA-seq " * log[2] * "FC (CRA028515, 3D vs. 1g)"),
    y = expression("Ribo-seq " * log[2] * "FC (CRA028542, 3D vs. 1g)")
  ) +
  theme_bw(base_size = 10) +
  theme(
    panel.grid.minor = element_blank(),
    plot.title.position = "plot",
    plot.title = element_text(face = "bold", size = 10.6, colour = "#0F172A")
  )

combined <- p_a + p_b + plot_layout(ncol = 2, widths = c(1, 1.05))
grDevices::quartz(file = file.path(out_dir, "fig_synthesis_kinetics_and_buffering.pdf"), type = "pdf", width = 12.6, height = 5.4)
print(combined)
grDevices::dev.off()
ggsave(file.path(out_dir, "fig_synthesis_kinetics_and_buffering.svg"), combined, width = 12.6, height = 5.4, device = svglite::svglite)
ggsave(file.path(out_dir, "fig_synthesis_kinetics_and_buffering.png"), combined, width = 12.6, height = 5.4, dpi = 300, bg = "white")
file.copy(file.path(out_dir, "fig_synthesis_kinetics_and_buffering.png"),
          file.path(repo_root, "docs", "assets", "fig13_npj_synthesis_kinetics_buffering.png"), overwrite = TRUE)
message("[Synthesis Figure] Saved PDF, SVG, and PNG to ", out_dir)
