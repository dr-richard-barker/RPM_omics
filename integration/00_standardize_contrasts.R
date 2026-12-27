#!/usr/bin/env Rscript
# Standardize every available differential-expression result into one schema so all studies can be
# meta-analyzed together. Convention: log2FoldChange = ALTERED GRAVITY vs 1g CONTROL (positive = up in
# microgravity / clinorotation / spaceflight), gene_id = Arabidopsis TAIR10 locus (rice is ortholog-mapped).
#
# Output: integration/results/standardized/<study_id>__<contrast>.csv
#   gene_id, log2FoldChange, pvalue, padj, study_id, contrast, species_source, tissue, platform, assay_layer, stats_source

suppressPackageStartupMessages({
  library(tidyverse)
})

args <- commandArgs(trailingOnly = FALSE)
script_path <- sub("--file=", "", args[grep("--file=", args)])
integ_dir <- normalizePath(dirname(script_path))
repo_root <- normalizePath(file.path(integ_dir, ".."))
out_dir <- file.path(integ_dir, "results", "standardized")
cara_ctrl_dir <- file.path(integ_dir, "results", "cara_deconvolution", "contrasts")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(cara_ctrl_dir, recursive = TRUE, showWarnings = FALSE)

write_std <- function(df, study_id, contrast, species_source, tissue, platform, assay_layer, stats_source, target_dir = out_dir) {
  df <- df %>%
    filter(!is.na(gene_id), !is.na(log2FoldChange), !is.na(pvalue)) %>%
    group_by(gene_id) %>% slice_min(pvalue, n = 1, with_ties = FALSE) %>% ungroup() %>%
    mutate(study_id = study_id, contrast = contrast, species_source = species_source, tissue = tissue,
           platform = platform, assay_layer = assay_layer, stats_source = stats_source)
  f <- file.path(target_dir, paste0(study_id, "__", contrast, ".csv"))
  write_csv(df, f)
  message(sprintf("  [%s | %s -> %s] %d genes, %d padj<0.05",
                  study_id, contrast, basename(target_dir), nrow(df), sum(df$padj < 0.05, na.rm = TRUE)))
  invisible(df)
}

# OSDR GLbulkRNAseq tables report Log2fc_(G1)v(G2) = log2(G1/G2). flip = TRUE when control is G1.
read_osdr_contrast <- function(path, g1, g2, flip) {
  hdr <- names(read_csv(path, n_max = 0, show_col_types = FALSE))
  id_col <- if ("TAIR" %in% hdr) "TAIR" else if ("ENSEMBL" %in% hdr) "ENSEMBL" else hdr[1]
  key <- paste0("(", g1, ")v(", g2, ")")
  cols <- c(lfc = paste0("Log2fc_", key), p = paste0("P.value_", key), padj = paste0("Adj.p.value_", key))
  missing <- setdiff(cols, hdr)
  if (length(missing) > 0) stop("Missing OSDR columns in ", basename(path), ": ", paste(missing, collapse = "; "))
  read_csv(path, col_select = all_of(c(id_col, unname(cols))), show_col_types = FALSE) %>%
    transmute(gene_id = sub("\\.[0-9]+$", "", as.character(.data[[id_col]])),
              log2FoldChange = if (flip) -.data[[cols[["lfc"]]]] else .data[[cols[["lfc"]]]],
              pvalue = .data[[cols[["p"]]]],
              padj = .data[[cols[["padj"]]]])
}

message("[Standardize] NASA OSDR processed tables")
osdr_dir <- file.path(repo_root, "studies", "osdr_bulk", "data")

f251 <- file.path(osdr_dir, "OSD-251", "processed", "GLDS-251_rna_seq_differential_expression_GLbulkRNAseq.csv")
if (file.exists(f251)) {
  read_osdr_contrast(f251, "Space Flight & 1G by centrifugation", "Space Flight & uG", flip = TRUE) %>%
    write_std("OSD-251", "FLT_uG_vs_FLT_1G", "Arabidopsis thaliana (Ler-0)", "seedling",
              "ISS_spaceflight_onboard_1g_centrifuge", "RNA", "OSDR_GLbulkRNAseq")
}

f565 <- file.path(osdr_dir, "OSD-565", "processed", "GLDS-558_rna_seq_differential_expression.csv")
if (file.exists(f565)) {
  # Treatment 5 = 4 h 14 min in KFT incl. 4 min clinorotation; Treatment 2 = 4 h 14 min in KFT, static (time-matched)
  read_osdr_contrast(f565, "Plant Roots & Treatment 2 & Not Applicable",
                     "Plant Roots & Treatment 5 & Clinorotated for 4 minutes", flip = TRUE) %>%
    write_std("OSD-565", "ROOT_clino4min_vs_static", "Arabidopsis thaliana", "root",
              "2D_clinostat_suborbital_sim", "RNA", "OSDR_bulkRNAseq")
  read_osdr_contrast(f565, "Plant Leaves & Treatment 2 & Not Applicable",
                     "Plant Leaves & Treatment 5 & Clinorotated for 4 minutes", flip = TRUE) %>%
    write_std("OSD-565", "LEAF_clino4min_vs_static", "Arabidopsis thaliana", "leaf",
              "2D_clinostat_suborbital_sim", "RNA", "OSDR_bulkRNAseq")
}

f120 <- file.path(osdr_dir, "OSD-120", "processed", "GLDS-120_rna_seq_differential_expression_GLbulkRNAseq.csv")
if (file.exists(f120)) {
  # Wild-type Col-0 CARA contrasts enter standardized/ for unbiased root meta-analysis
  read_osdr_contrast(f120, "Col-0 & Ground Control & Light Treatment",
                     "Col-0 & Space Flight & Light Treatment", flip = TRUE) %>%
    write_std("OSD-120", "CARA_Col0_Light_FLT_vs_GC", "Arabidopsis thaliana (Col-0)", "root_tip",
              "ISS_spaceflight_CARA_light", "RNA", "OSDR_GLbulkRNAseq", target_dir = out_dir) %>%
    write_std("OSD-120", "CARA_Col0_Light_FLT_vs_GC", "Arabidopsis thaliana (Col-0)", "root_tip",
              "ISS_spaceflight_CARA_light", "RNA", "OSDR_GLbulkRNAseq", target_dir = cara_ctrl_dir)

  read_osdr_contrast(f120, "Col-0 & Ground Control & Dark Treatment",
                     "Col-0 & Space Flight & Dark Treatment", flip = TRUE) %>%
    write_std("OSD-120", "CARA_Col0_Dark_FLT_vs_GC", "Arabidopsis thaliana (Col-0)", "root_tip",
              "ISS_spaceflight_CARA_dark", "RNA", "OSDR_GLbulkRNAseq", target_dir = out_dir) %>%
    write_std("OSD-120", "CARA_Col0_Dark_FLT_vs_GC", "Arabidopsis thaliana (Col-0)", "root_tip",
              "ISS_spaceflight_CARA_dark", "RNA", "OSDR_GLbulkRNAseq", target_dir = cara_ctrl_dir)

  # Multi-genotype CARA contrasts (phyD & Ws) kept in cara_deconvolution/contrasts/
  read_osdr_contrast(f120, "Col-0 PhyD & Ground Control & Light Treatment",
                     "Col-0 PhyD & Space Flight & Light Treatment", flip = TRUE) %>%
    write_std("OSD-120", "CARA_phyD_Light_FLT_vs_GC", "Arabidopsis thaliana (Col-0 phyD)", "root_tip",
              "ISS_spaceflight_CARA_light", "RNA", "OSDR_GLbulkRNAseq", target_dir = cara_ctrl_dir)
  read_osdr_contrast(f120, "Col-0 PhyD & Ground Control & Dark Treatment",
                     "Col-0 PhyD & Space Flight & Dark Treatment", flip = TRUE) %>%
    write_std("OSD-120", "CARA_phyD_Dark_FLT_vs_GC", "Arabidopsis thaliana (Col-0 phyD)", "root_tip",
              "ISS_spaceflight_CARA_dark", "RNA", "OSDR_GLbulkRNAseq", target_dir = cara_ctrl_dir)
  read_osdr_contrast(f120, "Wassilewskija ecotype & Ground Control & Light Treatment",
                     "Wassilewskija ecotype & Space Flight & Light Treatment", flip = TRUE) %>%
    write_std("OSD-120", "CARA_Ws_Light_FLT_vs_GC", "Arabidopsis thaliana (Ws)", "root_tip",
              "ISS_spaceflight_CARA_light", "RNA", "OSDR_GLbulkRNAseq", target_dir = cara_ctrl_dir)
  read_osdr_contrast(f120, "Wassilewskija ecotype & Ground Control & Dark Treatment",
                     "Wassilewskija ecotype & Space Flight & Dark Treatment", flip = TRUE) %>%
    write_std("OSD-120", "CARA_Ws_Dark_FLT_vs_GC", "Arabidopsis thaliana (Ws)", "root_tip",
              "ISS_spaceflight_CARA_dark", "RNA", "OSDR_GLbulkRNAseq", target_dir = cara_ctrl_dir)
}

f193 <- file.path(osdr_dir, "OSD-193", "processed", "GLDS-193_rna_seq_differential_expression_GLbulkRNAseq.csv")
if (file.exists(f193)) {
  read_osdr_contrast(f193, "Col-0 & Ground Control & 8 day",
                     "Col-0 & Space Flight & 8 day", flip = TRUE) %>%
    write_std("OSD-193", "Col0_Root_8d_FLT_vs_GC", "Arabidopsis thaliana (Col-0)", "seedling_root",
              "ISS_spaceflight_APEX03_8d", "RNA", "OSDR_GLbulkRNAseq", target_dir = out_dir) %>%
    write_std("OSD-193", "Col0_Root_8d_FLT_vs_GC", "Arabidopsis thaliana (Col-0)", "seedling_root",
              "ISS_spaceflight_APEX03_8d", "RNA", "OSDR_GLbulkRNAseq", target_dir = cara_ctrl_dir)
  read_osdr_contrast(f193, "Col-0 & Ground Control & 4 day",
                     "Col-0 & Space Flight & 4 day", flip = TRUE) %>%
    write_std("OSD-193", "Col0_Root_4d_FLT_vs_GC", "Arabidopsis thaliana (Col-0)", "seedling_root",
              "ISS_spaceflight_APEX03_4d", "RNA", "OSDR_GLbulkRNAseq", target_dir = cara_ctrl_dir)
}

f208 <- file.path(osdr_dir, "OSD-208", "processed", "GLDS-208_rna_seq_differential_expression_GLbulkRNAseq.csv")
if (file.exists(f208)) {
  # Ground spatial benchmark (positive LFC = distal 0.5mm Zone I vs 1.5mm Zone II)
  read_osdr_contrast(f208, "ROOT ZONE I (0.5mm)", "ROOT ZONE II (1.5mm)", flip = FALSE) %>%
    write_std("OSD-208", "RootApex_ZoneI_0.5mm_vs_ZoneII_1.5mm", "Arabidopsis thaliana (Col-0)", "root_apex_zones",
              "1g_spatial_benchmark", "RNA", "OSDR_GLbulkRNAseq", target_dir = cara_ctrl_dir)
}

message("[Standardize] Zhang et al. 2026 (CRA028515 RNA-seq / CRA028542 Ribo-seq)")
cra_dir <- file.path(repo_root, "studies", "CRA028515_arabidopsis_rpm", "results", "de")
reprocessed <- list.files(cra_dir, pattern = "^CRA028515_deseq2_.*\\.csv$", full.names = TRUE)
if (length(reprocessed) > 0) {
  read_csv(reprocessed[1], show_col_types = FALSE) %>% select(gene_id, log2FoldChange, pvalue, padj) %>%
    write_std("CRA028515", "ROOT_clino3D_vs_1g", "Arabidopsis thaliana (Col-0)", "seedling_root",
              "3D_clinostat", "RNA", "OSDR_style_reprocessed")
} else {
  for (layer in c("rnaseq", "riboseq")) {
    acc <- if (layer == "rnaseq") "CRA028515" else "CRA028542"
    f <- file.path(cra_dir, paste0(acc, "_", layer, "_author_CLINO3D_vs_CK.csv"))
    if (file.exists(f)) {
      read_csv(f, show_col_types = FALSE) %>% select(gene_id, log2FoldChange, pvalue, padj) %>%
        write_std(acc, "ROOT_clino3D_vs_1g", "Arabidopsis thaliana (Col-0)", "seedling_root", "3D_clinostat",
                  if (layer == "rnaseq") "RNA" else "RIBO", "author_supplement")
    }
  }
}

message("[Standardize] Kuya et al. 2023 rice (DRA013338) — ortholog-mapped")
harm_dir <- file.path(integ_dir, "results", "harmonized")
for (f in list.files(harm_dir, pattern = "^DRA013338_.*_ath_1to1\\.tsv$", full.names = TRUE)) {
  contrast <- sub("^DRA013338_deseq2_(.*)_ath_1to1\\.tsv$", "\\1", basename(f))
  read_tsv(f, show_col_types = FALSE) %>% transmute(gene_id = ath_gene_id, log2FoldChange, pvalue, padj) %>%
    write_std("DRA013338", contrast, "Oryza sativa (1:1 ortholog-mapped)", "root_tip",
              "3D_clinostat_plus_gravistimulation", "RNA", "OSDR_style_reprocessed")
}

message("[Standardize] Done -> ", out_dir)
