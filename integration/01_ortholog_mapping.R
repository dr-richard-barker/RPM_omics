#!/usr/bin/env Rscript
# Build a frozen Oryza sativa (IRGSP-1.0, RAP-DB IDs) <-> Arabidopsis thaliana (TAIR10) ortholog table
# from the Ensembl Plants Compara homology dump (release-59 FTP, Compara 112), then map DRA013338
# DESeq2 tables onto Arabidopsis TAIR IDs.
#
# Source file (fetched once, archived for reproducibility):
#   https://ftp.ensemblgenomes.ebi.ac.uk/pub/plants/release-59/tsv/ensembl-compara/homologies/
#     oryza_sativa/Compara.112.protein_default.homologies.tsv.gz  (filtered to homology_species == arabidopsis_thaliana)
# Note: BioMart (plants_mart) returned HTTP 405 in Dec 2026, so the FTP dump is the canonical source.

suppressPackageStartupMessages({
  library(tidyverse)
})

args <- commandArgs(trailingOnly = FALSE)
script_path <- sub("--file=", "", args[grep("--file=", args)])
integ_dir <- normalizePath(dirname(script_path))
repo_root <- normalizePath(file.path(integ_dir, ".."))

res_dir <- file.path(integ_dir, "resources")
out_dir <- file.path(integ_dir, "results", "harmonized")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

raw_file <- file.path(res_dir, "compara112_osa_ath_raw.tsv")
ortho_file <- file.path(res_dir, "osa_ath_orthologs.tsv")

if (!file.exists(raw_file)) {
  stop("Missing ", raw_file, ". Download with:\n",
       "curl -sL https://ftp.ensemblgenomes.ebi.ac.uk/pub/plants/release-59/tsv/ensembl-compara/homologies/",
       "oryza_sativa/Compara.112.protein_default.homologies.tsv.gz | gunzip -c | ",
       "awk -F'\\t' 'NR==1 || $8==\"arabidopsis_thaliana\"' > ", raw_file)
}

ortho_raw <- read_tsv(raw_file, show_col_types = FALSE, na = c("", "NA", "NULL")) %>%
  filter(str_starts(homology_type, "ortholog")) %>%
  transmute(
    osa_gene_id = gene_stable_id,
    ath_gene_id = homology_gene_stable_id,
    orthology_type = homology_type,
    osa_identity = identity,
    ath_identity = homology_identity,
    is_high_confidence = as.integer(is_high_confidence),
    wga_coverage = wga_coverage
  ) %>%
  distinct(osa_gene_id, ath_gene_id, .keep_all = TRUE)

write_tsv(ortho_raw, ortho_file)

ortho_1to1 <- ortho_raw %>%
  filter(orthology_type == "ortholog_one2one") %>%
  distinct(osa_gene_id, .keep_all = TRUE) %>%
  distinct(ath_gene_id, .keep_all = TRUE)
write_tsv(ortho_1to1, file.path(res_dir, "osa_ath_orthologs_1to1.tsv"))

summary_tbl <- ortho_raw %>% count(orthology_type, name = "n_pairs")
write_tsv(summary_tbl, file.path(res_dir, "osa_ath_orthologs_summary.tsv"))

message(sprintf("[Orthologs] %d ortholog pairs (%d rice genes, %d Arabidopsis genes); %d strict 1:1 pairs.",
                nrow(ortho_raw), n_distinct(ortho_raw$osa_gene_id), n_distinct(ortho_raw$ath_gene_id),
                nrow(ortho_1to1)))

de_dir <- file.path(repo_root, "studies", "DRA013338_rice_rpm", "results", "de")
de_files <- list.files(de_dir, pattern = "^DRA013338_deseq2_.*\\.csv$", full.names = TRUE)

if (length(de_files) == 0) {
  message("[Orthologs] No DRA013338 DE files yet in ", de_dir, "; lookup tables are ready.")
  quit(save = "no", status = 0)
}

report_lines <- c("# Rice-to-Arabidopsis Ortholog Mapping Report", "",
                  sprintf("Source: Ensembl Plants Compara 112; %d ortholog pairs, %d strict 1:1.",
                          nrow(ortho_raw), nrow(ortho_1to1)), "")

for (f in de_files) {
  contrast_name <- sub("\\.csv$", "", basename(f))
  de_df <- read_csv(f, show_col_types = FALSE)

  mapped_1to1 <- de_df %>%
    inner_join(ortho_1to1, by = c("gene_id" = "osa_gene_id")) %>%
    mutate(contrast = contrast_name)
  write_tsv(mapped_1to1, file.path(out_dir, paste0(contrast_name, "_ath_1to1.tsv")))

  # Collapsed many:1 — for each Arabidopsis gene keep the most significant rice paralog (provenance retained)
  mapped_collapsed <- de_df %>%
    inner_join(ortho_raw, by = c("gene_id" = "osa_gene_id"), relationship = "many-to-many") %>%
    group_by(ath_gene_id) %>%
    mutate(n_rice_paralogs = n()) %>%
    slice_min(order_by = pvalue, n = 1, with_ties = FALSE) %>%
    ungroup() %>%
    mutate(contrast = contrast_name)
  write_tsv(mapped_collapsed, file.path(out_dir, paste0(contrast_name, "_ath_collapsed.tsv")))

  report_lines <- c(report_lines, sprintf(
    "- **%s**: %d rice genes tested, %d DEGs (padj < 0.05); %d mapped 1:1 (%d DEGs); %d Arabidopsis genes via collapsed mapping.",
    contrast_name, nrow(de_df), sum(de_df$padj < 0.05, na.rm = TRUE),
    nrow(mapped_1to1), sum(mapped_1to1$padj < 0.05, na.rm = TRUE), nrow(mapped_collapsed)))
}

writeLines(report_lines, file.path(out_dir, "ortholog_mapping_report.md"))
message("[Orthologs] Mapping complete.")
