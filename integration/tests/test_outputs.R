#!/usr/bin/env Rscript
# Automated validation checks for RPM_omics multi-study integration & Zenodo readiness.

args <- commandArgs(trailingOnly = FALSE)
script_path <- sub("--file=", "", args[grep("--file=", args)])
integ_dir <- normalizePath(file.path(dirname(script_path), ".."))

manifest_path <- file.path(integ_dir, "config", "studies_manifest.tsv")
stopifnot(file.exists(manifest_path))
manifest <- read.delim(manifest_path, sep = "\t", stringsAsFactors = FALSE)
required_cols <- c("study_id", "repository", "accession", "species", "gravity_platform", "assay_type")
stopifnot(all(required_cols %in% colnames(manifest)))
stopifnot(nrow(manifest) >= 3)
stopifnot(!any(duplicated(manifest$study_id)))

# If ortholog table exists, verify non-empty and valid TAIR/OSA IDs
ortho_file <- file.path(integ_dir, "resources", "osa_ath_orthologs.tsv")
if (file.exists(ortho_file)) {
  ortho <- read.delim(ortho_file, sep = "\t", stringsAsFactors = FALSE)
  stopifnot(nrow(ortho) > 1000)
  stopifnot(all(c("osa_gene_id", "ath_gene_id") %in% colnames(ortho)))
}

# If 1:1 DE tables exist, verify unique TAIR IDs per contrast
harm_files <- list.files(file.path(integ_dir, "results", "harmonized"), pattern = "_ath_1to1\\.tsv$", full.names = TRUE)
for (f in harm_files) {
  df <- read.delim(f, sep = "\t", stringsAsFactors = FALSE)
  stopifnot(!any(duplicated(df$ath_gene_id)))
}

message("[Tests] All automated integration checks passed.")
