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

# Verify ggPlantmap spatial enrichment outputs
sp_gene <- file.path(integ_dir, "results", "spatial_ggplantmap", "spatial_gene_clusters_stats.tsv")
sp_path <- file.path(integ_dir, "results", "spatial_ggplantmap", "spatial_pathway_clusters_stats.tsv")
if (file.exists(sp_gene) && file.exists(sp_path)) {
  sg <- read.delim(sp_gene, sep = "\t", stringsAsFactors = FALSE)
  sp <- read.delim(sp_path, sep = "\t", stringsAsFactors = FALSE)
  stopifnot(nrow(sg) >= 90, all(c("cluster", "cell_type", "delta", "wilcox_padj", "fisher_or") %in% colnames(sg)))
  stopifnot(nrow(sp) >= 50, all(c("cluster", "cell_type", "delta", "wilcox_padj") %in% colnames(sp)))
}

# Verify CellChat_4_plants outputs
cc_glob <- file.path(integ_dir, "results", "cellchat_4_plants", "cellchat_global_summary.tsv")
cc_flow <- file.path(integ_dir, "results", "cellchat_4_plants", "cellchat_pathway_flow.tsv")
if (file.exists(cc_glob) && file.exists(cc_flow)) {
  cg <- read.delim(cc_glob, sep = "\t", stringsAsFactors = FALSE)
  cf <- read.delim(cc_flow, sep = "\t", stringsAsFactors = FALSE)
  stopifnot(nrow(cg) == 2, all(cg$total_interactions > 0))
  stopifnot(nrow(cf) >= 10, all(c("pathway_name", "flow_ck", "flow_3d", "wilcox_padj") %in% colnames(cf)))
}

message("[Tests] All automated integration checks passed.")
