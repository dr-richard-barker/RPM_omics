#!/usr/bin/env Rscript
# OSDR-harmonized DESeq2 normalization and DE analysis for CRA028515 (Arabidopsis thaliana).

suppressPackageStartupMessages({
  library(DESeq2)
  library(tidyverse)
})

args <- commandArgs(trailingOnly = FALSE)
script_path <- sub("--file=", "", args[grep("--file=", args)])
study_dir <- normalizePath(dirname(script_path))

meta <- read_csv(file.path(study_dir, "metadata", "samplesheet.csv"), show_col_types = FALSE) %>%
  mutate(
    run_accession = as.character(run_accession),
    condition = factor(make.names(coalesce(condition, sample_title)))
  )

fc <- read_tsv(file.path(study_dir, "results", "counts", "CRA028515_featureCounts.txt"), comment = "#", show_col_types = FALSE)
gene_lengths <- fc$Length
count_mat <- fc %>%
  select(-Chr, -Start, -End, -Strand, -Length) %>%
  column_to_rownames("Geneid") %>%
  as.matrix()
colnames(count_mat) <- sub("_Aligned\\.sortedByCoord\\.out\\.bam$", "", basename(colnames(count_mat)))
count_mat <- count_mat[, meta$run_accession, drop = FALSE]

out_expr <- file.path(study_dir, "results", "expression")
out_de <- file.path(study_dir, "results", "de")
dir.create(out_expr, recursive = TRUE, showWarnings = FALSE)
dir.create(out_de, recursive = TRUE, showWarnings = FALSE)

rpk <- sweep(count_mat, 1, gene_lengths / 1000, "/")
tpm <- sweep(rpk, 2, colSums(rpk, na.rm = TRUE) / 1e6, "/")
write_tsv(as_tibble(tpm, rownames = "gene_id"), file.path(out_expr, "CRA028515_tpm.tsv"))

dds <- DESeqDataSetFromMatrix(
  countData = round(count_mat),
  colData = as.data.frame(meta) %>% column_to_rownames("run_accession"),
  design = ~ condition
)
dds <- dds[rowSums(counts(dds) >= 10) >= 2, ]
dds <- DESeq(dds)

write_tsv(as_tibble(counts(dds, normalized = TRUE), rownames = "gene_id"),
          file.path(out_expr, "CRA028515_deseq2_norm_counts.tsv"))

lvls <- levels(colData(dds)$condition)
ref_lvl <- lvls[1]
for (lvl in lvls[-1]) {
  res <- as_tibble(as.data.frame(results(dds, contrast = c("condition", lvl, ref_lvl))), rownames = "gene_id") %>%
    arrange(padj, pvalue)
  write_csv(res, file.path(out_de, paste0("CRA028515_deseq2_", lvl, "_vs_", ref_lvl, ".csv")))
}
message("[CRA028515] DESeq2 reanalysis complete.")
