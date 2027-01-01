#!/usr/bin/env Rscript
# Genome-wide OSDR-harmonized DESeq2 + DeltaTE (interaction model) reanalysis of:
#   - CRA028515 (PRJCA043886): Arabidopsis Col-0 root 3D clinostat vs 1g RNA-seq (n=3 vs 3)
#   - CRA028542 (PRJCA044033): Arabidopsis Col-0 root 3D clinostat vs 1g Ribo-seq (n=3 vs 3)
#
# Inputs:
#   studies/CRA028515_arabidopsis_rpm/results/align_rnaseq/*_ReadsPerGene.out.tab
#   studies/CRA028515_arabidopsis_rpm/results/align_riboseq/*_ReadsPerGene.out.tab
# Outputs:
#   results/expression/CRA028515_star_raw_counts.tsv
#   results/expression/CRA028542_star_raw_counts.tsv
#   results/expression/CRA028515_deseq2_norm_counts.tsv
#   results/expression/CRA028542_deseq2_norm_counts.tsv
#   results/de/CRA028515_deseq2_CLINO3D_vs_CK.csv
#   results/de/CRA028542_deseq2_CLINO3D_vs_CK.csv
#   results/de/CRA028515_CRA028542_deltate_CLINO3D_vs_CK.csv
#   results/de/CRA028515_CRA028542_reprocessed_vs_author_qc.tsv

suppressPackageStartupMessages({
  library(DESeq2)
  library(tidyverse)
})

args <- commandArgs(trailingOnly = FALSE)
script_path <- sub("--file=", "", args[grep("--file=", args)])
study_dir <- normalizePath(dirname(script_path))

out_expr <- file.path(study_dir, "results", "expression")
out_de   <- file.path(study_dir, "results", "de")
dir.create(out_expr, recursive = TRUE, showWarnings = FALSE)
dir.create(out_de, recursive = TRUE, showWarnings = FALSE)

read_star_matrix <- function(samplesheet_path, align_dir, label) {
  meta <- read_csv(samplesheet_path, show_col_types = FALSE) %>%
    mutate(
      run_accession = as.character(run_accession),
      condition = factor(condition, levels = c("CK", "CLINO3D"))
    )

  # Inspect column sums across all runs to auto-detect strandedness
  col_totals <- c(unstranded = 0, forward = 0, reverse = 0)
  per_run <- list()
  for (r in meta$run_accession) {
    f <- file.path(align_dir, paste0(r, "_ReadsPerGene.out.tab"))
    if (!file.exists(f)) stop("Missing STAR ReadsPerGene.out.tab: ", f)
    tb <- read_tsv(f, col_names = c("gene_id", "unstranded", "forward", "reverse"),
                   show_col_types = FALSE) %>%
      filter(!str_starts(gene_id, "N_"))
    col_totals["unstranded"] <- col_totals["unstranded"] + sum(tb$unstranded)
    col_totals["forward"]    <- col_totals["forward"]    + sum(tb$forward)
    col_totals["reverse"]    <- col_totals["reverse"]    + sum(tb$reverse)
    per_run[[r]] <- tb
  }

  fwd_frac <- col_totals["forward"] / col_totals["unstranded"]
  rev_frac <- col_totals["reverse"] / col_totals["unstranded"]
  chosen_col <- if (fwd_frac > 0.85) {
    "forward"
  } else if (rev_frac > 0.85) {
    "reverse"
  } else {
    "unstranded"
  }
  message(sprintf("[%s] Strandedness check: fwd=%.3f, rev=%.3f -> using '%s' column (total=%s reads)",
                  label, fwd_frac, rev_frac, chosen_col,
                  format(col_totals[[chosen_col]], big.mark = ",")))

  gene_ids <- per_run[[1]]$gene_id
  mat <- sapply(meta$run_accession, function(r) per_run[[r]][[chosen_col]])
  rownames(mat) <- gene_ids
  list(meta = meta, counts = mat, strand = chosen_col, totals = col_totals)
}

rna  <- read_star_matrix(file.path(study_dir, "metadata", "samplesheet.csv"),
                         file.path(study_dir, "results", "align_rnaseq"), "CRA028515_RNA")
ribo <- read_star_matrix(file.path(study_dir, "metadata", "samplesheet_riboseq.csv"),
                         file.path(study_dir, "results", "align_riboseq"), "CRA028542_RIBO")

# Save raw STAR gene count matrices
write_tsv(as_tibble(rna$counts, rownames = "gene_id"),
          file.path(out_expr, "CRA028515_star_raw_counts.tsv"))
write_tsv(as_tibble(ribo$counts, rownames = "gene_id"),
          file.path(out_expr, "CRA028542_star_raw_counts.tsv"))

# 1. Per-layer DESeq2 (OSDR standard: rowSums >= 10 in >= 2 samples, Wald test, CLINO3D vs CK)
run_layer_deseq2 <- function(obj, acc) {
  coldata <- as.data.frame(obj$meta) %>% column_to_rownames("run_accession")
  dds <- DESeqDataSetFromMatrix(countData = round(obj$counts), colData = coldata, design = ~ condition)
  keep <- rowSums(counts(dds) >= 10) >= 2
  dds <- dds[keep, ]
  dds <- DESeq(dds)

  norm_df <- as_tibble(counts(dds, normalized = TRUE), rownames = "gene_id")
  write_tsv(norm_df, file.path(out_expr, paste0(acc, "_deseq2_norm_counts.tsv")))

  res <- as_tibble(as.data.frame(results(dds, contrast = c("condition", "CLINO3D", "CK"))),
                   rownames = "gene_id") %>%
    mutate(stats_source = "OSDR_style_reprocessed") %>%
    arrange(padj, pvalue)
  write_csv(res, file.path(out_de, paste0(acc, "_deseq2_CLINO3D_vs_CK.csv")))
  message(sprintf("[%s] DESeq2 complete: %d expressed genes, %d DEGs (padj<0.05), %d (|LFC|>=1 & padj<0.05)",
                  acc, nrow(res), sum(res$padj < 0.05, na.rm = TRUE),
                  sum(res$padj < 0.05 & abs(res$log2FoldChange) >= 1, na.rm = TRUE)))
  res
}

res_rna  <- run_layer_deseq2(rna,  "CRA028515")
res_ribo <- run_layer_deseq2(ribo, "CRA028542")

# 2. Joint DeltaTE interaction model (~ condition + assay + condition:assay)
shared_genes <- intersect(rownames(rna$counts), rownames(ribo$counts))
joint_counts <- cbind(rna$counts[shared_genes, ], ribo$counts[shared_genes, ])
joint_meta <- bind_rows(
  rna$meta  %>% transmute(run_accession, sample_title, condition, assay = "RNA"),
  ribo$meta %>% transmute(run_accession, sample_title, condition, assay = "RIBO")
) %>%
  mutate(
    condition = factor(condition, levels = c("CK", "CLINO3D")),
    assay     = factor(assay, levels = c("RNA", "RIBO"))
  ) %>%
  as.data.frame() %>%
  column_to_rownames("run_accession")

dds_te <- DESeqDataSetFromMatrix(
  countData = round(joint_counts),
  colData   = joint_meta,
  design    = ~ condition + assay + condition:assay
)
# Require >= 10 reads in >= 2 RNA samples AND >= 10 reads in >= 2 Ribo samples
keep_te <- rowSums(rna$counts[shared_genes, ] >= 10) >= 2 &
           rowSums(ribo$counts[shared_genes, ] >= 10) >= 2
dds_te <- dds_te[keep_te, ]
dds_te <- DESeq(dds_te)

res_te <- as_tibble(as.data.frame(results(dds_te, name = "conditionCLINO3D.assayRIBO")),
                    rownames = "gene_id") %>%
  transmute(gene_id, log2FC_TE = log2FoldChange, lfcSE_TE = lfcSE,
            stat_TE = stat, pvalue_TE = pvalue, padj_TE = padj)

deltate_full <- full_join(
  res_rna  %>% transmute(gene_id, baseMean_RNA = baseMean, log2FC_RNA = log2FoldChange,
                         pvalue_RNA = pvalue, padj_RNA = padj),
  res_ribo %>% transmute(gene_id, baseMean_RIBO = baseMean, log2FC_RIBO = log2FoldChange,
                         pvalue_RIBO = pvalue, padj_RIBO = padj),
  by = "gene_id"
) %>%
  left_join(res_te, by = "gene_id") %>%
  mutate(
    rna_sig  = !is.na(padj_RNA)  & padj_RNA  < 0.05,
    ribo_sig = !is.na(padj_RIBO) & padj_RIBO < 0.05,
    te_sig   = !is.na(padj_TE)   & padj_TE   < 0.05,
    deltate_class = case_when(
      te_sig & !rna_sig ~ "Exclusive",
      te_sig & rna_sig & (sign(log2FC_TE) == sign(log2FC_RNA)) ~ "Intensified",
      te_sig & rna_sig & (sign(log2FC_TE) != sign(log2FC_RNA)) ~ "Buffered",
      !te_sig & rna_sig & ribo_sig & (sign(log2FC_RNA) == sign(log2FC_RIBO)) ~ "Forwarded",
      !te_sig & rna_sig & !ribo_sig ~ "Buffered_nominal",
      !te_sig & !rna_sig & ribo_sig ~ "Exclusive_nominal",
      TRUE ~ "Unchanged"
    ),
    stats_source = "OSDR_style_reprocessed"
  ) %>%
  arrange(padj_TE, padj_RNA)

write_csv(deltate_full, file.path(out_de, "CRA028515_CRA028542_deltate_CLINO3D_vs_CK.csv"))

message("[DeltaTE] Class breakdown:")
print(deltate_full %>% count(deltate_class, sort = TRUE))

# 3. Cross-check against original author_supplement genome-wide statistics
author_path <- file.path(out_de, "CRA028515_CRA028542_author_genomewide_CLINO3D_vs_CK.csv")
if (file.exists(author_path)) {
  auth <- read_csv(author_path, show_col_types = FALSE)
  cmp <- deltate_full %>% inner_join(auth, by = "gene_id", suffix = c("_reproc", "_author"))
  qc_tbl <- tibble(
    layer = c("RNA_log2FC", "RIBO_log2FC", "TE_log2FC"),
    n_shared = c(
      sum(is.finite(cmp$log2FC_RNA_reproc)  & is.finite(cmp$log2FC_RNA_author)),
      sum(is.finite(cmp$log2FC_RIBO_reproc) & is.finite(cmp$log2FC_RIBO_author)),
      sum(is.finite(cmp$log2FC_TE_reproc)   & is.finite(cmp$log2FC_TE_author))
    ),
    pearson_r = c(
      cor(cmp$log2FC_RNA_reproc,  cmp$log2FC_RNA_author,  use = "complete.obs"),
      cor(cmp$log2FC_RIBO_reproc, cmp$log2FC_RIBO_author, use = "complete.obs"),
      cor(cmp$log2FC_TE_reproc,   cmp$log2FC_TE_author,   use = "complete.obs")
    ),
    spearman_rho = c(
      cor(cmp$log2FC_RNA_reproc,  cmp$log2FC_RNA_author,  use = "complete.obs", method = "spearman"),
      cor(cmp$log2FC_RIBO_reproc, cmp$log2FC_RIBO_author, use = "complete.obs", method = "spearman"),
      cor(cmp$log2FC_TE_reproc,   cmp$log2FC_TE_author,   use = "complete.obs", method = "spearman")
    )
  )
  write_tsv(qc_tbl, file.path(out_de, "CRA028515_CRA028542_reprocessed_vs_author_qc.tsv"))
  message("[QC] Reprocessed STAR+DESeq2/DeltaTE vs. Author Supplement:")
  print(qc_tbl)
}

message("[CRA028515/CRA028542] Full genome-wide reanalysis complete.")
