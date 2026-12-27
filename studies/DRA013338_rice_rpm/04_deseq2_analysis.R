#!/usr/bin/env Rscript
# OSDR-harmonized DESeq2 analysis for DRA013338 (Kuya et al. 2023, Front Plant Sci 10.3389/fpls.2023.1193042).
# Oryza sativa root tips; genotypes Sasanishiki (n=2/group) and qsor1-NIL (n=3/group).
# Groups: non-microgravity (1g control), and 0 / 0.5 / 1.5 / 3 h after 3D-clinostat simulated microgravity
# (i.e. 0 h = end of clinorotation, before gravistimulation; later points = recovery under 1g gravistimulation).
#
# Contrasts exported (log2FC = treatment vs 1g control):
#   pooled_<tp>_vs_1g      : design ~ genotype + timepoint (main effect, both genotypes)
#   <genotype>_<tp>_vs_1g  : design ~ group (genotype-specific)
# The pooled 0 h contrast ("pooled_SMG0h_vs_1g") is the primary simulated-microgravity signature for
# cross-study integration; later time points describe gravistimulation recovery dynamics.

suppressPackageStartupMessages({
  library(DESeq2)
  library(tidyverse)
})

args <- commandArgs(trailingOnly = FALSE)
script_path <- sub("--file=", "", args[grep("--file=", args)])
study_dir <- normalizePath(dirname(script_path))
repo_root <- normalizePath(file.path(study_dir, "..", ".."))

out_expr <- file.path(study_dir, "results", "expression")
out_de <- file.path(study_dir, "results", "de")
out_fig <- file.path(study_dir, "results", "figures")
for (d in c(out_expr, out_de, out_fig)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

# ---- Metadata --------------------------------------------------------------------------------
tp_levels <- c("1g", "SMG0h", "SMG0.5h", "SMG1.5h", "SMG3h")
meta <- read_csv(file.path(study_dir, "metadata", "samplesheet.csv"), show_col_types = FALSE) %>%
  mutate(
    run_accession = as.character(run_accession),
    genotype = str_trim(str_extract(sample_title, "^[^,]+")) %>% make.names() %>% str_replace_all("\\.", "_"),
    replicate = as.integer(str_extract(sample_title, "(?<=replicate )\\d+")),
    timepoint = case_when(
      str_detect(sample_title, "non-microgravity") ~ "1g",
      TRUE ~ paste0("SMG", str_extract(sample_title, "[0-9.]+(?= h after)"), "h")
    ),
    timepoint = factor(timepoint, levels = tp_levels),
    genotype = factor(genotype),
    group = factor(paste(genotype, timepoint, sep = "_"))
  ) %>%
  arrange(genotype, timepoint, replicate)
stopifnot(!any(is.na(meta$timepoint)), !any(is.na(meta$replicate)))
write_csv(meta %>% select(run_accession, sample_title, genotype, timepoint, replicate, group),
          file.path(study_dir, "metadata", "design_table.csv"))
print(count(meta, genotype, timepoint))

# ---- Counts (STAR GeneCounts from 03c, or featureCounts from Docker 03_qc_trim_align.sh) -----------
star_path <- file.path(study_dir, "results", "counts", "DRA013338_STAR_GeneCounts.tsv")
fc_path <- file.path(study_dir, "results", "counts", "DRA013338_featureCounts.txt")
gtf_path <- file.path(repo_root, "data", "ref", "irgsp1", "Oryza_sativa.IRGSP-1.0.59.gtf")

if (file.exists(star_path)) {
  count_mat <- read_tsv(star_path, show_col_types = FALSE) %>% column_to_rownames("gene_id") %>% as.matrix()
  quant_source <- "STAR_GeneCounts"
} else if (file.exists(fc_path)) {
  fc <- read_tsv(fc_path, comment = "#", show_col_types = FALSE)
  count_mat <- fc %>% select(-Chr, -Start, -End, -Strand, -Length) %>% column_to_rownames("Geneid") %>% as.matrix()
  colnames(count_mat) <- sub("_Aligned\\.sortedByCoord\\.out\\.bam$", "", basename(colnames(count_mat)))
  quant_source <- "featureCounts"
} else {
  stop("No count matrix found. Run 03c_run_all_native.sh (or 03_qc_trim_align.sh with Docker) first.")
}

missing_runs <- setdiff(meta$run_accession, colnames(count_mat))
if (length(missing_runs) > 0) {
  warning("Runs missing from count matrix (excluded): ", paste(missing_runs, collapse = ", "))
  meta <- meta %>% filter(run_accession %in% colnames(count_mat))
}
count_mat <- count_mat[, meta$run_accession, drop = FALSE]
message(sprintf("[DRA013338] %d genes x %d runs (%s).", nrow(count_mat), ncol(count_mat), quant_source))

# TPM using union exon length per gene from the GTF (if available)
if (file.exists(gtf_path)) {
  exons <- read_tsv(gtf_path, comment = "#", col_names = FALSE, show_col_types = FALSE,
                    col_types = cols(.default = "c")) %>%
    filter(X3 == "exon") %>%
    transmute(gene_id = str_match(X9, 'gene_id "([^"]+)"')[, 2], chr = X1,
              start = as.integer(X4), end = as.integer(X5))
  gene_len <- exons %>% arrange(gene_id, chr, start) %>% group_by(gene_id, chr) %>%
    mutate(grp = cumsum(start > lag(cummax(end), default = 0L))) %>%
    group_by(gene_id, chr, grp) %>% summarise(len = max(end) - min(start) + 1L, .groups = "drop") %>%
    group_by(gene_id) %>% summarise(length = sum(len))
  len <- gene_len$length[match(rownames(count_mat), gene_len$gene_id)]
  keep <- !is.na(len)
  rpk <- count_mat[keep, ] / (len[keep] / 1000)
  tpm <- sweep(rpk, 2, colSums(rpk) / 1e6, "/")
  write_tsv(as_tibble(tpm, rownames = "gene_id"), file.path(out_expr, "DRA013338_tpm.tsv"))
}
write_tsv(as_tibble(count_mat, rownames = "gene_id"), file.path(out_expr, "DRA013338_raw_counts.tsv"))

# ---- Pooled additive model -------------------------------------------------------------------
cd <- as.data.frame(meta) %>% column_to_rownames("run_accession")
dds <- DESeqDataSetFromMatrix(round(count_mat), cd, design = ~ genotype + timepoint)
dds <- dds[rowSums(counts(dds) >= 10) >= 2, ]
dds <- DESeq(dds)

write_tsv(as_tibble(counts(dds, normalized = TRUE), rownames = "gene_id"),
          file.path(out_expr, "DRA013338_deseq2_norm_counts.tsv"))
vsd <- vst(dds, blind = FALSE)
write_tsv(as_tibble(assay(vsd), rownames = "gene_id"), file.path(out_expr, "DRA013338_vst.tsv"))

pca <- plotPCA(vsd, intgroup = c("genotype", "timepoint"), returnData = TRUE)
pv <- round(100 * attr(pca, "percentVar"))
p <- ggplot(pca, aes(PC1, PC2, colour = timepoint, shape = genotype)) + geom_point(size = 3) +
  labs(x = paste0("PC1: ", pv[1], "%"), y = paste0("PC2: ", pv[2], "%"),
       title = "DRA013338 rice root tips (VST)") + theme_bw()
ggsave(file.path(out_fig, "DRA013338_pca.pdf"), p, width = 7, height = 5)

save_res <- function(res, name) {
  out <- as_tibble(as.data.frame(res), rownames = "gene_id") %>% arrange(padj, pvalue)
  write_csv(out, file.path(out_de, paste0("DRA013338_deseq2_", name, ".csv")))
  message(sprintf("  %-32s %5d DEGs (padj<0.05)", name, sum(out$padj < 0.05, na.rm = TRUE)))
}

message("[DRA013338] Pooled contrasts (~ genotype + timepoint):")
for (tp in tp_levels[-1]) {
  save_res(results(dds, contrast = c("timepoint", tp, "1g"), alpha = 0.05), paste0("pooled_", tp, "_vs_1g"))
}

# ---- Genotype-specific contrasts --------------------------------------------------------------
dds_g <- DESeqDataSetFromMatrix(round(count_mat), cd, design = ~ group)
dds_g <- dds_g[rowSums(counts(dds_g) >= 10) >= 2, ]
dds_g <- DESeq(dds_g)
message("[DRA013338] Genotype-specific contrasts (~ group):")
for (g in levels(cd$genotype)) for (tp in tp_levels[-1]) {
  save_res(results(dds_g, contrast = c("group", paste(g, tp, sep = "_"), paste(g, "1g", sep = "_")), alpha = 0.05),
           paste0(g, "_", tp, "_vs_1g"))
}

writeLines(capture.output(sessionInfo()), file.path(study_dir, "results", "sessionInfo_deseq2.txt"))
message("[DRA013338] DESeq2 reanalysis complete.")
