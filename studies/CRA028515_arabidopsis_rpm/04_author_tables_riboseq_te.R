#!/usr/bin/env Rscript
# Zhang et al. (2026) Commun Biol, doi:10.1038/s42003-026-09991-3
# Arabidopsis Col-0 seedling roots, 3D clinostat (CO1-3D) vs 1g control (CK), n = 3.
# RNA-seq: GSA CRA028515 | Ribo-seq: GSA CRA028542
#
# INTERIM harmonization from AUTHOR-PROVIDED GENOME-WIDE statistics while raw FASTQs are pending:
#   * Supplementary Data 2 (Classes A–I, 27,628 genes): FPKM, log2FC, PValue, QValue for the
#     transcriptional (RNA-seq) and translational (Ribo-seq) layers.
#   * Supplementary Data 4, "Figure 5" sheet: per-gene translational efficiency (TE = Ribo FPKM / RNA FPKM).
#   * Supplementary Data 1 contains only significant genes (FDR < 0.05) and is used for cross-checking.
#
# CAVEAT (documented for peer review): these statistics come from the authors' pipeline, not the
# OSDR-harmonized STAR/DESeq2 workflow. For meta-analysis they enter as signed author p-values and are
# flagged `stats_source = author_supplement`. Replace with 02_run_bulk_osdr.sh + 03_deseq2_analysis.R
# outputs once CRA028515/CRA028542 FASTQs are downloaded from NGDC GSA.

suppressPackageStartupMessages({
  library(tidyverse)
  library(readxl)
})

args <- commandArgs(trailingOnly = FALSE)
script_path <- sub("--file=", "", args[grep("--file=", args)])
study_dir <- normalizePath(dirname(script_path))
supp_dir <- file.path(study_dir, "supplementary")
out_de <- file.path(study_dir, "results", "de")
dir.create(out_de, recursive = TRUE, showWarnings = FALSE)

s1 <- file.path(supp_dir, "Supplementary_Data_1_MOESM3.xlsx")
s2 <- file.path(supp_dir, "Supplementary_Data_2_MOESM4.xlsx")
s4 <- file.path(supp_dir, "Supplementary_Data_4_MOESM6.xlsx")

class_desc <- c(
  "Class A" = "RNA up / Ribo down", "Class B" = "RNA up / Ribo unchanged", "Class C" = "RNA up / Ribo up",
  "Class D" = "RNA unchanged / Ribo up", "Class E" = "RNA unchanged / Ribo unchanged",
  "Class F" = "RNA unchanged / Ribo down", "Class G" = "RNA down / Ribo up",
  "Class H" = "RNA down / Ribo unchanged", "Class I" = "RNA down / Ribo down"
)

col_names <- c("gene_id",
               "RNA_CK_FPKM", "RNA_CLINO_FPKM", "log2FC_RNA", "pvalue_RNA", "qvalue_RNA", "sig_RNA",
               "spacer",
               "RIBO_CK_FPKM", "RIBO_CLINO_FPKM", "log2FC_RIBO", "pvalue_RIBO", "qvalue_RIBO", "sig_RIBO",
               "description")

read_class <- function(sheet) {
  read_excel(s2, sheet = sheet, skip = 3, col_names = col_names,
             col_types = c("text", rep("numeric", 5), "text", "skip", rep("numeric", 5), "text", "text")) %>%
    filter(str_detect(gene_id, "^AT[1-5CM]G\\d{5}$")) %>%
    mutate(author_class = sheet, author_class_desc = class_desc[[sheet]])
}

genome_wide <- map_dfr(names(class_desc), read_class) %>%
  distinct(gene_id, .keep_all = TRUE)

te <- read_excel(s4, sheet = "Figure 5") %>%
  transmute(gene_id = id, TE_CK = CK_mean, TE_CLINO = `CO1-3D_mean`, log2FC_TE = `log2(FC of TE)`)

genome_wide <- genome_wide %>%
  left_join(te, by = "gene_id") %>%
  mutate(stats_source = "author_supplement",
         study_id = "CRA028515_CRA028542",
         contrast = "CLINO3D_vs_CK")

# Cross-check against Supplementary Data 1 (significant genes only)
sig_rna <- read_excel(s1, sheet = "RNA-Seq") %>% transmute(gene_id = id, s1_log2FC_RNA = `log2(fc)`)
check <- genome_wide %>% inner_join(sig_rna, by = "gene_id")
cor_check <- cor(check$log2FC_RNA, check$s1_log2FC_RNA, use = "complete.obs")

write_csv(genome_wide, file.path(out_de, "CRA028515_CRA028542_author_genomewide_CLINO3D_vs_CK.csv"))

# OSDR-style per-layer tables (gene_id, log2FoldChange, pvalue, padj) for meta-analysis
genome_wide %>%
  transmute(gene_id, baseMean = (RNA_CK_FPKM + RNA_CLINO_FPKM) / 2, log2FoldChange = log2FC_RNA,
            pvalue = pvalue_RNA, padj = qvalue_RNA, stats_source) %>%
  write_csv(file.path(out_de, "CRA028515_rnaseq_author_CLINO3D_vs_CK.csv"))
genome_wide %>%
  transmute(gene_id, baseMean = (RIBO_CK_FPKM + RIBO_CLINO_FPKM) / 2, log2FoldChange = log2FC_RIBO,
            pvalue = pvalue_RIBO, padj = qvalue_RIBO, stats_source) %>%
  write_csv(file.path(out_de, "CRA028542_riboseq_author_CLINO3D_vs_CK.csv"))

summary_tbl <- genome_wide %>% count(author_class, author_class_desc, name = "n_genes")
write_tsv(summary_tbl, file.path(out_de, "CRA028515_CRA028542_author_class_summary.tsv"))

message(sprintf("[CRA028515/CRA028542] %d genes harmonized; %d RNA DEGs (q<0.05), %d Ribo DEGs (q<0.05); TE available for %d genes.",
                nrow(genome_wide), sum(genome_wide$qvalue_RNA < 0.05, na.rm = TRUE),
                sum(genome_wide$qvalue_RIBO < 0.05, na.rm = TRUE), sum(!is.na(genome_wide$log2FC_TE))))
message(sprintf("[CRA028515/CRA028542] Cross-check vs Supplementary Data 1: %d shared genes, r = %.3f.",
                nrow(check), cor_check))
print(summary_tbl)
