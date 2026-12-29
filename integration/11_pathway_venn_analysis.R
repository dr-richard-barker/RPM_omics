#!/usr/bin/env Rscript
# Uniform threshold-free GO Biological Process (GO:BP) pathway enrichment via fgsea
# across Orbital Spaceflight roots, Ground RPM/Clinostat Arabidopsis roots (bulk & scRNA),
# 3D-Clinostat Ribo-seq, and Monocot Rice 3D-Clinostat roots (DRA013338 1:1 orthologs).
#
# Outputs auditable tables in integration/results/pathway_venn/ for exact area-proportional
# 3-way and 2-way Venn diagrams in npj Microgravity style.

suppressPackageStartupMessages({
  library(fgsea)
  library(AnnotationDbi)
  library(org.At.tair.db)
  library(GO.db)
  library(tidyverse)
})
select <- dplyr::select

set.seed(42)

args <- commandArgs(trailingOnly = FALSE)
script_path <- sub("--file=", "", args[grep("--file=", args)])
integ_dir <- normalizePath(dirname(script_path))
repo_root <- normalizePath(file.path(integ_dir, ".."))

out_dir <- file.path(integ_dir, "results", "pathway_venn")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# 1. Build GO:BP gene sets from org.At.tair.db
message("[Pathway Venn] Building Arabidopsis GO:BP gene sets from org.At.tair.db...")
go_map <- AnnotationDbi::select(
  org.At.tair.db,
  keys = keys(org.At.tair.db, keytype = "TAIR"),
  columns = c("GOALL", "ONTOLOGYALL"),
  keytype = "TAIR"
) %>%
  as_tibble() %>%
  filter(ONTOLOGYALL == "BP", !is.na(GOALL), GOALL != "GO:0008150") %>%
  distinct(TAIR, GOALL)

pathways <- split(go_map$TAIR, go_map$GOALL)
pathways <- pathways[lengths(pathways) >= 15 & lengths(pathways) <= 500]
message(sprintf("[Pathway Venn] %d GO:BP gene sets (size 15-500).", length(pathways)))

go_terms <- AnnotationDbi::select(
  GO.db,
  keys = names(pathways),
  columns = "TERM",
  keytype = "GOID"
) %>%
  as_tibble() %>%
  distinct(GOID, .keep_all = TRUE)

# 2. Helper to run fgsea on standardized DE CSV
run_fgsea_contrast <- function(path, label, regime, is_scrna = FALSE) {
  df <- read_csv(path, show_col_types = FALSE)
  if (is_scrna) {
    df <- df %>%
      transmute(gene_id = gene, log2FoldChange = avg_log2FC, pvalue = p_val)
  } else {
    df <- df %>%
      select(gene_id, log2FoldChange, pvalue)
  }
  df <- df %>%
    filter(!is.na(gene_id), !is.na(log2FoldChange), !is.na(pvalue)) %>%
    mutate(
      p_clamp = pmin(pmax(pvalue, 1e-300), 1),
      stat = sign(log2FoldChange) * (-log10(p_clamp)) + 1e-6 * log2FoldChange
    ) %>%
    group_by(gene_id) %>%
    slice_max(abs(stat), n = 1, with_ties = FALSE) %>%
    ungroup()

  ranks <- setNames(df$stat, df$gene_id)
  ranks <- sort(ranks, decreasing = TRUE)

  res <- fgseaMultilevel(
    pathways = pathways,
    stats = ranks,
    minSize = 15,
    maxSize = 500,
    eps = 0
  ) %>%
    as_tibble() %>%
    select(pathway, pval, padj, ES, NES, size) %>%
    left_join(go_terms, by = c("pathway" = "GOID")) %>%
    mutate(contrast = label, regime = regime)

  n_up <- sum(res$padj < 0.05 & res$NES > 0, na.rm = TRUE)
  n_dn <- sum(res$padj < 0.05 & res$NES < 0, na.rm = TRUE)
  message(sprintf("  %-34s | Up: %3d | Down: %3d (padj<0.05)", label, n_up, n_dn))
  res
}

std_dir <- file.path(integ_dir, "results", "standardized")
cara_dir <- file.path(integ_dir, "results", "cara_deconvolution", "contrasts")
sc_path <- file.path(repo_root, "results", "downstream", "global_degs_3D_vs_CK.csv")

specs <- list(
  list(file.path(std_dir, "OSD-193__Col0_Root_8d_FLT_vs_GC.csv"), "OSD-193_Root_8d", "Orbital_Spaceflight", FALSE),
  list(file.path(cara_dir, "OSD-193__Col0_Root_4d_FLT_vs_GC.csv"), "OSD-193_Root_4d", "Orbital_Spaceflight", FALSE),
  list(file.path(std_dir, "OSD-120__CARA_Col0_Light_FLT_vs_GC.csv"), "OSD-120_CARA_Light", "Orbital_Spaceflight", FALSE),
  list(file.path(std_dir, "OSD-120__CARA_Col0_Dark_FLT_vs_GC.csv"), "OSD-120_CARA_Dark", "Orbital_Spaceflight", FALSE),
  list(file.path(std_dir, "CRA028515__ROOT_clino3D_vs_1g.csv"), "CRA028515_Clino3D_RNA", "Ground_RPM_Bulk", FALSE),
  list(file.path(std_dir, "OSD-565__ROOT_clino4min_vs_static.csv"), "OSD-565_Clino2D_Root", "Ground_RPM_Bulk", FALSE),
  list(sc_path, "CRA032965_Clino3D_scRNA", "Ground_RPM_scRNA", TRUE),
  list(file.path(std_dir, "CRA028542__ROOT_clino3D_vs_1g.csv"), "CRA028542_Clino3D_Ribo", "Ground_RPM_Ribo", FALSE),
  list(file.path(std_dir, "DRA013338__pooled_SMG0h_vs_1g.csv"), "DRA013338_Rice_0h", "Rice_Clino3D", FALSE),
  list(file.path(std_dir, "DRA013338__pooled_SMG3h_vs_1g.csv"), "DRA013338_Rice_3h", "Rice_Clino3D", FALSE)
)

all_fgsea <- map_dfr(specs, function(s) {
  if (!file.exists(s[[1]])) stop("Missing contrast file: ", s[[1]])
  run_fgsea_contrast(s[[1]], s[[2]], s[[3]], s[[4]])
})

sig_fgsea <- all_fgsea %>%
  filter(!is.na(padj), padj < 0.05) %>%
  mutate(direction = if_else(NES > 0, "Induced", "Repressed"))

write_tsv(sig_fgsea, file.path(out_dir, "go_bp_fgsea_all_contrasts.tsv"))

# 3. Helper to compute 3-way Venn region breakdown and top representative pathways
rank_terms <- function(go_ids, sub_df) {
  if (length(go_ids) == 0) return("")
  sub_df %>%
    filter(pathway %in% go_ids) %>%
    group_by(pathway, TERM) %>%
    summarise(max_abs_nes = max(abs(NES)), min_padj = min(padj), .groups = "drop") %>%
    arrange(min_padj, desc(max_abs_nes)) %>%
    head(6) %>%
    pull(TERM) %>%
    paste(collapse = "; ")
}

build_3way <- function(dir_label) {
  sub <- sig_fgsea %>% filter(direction == dir_label)
  A <- unique(sub$pathway[sub$regime == "Orbital_Spaceflight"])
  B <- unique(sub$pathway[sub$regime %in% c("Ground_RPM_Bulk", "Ground_RPM_scRNA")])
  C <- unique(sub$pathway[sub$regime == "Rice_Clino3D"])

  regs <- list(
    "100" = setdiff(A, union(B, C)),
    "010" = setdiff(B, union(A, C)),
    "001" = setdiff(C, union(A, B)),
    "110" = setdiff(intersect(A, B), C),
    "101" = setdiff(intersect(A, C), B),
    "011" = setdiff(intersect(B, C), A),
    "111" = Reduce(intersect, list(A, B, C))
  )
  imap_dfr(regs, function(ids, code) {
    tibble(
      direction = dir_label,
      region_code = code,
      n_pathways = length(ids),
      top_terms = rank_terms(ids, sub)
    )
  })
}

venn3_tbl <- bind_rows(build_3way("Induced"), build_3way("Repressed"))
write_tsv(venn3_tbl, file.path(out_dir, "venn_3way_regions.tsv"))
message("\n=== 3-WAY VENN REGIONS (A=Orbital, B=Ground RPM Ath, C=Rice Clino3D) ===")
print(venn3_tbl %>% select(direction, region_code, n_pathways, top_terms), n = 20)

# 4. Build 2-way montage regions
build_2way <- function(panel_id, title, setA_name, setB_name, setA, setB, sub_df) {
  onlyA <- setdiff(setA, setB)
  onlyB <- setdiff(setB, setA)
  both <- intersect(setA, setB)
  jacc <- if (length(union(setA, setB)) > 0) length(both) / length(union(setA, setB)) else 0
  tibble(
    panel = panel_id,
    title = title,
    setA_label = setA_name,
    setB_label = setB_name,
    n_onlyA = length(onlyA),
    n_onlyB = length(onlyB),
    n_both = length(both),
    jaccard = round(jacc, 3),
    top_onlyA = rank_terms(onlyA, sub_df),
    top_both = rank_terms(both, sub_df),
    top_onlyB = rank_terms(onlyB, sub_df)
  )
}

sub_up <- sig_fgsea %>% filter(direction == "Induced")
sub_dn <- sig_fgsea %>% filter(direction == "Repressed")

venn2_tbl <- bind_rows(
  build_2way(
    "a", "Ground RPM/Clinostat vs. Orbital Spaceflight (Induced, NES > 0)",
    "Ground RPM/Clinostat (Arabidopsis roots)", "Orbital Spaceflight (ISS roots)",
    unique(sub_up$pathway[sub_up$regime %in% c("Ground_RPM_Bulk", "Ground_RPM_scRNA")]),
    unique(sub_up$pathway[sub_up$regime == "Orbital_Spaceflight"]),
    sub_up
  ),
  build_2way(
    "b", "Ground RPM/Clinostat vs. Orbital Spaceflight (Repressed, NES < 0)",
    "Ground RPM/Clinostat (Arabidopsis roots)", "Orbital Spaceflight (ISS roots)",
    unique(sub_dn$pathway[sub_dn$regime %in% c("Ground_RPM_Bulk", "Ground_RPM_scRNA")]),
    unique(sub_dn$pathway[sub_dn$regime == "Orbital_Spaceflight"]),
    sub_dn
  ),
  build_2way(
    "c", "3D Clinostat Bulk RNA-seq vs. Ribo-seq (Translational Buffering)",
    "CRA028515 RNA-seq", "CRA028542 Ribo-seq",
    unique(sig_fgsea$pathway[sig_fgsea$contrast == "CRA028515_Clino3D_RNA"]),
    unique(sig_fgsea$pathway[sig_fgsea$contrast == "CRA028542_Clino3D_Ribo"]),
    sig_fgsea %>% filter(contrast %in% c("CRA028515_Clino3D_RNA", "CRA028542_Clino3D_Ribo"))
  ),
  build_2way(
    "d", "Intact Bulk Clinostat vs. Protoplasted scRNA-seq (CRA032965)",
    "Intact Bulk Clinostat (CRA028515 + OSD-565)", "Protoplasted scRNA-seq (CRA032965)",
    unique(sig_fgsea$pathway[sig_fgsea$regime == "Ground_RPM_Bulk"]),
    unique(sig_fgsea$pathway[sig_fgsea$regime == "Ground_RPM_scRNA"]),
    sig_fgsea %>% filter(regime %in% c("Ground_RPM_Bulk", "Ground_RPM_scRNA"))
  )
)

write_tsv(venn2_tbl, file.path(out_dir, "venn_2way_montage_regions.tsv"))
message("\n=== 2-WAY MONTAGE REGIONS ===")
print(venn2_tbl %>% select(panel, n_onlyA, n_both, n_onlyB, jaccard))
message("[Pathway Venn] Complete -> ", out_dir)
