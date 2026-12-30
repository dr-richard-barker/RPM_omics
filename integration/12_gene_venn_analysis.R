#!/usr/bin/env Rscript
# Cross-species gene-level Venn overlaps & fully annotated ortholog-linked gene lists
# connecting Oryza sativa (DRA013338) and Arabidopsis thaliana (CRA028515, CRA028542,
# CRA032965, OSD-193, OSD-120, OSD-565) via Ensembl Plants release-59 Compara 112 orthologs.

suppressPackageStartupMessages({
  library(AnnotationDbi)
  library(org.At.tair.db)
  library(tidyverse)
})
select <- dplyr::select

args <- commandArgs(trailingOnly = FALSE)
script_path <- sub("--file=", "", args[grep("--file=", args)])
integ_dir <- normalizePath(dirname(script_path))
repo_root <- normalizePath(file.path(integ_dir, ".."))

out_dir <- file.path(integ_dir, "results", "gene_venn")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

std_dir <- file.path(integ_dir, "results", "standardized")
cara_dir <- file.path(integ_dir, "results", "cara_deconvolution", "contrasts")
harm_dir <- file.path(integ_dir, "results", "harmonized")
sc_path <- file.path(repo_root, "results", "downstream", "global_degs_3D_vs_CK.csv")

# 1. Load Arabidopsis gene symbols & descriptions from org.At.tair.db
message("[Gene Venn] Loading TAIR10 annotations from org.At.tair.db...")
tair_keys <- keys(org.At.tair.db, keytype = "TAIR")
ath_annot <- AnnotationDbi::select(
  org.At.tair.db,
  keys = tair_keys,
  columns = c("SYMBOL", "GENENAME"),
  keytype = "TAIR"
) %>%
  as_tibble() %>%
  group_by(TAIR) %>%
  summarise(
    ath_symbol = first(na.omit(SYMBOL)),
    ath_genename = first(na.omit(GENENAME)),
    .groups = "drop"
  ) %>%
  rename(ath_gene_id = TAIR)

# 2. Load frozen rice-Arabidopsis ortholog lookup (Ensembl Compara 112)
ortho_all <- read_tsv(file.path(integ_dir, "resources", "osa_ath_orthologs.tsv"), show_col_types = FALSE) %>%
  group_by(ath_gene_id) %>%
  arrange(desc(orthology_type == "ortholog_one2one"), desc(is_high_confidence), desc(osa_identity)) %>%
  slice(1) %>%
  ungroup() %>%
  select(ath_gene_id, osa_gene_id, orthology_type, osa_identity)

# 3. Helper to read DE CSV/TSV into standardized gene table
read_de <- function(path, id_col = "gene_id", fc_col = "log2FoldChange", p_col = "padj", fc_thr = 0.0) {
  df <- if (str_ends(path, "\\.tsv")) read_tsv(path, show_col_types = FALSE) else read_csv(path, show_col_types = FALSE)
  df %>%
    transmute(
      ath_gene_id = as.character(.data[[id_col]]),
      lfc = as.numeric(.data[[fc_col]]),
      padj = as.numeric(.data[[p_col]])
    ) %>%
    filter(!is.na(ath_gene_id), !is.na(lfc), !is.na(padj)) %>%
    group_by(ath_gene_id) %>%
    slice_min(padj, n = 1, with_ties = FALSE) %>%
    ungroup() %>%
    mutate(sig = padj < 0.05 & abs(lfc) >= fc_thr)
}

# Load per-study DE tables
osd193_8d <- read_de(file.path(std_dir, "OSD-193__Col0_Root_8d_FLT_vs_GC.csv"))
osd193_4d <- read_de(file.path(cara_dir, "OSD-193__Col0_Root_4d_FLT_vs_GC.csv"))
osd120_lt <- read_de(file.path(std_dir, "OSD-120__CARA_Col0_Light_FLT_vs_GC.csv"))
osd120_dk <- read_de(file.path(std_dir, "OSD-120__CARA_Col0_Dark_FLT_vs_GC.csv"))

cra_rna  <- read_de(file.path(std_dir, "CRA028515__ROOT_clino3D_vs_1g.csv"))
osd565_r <- read_de(file.path(std_dir, "OSD-565__ROOT_clino4min_vs_static.csv"))
cra_sc   <- read_de(sc_path, id_col = "gene", fc_col = "avg_log2FC", p_col = "p_val_adj", fc_thr = 0.25)
cra_ribo <- read_de(file.path(std_dir, "CRA028542__ROOT_clino3D_vs_1g.csv"))

rice_1to1_0h <- read_de(file.path(harm_dir, "DRA013338_deseq2_pooled_SMG0h_vs_1g_ath_1to1.tsv"), id_col = "ath_gene_id")
rice_1to1_3h <- read_de(file.path(harm_dir, "DRA013338_deseq2_pooled_SMG3h_vs_1g_ath_1to1.tsv"), id_col = "ath_gene_id")
rice_coll_0h <- read_de(file.path(harm_dir, "DRA013338_deseq2_pooled_SMG0h_vs_1g_ath_collapsed.tsv"), id_col = "ath_gene_id")
rice_coll_3h <- read_de(file.path(harm_dir, "DRA013338_deseq2_pooled_SMG3h_vs_1g_ath_collapsed.tsv"), id_col = "ath_gene_id")

# Build regime-level summary stats per gene (for rich gene-list annotations)
collapse_regime <- function(tbl_list, prefix) {
  bind_rows(tbl_list) %>%
    group_by(ath_gene_id) %>%
    summarise(
      !!paste0(prefix, "_min_padj") := min(padj, na.rm = TRUE),
      !!paste0(prefix, "_max_up_lfc") := ifelse(any(sig & lfc > 0), max(lfc[sig & lfc > 0]), NA_real_),
      !!paste0(prefix, "_min_dn_lfc") := ifelse(any(sig & lfc < 0), min(lfc[sig & lfc < 0]), NA_real_),
      !!paste0(prefix, "_up") := any(sig & lfc > 0),
      !!paste0(prefix, "_dn") := any(sig & lfc < 0),
      .groups = "drop"
    )
}

reg_iss  <- collapse_regime(list(osd193_8d, osd193_4d, osd120_lt, osd120_dk), "iss")
reg_rpm  <- collapse_regime(list(cra_rna, osd565_r, cra_sc), "rpm")
reg_bulk <- collapse_regime(list(cra_rna, osd565_r), "bulk_clino")
reg_sc   <- collapse_regime(list(cra_sc), "scrna")
reg_rna  <- collapse_regime(list(cra_rna), "clino_rna")
reg_ribo <- collapse_regime(list(cra_ribo), "clino_ribo")
reg_r1   <- collapse_regime(list(rice_1to1_0h, rice_1to1_3h), "rice_1to1")
reg_rc   <- collapse_regime(list(rice_coll_0h, rice_coll_3h), "rice_coll")

# Helper to pick top named gene symbols per region
top_symbols <- function(df, score_col, n_top = 6) {
  if (nrow(df) == 0) return("")
  df %>%
    arrange(is.na(ath_symbol), .data[[score_col]]) %>%
    mutate(lbl = if_else(!is.na(ath_symbol) & ath_symbol != "", ath_symbol, ath_gene_id)) %>%
    distinct(lbl) %>%
    head(n_top) %>%
    pull(lbl) %>%
    paste(collapse = ", ")
}

# 4. Build 3-way cross-species gene Venns (both collapsed many:1 AND strict 1:1, restricted to shared ortholog universe)
build_3way_gene <- function(rice_reg, rice_prefix, universe_ids, tag) {
  base_tbl <- tibble(ath_gene_id = unique(universe_ids)) %>%
    left_join(ath_annot, by = "ath_gene_id") %>%
    left_join(ortho_all, by = "ath_gene_id") %>%
    left_join(reg_iss, by = "ath_gene_id") %>%
    left_join(reg_rpm, by = "ath_gene_id") %>%
    left_join(rice_reg, by = "ath_gene_id") %>%
    left_join(reg_ribo %>% select(ath_gene_id, clino_ribo_min_padj, clino_ribo_max_up_lfc, clino_ribo_min_dn_lfc), by = "ath_gene_id")

  all_regions <- list()
  all_genes <- list()

  for (dir_lbl in c("Induced", "Repressed")) {
    suf <- if (dir_lbl == "Induced") "_up" else "_dn"
    df_dir <- base_tbl %>%
      mutate(
        inA = replace_na(.data[[paste0("iss", suf)]], FALSE),
        inB = replace_na(.data[[paste0("rpm", suf)]], FALSE),
        inC = replace_na(.data[[paste0(rice_prefix, suf)]], FALSE),
        region_code = paste0(as.integer(inA), as.integer(inB), as.integer(inC)),
        direction = dir_lbl,
        best_padj = pmin(
          replace_na(iss_min_padj, 1),
          replace_na(rpm_min_padj, 1),
          replace_na(.data[[paste0(rice_prefix, "_min_padj")]], 1)
        )
      ) %>%
      filter(region_code != "000")

    all_genes[[dir_lbl]] <- df_dir %>%
      select(
        direction, region_code, ath_gene_id, ath_symbol, osa_gene_id, orthology_type, osa_identity,
        iss_min_padj, iss_max_up_lfc, iss_min_dn_lfc,
        rpm_min_padj, rpm_max_up_lfc, rpm_min_dn_lfc,
        starts_with(rice_prefix),
        clino_ribo_min_padj, ath_genename
      ) %>%
      arrange(region_code != "111", desc(inA <- str_sub(region_code, 1, 1)), best_padj <- pmin(replace_na(iss_min_padj, 1), replace_na(rpm_min_padj, 1)))

    codes <- c("100", "010", "001", "110", "101", "011", "111")
    all_regions[[dir_lbl]] <- map_dfr(codes, function(cd) {
      sub <- df_dir %>% filter(region_code == cd)
      tibble(
        universe = tag,
        universe_size = length(unique(universe_ids)),
        direction = dir_lbl,
        region_code = cd,
        n_genes = nrow(sub),
        top_symbols = top_symbols(sub, "best_padj", 8)
      )
    })
  }

  reg_out <- bind_rows(all_regions)
  gene_out <- bind_rows(all_genes)
  write_tsv(reg_out, file.path(out_dir, paste0("gene_venn_3way_regions_", tag, ".tsv")))
  write_tsv(gene_out, file.path(out_dir, paste0("gene_venn_3way_genelist_", tag, ".tsv")))
  message(sprintf("\n=== 3-WAY GENE VENN (%s; universe = %d orthologs) ===", tag, length(unique(universe_ids))))
  print(reg_out %>% select(direction, region_code, n_genes, top_symbols), n = 16)
}

build_3way_gene(reg_rc, "rice_coll", union(rice_coll_0h$ath_gene_id, rice_coll_3h$ath_gene_id), "collapsed")
build_3way_gene(reg_r1, "rice_1to1", union(rice_1to1_0h$ath_gene_id, rice_1to1_3h$ath_gene_id), "1to1")

# 5. Build 2-way Arabidopsis gene-level montage (full Arabidopsis universe)
build_2way_gene <- function(pid, title, lblA, lblB, setA, setB, score_tbl) {
  onlyA <- setdiff(setA, setB)
  onlyB <- setdiff(setB, setA)
  both  <- intersect(setA, setB)
  jacc  <- if (length(union(setA, setB)) > 0) length(both) / length(union(setA, setB)) else 0

  annot_sub <- function(ids, reg_name) {
    tibble(ath_gene_id = ids) %>%
      left_join(ath_annot, by = "ath_gene_id") %>%
      left_join(ortho_all, by = "ath_gene_id") %>%
      left_join(score_tbl, by = "ath_gene_id") %>%
      mutate(panel = pid, region = reg_name)
  }
  gl <- bind_rows(annot_sub(both, "Shared"), annot_sub(onlyA, "Only_A"), annot_sub(onlyB, "Only_B"))

  list(
    summary = tibble(
      panel = pid, title = title, setA_label = lblA, setB_label = lblB,
      n_onlyA = length(onlyA), n_onlyB = length(onlyB), n_both = length(both),
      jaccard = round(jacc, 3),
      top_onlyA = top_symbols(filter(gl, region == "Only_A"), "score_p", 6),
      top_both  = top_symbols(filter(gl, region == "Shared"), "score_p", 6),
      top_onlyB = top_symbols(filter(gl, region == "Only_B"), "score_p", 6)
    ),
    genelist = gl %>% select(panel, region, ath_gene_id, ath_symbol, osa_gene_id, orthology_type, score_p, ath_genename)
  )
}

mk_score <- function(t1, t2, c1, c2) {
  full_join(t1 %>% select(ath_gene_id, p1 = all_of(c1)), t2 %>% select(ath_gene_id, p2 = all_of(c2)), by = "ath_gene_id") %>%
    mutate(score_p = pmin(replace_na(p1, 1), replace_na(p2, 1))) %>%
    select(ath_gene_id, score_p)
}

p2a <- build_2way_gene(
  "a", "Ground RPM/Clinostat vs. Orbital Flight (Induced DEGs)",
  "Ground RPM/Clinostat (Arabidopsis)", "Orbital Spaceflight (ISS)",
  reg_rpm$ath_gene_id[reg_rpm$rpm_up], reg_iss$ath_gene_id[reg_iss$iss_up],
  mk_score(reg_rpm, reg_iss, "rpm_min_padj", "iss_min_padj")
)
p2b <- build_2way_gene(
  "b", "Ground RPM/Clinostat vs. Orbital Flight (Repressed DEGs)",
  "Ground RPM/Clinostat (Arabidopsis)", "Orbital Spaceflight (ISS)",
  reg_rpm$ath_gene_id[reg_rpm$rpm_dn], reg_iss$ath_gene_id[reg_iss$iss_dn],
  mk_score(reg_rpm, reg_iss, "rpm_min_padj", "iss_min_padj")
)
p2c <- build_2way_gene(
  "c", "3D Clinostat Bulk RNA-seq vs. Ribo-seq (Translational Buffering)",
  "CRA028515 RNA-seq", "CRA028542 Ribo-seq",
  reg_rna$ath_gene_id[reg_rna$clino_rna_up | reg_rna$clino_rna_dn],
  reg_ribo$ath_gene_id[reg_ribo$clino_ribo_up | reg_ribo$clino_ribo_dn],
  mk_score(reg_rna, reg_ribo, "clino_rna_min_padj", "clino_ribo_min_padj")
)
p2d <- build_2way_gene(
  "d", "Intact Bulk Clinostat vs. Protoplasted scRNA-seq (CRA032965)",
  "Intact Bulk Clinostat (CRA028515 + OSD-565)", "Protoplasted scRNA-seq (CRA032965)",
  reg_bulk$ath_gene_id[reg_bulk$bulk_clino_up | reg_bulk$bulk_clino_dn],
  reg_sc$ath_gene_id[reg_sc$scrna_up | reg_sc$scrna_dn],
  mk_score(reg_bulk, reg_sc, "bulk_clino_min_padj", "scrna_min_padj")
)

v2_sum <- bind_rows(p2a$summary, p2b$summary, p2c$summary, p2d$summary)
v2_gl  <- bind_rows(p2a$genelist, p2b$genelist, p2c$genelist, p2d$genelist)
write_tsv(v2_sum, file.path(out_dir, "gene_venn_2way_montage_regions.tsv"))
write_tsv(v2_gl, file.path(out_dir, "gene_venn_2way_montage_genelists.tsv"))

message("\n=== 2-WAY GENE MONTAGE ===")
print(v2_sum %>% select(panel, n_onlyA, n_both, n_onlyB, jaccard, top_both))
message("[Gene Venn] Complete -> ", out_dir)
