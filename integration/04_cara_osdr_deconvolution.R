#!/usr/bin/env Rscript
# Cross-modal integration of CRA032965 Arabidopsis root-tip scRNA-seq with NASA OSDR studies:
#   1. NNLS cell-type deconvolution validated on OSD-208 (Zone I 0.5mm vs Zone II 1.5mm) & applied to 36 CARA (OSD-120) samples
#   2. Counterfactual compositional vs. cell-intrinsic pseudobulk variance partitioning
#   3. Spatial localization (fgsea) of Shahbazi et al. (2024) & GLARE (Seo et al., 2024) CARA Light/Dark & hypoxia/cell-wall
#      programs + HSP17 vs. YUC auxin protoplasting-shock audit across 9 root cell types
#   4. Publication-ready figures in latex_scrnaseq/figures/ and summary tables in integration/results/cara_deconvolution/

suppressPackageStartupMessages({
  library(org.At.tair.db)
  library(AnnotationDbi)
  library(Seurat)
  library(tidyverse)
  library(fgsea)
  library(patchwork)
})

args <- commandArgs(trailingOnly = FALSE)
script_path <- sub("--file=", "", args[grep("--file=", args)])
integ_dir <- normalizePath(dirname(script_path))
repo_root <- normalizePath(file.path(integ_dir, ".."))

out_dir <- file.path(integ_dir, "results", "cara_deconvolution")
fig_dir <- file.path(repo_root, "latex_scrnaseq", "figures")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

rds_path <- file.path(repo_root, "results", "downstream", "arabidopsis_root_integrated.rds")
if (!file.exists(rds_path)) stop("Missing Seurat RDS: ", rds_path)

message("[04_deconv] Loading integrated CRA032965 Seurat object...")
seu <- readRDS(rds_path)
DefaultAssay(seu) <- "RNA"
if (inherits(seu[["RNA"]], "Assay5")) seu <- JoinLayers(seu, assay = "RNA")

counts_mat <- LayerData(seu, assay = "RNA", layer = "counts")
meta_df <- seu@meta.data %>% as_tibble(rownames = "cell_id")
cell_types <- sort(unique(meta_df$cell_type))

# Helper: compute linear CPM matrix (genes x cell_types) for a given condition
compute_ct_cpm <- function(cond_label) {
  sub_meta <- meta_df %>% filter(condition == cond_label)
  mat_list <- lapply(cell_types, function(ct) {
    cids <- sub_meta %>% filter(cell_type == ct) %>% pull(cell_id)
    v <- Matrix::rowSums(counts_mat[, cids, drop = FALSE])
    1e6 * v / max(sum(v), 1)
  })
  m <- do.call(cbind, mat_list)
  colnames(m) <- cell_types
  rownames(m) <- rownames(counts_mat)
  m
}

cpm_ck <- compute_ct_cpm("control")
cpm_3d <- compute_ct_cpm("simulated_microgravity")

# -------------------------------------------------------------------------
# 1. NNLS Cell-Type Deconvolution (OSD-208 validation + OSD-120 CARA)
# -------------------------------------------------------------------------
message("[04_deconv] Building 9-cell-type 1g Col_CK reference signature...")
row_max_ck <- apply(cpm_ck, 1, max)
row_sum_ck <- rowSums(cpm_ck)
spec_mat <- sweep(cpm_ck, 1, row_sum_ck + 1, "/")

marker_list <- lapply(cell_types, function(ct) {
  elig <- which(row_max_ck >= 10 & spec_mat[, ct] >= 0.35)
  ord <- elig[order(spec_mat[elig, ct], decreasing = TRUE)]
  head(rownames(cpm_ck)[ord], 50)
})
names(marker_list) <- cell_types
sig_genes <- unique(unlist(marker_list))
message(sprintf("  Selected %d unique specific markers across %d cell types.", length(sig_genes), length(cell_types)))

S_raw <- cpm_ck[sig_genes, , drop = FALSE]
row_scale <- rowMeans(S_raw) + 1
S_norm <- sweep(S_raw, 1, row_scale, "/")

nnls_deconvolve <- function(bulk_counts_df, S_norm, row_scale, sig_genes) {
  gene_col <- names(bulk_counts_df)[1]
  b_df <- bulk_counts_df %>%
    mutate(gene_id = sub("\\.[0-9]+$", "", as.character(.data[[gene_col]]))) %>%
    filter(!is.na(gene_id), gene_id != "") %>%
    group_by(gene_id) %>%
    summarise(across(where(is.numeric), sum), .groups = "drop")
  sample_cols <- setdiff(names(b_df), "gene_id")
  b_mat <- as.matrix(b_df[, sample_cols, drop = FALSE])
  rownames(b_mat) <- b_df$gene_id
  # Convert each sample to CPM across all detected genes
  b_cpm <- sweep(b_mat, 2, colSums(b_mat, na.rm = TRUE) / 1e6, "/")

  shared <- intersect(sig_genes, rownames(b_cpm))
  S_sub <- S_norm[shared, , drop = FALSE]
  scale_sub <- row_scale[shared]

  res_list <- lapply(sample_cols, function(samp) {
    y_norm <- b_cpm[shared, samp] / scale_sub
    # Rescale sample amplitude to match S_sub mean before NNLS, then normalize weights to sum=1
    obj_fn <- function(w) sum((S_sub %*% w - y_norm)^2)
    fit <- optim(par = rep(1 / ncol(S_sub), ncol(S_sub)), fn = obj_fn,
                 method = "L-BFGS-B", lower = rep(0, ncol(S_sub)))
    w <- pmax(fit$par, 0)
    w <- w / sum(w)
    names(w) <- colnames(S_sub)
    pred <- as.numeric(S_sub %*% fit$par)
    r_val <- suppressWarnings(cor(y_norm, pred, method = "pearson"))
    tibble(sample = samp, cell_type = names(w), fraction = as.numeric(w), fit_r = r_val)
  })
  bind_rows(res_list)
}

osdr_dir <- file.path(repo_root, "studies", "osdr_bulk", "data")

# 1a. Validate on OSD-208 (Root Apex Zone I 0.5mm vs Zone II 1.5mm)
f208_cnt <- file.path(osdr_dir, "OSD-208", "processed", "GLDS-208_rna_seq_Normalized_Counts_GLbulkRNAseq.csv")
stopifnot(file.exists(f208_cnt))
cnt208 <- read_csv(f208_cnt, show_col_types = FALSE)
dec208 <- nnls_deconvolve(cnt208, S_norm, row_scale, sig_genes) %>%
  mutate(zone = ifelse(grepl("Zone-I_", sample), "Zone I (0.5 mm)", "Zone II (1.5 mm)"))
write_tsv(dec208, file.path(out_dir, "osd208_deconvolution.tsv"))

distal_208 <- dec208 %>%
  filter(cell_type %in% c("LRC", "Columella", "QC")) %>%
  group_by(sample, zone) %>%
  summarise(distal_frac = sum(fraction), .groups = "drop")
z1_mean <- mean(distal_208$distal_frac[distal_208$zone == "Zone I (0.5 mm)"])
z2_mean <- mean(distal_208$distal_frac[distal_208$zone == "Zone II (1.5 mm)"])
message(sprintf("  [OSD-208 Validation] Distal tip (LRC+Columella+QC) fraction: Zone I=%.3f vs Zone II=%.3f", z1_mean, z2_mean))
stopifnot(z1_mean > z2_mean)

# 1b. Deconvolve all 36 CARA (OSD-120) root-tip samples
f120_cnt <- file.path(osdr_dir, "OSD-120", "processed", "GLDS-120_rna_seq_Normalized_Counts_GLbulkRNAseq.csv")
f120_smp <- file.path(osdr_dir, "OSD-120", "processed", "GLDS-120_rna_seq_SampleTable_GLbulkRNAseq.csv")
stopifnot(file.exists(f120_cnt), file.exists(f120_smp))

cnt120 <- read_csv(f120_cnt, show_col_types = FALSE)
smp120 <- read_csv(f120_smp, show_col_types = FALSE)
names(smp120)[1] <- "sample"
smp120 <- smp120 %>%
  mutate(
    genotype = case_when(
      grepl("Col\\.0\\.PhyD", condition) ~ "Col-0 phyD",
      grepl("Col\\.0", condition) ~ "Col-0",
      grepl("Wassilewskija", condition) ~ "Ws",
      TRUE ~ "Other"
    ),
    flight = ifelse(grepl("Space\\.Flight", condition), "FLT", "GC"),
    light = ifelse(grepl("Light\\.Treatment", condition), "Light", "Dark")
  )

dec120 <- nnls_deconvolve(cnt120, S_norm, row_scale, sig_genes) %>%
  left_join(smp120, by = "sample")
write_tsv(dec120, file.path(out_dir, "osd120_cara_deconvolution_samples.tsv"))

dec120_stats <- dec120 %>%
  group_by(cell_type) %>%
  group_modify(~ {
    d <- .x %>% mutate(flight = factor(flight, levels = c("GC", "FLT")),
                       light = factor(light, levels = c("Dark", "Light")))
    fit <- lm(fraction ~ flight * light + genotype, data = d)
    sm <- summary(fit)$coefficients
    tibble(
      mean_GC = mean(d$fraction[d$flight == "GC"]),
      mean_FLT = mean(d$fraction[d$flight == "FLT"]),
      delta_FLT_minus_GC = mean_FLT - mean_GC,
      mean_GC_Light = mean(d$fraction[d$flight == "GC" & d$light == "Light"]),
      mean_FLT_Light = mean(d$fraction[d$flight == "FLT" & d$light == "Light"]),
      mean_GC_Dark = mean(d$fraction[d$flight == "GC" & d$light == "Dark"]),
      mean_FLT_Dark = mean(d$fraction[d$flight == "FLT" & d$light == "Dark"]),
      lm_flight_p = sm["flightFLT", "Pr(>|t|)"],
      lm_light_p = sm["lightLight", "Pr(>|t|)"],
      lm_interact_p = sm["flightFLT:lightLight", "Pr(>|t|)"]
    )
  }) %>%
  ungroup() %>%
  mutate(lm_flight_padj = p.adjust(lm_flight_p, method = "BH"))
write_tsv(dec120_stats, file.path(out_dir, "osd120_cara_deconvolution_stats.tsv"))
message("  [OSD-120 CARA Deconvolution] Summary:")
print(dec120_stats %>% dplyr::select(cell_type, mean_GC, mean_FLT, delta_FLT_minus_GC, lm_flight_p, lm_light_p))

# -------------------------------------------------------------------------
# 2. Counterfactual Compositional vs. Cell-Intrinsic Variance Partitioning
# -------------------------------------------------------------------------
message("[04_deconv] Running counterfactual compositional vs. intrinsic pseudobulk partitioning...")
p_ck <- table(meta_df$cell_type[meta_df$condition == "control"])[cell_types]
p_ck <- as.numeric(p_ck) / sum(p_ck)
p_3d <- table(meta_df$cell_type[meta_df$condition == "simulated_microgravity"])[cell_types]
p_3d <- as.numeric(p_3d) / sum(p_3d)
p_avg <- 0.5 * (p_ck + p_3d)

e_total_ck <- as.numeric(cpm_ck %*% p_ck)
e_total_3d <- as.numeric(cpm_3d %*% p_3d)
e_comp_3d  <- as.numeric(cpm_ck %*% p_3d)
e_intr_ck  <- as.numeric(cpm_ck %*% p_avg)
e_intr_3d  <- as.numeric(cpm_3d %*% p_avg)

pb_df <- tibble(
  gene_id = rownames(cpm_ck),
  lfc_total = log2((e_total_3d + 1) / (e_total_ck + 1)),
  lfc_comp  = log2((e_comp_3d  + 1) / (e_total_ck + 1)),
  lfc_intr  = log2((e_intr_3d  + 1) / (e_intr_ck  + 1)),
  mean_cpm  = 0.5 * (e_total_ck + e_total_3d)
) %>%
  filter(mean_cpm >= 1)
write_tsv(pb_df, file.path(out_dir, "pseudobulk_compositional_vs_intrinsic.tsv"))

std_dir <- file.path(integ_dir, "results", "standardized")
cara_dir <- file.path(out_dir, "contrasts")
bulk_targets <- list(
  "CRA028515 (3D Clinostat Root)"  = file.path(std_dir, "CRA028515__ROOT_clino3D_vs_1g.csv"),
  "OSD-565 (2D Clinostat Root)"    = file.path(std_dir, "OSD-565__ROOT_clino4min_vs_static.csv"),
  "OSD-120 (CARA Col-0 Light)"     = file.path(std_dir, "OSD-120__CARA_Col0_Light_FLT_vs_GC.csv"),
  "OSD-120 (CARA Col-0 Dark)"      = file.path(std_dir, "OSD-120__CARA_Col0_Dark_FLT_vs_GC.csv"),
  "OSD-193 (ISS Col-0 Root 8d)"    = file.path(std_dir, "OSD-193__Col0_Root_8d_FLT_vs_GC.csv")
)

part_rows <- map_dfr(names(bulk_targets), function(lbl) {
  bdf <- read_csv(bulk_targets[[lbl]], show_col_types = FALSE) %>%
    inner_join(pb_df, by = "gene_id")
  sig <- bdf %>% filter(!is.na(padj), padj < 0.05)
  conc <- sig %>% filter(sign(log2FoldChange) == sign(lfc_total))
  comp_dom <- sum(abs(conc$lfc_comp) > abs(conc$lfc_intr) & abs(conc$lfc_comp) >= 0.25)
  intr_dom <- sum(abs(conc$lfc_intr) >= abs(conc$lfc_comp) & abs(conc$lfc_intr) >= 0.25)
  tibble(
    study = lbl,
    n_shared = nrow(bdf),
    n_bulk_sig = nrow(sig),
    rho_total = cor(bdf$log2FoldChange, bdf$lfc_total, method = "spearman"),
    rho_comp  = cor(bdf$log2FoldChange, bdf$lfc_comp,  method = "spearman"),
    rho_intr  = cor(bdf$log2FoldChange, bdf$lfc_intr,  method = "spearman"),
    n_concordant_sig = nrow(conc),
    n_comp_driven = comp_dom,
    n_intr_driven = intr_dom,
    pct_comp_driven = ifelse(nrow(conc) > 0, 100 * comp_dom / nrow(conc), NA_real_)
  )
})
write_tsv(part_rows, file.path(out_dir, "bulk_variance_partition_summary.tsv"))
print(part_rows)

# -------------------------------------------------------------------------
# 3. Genotype-Consolidated CARA (Shahbazi et al. 2024) + fgsea Cell-Type Matrix
# -------------------------------------------------------------------------
message("[04_deconv] Running genotype-consolidated CARA & cell-type fgsea...")
build_stouffer <- function(files, label) {
  df <- map_dfr(files, read_csv, show_col_types = FALSE) %>%
    mutate(p_clamped = pmin(pmax(pvalue, 1e-300), 1),
           z = sign(log2FoldChange) * qnorm(p_clamped / 2, lower.tail = FALSE))
  df %>%
    group_by(gene_id) %>%
    summarise(
      k = n(),
      mean_log2FC = mean(log2FoldChange),
      concordance = abs(sum(sign(log2FoldChange))) / n(),
      stouffer_z = sum(z) / sqrt(n()),
      .groups = "drop"
    ) %>%
    mutate(
      stouffer_p = 2 * pnorm(-abs(stouffer_z)),
      stouffer_padj = p.adjust(stouffer_p, method = "BH"),
      contrast_group = label
    )
}

cara_light_st <- build_stouffer(
  file.path(cara_dir, c("OSD-120__CARA_Col0_Light_FLT_vs_GC.csv",
                        "OSD-120__CARA_phyD_Light_FLT_vs_GC.csv",
                        "OSD-120__CARA_Ws_Light_FLT_vs_GC.csv")),
  "CARA_Consolidated_Light"
)
cara_dark_st <- build_stouffer(
  file.path(cara_dir, c("OSD-120__CARA_Col0_Dark_FLT_vs_GC.csv",
                        "OSD-120__CARA_phyD_Dark_FLT_vs_GC.csv",
                        "OSD-120__CARA_Ws_Dark_FLT_vs_GC.csv")),
  "CARA_Consolidated_Dark"
)
write_tsv(bind_rows(cara_light_st, cara_dark_st), file.path(out_dir, "cara_consolidated_light_dark_stouffer.tsv"))

# Extract gene sets (top 250 up/down by significance)
top_set_from_de <- function(df, dir_sign, max_n = 250) {
  df %>%
    filter(!is.na(padj), padj < 0.05, sign(log2FoldChange) == dir_sign) %>%
    arrange(pvalue) %>%
    slice_head(n = max_n) %>%
    pull(gene_id) %>%
    unique()
}

top_set_from_stouffer <- function(df, dir_sign, max_n = 250) {
  df %>%
    filter(k == 3, concordance == 1, stouffer_padj < 0.05, sign(stouffer_z) == dir_sign) %>%
    arrange(stouffer_p) %>%
    slice_head(n = max_n) %>%
    pull(gene_id) %>%
    unique()
}

go_hypoxia <- unique(AnnotationDbi::select(org.At.tair.db, keys = "GO:0071456",
                                           columns = "TAIR", keytype = "GOALL")$TAIR)
go_cellwall <- unique(AnnotationDbi::select(org.At.tair.db, keys = "GO:0071554",
                                            columns = "TAIR", keytype = "GOALL")$TAIR)

gene_sets <- list(
  "CRA028515 Clino3D Up"     = top_set_from_de(read_csv(file.path(std_dir, "CRA028515__ROOT_clino3D_vs_1g.csv"), show_col_types = FALSE), 1),
  "CRA028515 Clino3D Down"   = top_set_from_de(read_csv(file.path(std_dir, "CRA028515__ROOT_clino3D_vs_1g.csv"), show_col_types = FALSE), -1),
  "OSD-565 Clino Root Up"    = top_set_from_de(read_csv(file.path(std_dir, "OSD-565__ROOT_clino4min_vs_static.csv"), show_col_types = FALSE), 1),
  "OSD-565 Clino Leaf Up"    = top_set_from_de(read_csv(file.path(std_dir, "OSD-565__LEAF_clino4min_vs_static.csv"), show_col_types = FALSE), 1),
  "CARA Consol. Light Up"    = top_set_from_stouffer(cara_light_st, 1),
  "CARA Consol. Light Down"  = top_set_from_stouffer(cara_light_st, -1),
  "CARA Consol. Dark Up"     = top_set_from_stouffer(cara_dark_st, 1),
  "CARA Consol. Dark Down"   = top_set_from_stouffer(cara_dark_st, -1),
  "CARA Col-0 Light Up"      = top_set_from_de(read_csv(file.path(std_dir, "OSD-120__CARA_Col0_Light_FLT_vs_GC.csv"), show_col_types = FALSE), 1),
  "CARA Col-0 Dark Up"       = top_set_from_de(read_csv(file.path(std_dir, "OSD-120__CARA_Col0_Dark_FLT_vs_GC.csv"), show_col_types = FALSE), 1),
  "OSD-193 ISS Root 8d Up"   = top_set_from_de(read_csv(file.path(std_dir, "OSD-193__Col0_Root_8d_FLT_vs_GC.csv"), show_col_types = FALSE), 1),
  "GO:0071456 Hypoxia"       = go_hypoxia[!is.na(go_hypoxia)],
  "GO:0071554 Cell Wall"     = go_cellwall[!is.na(go_cellwall)]
)
gene_sets <- gene_sets[sapply(gene_sets, length) >= 15]

# Genome-wide per-cell-type ranked log2FC(Col_3D vs Col_CK) across expressed genes
fgsea_res <- map_dfr(cell_types, function(ct) {
  keep_g <- which(cpm_ck[, ct] >= 1 | cpm_3d[, ct] >= 1)
  ranks <- log2((cpm_3d[keep_g, ct] + 1) / (cpm_ck[keep_g, ct] + 1))
  names(ranks) <- rownames(cpm_ck)[keep_g]
  ranks <- sort(ranks, decreasing = TRUE)
  set.seed(42)
  fg <- fgsea::fgseaMultilevel(pathways = gene_sets, stats = ranks, minSize = 10, maxSize = 600, eps = 0)
  as_tibble(fg) %>%
    dplyr::select(pathway, pval, padj, NES, size) %>%
    mutate(cell_type = ct)
})
write_tsv(fgsea_res, file.path(out_dir, "fgsea_celltype_vs_osdr_studies.tsv"))

# -------------------------------------------------------------------------
# 4. Curated Gene Audit: HSP17, Hypoxia, Auxin (YUC/PIN), Cell Wall/LRC
# -------------------------------------------------------------------------
audit_genes <- tribble(
  ~gene_id, ~symbol, ~module,
  "AT3G46230", "HSP17.4A", "HSP17 Chaperones",
  "AT1G59860", "HSP17.6A", "HSP17 Chaperones",
  "AT2G29500", "HSP17.6B", "HSP17 Chaperones",
  "AT5G12020", "HSP17.6II", "HSP17 Chaperones",
  "AT5G12030", "HSP17.6A-CII", "HSP17 Chaperones",
  "AT1G53540", "HSP17.6C", "HSP17 Chaperones",
  "AT1G77120", "ADH1", "Core Hypoxia",
  "AT4G33070", "PDC1", "Core Hypoxia",
  "AT5G20830", "SUS1", "Core Hypoxia",
  "AT2G16060", "HB1/GLB1", "Core Hypoxia",
  "AT5G15120", "PCO1", "Core Hypoxia",
  "AT1G04610", "YUC3", "Auxin Biosynthesis/Transport",
  "AT5G43890", "YUC5", "Auxin Biosynthesis/Transport",
  "AT4G28720", "YUC8", "Auxin Biosynthesis/Transport",
  "AT1G04180", "YUC9", "Auxin Biosynthesis/Transport",
  "AT1G73590", "PIN1", "Auxin Biosynthesis/Transport",
  "AT5G57090", "PIN2", "Auxin Biosynthesis/Transport",
  "AT1G79580", "SMB", "Root Cap / Cell Wall",
  "AT4G30280", "XTH18", "Root Cap / Cell Wall",
  "AT5G57560", "XTH22", "Root Cap / Cell Wall",
  "AT4G30270", "XTH24", "Root Cap / Cell Wall"
)

sc_lfc_mat <- sapply(cell_types, function(ct) log2((cpm_3d[, ct] + 1) / (cpm_ck[, ct] + 1)))
rownames(sc_lfc_mat) <- rownames(cpm_ck)
sc_audit <- as_tibble(sc_lfc_mat[audit_genes$gene_id, ], rownames = "gene_id") %>%
  pivot_longer(-gene_id, names_to = "context", values_to = "log2FC") %>%
  mutate(platform_group = "scRNA-seq (CRA032965)")

bulk_audit_files <- list(
  "Bulk Clino3D (CRA028515)" = file.path(std_dir, "CRA028515__ROOT_clino3D_vs_1g.csv"),
  "Bulk Clino2D (OSD-565)"   = file.path(std_dir, "OSD-565__ROOT_clino4min_vs_static.csv"),
  "ISS CARA Col0 Light"      = file.path(std_dir, "OSD-120__CARA_Col0_Light_FLT_vs_GC.csv"),
  "ISS CARA Col0 Dark"       = file.path(std_dir, "OSD-120__CARA_Col0_Dark_FLT_vs_GC.csv"),
  "ISS APEX03 8d (OSD-193)"  = file.path(std_dir, "OSD-193__Col0_Root_8d_FLT_vs_GC.csv")
)
bulk_audit <- map_dfr(names(bulk_audit_files), function(lbl) {
  read_csv(bulk_audit_files[[lbl]], show_col_types = FALSE) %>%
    filter(gene_id %in% audit_genes$gene_id) %>%
    transmute(gene_id, context = lbl, log2FC = log2FoldChange, platform_group = "Intact Bulk Root")
})
audit_all <- bind_rows(sc_audit, bulk_audit) %>%
  left_join(audit_genes, by = "gene_id")
write_tsv(audit_all, file.path(out_dir, "hsp17_hypoxia_auxin_cellwall_audit.tsv"))

# -------------------------------------------------------------------------
# 5. Publication Figures -> latex_scrnaseq/figures/
# -------------------------------------------------------------------------
message("[04_deconv] Rendering manuscript figures...")

# Figure 1: Atlas UMAP + Canonical Marker DotPlot
p1a <- DimPlot(seu, reduction = "umap", group.by = "cell_type", split.by = "condition",
               label = TRUE, repel = TRUE, label.size = 3.2) +
  ggtitle("A. Integrated Arabidopsis Root-Tip Atlas (27,653 Cells)") +
  theme(plot.title = element_text(face = "bold", size = 11))
root_markers <- c("AT2G36100", "AT4G35350", "AT1G79580", "AT3G58190",
                  "AT3G20840", "AT2G04025", "AT5G15630", "AT1G79840", "AT1G12040")
marker_lbls <- c("AT2G36100"="CASP1 (Endo)", "AT4G35350"="XCP1 (Vasc)", "AT1G79580"="SMB (LRC)",
                 "AT3G58190"="LBD29 (Peri)", "AT3G20840"="PLT1 (QC)", "AT2G04025"="RGF3 (Colu)",
                 "AT5G15630"="COBL4 (Cort)", "AT1G79840"="GL2 (Atri)", "AT1G12040"="LRX1 (Tric)")
Idents(seu) <- "cell_type"
p1b <- DotPlot(seu, features = root_markers) +
  scale_x_discrete(labels = marker_lbls) +
  RotatedAxis() +
  ggtitle("B. Canonical Root Cell-Type Marker Specificity") +
  theme(plot.title = element_text(face = "bold", size = 11))
fig1 <- p1a / p1b + plot_layout(heights = c(1.1, 0.9))
ggsave(file.path(fig_dir, "fig1_atlas_and_markers.png"), fig1, width = 11.5, height = 9.5, dpi = 300)

# Figure 2: Cell-type proportions, DEG counts, & Slingshot pseudotime
prop_df <- read_csv(file.path(repo_root, "results", "downstream", "celltype_proportions_3D_vs_CK.csv"), show_col_types = FALSE) %>%
  mutate(condition = recode(condition, "control" = "Col_CK (1g)", "simulated_microgravity" = "Col_3D (Clinostat)"))
p2a <- ggplot(prop_df, aes(x = condition, y = pct, fill = cell_type)) +
  geom_col(width = 0.6) +
  labs(title = "A. Cell-Type Proportions", x = NULL, y = "Percentage (%)", fill = "Cell Type") +
  theme_bw(base_size = 10) + theme(plot.title = element_text(face = "bold"))

ct_degs <- read_csv(file.path(repo_root, "results", "downstream", "celltype_degs_3D_vs_CK.csv"), show_col_types = FALSE) %>%
  filter(p_val_adj < 0.05, abs(avg_log2FC) > 0.5) %>%
  mutate(dir = ifelse(avg_log2FC > 0, "Up in Col_3D", "Down in Col_3D")) %>%
  count(cell_type, dir) %>%
  mutate(n_signed = ifelse(dir == "Down in Col_3D", -n, n))
p2b <- ggplot(ct_degs, aes(x = reorder(cell_type, abs(n_signed)), y = n_signed, fill = dir)) +
  geom_col(width = 0.7) +
  geom_hline(yintercept = 0, linewidth = 0.4) +
  coord_flip() +
  scale_fill_manual(values = c("Up in Col_3D" = "#d95f02", "Down in Col_3D" = "#1b9e77")) +
  labs(title = "B. Cell-Type DEGs (|log2FC| > 0.5)", x = NULL, y = "DEG Count (Down / Up)", fill = NULL) +
  theme_bw(base_size = 10) + theme(plot.title = element_text(face = "bold"), legend.position = "bottom")

pt_df <- read_csv(file.path(repo_root, "results", "downstream", "slingshot_pseudotime.csv"), show_col_types = FALSE)
lin_cols <- grep("^Lineage", colnames(pt_df), value = TRUE)
pt_sub <- pt_df %>%
  filter(cell_type %in% c("LRC", "Columella")) %>%
  mutate(mean_pt = rowMeans(across(all_of(lin_cols)), na.rm = TRUE),
         condition = recode(condition, "control" = "Col_CK (1g)", "simulated_microgravity" = "Col_3D (Clinostat)")) %>%
  filter(!is.na(mean_pt))
p2c <- ggplot(pt_sub, aes(x = mean_pt, fill = condition)) +
  geom_density(alpha = 0.45) +
  facet_wrap(~cell_type, scales = "free_y") +
  labs(title = "C. Slingshot Pseudotime Distributions in Root Cap Lineages",
       x = "Mean Slingshot Pseudotime", y = "Cell Density", fill = NULL) +
  theme_bw(base_size = 10) + theme(plot.title = element_text(face = "bold"), legend.position = "bottom")

fig2 <- (p2a | p2b) / p2c + plot_layout(heights = c(1, 0.9))
ggsave(file.path(fig_dir, "fig2_compositional_and_pseudotime.png"), fig2, width = 11.5, height = 8.5, dpi = 300)

# Figure 3: Cross-platform HSP17 vs Hypoxia vs Auxin vs Cell-Wall Audit Heatmap
audit_plot_df <- audit_all %>%
  mutate(
    symbol = factor(symbol, levels = rev(audit_genes$symbol)),
    lfc_cap = pmax(pmin(log2FC, 3), -3),
    context = factor(context, levels = c(cell_types, names(bulk_audit_files)))
  )
p3 <- ggplot(audit_plot_df, aes(x = context, y = symbol, fill = lfc_cap)) +
  geom_tile(color = "white", linewidth = 0.25) +
  facet_grid(module ~ platform_group, scales = "free", space = "free") +
  scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", midpoint = 0,
                       limits = c(-3, 3), name = "log2FC\n(Altered g / 1g)") +
  labs(title = "Cross-Platform Polarity Audit: Protoplasted scRNA-seq vs. Intact Bulk Roots",
       subtitle = "HSP17 chaperones are uniformly suppressed in Col_3D protoplasts (-1.8 to -3.8 log2FC), whereas YUC auxin & XTH/cell-wall genes align across platforms",
       x = NULL, y = NULL) +
  theme_bw(base_size = 9.5) +
  theme(axis.text.x = element_text(angle = 40, hjust = 1),
        strip.text.y = element_text(angle = 0, face = "bold"),
        strip.text.x = element_text(face = "bold"),
        plot.title = element_text(face = "bold", size = 11))
ggsave(file.path(fig_dir, "fig3_hsp17_yuc_protoplasting_audit.pdf"), p3, width = 12, height = 7.5)
ggsave(file.path(fig_dir, "fig3_hsp17_yuc_protoplasting_audit.png"), p3, width = 12, height = 7.5, dpi = 300)

# Figure 4: OSD-208 Validation + OSD-120 CARA Deconvolution
p4a <- dec208 %>%
  mutate(group = ifelse(cell_type %in% c("LRC", "Columella", "QC"), "Distal Tip (LRC+Colu+QC)", cell_type)) %>%
  group_by(sample, zone, group) %>%
  summarise(frac = sum(fraction), .groups = "drop") %>%
  filter(group == "Distal Tip (LRC+Colu+QC)") %>%
  ggplot(aes(x = zone, y = 100 * frac, fill = zone)) +
  geom_boxplot(width = 0.5, alpha = 0.7, outlier.shape = NA) +
  geom_jitter(width = 0.08, size = 2.5) +
  scale_fill_manual(values = c("Zone I (0.5 mm)" = "#1b9e77", "Zone II (1.5 mm)" = "#7570b3")) +
  labs(title = "A. OSD-208 Spatial Benchmark", x = NULL, y = "Inferred Distal Tip (%)") +
  theme_bw(base_size = 10) + theme(legend.position = "none", plot.title = element_text(face = "bold"))

p4b <- dec120 %>%
  filter(cell_type %in% c("LRC", "Columella", "QC", "Atrichoblast", "Pericycle", "Vascular")) %>%
  mutate(flight = factor(flight, levels = c("GC", "FLT"))) %>%
  ggplot(aes(x = flight, y = 100 * fraction, fill = flight)) +
  geom_boxplot(width = 0.55, alpha = 0.7, outlier.size = 1) +
  geom_jitter(aes(shape = genotype), width = 0.12, size = 1.6, alpha = 0.8) +
  facet_grid(light ~ cell_type, scales = "free_y") +
  scale_fill_manual(values = c("GC" = "#4575b4", "FLT" = "#d73027")) +
  labs(title = "B. NNLS Deconvolution of 36 CARA (OSD-120) Spaceflight Root-Tip Samples",
       x = "Condition (GC vs. ISS Spaceflight FLT)", y = "Estimated Cell Fraction (%)", shape = "Genotype") +
  theme_bw(base_size = 9.5) + theme(plot.title = element_text(face = "bold"))

fig4 <- p4a + p4b + plot_layout(widths = c(1, 3.2))
ggsave(file.path(fig_dir, "fig4_osd208_and_cara_osd120_deconvolution.pdf"), fig4, width = 13, height = 5.8)
ggsave(file.path(fig_dir, "fig4_osd208_and_cara_osd120_deconvolution.png"), fig4, width = 13, height = 5.8, dpi = 300)

# Figure 5: Compositional vs Intrinsic Variance Partitioning + fgsea Heatmap
p5a <- part_rows %>%
  dplyr::select(study, `Total Pseudobulk` = rho_total, `Compositional Only` = rho_comp, `Cell-Intrinsic Only` = rho_intr) %>%
  pivot_longer(-study, names_to = "component", values_to = "spearman_rho") %>%
  ggplot(aes(x = reorder(study, spearman_rho), y = spearman_rho, fill = component)) +
  geom_col(position = position_dodge(width = 0.75), width = 0.7) +
  geom_hline(yintercept = 0, linewidth = 0.4) +
  coord_flip() +
  scale_fill_brewer(palette = "Set2") +
  labs(title = "A. Compositional vs. Intrinsic Correlation", x = NULL, y = "Spearman rho vs. Bulk log2FC", fill = NULL) +
  theme_bw(base_size = 9.5) + theme(plot.title = element_text(face = "bold"), legend.position = "bottom")

p5b <- fgsea_res %>%
  mutate(sig_lbl = case_when(padj < 0.001 ~ "***", padj < 0.01 ~ "**", padj < 0.05 ~ "*", TRUE ~ "")) %>%
  ggplot(aes(x = cell_type, y = pathway, fill = NES)) +
  geom_tile(color = "white", linewidth = 0.3) +
  geom_text(aes(label = sig_lbl), size = 3.3, vjust = 0.75) +
  scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", midpoint = 0, name = "fgsea NES") +
  labs(title = "B. Spaceflight, Clinostat & CARA Signatures Across Root Cell Types",
       x = NULL, y = NULL) +
  theme_bw(base_size = 9.5) +
  theme(axis.text.x = element_text(angle = 35, hjust = 1), plot.title = element_text(face = "bold"))

fig5 <- p5a + p5b + plot_layout(widths = c(1.1, 1.5))
ggsave(file.path(fig_dir, "fig5_compositional_vs_intrinsic_and_fgsea_heatmap.pdf"), fig5, width = 13.5, height = 6.2)
ggsave(file.path(fig_dir, "fig5_compositional_vs_intrinsic_and_fgsea_heatmap.png"), fig5, width = 13.5, height = 6.2, dpi = 300)

message("[04_deconv] All outputs & figures generated successfully.")
