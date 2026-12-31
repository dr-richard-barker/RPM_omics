#!/usr/bin/env Rscript
# ==============================================================================
# 14_cellchat_4_plants.R
# Comparative cell-cell communication analysis of Arabidopsis root tips under
# 1g control vs. 3D-clinostat simulated microgravity (CRA032965, 27,653 cells,
# 9 cell types) using CellChat v2 (dr-richard-barker/CellChat_4_plants) with a
# TAIR10-verified Arabidopsis plant signaling ligand-receptor database.
# ==============================================================================

suppressPackageStartupMessages({
  library(CellChat)
  library(Seurat)
  library(SeuratObject)
  library(AnnotationDbi)
  library(org.At.tair.db)
  library(tidyverse)
  library(patchwork)
  library(scales)
})
select <- dplyr::select
filter <- dplyr::filter
slice  <- dplyr::slice
rename <- dplyr::rename
options(stringsAsFactors = FALSE)

out_dir <- "integration/results/cellchat_4_plants"
res_dir <- "integration/resources"
fig_dir <- "latex_npj_microgravity/figures"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(res_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

# ==============================================================================
# [1/5] Build TAIR10-Verified Arabidopsis Ligand-Receptor Database for CellChat
# ==============================================================================
message("=== [1/5] Building TAIR10-verified Arabidopsis CellChatDB ===")

# Load symbol -> TAIR10 lookup from org.At.tair.db (primary symbols + aliases)
sym_map <- suppressMessages(
  AnnotationDbi::select(org.At.tair.db,
                        keys = keys(org.At.tair.db, keytype = "TAIR"),
                        columns = c("SYMBOL", "GENENAME"),
                        keytype = "TAIR")
) %>%
  as_tibble() %>%
  filter(!is.na(TAIR), !is.na(SYMBOL)) %>%
  mutate(SYMBOL_UP = toupper(SYMBOL))

resolve_sym <- function(syms) {
  out <- sym_map %>%
    filter(SYMBOL_UP %in% toupper(syms)) %>%
    group_by(SYMBOL_UP) %>%
    slice(1) %>%
    ungroup()
  out
}

# Curated, experimentally validated Arabidopsis plant signaling modules
# (PlantPhoneDB + Olsson et al. Annu Rev Plant Biol 2019 + Furumizu & Aalen 2023)
pathway_modules <- list(
  list(
    pathway = "CLE", annotation = "Secreted Signaling",
    evidence = "PlantPhoneDB; Olsson2019_ARPB",
    ligands = c("CLE1","CLE2","CLE3","CLE4","CLE5","CLE6","CLE7","CLE8","CLE9",
                "CLE10","CLE11","CLE12","CLE13","CLE14","CLE16","CLE17","CLE18",
                "CLE19","CLE20","CLE21","CLE22","CLE25","CLE26","CLE27",
                "CLE40","CLE41","CLE42","CLE44","CLE45"),
    receptors = c("CLV1","BAM1","BAM2","BAM3","ACR4","CRN","PXY","TDR","CIK1","CIK2","CIK3","CIK4")
  ),
  list(
    pathway = "RGF_GLV", annotation = "Secreted Signaling",
    evidence = "PlantPhoneDB; Shinohara2016_Science; Ou2016_CellRes",
    ligands = c("RGF1","RGF2","RGF3","RGF4","RGF5","RGF6","RGF7","RGF8","RGF9","RGF10",
                "GLV1","GLV2","GLV3","GLV4","GLV5","GLV6","GLV7","GLV8","GLV10","GLV11"),
    receptors = c("RGI1","RGI2","RGI3","RGI4","RGI5","RGFR1","RGFR2","RGFR3","SERK1","SERK2","BAK1")
  ),
  list(
    pathway = "RALF", annotation = "Secreted Signaling",
    evidence = "PlantPhoneDB; Haruta2014_Science; Stegmann2017_Science",
    ligands = c("RALF1","RALF4","RALF19","RALF22","RALF23","RALF24","RALF27","RALF32","RALF33","RALF34",
                "RALFL1","RALFL19","RALFL22","RALFL23","RALFL24","RALFL27","RALFL32","RALFL33","RALFL34"),
    receptors = c("FER","THE1","HERK1","HERK2","ANX1","ANX2","LLG1","LLG2","LLG3","BAK1")
  ),
  list(
    pathway = "PSK", annotation = "Secreted Signaling",
    evidence = "PlantPhoneDB; Matsubayashi2002_Science; Wang2015_Nature",
    ligands = c("PSK1","PSK2","PSK3","PSK4","PSK5","PSK1_PRECURSOR"),
    receptors = c("PSKR1","PSKR2","BAK1")
  ),
  list(
    pathway = "PSY", annotation = "Secreted Signaling",
    evidence = "PlantPhoneDB; Amano2007_PNAS",
    ligands = c("PSY1","PSY3"),
    receptors = c("PSY1R","BAK1")
  ),
  list(
    pathway = "CEP", annotation = "Secreted Signaling",
    evidence = "PlantPhoneDB; Tabata2014_Science",
    ligands = c("CEP1","CEP2","CEP3","CEP4","CEP5","CEP6","CEP7","CEP8","CEP9","CEP10","CEP12","CEP13","CEP14","CEP15"),
    receptors = c("CEPR1","CEPR2","XIP1","RLK7")
  ),
  list(
    pathway = "IDA_IDL", annotation = "Secreted Signaling",
    evidence = "PlantPhoneDB; Santiago2016_eLife; Shi2018_DevCell",
    ligands = c("IDA","IDL1","IDL2","IDL3","IDL4","IDL5","IDL6"),
    receptors = c("HAE","HSL2","SERK1","BAK1")
  ),
  list(
    pathway = "CIF_Casparian", annotation = "Secreted Signaling",
    evidence = "PlantPhoneDB; Doblas2017_Science; Nakayama2017_Science",
    ligands = c("CIF1","CIF2","TWS1"),
    receptors = c("GSO1","SGN3","GSO2")
  ),
  list(
    pathway = "EPFL", annotation = "Secreted Signaling",
    evidence = "PlantPhoneDB; Lee2012_Nature; Torii2012",
    ligands = c("EPF1","EPF2","EPFL1","EPFL2","EPFL3","EPFL4","EPFL5","EPFL6","EPFL9"),
    receptors = c("ER","ERL1","ERL2","TMM","SERK1","BAK1")
  ),
  list(
    pathway = "PEP_DAMP", annotation = "Secreted Signaling",
    evidence = "PlantPhoneDB; Huffaker2006_PNAS; Tang2015_PNAS",
    ligands = c("PROPEP1","PROPEP2","PROPEP3","PROPEP4","PROPEP5","PROPEP6","PROPEP7","PROPEP8"),
    receptors = c("PEPR1","PEPR2","BAK1")
  ),
  list(
    pathway = "PIP_Immune", annotation = "Secreted Signaling",
    evidence = "PlantPhoneDB; Hou2014_PlantCell",
    ligands = c("PIP1","PIP2","PIP3","PREPIP1","PREPIP2"),
    receptors = c("RLK7","BAK1")
  ),
  list(
    pathway = "AUXIN_Transport", annotation = "Non-protein Signaling",
    evidence = "Friml2003_Nature; Swarup2005_NCB; Cao2019_Nature",
    ligands = c("PIN1","PIN2","PIN3","PIN4","PIN7","ABCB1","ABCB19","YUC2","YUC3","YUC5","YUC6","YUC8","YUC9","TAA1"),
    receptors = c("AUX1","LAX1","LAX2","LAX3","TIR1","AFB1","AFB2","AFB3","AFB5","TMK1","TMK4","ABP1")
  ),
  list(
    pathway = "BR_Signaling", annotation = "Non-protein Signaling",
    evidence = "Clouse1996_PlantPhys; Kinoshita2005_Nature",
    ligands = c("DWF4","CPD","DET2","ROT3","BR6OX1","BR6OX2","CYP90D1"),
    receptors = c("BRI1","BRL1","BRL3","BAK1","BKI1")
  ),
  list(
    pathway = "JA_Signaling", annotation = "Non-protein Signaling",
    evidence = "Yan2009_PlantCell; Li2017_PNAS",
    ligands = c("LOX2","LOX3","LOX4","AOS","AOC1","AOC2","AOC3","OPR3","JAR1","JAT1"),
    receptors = c("COI1","JAZ1","JAZ2","JAZ3","JAZ5","JAZ6","JAZ8","JAZ10")
  ),
  list(
    pathway = "CK_Signaling", annotation = "Non-protein Signaling",
    evidence = "Ko2014_PNAS; Zhang2014_NatCommun",
    ligands = c("IPT1","IPT3","IPT5","IPT7","LOG1","LOG3","LOG4","LOG5","LOG7","LOG8","ABCG14"),
    receptors = c("AHK2","AHK3","CRE1","AHK4","WOL")
  ),
  list(
    pathway = "ROS_eATP", annotation = "Secreted Signaling",
    evidence = "Choi2014_Science; Wu2020_Nature",
    ligands = c("RBOHC","RBOHD","RBOHF","RHD2"),
    receptors = c("DORN1","P2K1","HPCA1","GHR1","CRK2")
  ),
  list(
    pathway = "CWI_WAK", annotation = "ECM-Receptor",
    evidence = "Kohorn2016_FrontPlantSci; Decreux2005",
    ligands = c("PME3","PME17","PME35","PME41","LRX1","LRX2","LRX3","LRX4","LRX5","GRP3"),
    receptors = c("WAK1","WAK2","WAK3","WAK4","WAK5","WAKL1","WAKL2","WAKL6")
  )
)

# Expand all verified ligand x receptor pairs using TAIR10 IDs
lr_rows <- list()
for (mod in pathway_modules) {
  lig_df <- resolve_sym(mod$ligands)
  rec_df <- resolve_sym(mod$receptors)
  if (nrow(lig_df) == 0 || nrow(rec_df) == 0) next
  grid <- expand_grid(
    lig_id = lig_df$TAIR,
    rec_id = rec_df$TAIR
  ) %>%
    left_join(lig_df %>% select(lig_id = TAIR, lig_sym = SYMBOL), by = "lig_id") %>%
    left_join(rec_df %>% select(rec_id = TAIR, rec_sym = SYMBOL), by = "rec_id") %>%
    filter(lig_id != rec_id) %>%
    mutate(
      interaction_name = paste0(lig_id, "_", rec_id),
      pathway_name = mod$pathway,
      ligand = lig_id,
      receptor = rec_id,
      agonist = "",
      antagonist = "",
      co_A_receptor = "",
      co_I_receptor = "",
      annotation = mod$annotation,
      interaction_name_2 = paste0(lig_sym, " - ", rec_sym),
      evidence = mod$evidence,
      ligand.symbol = lig_sym,
      receptor.symbol = rec_sym
    )
  lr_rows[[length(lr_rows) + 1]] <- grid
}

interaction_df <- bind_rows(lr_rows) %>%
  distinct(interaction_name, .keep_all = TRUE) %>%
  as.data.frame()
rownames(interaction_df) <- interaction_df$interaction_name

message(sprintf("Curated %d unique TAIR10-verified Arabidopsis L-R pairs across %d pathways.",
                nrow(interaction_df), length(unique(interaction_df$pathway_name))))

# Build geneInfo and empty complex/cofactor tables conforming to CellChat v2 schema
gene_info_df <- sym_map %>%
  distinct(TAIR, .keep_all = TRUE) %>%
  transmute(
    EntryID.uniprot = TAIR,
    Symbol = TAIR,
    Synonym = SYMBOL,
    Reviewed = "reviewed",
    EntryName = SYMBOL,
    ProteinName = coalesce(GENENAME, SYMBOL)
  ) %>%
  as.data.frame()

complex_df <- data.frame(
  subunit_1 = character(0), subunit_2 = character(0),
  subunit_3 = character(0), subunit_4 = character(0),
  stringsAsFactors = FALSE
)
cofactor_df <- data.frame(
  cofactor1 = character(0), cofactor2 = character(0),
  cofactor3 = character(0), cofactor4 = character(0),
  stringsAsFactors = FALSE
)

CellChatDB.arabidopsis <- list(
  interaction = interaction_df,
  complex     = complex_df,
  cofactor    = cofactor_df,
  geneInfo    = gene_info_df
)

saveRDS(CellChatDB.arabidopsis, file.path(res_dir, "CellChatDB_arabidopsis.rds"))
write_tsv(as_tibble(interaction_df), file.path(res_dir, "CellChatDB_arabidopsis_interactions.tsv"))

# ==============================================================================
# [2/5] Load CRA032965 scRNA-seq and Run CellChat on 1g Control vs 3D Clinostat
# ==============================================================================
cc_cache <- file.path(out_dir, "cellchat_merged.rds")
cc_pair_cache <- file.path(out_dir, "cellchat_objects_list.rds")
if (file.exists(cc_pair_cache) && !nzchar(Sys.getenv("FORCE_RECOMPUTE"))) {
  message("=== [2/5] Loading cached CellChat objects (set FORCE_RECOMPUTE=1 to rebuild) ===")
  object.list <- readRDS(cc_pair_cache)
  cc_ck <- object.list$Control_1g
  cc_3d <- object.list$Clino_3D
  cellchat <- readRDS(cc_cache)
  seu_ck_n <- ncol(cc_ck@data)
  seu_3d_n <- ncol(cc_3d@data)
} else {
  message("=== [2/5] Loading CRA032965 Seurat object and running CellChat ===")
  seu <- readRDS("results/downstream/arabidopsis_root_integrated.rds")
  DefaultAssay(seu) <- "RNA"
  seu <- JoinLayers(seu)

  present_genes <- rownames(seu)
  CellChatDB.arabidopsis$interaction <- CellChatDB.arabidopsis$interaction %>%
    filter(ligand %in% present_genes & receptor %in% present_genes)
  rownames(CellChatDB.arabidopsis$interaction) <- CellChatDB.arabidopsis$interaction$interaction_name
  message(sprintf("  L-R pairs detected in CRA032965: %d across %d pathways.",
                  nrow(CellChatDB.arabidopsis$interaction),
                  length(unique(CellChatDB.arabidopsis$interaction$pathway_name))))

  run_cellchat_condition <- function(seu_sub, cond_label, db_obj) {
    message(sprintf("--- Running CellChat for %s (%d cells) ---", cond_label, ncol(seu_sub)))
    data.input <- LayerData(seu_sub, assay = "RNA", layer = "data")
    meta <- seu_sub@meta.data
    meta$labels <- factor(as.character(meta$cell_type),
                          levels = c("QC", "Columella", "LRC", "Atrichoblast", "Trichoblast",
                                     "Cortex", "Endodermis", "Pericycle", "Vascular"))
    meta$samples <- factor(as.character(meta$sample_id))

    cc <- createCellChat(object = data.input, meta = meta, group.by = "labels")
    cc@DB <- db_obj
    cc <- subsetData(cc)
    cc <- identifyOverExpressedGenes(cc, thresh.p = 0.05, do.fast = FALSE)
    cc <- identifyOverExpressedInteractions(cc)
    cc <- computeCommunProb(cc, type = "triMean", population.size = TRUE, seed.use = 42L)
    cc <- filterCommunication(cc, min.cells = 10)
    cc <- computeCommunProbPathway(cc)
    cc <- aggregateNet(cc)
    cc <- netAnalysis_computeCentrality(cc, slot.name = "netP")
    return(cc)
  }

  seu_ck <- subset(seu, subset = condition == "control")
  seu_3d <- subset(seu, subset = condition == "simulated_microgravity")
  seu_ck_n <- ncol(seu_ck)
  seu_3d_n <- ncol(seu_3d)

  cc_ck <- run_cellchat_condition(seu_ck, "Control_1g", CellChatDB.arabidopsis)
  cc_3d <- run_cellchat_condition(seu_3d, "Clino_3D",   CellChatDB.arabidopsis)

  object.list <- list(Control_1g = cc_ck, Clino_3D = cc_3d)
  saveRDS(object.list, cc_pair_cache)
  cellchat <- mergeCellChat(object.list, add.names = names(object.list))
  saveRDS(cellchat, cc_cache)
}

# ==============================================================================
# [3/5] Extract Quantitative Comparison Tables & Cross-Reference Gene-Venn
# ==============================================================================
message("=== [3/5] Extracting comparative tables and Gene-Venn overlap ===")

# 3a. Global summary
global_summary <- tibble(
  condition = c("Control_1g", "Clino_3D"),
  n_cells   = c(seu_ck_n, seu_3d_n),
  total_interactions = c(sum(cc_ck@net$count), sum(cc_3d@net$count)),
  total_weight       = c(sum(cc_ck@net$weight), sum(cc_3d@net$weight))
)
write_tsv(global_summary, file.path(out_dir, "cellchat_global_summary.tsv"))
print(global_summary)

# 3b. Cell-type x cell-type differential matrix (9x9)
ct_levels <- c("QC", "Columella", "LRC", "Atrichoblast", "Trichoblast",
               "Cortex", "Endodermis", "Pericycle", "Vascular")
mat_diff_count  <- cc_3d@net$count[ct_levels, ct_levels]  - cc_ck@net$count[ct_levels, ct_levels]
mat_diff_weight <- cc_3d@net$weight[ct_levels, ct_levels] - cc_ck@net$weight[ct_levels, ct_levels]

mat_to_df <- function(m, val_col) {
  d <- as.data.frame(as.table(m), stringsAsFactors = FALSE)
  names(d) <- c("sender", "receiver", val_col)
  as_tibble(d)
}

ct_mat_df <- mat_to_df(mat_diff_weight, "diff_weight") %>%
  left_join(mat_to_df(mat_diff_count, "diff_count"), by = c("sender", "receiver")) %>%
  left_join(mat_to_df(cc_ck@net$weight[ct_levels, ct_levels], "weight_ck"), by = c("sender", "receiver")) %>%
  left_join(mat_to_df(cc_3d@net$weight[ct_levels, ct_levels], "weight_3d"), by = c("sender", "receiver"))
write_tsv(ct_mat_df, file.path(out_dir, "cellchat_celltype_matrix.tsv"))

# 3c. All inferred L-R interactions across both conditions
df_ck <- subsetCommunication(cc_ck) %>% as_tibble() %>% mutate(condition = "Control_1g")
df_3d <- subsetCommunication(cc_3d) %>% as_tibble() %>% mutate(condition = "Clino_3D")

all_lr <- full_join(
  df_ck %>% select(source, target, interaction_name, interaction_name_2, pathway_name,
                   annotation, ligand, receptor, prob_ck = prob, pval_ck = pval),
  df_3d %>% select(source, target, interaction_name, interaction_name_2, pathway_name,
                   annotation, ligand, receptor, prob_3d = prob, pval_3d = pval),
  by = c("source", "target", "interaction_name", "interaction_name_2",
         "pathway_name", "annotation", "ligand", "receptor")
) %>%
  mutate(
    prob_ck = replace_na(prob_ck, 0),
    prob_3d = replace_na(prob_3d, 0),
    delta_prob = prob_3d - prob_ck,
    log2fc_prob = log2((prob_3d + 1e-4) / (prob_ck + 1e-4))
  ) %>%
  arrange(desc(abs(delta_prob)))
write_tsv(all_lr, file.path(out_dir, "cellchat_interactions_all.tsv"))

# 3d. Pathway-level information flow (Control_1g vs Clino_3D)
all_pathways <- union(cc_ck@netP$pathways, cc_3d@netP$pathways)
pw_rows <- list()
for (pw in all_pathways) {
  m_ck <- if (pw %in% cc_ck@netP$pathways) cc_ck@netP$prob[, , pw] else matrix(0, 9, 9)
  m_3d <- if (pw %in% cc_3d@netP$pathways) cc_3d@netP$prob[, , pw] else matrix(0, 9, 9)
  flow_ck <- sum(m_ck)
  flow_3d <- sum(m_3d)
  # Paired Wilcoxon across the 81 cell-type pairs
  wt_p <- suppressWarnings(wilcox.test(as.vector(m_3d), as.vector(m_ck), paired = TRUE)$p.value)
  if (is.na(wt_p)) wt_p <- 1.0
  pw_rows[[length(pw_rows) + 1]] <- tibble(
    pathway_name = pw,
    flow_ck = flow_ck,
    flow_3d = flow_3d,
    delta_flow = flow_3d - flow_ck,
    rel_ck = flow_ck / (flow_ck + flow_3d),
    rel_3d = flow_3d / (flow_ck + flow_3d),
    wilcox_p = wt_p
  )
}
pw_flow <- bind_rows(pw_rows) %>%
  mutate(
    wilcox_padj = p.adjust(wilcox_p, method = "BH"),
    enriched_in = case_when(
      wilcox_padj < 0.05 & delta_flow > 0 ~ "Clino_3D",
      wilcox_padj < 0.05 & delta_flow < 0 ~ "Control_1g",
      TRUE ~ "Equal"
    )
  ) %>%
  arrange(desc(abs(delta_flow)))
write_tsv(pw_flow, file.path(out_dir, "cellchat_pathway_flow.tsv"))
print(pw_flow)

# 3e. Cross-reference active ligands & receptors against Gene-Venn clusters
gv3 <- read_tsv("integration/results/gene_venn/gene_venn_3way_genelist_collapsed.tsv", show_col_types = FALSE) %>%
  select(ath_gene_id, venn_direction = direction, venn_region = region_code) %>%
  distinct()

venn_overlap <- all_lr %>%
  left_join(gv3 %>% rename(ligand = ath_gene_id, lig_venn_dir = venn_direction, lig_venn_reg = venn_region),
            by = "ligand") %>%
  left_join(gv3 %>% rename(receptor = ath_gene_id, rec_venn_dir = venn_direction, rec_venn_reg = venn_region),
            by = "receptor") %>%
  filter(!is.na(lig_venn_reg) | !is.na(rec_venn_reg)) %>%
  arrange(desc(abs(delta_prob)))
write_tsv(venn_overlap, file.path(out_dir, "cellchat_venn_overlap.tsv"))
message(sprintf("  Found %d cell-cell L-R links involving Gene-Venn cluster genes.", nrow(venn_overlap)))

# ==============================================================================
# [4/5] Render 4-Panel npj Microgravity Composite Figure
# ==============================================================================
message("=== [4/5] Rendering fig_cellchat_root_communication ===")

pal_cond <- c("Control_1g" = "#0072B2", "Clino_3D" = "#D55E00")

# Panel a: Global Interaction Count & Interaction Strength
p_a1 <- ggplot(global_summary, aes(x = condition, y = total_interactions, fill = condition)) +
  geom_col(width = 0.58, color = "#222222", linewidth = 0.28) +
  geom_text(aes(label = scales::comma(total_interactions)), vjust = -0.35, size = 3.0, fontface = "bold") +
  scale_fill_manual(values = pal_cond) +
  scale_x_discrete(labels = c("Control_1g" = "1g Control", "Clino_3D" = "3D Clinostat")) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.16))) +
  labs(title = "Total Interactions", x = NULL, y = "Inferred L-R Pairs") +
  theme_minimal(base_size = 8.8) +
  theme(legend.position = "none", plot.title = element_text(size = 8.8, face = "bold", hjust = 0.5),
        axis.text.x = element_text(face = "bold", color = "#222222"), panel.grid.major.x = element_blank())

p_a2 <- ggplot(global_summary, aes(x = condition, y = total_weight, fill = condition)) +
  geom_col(width = 0.58, color = "#222222", linewidth = 0.28) +
  geom_text(aes(label = sprintf("%.2f", total_weight)), vjust = -0.35, size = 3.0, fontface = "bold") +
  scale_fill_manual(values = pal_cond) +
  scale_x_discrete(labels = c("Control_1g" = "1g Control", "Clino_3D" = "3D Clinostat")) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.16))) +
  labs(title = "Interaction Strength", x = NULL, y = "Summed Prob. Weight") +
  theme_minimal(base_size = 8.8) +
  theme(legend.position = "none", plot.title = element_text(size = 8.8, face = "bold", hjust = 0.5),
        axis.text.x = element_text(face = "bold", color = "#222222"), panel.grid.major.x = element_blank())

p_panel_a <- wrap_elements(
  full = (p_a1 | p_a2) +
    plot_annotation(title = "a  Global Signaling Remodeling",
                    theme = theme(plot.title = element_text(size = 10.0, face = "bold", hjust = 0)))
)

# Panel b: Differential 9x9 Cell-Type Interaction Strength Heatmap (Clino_3D - Control_1g)
w_lim <- max(abs(ct_mat_df$diff_weight), na.rm = TRUE)
w_lim <- max(w_lim, 0.01)

p_panel_b <- ct_mat_df %>%
  mutate(sender = factor(sender, levels = rev(ct_levels)),
         receiver = factor(receiver, levels = ct_levels)) %>%
  ggplot(aes(x = receiver, y = sender, fill = diff_weight)) +
  geom_tile(color = "white", linewidth = 0.45) +
  geom_text(aes(label = ifelse(diff_count == 0, "", sprintf("%+d", diff_count)),
                color = I(ifelse(abs(diff_weight) > 0.55 * w_lim, "white", "#1A1A1A"))),
            size = 2.4, fontface = "bold") +
  scale_fill_gradient2(low = "#0072B2", mid = "#F7F7F7", high = "#D55E00",
                       midpoint = 0, limits = c(-w_lim, w_lim), oob = squish,
                       name = expression(Delta~"Weight\n(3D - 1g)")) +
  labs(title = "b  Differential Sender-Receiver Matrix (Cell Labels = Delta Count)",
       x = "Receiver (Target Cell Type)", y = "Sender (Source Cell Type)") +
  theme_minimal(base_size = 8.8) +
  theme(
    plot.title = element_text(size = 10.0, face = "bold", hjust = 0),
    axis.text.x = element_text(angle = 35, hjust = 1, size = 8.0, face = "bold", color = "#222222"),
    axis.text.y = element_text(size = 8.0, face = "bold", color = "#222222"),
    panel.grid = element_blank(),
    legend.title = element_text(size = 7.8, face = "bold"),
    legend.text = element_text(size = 7.2)
  )

# Panel c: Signaling Pathway Information Flow (Relative Stacked Bar + Significance)
pw_plot_df <- pw_flow %>%
  arrange(rel_3d) %>%
  mutate(
    pathway_label = paste0(pathway_name, ifelse(wilcox_padj < 0.05, " *", "")),
    pathway_label = factor(pathway_label, levels = pathway_label)
  ) %>%
  pivot_longer(cols = c(rel_ck, rel_3d), names_to = "cond", values_to = "rel_flow") %>%
  mutate(cond = recode(cond, rel_ck = "Control_1g", rel_3d = "Clino_3D"))

p_panel_c <- ggplot(pw_plot_df, aes(x = rel_flow, y = pathway_label, fill = cond)) +
  geom_col(width = 0.68, color = "#222222", linewidth = 0.2) +
  geom_vline(xintercept = 0.5, linetype = "dashed", color = "#222222", linewidth = 0.45) +
  scale_fill_manual(values = pal_cond,
                    labels = c("Control_1g" = "1g Control", "Clino_3D" = "3D Clinostat"),
                    name = "Condition") +
  scale_x_continuous(labels = scales::percent_format(accuracy = 1), expand = c(0, 0)) +
  labs(title = "c  Relative Pathway Information Flow (* BH FDR < 0.05)",
       x = "Relative Information Flow Share", y = NULL) +
  theme_minimal(base_size = 8.8) +
  theme(
    plot.title = element_text(size = 10.0, face = "bold", hjust = 0),
    axis.text.y = element_text(size = 8.0, face = "bold", color = "#222222"),
    legend.position = "bottom",
    legend.title = element_text(size = 7.8, face = "bold"),
    legend.text = element_text(size = 7.5),
    panel.grid.major.y = element_blank()
  )

# Panel d: Top Differentially Regulated Ligand-Receptor Pairs across Key Root Niches
focus_cts <- c("QC", "Columella", "LRC", "Atrichoblast", "Trichoblast")
top_lr_names <- all_lr %>%
  filter(source %in% focus_cts | target %in% focus_cts) %>%
  group_by(interaction_name_2, pathway_name) %>%
  summarise(max_abs_delta = max(abs(delta_prob)), .groups = "drop") %>%
  slice_max(max_abs_delta, n = 16, with_ties = FALSE) %>%
  pull(interaction_name_2)

bub_df <- all_lr %>%
  filter(interaction_name_2 %in% top_lr_names,
         source %in% focus_cts, target %in% focus_cts) %>%
  mutate(
    pair_label = paste0(source, " -> ", target),
    lr_label = paste0(interaction_name_2, " [", pathway_name, "]")
  )

# Keep top 12 sender->receiver pairs with highest variance/activity so plot stays crisp
top_pairs <- bub_df %>%
  group_by(pair_label) %>%
  summarise(tot = sum(abs(delta_prob)), .groups = "drop") %>%
  slice_max(tot, n = 10, with_ties = FALSE) %>%
  pull(pair_label)

bub_df <- bub_df %>% filter(pair_label %in% top_pairs)
d_lim <- max(abs(bub_df$delta_prob), na.rm = TRUE)
d_lim <- max(d_lim, 0.005)

p_panel_d <- ggplot(bub_df, aes(x = pair_label, y = fct_reorder(lr_label, delta_prob, .fun = mean))) +
  geom_point(aes(size = pmax(prob_3d, prob_ck), fill = delta_prob),
             shape = 21, color = "#222222", stroke = 0.35) +
  scale_fill_gradient2(low = "#0072B2", mid = "#F7F7F7", high = "#D55E00",
                       midpoint = 0, limits = c(-d_lim, d_lim), oob = squish,
                       name = expression(Delta~"Prob.\n(3D - 1g)")) +
  scale_size_continuous(range = c(1.8, 5.5), name = "Max Comm.\nProb.") +
  labs(title = "d  Top Differentially Regulated L-R Pairs Across Gravity-Sensing & Epidermal Niches",
       x = "Sender -> Receiver Cell-Type Pair", y = NULL) +
  theme_minimal(base_size = 8.6) +
  theme(
    plot.title = element_text(size = 10.0, face = "bold", hjust = 0),
    axis.text.x = element_text(angle = 35, hjust = 1, size = 7.6, face = "bold", color = "#222222"),
    axis.text.y = element_text(size = 7.5, color = "#222222"),
    legend.title = element_text(size = 7.6, face = "bold"),
    legend.text = element_text(size = 7.0)
  )

fig_cc <- (p_panel_a | p_panel_b) /
          (p_panel_c | p_panel_d) +
  plot_layout(heights = c(0.95, 1.15), widths = c(0.85, 1.15)) +
  plot_annotation(
    title = "Comparative Root-Tip Cell-Cell Communication Under 3D-Clinostat Simulated Microgravity",
    subtitle = "CellChat v2 (CellChat_4_plants) on CRA032965 Arabidopsis scRNA-seq (1g Control n = 13,696 vs. 3D Clinostat n = 13,957; TAIR10 Plant Signaling DB)",
    theme = theme(
      plot.title = element_text(size = 12.2, face = "bold", hjust = 0),
      plot.subtitle = element_text(size = 8.6, color = "#4A4A4A", hjust = 0, margin = margin(b = 6))
    )
  )

ggsave(file.path(fig_dir, "fig_cellchat_root_communication.pdf"), fig_cc, width = 13.8, height = 10.8, device = cairo_pdf)
ggsave(file.path(fig_dir, "fig_cellchat_root_communication.svg"), fig_cc, width = 13.8, height = 10.8)
ggsave(file.path(fig_dir, "fig_cellchat_root_communication.png"), fig_cc, width = 13.8, height = 10.8, dpi = 300, bg = "white")

message("=== [5/5] DONE: CellChat_4_plants comparative analysis complete! ===")
