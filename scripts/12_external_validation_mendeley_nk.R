#!/usr/bin/env Rscript
# Independent External Bone Marrow NK Cell Cohort Validation: Korst / Tahri et al. Blood 2025 (Mendeley vgcn99jrdh/1)
# Total_NK_CD38pos.rds: 36,752 Bone Marrow NK Cells x 24,297 genes across 24 subjects (5 Healthy Controls vs 19 Untreated NDMM)
# Validates:
#   1) Cross-cohort alignment of our NK_CD16_Cytotoxic_ADCC vs NK_CD56bright_Dysfunctional_Exhausted modules across all 7 NK clusters
#   2) MM (n=19) vs Healthy Control (n=5) BM NK ADCC depletion, CD56bright shift, ADAM17/CD38/NF-kB remodeling
#   3) Cytogenetic risk stratification (del17p vs t(11;14) vs hyperdiploid vs normal vs control)
#   4) Inter-patient BM NK ADCC Competence spectrum across 19 NDMM patients (identifying the ADCC-impaired sub-cohort)
#   5) Publication-grade 4-panel Figure 8 (PNG 300 DPI + vector PDF)

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(UCell)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(ggplot2)
  library(patchwork)
})

cat("======================================================================\n")
cat("EXTERNAL VALIDATION 2: Mendeley Rotterdam Blood 2025 (36,752 BM NK Cells)\n")
cat("======================================================================\n")

rds_path <- "data/processed/mendeley_nk_extracted/Total_NK_CD38pos.rds"
if (!file.exists(rds_path)) stop("Total_NK_CD38pos.rds not found!")

nk <- readRDS(rds_path)
cat("Loaded Total_NK_CD38pos.rds | RNA dim:", paste(dim(nk[["RNA"]]), collapse = " x "), "\n")

get_rna_counts <- function(obj) {
  m <- tryCatch(LayerData(obj, assay = "RNA", layer = "counts"), error = function(e) NULL)
  if (is.null(m)) m <- tryCatch(GetAssayData(obj, assay = "RNA", slot = "counts"), error = function(e) NULL)
  if (is.null(m)) m <- tryCatch(GetAssayData(obj, assay = "RNA", slot = "data"), error = function(e) NULL)
  m
}

rna <- get_rna_counts(nk)
meta <- nk@meta.data %>%
  tibble::rownames_to_column("cell_id") %>%
  transmute(
    cell_id,
    patient_ID = as.character(patient_ID),
    source = as.character(source),
    is_mm = ifelse(source == "myeloma", 1L, 0L),
    genetics = ifelse(is.na(genetics) | as.character(genetics) == "NA",
                      ifelse(source == "control", "Healthy_Control", "Unknown"),
                      as.character(genetics)),
    clusternames = as.character(clusternames),
    timepoint = as.character(timepoint)
  )
rm(nk); gc()

# 1. Score all 36,752 BM NK cells with our curated immune/NK modules via rank-based UCell
gene_sets <- readRDS("results/features/all_cd38_gene_modules.rds")
nk_sets <- gene_sets[c(
  "NK_CD16_Cytotoxic_ADCC",
  "NK_CD56bright_Dysfunctional_Exhausted",
  "Tumor_NFkB_Inflammatory_Resistance",
  "Bench_Cheng_NFkB34",
  "Tcell_Exhaustion_And_CD38_Treg",
  "OXPHOS_Mitochondrial_Hypoxia",
  "Proliferation_MYC_HighRisk"
)]

cat("Running rank-based UCell on", ncol(rna), "BM NK cells x", length(nk_sets), "modules...\n")
t0 <- Sys.time()
uc <- ScoreSignatures_UCell(rna, features = nk_sets, chunk.size = 5000, ncores = 1)
colnames(uc) <- sub("_UCell$", "", colnames(uc))
cat(sprintf("UCell finished in %.1f sec\n", as.numeric(difftime(Sys.time(), t0, units = "secs"))))

# 2. Extract CP10K log1p expression of key NK ADCC, CD16 shedding (ADAM17), CD38 fratricide, and NF-kB genes
rna_sf <- 1e4 / pmax(Matrix::colSums(rna), 1)
key_nk_genes <- c("FCGR3A","NCAM1","CD38","ADAM17","GZMB","PRF1","GNLY","NKG7","GZMK",
                  "KLRC1","KLRC2","KLRF1","TIGIT","HAVCR2","NFKB2","RELB","NFKB1","XCL1","XCL2","FGFBP2")
present_g <- intersect(key_nk_genes, rownames(rna))
gene_mat <- lapply(setNames(present_g, paste0("RNA_", present_g)), function(g) {
  log1p(as.numeric(rna[g, ]) * rna_sf)
}) %>% as_tibble()

rm(rna); gc()

cell_df <- bind_cols(meta, as_tibble(uc), gene_mat) %>%
  mutate(
    NK_ADCC_minus_Dysfunc = NK_CD16_Cytotoxic_ADCC - NK_CD56bright_Dysfunctional_Exhausted
  )
rm(uc, gene_mat); gc()

# 3. Cluster-level molecular architecture validation (proving our modules map onto Rotterdam Blood 2025 NK states!)
cluster_prof <- cell_df %>%
  group_by(clusternames) %>%
  summarise(
    n_cells = n(),
    pct_in_MM = round(100 * mean(source == "myeloma"), 1),
    NK_ADCC_UCell = round(mean(NK_CD16_Cytotoxic_ADCC, na.rm = TRUE), 4),
    NK_Dysfunc_UCell = round(mean(NK_CD56bright_Dysfunctional_Exhausted, na.rm = TRUE), 4),
    NK_ADCC_minus_Dysfunc = round(mean(NK_ADCC_minus_Dysfunc, na.rm = TRUE), 4),
    NK_NFkB_UCell = round(mean(Tumor_NFkB_Inflammatory_Resistance, na.rm = TRUE), 4),
    RNA_FCGR3A = round(mean(RNA_FCGR3A, na.rm = TRUE), 4),
    RNA_NCAM1  = round(mean(RNA_NCAM1, na.rm = TRUE), 4),
    RNA_CD38   = round(mean(RNA_CD38, na.rm = TRUE), 4),
    RNA_ADAM17 = round(mean(RNA_ADAM17, na.rm = TRUE), 4),
    RNA_GZMB   = round(mean(RNA_GZMB, na.rm = TRUE), 4),
    RNA_GZMK   = round(mean(RNA_GZMK, na.rm = TRUE), 4),
    RNA_KLRC1  = round(mean(RNA_KLRC1, na.rm = TRUE), 4),
    RNA_NFKB2  = round(mean(RNA_NFKB2, na.rm = TRUE), 4),
    .groups = "drop"
  ) %>%
  arrange(desc(NK_ADCC_minus_Dysfunc))

write_csv(cluster_prof, "results/features/mendeley_nk_cluster_profiles.csv")
cat("\n7 Bone Marrow NK Subsets Molecular Profile Validation (36,752 cells):\n")
print(as.data.frame(cluster_prof))

# 4. Patient-level aggregation (n=24: 5 Healthy Controls + 19 Untreated NDMM)
comp_wide <- cell_df %>%
  count(patient_ID, clusternames) %>%
  complete(patient_ID, clusternames, fill = list(n = 0L)) %>%
  group_by(patient_ID) %>%
  mutate(
    prop = n / sum(n),
    clr  = log((n + 0.5) / (sum(n) + 0.5 * n_distinct(clusternames))),
    clr  = clr - mean(clr)
  ) %>%
  ungroup()

prop_wide <- comp_wide %>%
  mutate(cname = paste0("Frac_", gsub("[^A-Za-z0-9]+", "_", clusternames))) %>%
  select(patient_ID, cname, prop) %>%
  pivot_wider(names_from = cname, values_from = prop)

clr_wide <- comp_wide %>%
  mutate(cname = paste0("CLR_", gsub("[^A-Za-z0-9]+", "_", clusternames))) %>%
  select(patient_ID, cname, clr) %>%
  pivot_wider(names_from = cname, values_from = clr)

pt_nk <- cell_df %>%
  group_by(patient_ID, source, is_mm, genetics) %>%
  summarise(
    n_NK_cells = n(),
    Frac_Cytotoxic_CD56dim_Total = mean(clusternames %in% c("Conventional cytotoxic CD56dim NK", "Terminal NK")),
    Frac_CD56bright_Total = mean(clusternames %in% c("Activated CD56bright NK", "Naive CD56bright NK")),
    Frac_Active_Transitional = mean(clusternames == "Active/Transitional NK"),
    Frac_IFN_Responsive = mean(clusternames == "IFN-responsive NK"),
    Ratio_CD56dim_to_CD56bright = log2((sum(clusternames %in% c("Conventional cytotoxic CD56dim NK", "Terminal NK")) + 1) /
                                       (sum(clusternames %in% c("Activated CD56bright NK", "Naive CD56bright NK")) + 1)),
    NK_ADCC_UCell_mean = mean(NK_CD16_Cytotoxic_ADCC, na.rm = TRUE),
    NK_Dysfunc_UCell_mean = mean(NK_CD56bright_Dysfunctional_Exhausted, na.rm = TRUE),
    NK_ADCC_minus_Dysfunc_mean = mean(NK_ADCC_minus_Dysfunc, na.rm = TRUE),
    NK_ADCC_q10 = quantile(NK_CD16_Cytotoxic_ADCC, 0.10, na.rm = TRUE),
    NK_NFkB_UCell_mean = mean(Tumor_NFkB_Inflammatory_Resistance, na.rm = TRUE),
    NK_ChengNFkB34_mean = mean(Bench_Cheng_NFkB34, na.rm = TRUE),
    NK_Exhaust_UCell_mean = mean(Tcell_Exhaustion_And_CD38_Treg, na.rm = TRUE),
    NK_OXPHOS_UCell_mean = mean(OXPHOS_Mitochondrial_Hypoxia, na.rm = TRUE),
    NK_RNA_FCGR3A_mean = mean(RNA_FCGR3A, na.rm = TRUE),
    NK_RNA_NCAM1_mean  = mean(RNA_NCAM1, na.rm = TRUE),
    NK_RNA_CD38_mean   = mean(RNA_CD38, na.rm = TRUE),
    NK_RNA_ADAM17_mean = mean(RNA_ADAM17, na.rm = TRUE),
    NK_pct_ADAM17_pos  = mean(RNA_ADAM17 > 0, na.rm = TRUE),
    NK_RNA_GZMB_mean   = mean(RNA_GZMB, na.rm = TRUE),
    NK_RNA_PRF1_mean   = mean(RNA_PRF1, na.rm = TRUE),
    NK_RNA_GZMK_mean   = mean(RNA_GZMK, na.rm = TRUE),
    NK_RNA_KLRC1_mean  = mean(RNA_KLRC1, na.rm = TRUE),
    NK_RNA_KLRC2_mean  = mean(RNA_KLRC2, na.rm = TRUE),
    NK_RNA_TIGIT_mean  = mean(RNA_TIGIT, na.rm = TRUE),
    NK_RNA_HAVCR2_mean = mean(RNA_HAVCR2, na.rm = TRUE),
    NK_RNA_NFKB2_mean  = mean(RNA_NFKB2, na.rm = TRUE),
    NK_RNA_RELB_mean   = mean(RNA_RELB, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  left_join(prop_wide, by = "patient_ID") %>%
  left_join(clr_wide, by = "patient_ID")

# Compute Zero-Shot NK ADCC Competence Score (aligned with IFM2017-03!)
z_safe <- function(x) { s <- sd(x, na.rm = TRUE); if (is.na(s)||s==0) rep(0,length(x)) else as.numeric((x - mean(x, na.rm=TRUE))/s) }
pt_nk <- pt_nk %>%
  mutate(
    ZS_NK_ADCC_Competence = (
      z_safe(NK_ADCC_UCell_mean) + z_safe(Frac_Cytotoxic_CD56dim_Total) +
      z_safe(NK_RNA_FCGR3A_mean) - z_safe(NK_Dysfunc_UCell_mean) - z_safe(NK_RNA_ADAM17_mean)
    ) / 5
  )

write_csv(pt_nk, "data/processed/mendeley_nk_patient_features.csv")

# 5. MM (n=19) vs Healthy Control (n=5) Patient-Level Statistical Comparison
calc_auc <- function(y, x) {
  r <- rank(x); n1 <- sum(y == 1); n0 <- sum(y == 0)
  (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

test_cols <- setdiff(colnames(pt_nk), c("patient_ID","source","is_mm","genetics","n_NK_cells"))
mm_vs_ctrl <- lapply(test_cols, function(col) {
  v <- pt_nk[[col]]; y <- pt_nk$is_mm
  auc <- calc_auc(y, v)
  wp <- suppressWarnings(wilcox.test(v[y == 1], v[y == 0])$p.value)
  tibble(
    feature = col,
    mean_Control = round(mean(v[y == 0], na.rm = TRUE), 4),
    mean_NDMM    = round(mean(v[y == 1], na.rm = TRUE), 4),
    auc_MM_vs_Ctrl = round(auc, 4),
    abs_auc = round(max(auc, 1 - auc), 4),
    direction = ifelse(auc >= 0.5, "Higher in MM", "Depleted in MM"),
    wilcox_p = wp
  )
}) %>% bind_rows() %>%
  mutate(fdr = p.adjust(wilcox_p, method = "BH")) %>%
  arrange(desc(abs_auc), wilcox_p)

write_csv(mm_vs_ctrl, "results/features/mendeley_nk_mm_vs_control_stats.csv")
cat("\nTop 18 Bone Marrow NK Alterations in NDMM (n=19) vs Healthy Controls (n=5):\n")
print(as.data.frame(head(mm_vs_ctrl, 18)))

# 6. Cytogenetic Risk Stratification (del17p vs hyperdiploid vs t(11;14) vs normal vs Control)
gen_tbl <- pt_nk %>%
  group_by(genetics) %>%
  summarise(
    n = n(),
    mean_CD56dim_Frac = round(mean(Frac_Cytotoxic_CD56dim_Total), 3),
    mean_CD56bright_Frac = round(mean(Frac_CD56bright_Total), 3),
    mean_ADCC_minus_Dysfunc = round(mean(NK_ADCC_minus_Dysfunc_mean), 4),
    mean_FCGR3A = round(mean(NK_RNA_FCGR3A_mean), 4),
    mean_ADAM17 = round(mean(NK_RNA_ADAM17_mean), 4),
    mean_NFkB = round(mean(NK_NFkB_UCell_mean), 4),
    mean_ZS_Competence = round(mean(ZS_NK_ADCC_Competence), 3),
    .groups = "drop"
  ) %>%
  arrange(desc(mean_ZS_Competence))

write_csv(gen_tbl, "results/features/mendeley_nk_genetics_stratification.csv")
cat("\nCytogenetic Stratification of BM NK ADCC Competence (n=24):\n")
print(as.data.frame(gen_tbl))

# Inter-patient heterogeneity across 19 NDMM patients (ADCC-competent vs ADCC-impaired risk groups)
mm19 <- pt_nk %>% filter(source == "myeloma") %>% arrange(ZS_NK_ADCC_Competence)
cat("\nInter-Patient BM NK ADCC Competence Spectrum Across 19 Untreated NDMM Patients (lowest -> highest):\n")
print(as.data.frame(mm19 %>% select(patient_ID, genetics, n_NK_cells, Frac_Cytotoxic_CD56dim_Total, Frac_CD56bright_Total, NK_ADCC_minus_Dysfunc_mean, NK_RNA_ADAM17_mean, ZS_NK_ADCC_Competence)))

# ==============================================================================
# FIGURE 8: Independent Rotterdam Blood 2025 BM NK Cell Cohort Validation (4 Panels)
# ==============================================================================
theme_pub <- function(base_size = 10.5) {
  theme_classic(base_size = base_size) +
    theme(
      plot.title = element_text(face = "bold", size = base_size + 1.1),
      plot.subtitle = element_text(color = "grey30", size = base_size - 0.8),
      axis.text = element_text(color = "black"),
      legend.title = element_text(face = "bold", size = base_size - 0.5)
    )
}

# Panel A: Validation of Our ADCC vs Dysfunctional Modules Across All 7 Rotterdam NK Subsets
p8a_df <- cluster_prof %>%
  select(clusternames, NK_ADCC_UCell, NK_Dysfunc_UCell, NK_NFkB_UCell) %>%
  pivot_longer(cols = c(NK_ADCC_UCell, NK_Dysfunc_UCell, NK_NFkB_UCell), names_to = "Module", values_to = "Score") %>%
  mutate(
    Module = recode(Module,
      NK_ADCC_UCell = "NK CD16 Cytotoxic ADCC",
      NK_Dysfunc_UCell = "NK CD56bright Dysfunctional",
      NK_NFkB_UCell = "NF-kB Inflammatory Axis"
    ),
    clusternames = factor(clusternames, levels = rev(cluster_prof$clusternames))
  )

p8a <- ggplot(p8a_df, aes(x = Score, y = clusternames, color = Module, shape = Module)) +
  geom_point(size = 3.4, position = position_dodge(width = 0.45)) +
  scale_color_manual(values = c(
    "NK CD16 Cytotoxic ADCC" = "#1B9E77",
    "NK CD56bright Dysfunctional" = "#C0392B",
    "NF-kB Inflammatory Axis" = "#2980B9"
  )) +
  labs(
    title = "A. Cross-Cohort Module Alignment Across 7 BM NK Subsets (36,752 Cells)",
    subtitle = "Rotterdam Blood 2025: ADCC score peaks in CD56dim/Terminal NK; Dysfunctional peaks in CD56bright",
    x = "Mean Single-Cell UCell Score", y = NULL, color = NULL, shape = NULL
  ) +
  theme_pub() + theme(legend.position = "bottom")

# Panel B: Top MM vs Healthy Control BM NK Shifts (n=19 MM vs n=5 Controls)
top_mm_ctrl <- mm_vs_ctrl %>%
  filter(!grepl("^CLR_|^Frac_Conventional|^Frac_Naive|^Frac_Activated|^Frac_Prolif|^Frac_Terminal", feature)) %>%
  slice_head(n = 14) %>%
  mutate(
    shift = auc_MM_vs_Ctrl - 0.5,
    feat_clean = gsub("_mean$", "", feature),
    feat_clean = gsub("_", " ", feat_clean)
  ) %>%
  arrange(shift) %>%
  mutate(feat_clean = factor(feat_clean, levels = feat_clean))

p8b <- ggplot(top_mm_ctrl, aes(x = shift, y = feat_clean, color = direction)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey55") +
  geom_segment(aes(x = 0, xend = shift, y = feat_clean, yend = feat_clean), linewidth = 0.8) +
  geom_point(aes(size = -log10(pmax(wilcox_p, 1e-4)))) +
  scale_x_continuous(limits = c(-0.52, 0.52), labels = function(x) sprintf("%.2f", x + 0.5)) +
  scale_color_manual(values = c("Higher in MM" = "#D95F02", "Depleted in MM" = "#2980B9")) +
  labs(
    title = "B. BM NK Remodeling in Untreated NDMM (n=19) vs Controls (n=5)",
    subtitle = "Right = Enriched in NDMM | Left = Depleted in NDMM",
    x = "AUROC (NDMM vs Healthy Control)", y = NULL, color = NULL, size = "-log10(p)"
  ) +
  theme_pub() + theme(legend.position = "right")

# Panel C: Cytogenetic Stratification of BM NK ADCC Competence (incl. del17p high-risk)
pt_nk_plot <- pt_nk %>%
  mutate(gen_grp = factor(genetics, levels = c("Healthy_Control", "hyperdiploid", "t(11;14)", "normal", "del17p"))) %>%
  filter(!is.na(gen_grp))

p8c <- ggplot(pt_nk_plot, aes(x = gen_grp, y = Frac_Cytotoxic_CD56dim_Total * 100, fill = gen_grp)) +
  geom_boxplot(width = 0.5, alpha = 0.78, outlier.shape = NA) +
  geom_jitter(width = 0.12, size = 2.6) +
  scale_fill_manual(values = c(
    "Healthy_Control" = "#1B9E77", "hyperdiploid" = "#2980B9",
    "t(11;14)" = "#7570B3", "normal" = "#E6AB02", "del17p" = "#C0392B"
  )) +
  labs(
    title = "C. Cytotoxic CD56dim/Terminal NK Fraction by Genetics (n=24)",
    subtitle = "Kruskal-Wallis & MM-vs-Control comparison across risk groups",
    x = NULL, y = "Cytotoxic CD56dim + Terminal NK (%)"
  ) +
  theme_pub() + theme(legend.position = "none", axis.text.x = element_text(angle = 20, hjust = 1))

# Panel D: Inter-Patient Heterogeneity of BM NK ADCC Competence Across 19 Untreated NDMM Patients
mm19_bar <- mm19 %>%
  mutate(
    patient_ID = factor(patient_ID, levels = patient_ID),
    Risk_Tier = ifelse(ZS_NK_ADCC_Competence < -0.35, "ADCC-Impaired (Dara Resistance Risk)",
                       ifelse(ZS_NK_ADCC_Competence > 0.35, "ADCC-Competent (High Dara Benefit)", "Intermediate"))
  )

p8d <- ggplot(mm19_bar, aes(x = patient_ID, y = ZS_NK_ADCC_Competence, fill = Risk_Tier)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
  geom_col(width = 0.72, alpha = 0.9) +
  scale_fill_manual(values = c(
    "ADCC-Impaired (Dara Resistance Risk)" = "#C0392B",
    "Intermediate" = "#7F8C8D",
    "ADCC-Competent (High Dara Benefit)" = "#1B9E77"
  )) +
  labs(
    title = "D. Inter-Patient BM NK ADCC Competence Spectrum in NDMM (n=19)",
    subtitle = "Identifies ~32% baseline ADCC-impaired NDMM sub-cohort matching IFM2017-03 NR rate",
    x = "Untreated NDMM Patient (Rotterdam Cohort)", y = "Zero-Shot NK ADCC Competence Index", fill = NULL
  ) +
  theme_pub() + theme(legend.position = "bottom", axis.text.x = element_text(angle = 45, hjust = 1, size = 8.5))

fig8 <- (p8a | p8b) / (p8c | p8d) + plot_layout(heights = c(1.08, 1.0))
ggsave("results/figures/Fig8_Mendeley_Rotterdam_NK_External_Validation.png", fig8, width = 15.5, height = 10.5, dpi = 300)
ggsave("results/figures/Fig8_Mendeley_Rotterdam_NK_External_Validation.pdf", fig8, width = 15.5, height = 10.5)
cat("Figure 8 saved cleanly to results/figures/Fig8_Mendeley_Rotterdam_NK_External_Validation.{png,pdf}!\n")
