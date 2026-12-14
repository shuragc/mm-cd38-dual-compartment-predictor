#!/usr/bin/env Rscript
# Full Bone Marrow Microenvironment + Tumor Dual-Compartment Single-Cell CITE-seq Analysis
# BioStudies S-BSST2098: MM_obj_20250308.rds (85,091 BM cells, 21 IFM2017-03 Dara-Len patients: 11 CR vs 10 NR)
# Includes:
#   1) 21-patient full-BM immune ecosystem extraction (NK, Myeloid cMo/CD16+Mo, CD4/CD8 T, B, CLR composition, 35-plex ADT)
#   2) Mechanistic cellular deconstruction of the Cross-Compartment Simpson's Paradox (MMPC vs T/NK vs Myeloid vs Bulk)
#   3) Strict patient-level LOPOCV (21-pt BME models + 14-pt True Dual-Compartment Tumor+BME fusion)
#   4) Publication-grade 4-panel Figure 6 (PNG 300 DPI + vector PDF)

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(UCell)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(glmnet)
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
})

rds_path <- "data/raw/biostudies_ifm/S-BSST2098/files/MM_obj_20250308.rds"
if (!file.exists(rds_path)) stop("MM_obj_20250308.rds not found.")

cat("Loading MM_obj_20250308.rds ...\n")
mm <- readRDS(rds_path)
cat("Loaded! Dim:", paste(dim(mm), collapse = " x "), "| Assays:", paste(Assays(mm), collapse = ", "), "\n")

md_raw <- mm@meta.data
keep_cells <- rownames(md_raw)[as.character(md_raw$Response) %in% c("CR", "NR")]
mm <- subset(mm, cells = keep_cells)
gc()

get_counts_mat <- function(obj, assay = "RNA") {
  m <- tryCatch(LayerData(obj, assay = assay, layer = "counts"), error = function(e) NULL)
  if (is.null(m)) m <- tryCatch(GetAssayData(obj, assay = assay, slot = "counts"), error = function(e) NULL)
  if (is.null(m)) m <- tryCatch(GetAssayData(obj, assay = assay, slot = "data"), error = function(e) NULL)
  m
}

rna <- get_counts_mat(mm, "RNA")
adt <- get_counts_mat(mm, "ADT")
meta_df <- mm@meta.data %>%
  tibble::rownames_to_column("cell_id") %>%
  transmute(
    cell_id,
    Patient = as.character(Patient),
    Response = as.character(Response),
    response_bin = ifelse(Response == "CR", 1L, 0L),
    Age = suppressWarnings(as.numeric(as.character(Age))),
    Gender = as.character(Gender),
    SCISS = as.character(SCISS),
    celltype = as.character(celltype),
    celltype_big = as.character(celltype_big)
  )
rm(mm); gc()

cat(sprintf("Retained %d cells across %d patients (CR=%d, NR=%d)\n",
            nrow(meta_df),
            n_distinct(meta_df$Patient),
            n_distinct(meta_df$Patient[meta_df$Response == "CR"]),
            n_distinct(meta_df$Patient[meta_df$Response == "NR"])))

# 1. Rank-based single-cell UCell scoring (zero cross-patient leakage)
gene_sets <- readRDS("results/features/all_cd38_gene_modules.rds")
bme_sets <- gene_sets[c(
  "NK_CD16_Cytotoxic_ADCC",
  "NK_CD56bright_Dysfunctional_Exhausted",
  "Myeloid_Phagocytosis_ADCP_Competent",
  "Myeloid_Inflammatory_Immunosuppressive",
  "Tcell_Exhaustion_And_CD38_Treg",
  "Tumor_NFkB_Inflammatory_Resistance",
  "CD38_Target_Positive_Regulators",
  "Proliferation_MYC_HighRisk",
  "Bench_Cheng_NFkB34",
  "ADCP_DontEatMe_Checkpoints"
)]

cat("Running rank-based UCell on", ncol(rna), "cells x", length(bme_sets), "modules (chunk.size=5000)...\n")
t0 <- Sys.time()
uc <- ScoreSignatures_UCell(rna, features = bme_sets, chunk.size = 5000, ncores = 1)
colnames(uc) <- sub("_UCell$", "", colnames(uc))
cat(sprintf("UCell finished in %.1f sec\n", as.numeric(difftime(Sys.time(), t0, units = "secs"))))

# 2. Extract key CP10K log1p RNA genes for cell-type paradox deconstruction
rna_sf <- 1e4 / pmax(Matrix::colSums(rna), 1)
get_rna_gene <- function(g) {
  if (!(g %in% rownames(rna))) return(rep(NA_real_, ncol(rna)))
  log1p(as.numeric(rna[g, ]) * rna_sf)
}
paradox_genes <- c("CD38", "NFKB2", "RELB", "NFKB1", "RELA", "FCGR3A", "S100A8", "CD47", "MKI67", "SDC1")
rna_gene_df <- as_tibble(lapply(setNames(paradox_genes, paste0("RNA_", paradox_genes)), get_rna_gene))

# 3. Extract key normalized ADT surface proteins (log1p CP1K)
adt_sf <- 1e3 / pmax(Matrix::colSums(adt), 1)
get_adt_pat <- function(pat) {
  h <- grep(pat, rownames(adt), value = TRUE)[1]
  if (is.na(h)) return(rep(NA_real_, ncol(adt)))
  log1p(as.numeric(adt[h, ]) * adt_sf)
}
adt_df <- tibble(
  ADT_CD16    = get_adt_pat("^CD16:"),
  ADT_CD56    = get_adt_pat("^CD56:"),
  ADT_CD38    = get_adt_pat("^CD38:"),
  ADT_CD14    = get_adt_pat("^CD14:"),
  ADT_CD11b   = get_adt_pat("^CD11b:"),
  ADT_CD11c   = get_adt_pat("^CD11c:"),
  ADT_HLADR   = get_adt_pat("^HLA-DR"),
  ADT_PD1     = get_adt_pat("^CD279:"),
  ADT_LAG3    = get_adt_pat("^LAG-3"),
  ADT_TIM3    = get_adt_pat("^Tim3"),
  ADT_CTLA4   = get_adt_pat("^CD152"),
  ADT_CD25    = get_adt_pat("^CD25:"),
  ADT_CD127   = get_adt_pat("^CD127"),
  ADT_CD27    = get_adt_pat("^CD27:"),
  ADT_CD28    = get_adt_pat("^CD28:"),
  ADT_CD161   = get_adt_pat("^CD161:"),
  ADT_CD45RA  = get_adt_pat("^CD45RA:"),
  ADT_CD45RO  = get_adt_pat("^CD45RO"),
  ADT_CCR7    = get_adt_pat("^CD197")
)

rm(rna, adt); gc()

full_cell <- bind_cols(meta_df, as_tibble(uc), rna_gene_df, adt_df)
rm(uc, rna_gene_df, adt_df); gc()

# Helper functions
calc_auc <- function(y, x) {
  ok <- !is.na(y) & !is.na(x)
  y <- y[ok]; x <- x[ok]
  n1 <- sum(y == 1); n0 <- sum(y == 0)
  if (n1 < 2 || n0 < 2) return(NA_real_)
  r <- rank(x)
  (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

boot_auc_ci <- function(y, prob, B = 1000, seed = 42) {
  set.seed(seed)
  n <- length(y)
  vals <- replicate(B, {
    idx <- sample.int(n, n, replace = TRUE)
    if (length(unique(y[idx])) < 2) return(NA_real_)
    calc_auc(y[idx], prob[idx])
  })
  quantile(vals, c(0.025, 0.975), na.rm = TRUE)
}

calc_auprc <- function(y, prob) {
  ord <- order(prob, decreasing = TRUE)
  y <- y[ord]
  tp <- cumsum(y == 1); fp <- cumsum(y == 0)
  prec <- tp / (tp + fp); rec <- tp / sum(y == 1)
  sum(diff(c(0, rec)) * prec)
}

# ==============================================================================
# PART 1: Tumor-Burden-Independent Immune Composition (CLR excluding MMPC)
# ==============================================================================
bme_cells <- full_cell %>% filter(!(celltype %in% c("MMPC", "nPC")))

comp_fine <- bme_cells %>%
  count(Patient, celltype) %>%
  complete(Patient, celltype, fill = list(n = 0L)) %>%
  group_by(Patient) %>%
  mutate(
    prop = (n + 0.5) / (sum(n) + 0.5 * n_distinct(celltype)),
    clr  = log(prop) - mean(log(prop))
  ) %>%
  ungroup()

comp_wide <- comp_fine %>%
  mutate(ct_clean = gsub("[^A-Za-z0-9]+", "_", celltype)) %>%
  select(Patient, ct_clean, clr) %>%
  pivot_wider(names_from = ct_clean, values_from = clr, names_prefix = "CLR_")

ratios_comp <- bme_cells %>%
  group_by(Patient) %>%
  summarise(
    n_BME_cells = n(),
    frac_NK_in_BME = mean(celltype == "NK"),
    frac_CD8_in_BME = mean(celltype == "CD8_T"),
    frac_CD4_in_BME = mean(celltype == "CD4_T"),
    frac_cMo_in_BME = mean(celltype == "cMo"),
    frac_CD16Mo_in_BME = mean(celltype == "CD16+ Mo"),
    frac_Myeloid_in_BME = mean(celltype_big == "Myeloid cells"),
    frac_TandNK_in_BME = mean(celltype_big == "T & NK"),
    Ratio_Lymph_to_Myeloid = log2((sum(celltype_big == "T & NK") + 1) / (sum(celltype_big == "Myeloid cells") + 1)),
    Ratio_CD16Mo_to_cMo = log2((sum(celltype == "CD16+ Mo") + 1) / (sum(celltype == "cMo") + 1)),
    Ratio_NK_to_Myeloid = log2((sum(celltype == "NK") + 1) / (sum(celltype_big == "Myeloid cells") + 1)),
    .groups = "drop"
  )

# ==============================================================================
# PART 2: Lineage-Specific Functional States (RNA UCell + Surface ADT)
# ==============================================================================
nk_feat <- full_cell %>%
  filter(celltype == "NK") %>%
  group_by(Patient) %>%
  summarise(
    n_NK = n(),
    NK_ADCC_UCell = mean(NK_CD16_Cytotoxic_ADCC, na.rm = TRUE),
    NK_Dysfunc_UCell = mean(NK_CD56bright_Dysfunctional_Exhausted, na.rm = TRUE),
    NK_ADCC_minus_Dysfunc = NK_ADCC_UCell - NK_Dysfunc_UCell,
    NK_NFkB_UCell = mean(Tumor_NFkB_Inflammatory_Resistance, na.rm = TRUE),
    NK_ChengNFkB34 = mean(Bench_Cheng_NFkB34, na.rm = TRUE),
    NK_ADT_CD16_mean = mean(ADT_CD16, na.rm = TRUE),
    NK_ADT_CD16_q90  = quantile(ADT_CD16, 0.90, na.rm = TRUE),
    NK_ADT_CD56_mean = mean(ADT_CD56, na.rm = TRUE),
    NK_ADT_CD16_minus_CD56 = mean(ADT_CD16 - ADT_CD56, na.rm = TRUE),
    NK_ADT_CD38_mean = mean(ADT_CD38, na.rm = TRUE),
    NK_ADT_TIM3_mean = mean(ADT_TIM3, na.rm = TRUE),
    NK_ADT_CD161_mean = mean(ADT_CD161, na.rm = TRUE),
    NK_pct_CD16hi = mean(ADT_CD16 > median(full_cell$ADT_CD16[full_cell$celltype == "NK"], na.rm = TRUE), na.rm = TRUE),
    .groups = "drop"
  )

mye_feat <- full_cell %>%
  filter(celltype_big == "Myeloid cells") %>%
  group_by(Patient) %>%
  summarise(
    n_Myeloid = n(),
    Mye_ADCP_UCell = mean(Myeloid_Phagocytosis_ADCP_Competent, na.rm = TRUE),
    Mye_Inflam_UCell = mean(Myeloid_Inflammatory_Immunosuppressive, na.rm = TRUE),
    Mye_ADCP_minus_Inflam = Mye_ADCP_UCell - Mye_Inflam_UCell,
    Mye_NFkB_UCell = mean(Tumor_NFkB_Inflammatory_Resistance, na.rm = TRUE),
    Mye_ChengNFkB34 = mean(Bench_Cheng_NFkB34, na.rm = TRUE),
    Mye_ADT_CD16_mean = mean(ADT_CD16, na.rm = TRUE),
    Mye_ADT_CD14_mean = mean(ADT_CD14, na.rm = TRUE),
    Mye_ADT_HLADR_mean = mean(ADT_HLADR, na.rm = TRUE),
    Mye_ADT_CD11b_mean = mean(ADT_CD11b, na.rm = TRUE),
    Mye_ADT_CD38_mean = mean(ADT_CD38, na.rm = TRUE),
    .groups = "drop"
  )

cd8_feat <- full_cell %>%
  filter(celltype == "CD8_T") %>%
  group_by(Patient) %>%
  summarise(
    n_CD8 = n(),
    CD8_Exhaust_UCell = mean(Tcell_Exhaustion_And_CD38_Treg, na.rm = TRUE),
    CD8_NFkB_UCell = mean(Tumor_NFkB_Inflammatory_Resistance, na.rm = TRUE),
    CD8_ChengNFkB34 = mean(Bench_Cheng_NFkB34, na.rm = TRUE),
    CD8_ADT_PD1_mean = mean(ADT_PD1, na.rm = TRUE),
    CD8_ADT_LAG3_mean = mean(ADT_LAG3, na.rm = TRUE),
    CD8_ADT_TIM3_mean = mean(ADT_TIM3, na.rm = TRUE),
    CD8_ADT_CD38_mean = mean(ADT_CD38, na.rm = TRUE),
    CD8_ADT_CD27_mean = mean(ADT_CD27, na.rm = TRUE),
    CD8_ADT_CD28_mean = mean(ADT_CD28, na.rm = TRUE),
    CD8_ADT_CD45RO_vs_RA = mean(ADT_CD45RO - ADT_CD45RA, na.rm = TRUE),
    .groups = "drop"
  )

cd4_feat <- full_cell %>%
  filter(celltype == "CD4_T") %>%
  group_by(Patient) %>%
  summarise(
    n_CD4 = n(),
    CD4_Exhaust_UCell = mean(Tcell_Exhaustion_And_CD38_Treg, na.rm = TRUE),
    CD4_NFkB_UCell = mean(Tumor_NFkB_Inflammatory_Resistance, na.rm = TRUE),
    CD4_ChengNFkB34 = mean(Bench_Cheng_NFkB34, na.rm = TRUE),
    CD4_ADT_CD25_mean = mean(ADT_CD25, na.rm = TRUE),
    CD4_ADT_CD38_mean = mean(ADT_CD38, na.rm = TRUE),
    CD4_ADT_PD1_mean = mean(ADT_PD1, na.rm = TRUE),
    CD4_ADT_CTLA4_mean = mean(ADT_CTLA4, na.rm = TRUE),
    CD4_ADT_CD127_mean = mean(ADT_CD127, na.rm = TRUE),
    CD4_Treg_CD25_minus_CD127 = mean(ADT_CD25 - ADT_CD127, na.rm = TRUE),
    .groups = "drop"
  )

pt_bme <- full_cell %>%
  group_by(Patient, Response, response_bin) %>%
  summarise(
    Age = first(Age),
    Gender = first(Gender),
    SCISS = first(SCISS),
    total_cells = n(),
    n_MMPC = sum(celltype == "MMPC"),
    pct_MMPC = mean(celltype == "MMPC"),
    .groups = "drop"
  ) %>%
  left_join(ratios_comp, by = "Patient") %>%
  left_join(comp_wide, by = "Patient") %>%
  left_join(nk_feat, by = "Patient") %>%
  left_join(mye_feat, by = "Patient") %>%
  left_join(cd8_feat, by = "Patient") %>%
  left_join(cd4_feat, by = "Patient")

write_csv(pt_bme, "data/processed/sbsst2098_full_bme_patient_features.csv")
cat(sprintf("Saved 21-patient Full-BM feature table: %d patients (CR=%d, NR=%d), %d columns\n",
            nrow(pt_bme), sum(pt_bme$response_bin == 1), sum(pt_bme$response_bin == 0), ncol(pt_bme)))

# Univariate screening across ALL BME features (21 patients: 11 CR vs 10 NR)
skip_cols <- c("Patient","Response","response_bin","Age","Gender","SCISS","total_cells","n_MMPC",
               "pct_MMPC","n_BME_cells","n_NK","n_Myeloid","n_CD8","n_CD4")
bme_test_cols <- setdiff(colnames(pt_bme), skip_cols)

bme_uni <- lapply(bme_test_cols, function(col) {
  v <- pt_bme[[col]]
  y <- pt_bme$response_bin
  if (sum(!is.na(v)) < 10) return(NULL)
  auc <- calc_auc(y, v)
  wp <- suppressWarnings(wilcox.test(v[y == 1], v[y == 0])$p.value)
  lineage <- case_when(
    grepl("^NK_", col) ~ "NK Cell",
    grepl("^Mye_", col) ~ "Myeloid",
    grepl("^CD8_", col) ~ "CD8 T Cell",
    grepl("^CD4_", col) ~ "CD4 T Cell",
    TRUE ~ "BM Composition"
  )
  tibble(
    feature = col,
    lineage = lineage,
    mean_CR = round(mean(v[y == 1], na.rm = TRUE), 4),
    mean_NR = round(mean(v[y == 0], na.rm = TRUE), 4),
    auc_CR_vs_NR = round(auc, 4),
    abs_auc = round(max(auc, 1 - auc), 4),
    direction = ifelse(auc >= 0.5, "Higher in CR", "Higher in NR"),
    wilcox_p = wp
  )
}) %>% bind_rows() %>%
  mutate(fdr = p.adjust(wilcox_p, method = "BH")) %>%
  arrange(desc(abs_auc), wilcox_p)

write_csv(bme_uni, "results/features/sbsst2098_full_bme_univariate_screening.csv")
cat("\nTop 20 Full-BM Immune Microenvironment Univariate Predictors (n=21: 11 CR vs 10 NR):\n")
print(as.data.frame(head(bme_uni, 20)))

# ==============================================================================
# PART 3: Mechanistic Cellular Deconstruction of the Cross-Compartment Simpson's Paradox
# ==============================================================================
cat("\nRunning Cell-Type-Resolved Deconstruction of the Simpson's Paradox...\n")
paradox_features <- c(
  "RNA_CD38", "RNA_NFKB2", "RNA_RELB", "RNA_NFKB1", "RNA_RELA",
  "RNA_S100A8", "RNA_FCGR3A", "RNA_CD47", "RNA_MKI67",
  "Bench_Cheng_NFkB34", "Tumor_NFkB_Inflammatory_Resistance",
  "Proliferation_MYC_HighRisk", "CD38_Target_Positive_Regulators"
)

comp_groups <- list(
  "MMPC (Tumor)"      = full_cell %>% filter(celltype == "MMPC"),
  "CD4 T"             = full_cell %>% filter(celltype == "CD4_T"),
  "CD8 T"             = full_cell %>% filter(celltype == "CD8_T"),
  "NK Cells"          = full_cell %>% filter(celltype == "NK"),
  "Myeloid"           = full_cell %>% filter(celltype_big == "Myeloid cells"),
  "B Cells"           = full_cell %>% filter(celltype_big == "B cells"),
  "All-BM Pseudobulk" = full_cell
)

paradox_rows <- list()
for (cname in names(comp_groups)) {
  sub_df <- comp_groups[[cname]]
  pt_agg <- sub_df %>%
    group_by(Patient, response_bin) %>%
    summarise(across(all_of(paradox_features), ~ mean(.x, na.rm = TRUE)),
              n_cells_ct = n(), .groups = "drop") %>%
    filter(n_cells_ct >= 10)
  for (f in paradox_features) {
    auc <- calc_auc(pt_agg$response_bin, pt_agg[[f]])
    wp <- tryCatch(suppressWarnings(wilcox.test(pt_agg[[f]][pt_agg$response_bin == 1],
                                                pt_agg[[f]][pt_agg$response_bin == 0])$p.value),
                   error = function(e) NA_real_)
    paradox_rows[[paste0(cname, "__", f)]] <- tibble(
      compartment = cname,
      feature = f,
      n_patients = nrow(pt_agg),
      mean_CR = round(mean(pt_agg[[f]][pt_agg$response_bin == 1], na.rm = TRUE), 4),
      mean_NR = round(mean(pt_agg[[f]][pt_agg$response_bin == 0], na.rm = TRUE), 4),
      auc_CR_vs_NR = round(auc, 4),
      wilcox_p = signif(wp, 3)
    )
  }
}

# Append Unsorted Whole-BM Bulk (TPM_values.csv, n=43) for direct side-by-side comparison!
if (file.exists("results/features/sbsst2098_bulk_univariate_screening.csv")) {
  bulk_uni <- read_csv("results/features/sbsst2098_bulk_univariate_screening.csv", show_col_types = FALSE)
  map_bulk <- c(
    "RNA_CD38" = "Gene_CD38", "RNA_NFKB2" = "Gene_NFKB2", "RNA_RELB" = "Gene_RELB",
    "RNA_NFKB1" = "Gene_NFKB1", "RNA_RELA" = "Gene_RELA", "RNA_S100A8" = "Gene_S100A8",
    "RNA_FCGR3A" = "Gene_FCGR3A", "RNA_CD47" = "Gene_CD47",
    "Bench_Cheng_NFkB34" = "Bench_Cheng_NFkB34",
    "Tumor_NFkB_Inflammatory_Resistance" = "Tumor_NFkB_Inflammatory_Resistance",
    "Proliferation_MYC_HighRisk" = "Proliferation_MYC_HighRisk",
    "CD38_Target_Positive_Regulators" = "CD38_Target_Positive_Regulators"
  )
  for (f in names(map_bulk)) {
    hit <- bulk_uni %>% filter(feature == map_bulk[[f]])
    if (nrow(hit) == 1) {
      paradox_rows[[paste0("Bulk__", f)]] <- tibble(
        compartment = "Whole-BM Bulk (n=43)",
        feature = f,
        n_patients = 43L,
        mean_CR = round(hit$mean_Resp, 4),
        mean_NR = round(hit$mean_NR, 4),
        auc_CR_vs_NR = round(hit$auc_Resp_vs_NR, 4),
        wilcox_p = signif(hit$wilcox_p, 3)
      )
    }
  }
}

paradox_tbl <- bind_rows(paradox_rows)
write_csv(paradox_tbl, "results/features/sbsst2098_celltype_paradox_deconstruction.csv")
cat("\nCellular Deconstruction of Key Paradox Features (AUC > 0.5 = Higher in CR, < 0.5 = Higher in NR):\n")
print(as.data.frame(
  paradox_tbl %>%
    filter(feature %in% c("RNA_NFKB2","RNA_RELB","Bench_Cheng_NFkB34","Tumor_NFkB_Inflammatory_Resistance","Proliferation_MYC_HighRisk","RNA_CD38")) %>%
    select(feature, compartment, auc_CR_vs_NR) %>%
    pivot_wider(names_from = compartment, values_from = auc_CR_vs_NR)
))

# ==============================================================================
# PART 4: Strict Patient-Level LOPOCV (21-pt BME + 14-pt True Dual-Compartment)
# ==============================================================================
run_lopo <- function(df, cols, alpha = 0) {
  X <- as.matrix(df[, cols, drop = FALSE])
  y <- df$response_bin
  n <- nrow(X)
  oof <- rep(NA_real_, n)
  for (i in seq_len(n)) {
    tr <- setdiff(seq_len(n), i)
    X_tr <- X[tr, , drop = FALSE]; X_te <- X[i, , drop = FALSE]
    meds <- apply(X_tr, 2, median, na.rm = TRUE); meds[!is.finite(meds)] <- 0
    for (j in seq_len(ncol(X_tr))) {
      X_tr[is.na(X_tr[, j]), j] <- meds[j]
      X_te[is.na(X_te[, j]), j] <- meds[j]
    }
    mu <- colMeans(X_tr); sdv <- apply(X_tr, 2, sd); sdv[is.na(sdv) | sdv == 0] <- 1
    X_tr_s <- scale(X_tr, mu, sdv); X_te_s <- scale(X_te, mu, sdv)
    if (ncol(X_tr_s) == 1) {
      f <- suppressWarnings(glm(y ~ ., data = data.frame(y = y[tr], X_tr_s), family = binomial()))
      oof[i] <- as.numeric(predict(f, newdata = data.frame(X_te_s), type = "response"))
    } else {
      set.seed(100 + i)
      nf <- min(5, sum(y[tr] == 1), sum(y[tr] == 0))
      nf <- max(3, nf)
      cf <- tryCatch(
        cv.glmnet(X_tr_s, y[tr], family = "binomial", alpha = alpha, nfolds = nf, standardize = FALSE),
        error = function(e) glmnet(X_tr_s, y[tr], family = "binomial", alpha = alpha, lambda = 0.5, standardize = FALSE)
      )
      oof[i] <- if (inherits(cf, "cv.glmnet")) {
        as.numeric(predict(cf, newx = X_te_s, s = "lambda.min", type = "response"))
      } else {
        as.numeric(predict(cf, newx = X_te_s, type = "response"))
      }
    }
  }
  auc <- calc_auc(y, oof)
  ci <- boot_auc_ci(y, oof, B = 1000)
  list(
    oof = oof,
    metrics = tibble(
      n_patients = n, n_pos = sum(y == 1), n_neg = sum(y == 0),
      lopocv_auc = round(auc, 4),
      auc_ci_low = round(unname(ci[1]), 4),
      auc_ci_high = round(unname(ci[2]), 4),
      lopocv_auprc = round(calc_auprc(y, oof), 4),
      lopocv_brier = round(mean((y - oof)^2), 4)
    )
  )
}

# Zero-shot training-free BME Competence Index
z_safe <- function(x) { s <- sd(x, na.rm = TRUE); if (is.na(s) || s == 0) rep(0, length(x)) else as.numeric((x - mean(x, na.rm = TRUE)) / s) }
pt_bme <- pt_bme %>%
  mutate(
    ZS_BME_Competence_Index = (
      z_safe(NK_ADCC_UCell) + z_safe(NK_ADT_CD16_mean) + z_safe(Ratio_Lymph_to_Myeloid) -
      z_safe(Mye_Inflam_UCell) - z_safe(CD8_Exhaust_UCell)
    ) / 5
  )
zs_bme_auc <- calc_auc(pt_bme$response_bin, pt_bme$ZS_BME_Competence_Index)
zs_bme_ci  <- boot_auc_ci(pt_bme$response_bin, pt_bme$ZS_BME_Competence_Index)
cat(sprintf("\nZero-Shot Training-Free BME Competence Index (n=21): AUROC = %.4f (95%% CI %.4f-%.4f)\n",
            zs_bme_auc, zs_bme_ci[1], zs_bme_ci[2]))

bme_models <- list(
  BME_CLR_Composition       = list(cols = c("Ratio_Lymph_to_Myeloid","Ratio_CD16Mo_to_cMo","Ratio_NK_to_Myeloid","CLR_NK","CLR_CD8_T","CLR_CD4_T","CLR_cMo","CLR_CD16_Mo"), alpha = 0),
  BME_NK_CD16_ADT_Only      = list(cols = c("NK_ADT_CD16_mean"), alpha = 0),
  BME_NK_RNA_plus_ADT       = list(cols = c("NK_ADCC_UCell","NK_Dysfunc_UCell","NK_ADT_CD16_mean","NK_ADT_CD16_minus_CD56","NK_ADT_CD38_mean","NK_NFkB_UCell"), alpha = 0),
  BME_Myeloid_RNA_plus_ADT  = list(cols = c("Mye_ADCP_UCell","Mye_Inflam_UCell","Mye_ADCP_minus_Inflam","Mye_NFkB_UCell","Mye_ADT_CD16_mean","Mye_ADT_HLADR_mean"), alpha = 0),
  BME_Tcell_RNA_plus_ADT    = list(cols = c("CD8_Exhaust_UCell","CD8_ADT_PD1_mean","CD8_ADT_LAG3_mean","CD8_ADT_CD38_mean","CD8_NFkB_UCell","CD4_Treg_CD25_minus_CD127","CD4_ADT_CD38_mean","CD4_NFkB_UCell"), alpha = 0),
  BME_PanImmune_NFkB_Axis   = list(cols = c("NK_NFkB_UCell","Mye_NFkB_UCell","CD8_NFkB_UCell","CD4_NFkB_UCell","NK_ChengNFkB34","Mye_ChengNFkB34","CD8_ChengNFkB34","CD4_ChengNFkB34"), alpha = 0),
  BME_Full_Ecosystem_Ridge  = list(cols = c("Ratio_Lymph_to_Myeloid","Ratio_CD16Mo_to_cMo","NK_ADCC_UCell","NK_Dysfunc_UCell","NK_ADT_CD16_mean","NK_ADT_CD38_mean","NK_NFkB_UCell",
                                            "Mye_ADCP_UCell","Mye_Inflam_UCell","Mye_NFkB_UCell","Mye_ADT_CD16_mean","Mye_ADT_HLADR_mean",
                                            "CD8_Exhaust_UCell","CD8_ADT_PD1_mean","CD8_ADT_CD38_mean","CD8_NFkB_UCell","CD4_Treg_CD25_minus_CD127","CD4_NFkB_UCell"), alpha = 0),
  BME_Full_Ecosystem_ENet   = list(cols = c("Ratio_Lymph_to_Myeloid","Ratio_CD16Mo_to_cMo","NK_ADCC_UCell","NK_Dysfunc_UCell","NK_ADT_CD16_mean","NK_ADT_CD38_mean","NK_NFkB_UCell",
                                            "Mye_ADCP_UCell","Mye_Inflam_UCell","Mye_NFkB_UCell","Mye_ADT_CD16_mean","Mye_ADT_HLADR_mean",
                                            "CD8_Exhaust_UCell","CD8_ADT_PD1_mean","CD8_ADT_CD38_mean","CD8_NFkB_UCell","CD4_Treg_CD25_minus_CD127","CD4_NFkB_UCell"), alpha = 0.5)
)

bme_res_rows <- lapply(names(bme_models), function(mn) {
  sp <- bme_models[[mn]]
  cols <- intersect(sp$cols, colnames(pt_bme))
  r <- run_lopo(pt_bme, cols, alpha = sp$alpha)
  r$metrics %>% mutate(cohort = "Full_BME_21pt", model = mn, n_features = length(cols)) %>%
    select(cohort, model, n_features, everything())
})

# Add zero-shot row
bme_res_rows[["BME_ZeroShot_Competence"]] <- tibble(
  cohort = "Full_BME_21pt", model = "BME_ZeroShot_Competence", n_features = 5L,
  n_patients = nrow(pt_bme), n_pos = sum(pt_bme$response_bin == 1), n_neg = sum(pt_bme$response_bin == 0),
  lopocv_auc = round(zs_bme_auc, 4), auc_ci_low = round(unname(zs_bme_ci[1]), 4), auc_ci_high = round(unname(zs_bme_ci[2]), 4),
  lopocv_auprc = round(calc_auprc(pt_bme$response_bin, pt_bme$ZS_BME_Competence_Index), 4),
  lopocv_brier = NA_real_
)

bme_res_21 <- bind_rows(bme_res_rows) %>% arrange(desc(lopocv_auc))

# True Dual-Compartment Single-Cell Fusion on 14 Paired Patients (MMPC + Full BME)
dual_res_14 <- tibble()
if (file.exists("data/processed/sbsst2098_mmpc_patient_features.csv")) {
  mmpc_pt <- read_csv("data/processed/sbsst2098_mmpc_patient_features.csv", show_col_types = FALSE)
  paired14 <- mmpc_pt %>%
    inner_join(pt_bme %>% select(-Response, -response_bin, -Age, -Gender, -SCISS), by = "Patient")
  cat(sprintf("\nTrue Single-Cell Dual-Compartment (MMPC + BME) Matched Patients: n=%d (CR=%d, NR=%d)\n",
              nrow(paired14), sum(paired14$response_bin == 1), sum(paired14$response_bin == 0)))
  write_csv(paired14, "data/processed/sbsst2098_dual14_mmpc_plus_bme.csv")

  tumor_cols14 <- intersect(c(
    "CD38_Target_Positive_Regulators__q90","ADCP_DontEatMe_Checkpoints__mean",
    "Tumor_NFkB_Inflammatory_Resistance__q90","UPR_ProteinFolding_KYDAR_Resistance__q90",
    "OXPHOS_Mitochondrial_Hypoxia__q90","Proliferation_MYC_HighRisk__mean",
    "Isatuximab_1q_FOXM1_DirectDeath_Axis__q90","Causal_CD38_Priming_Up__mean"
  ), colnames(paired14))

  bme_cols14 <- intersect(c(
    "Ratio_Lymph_to_Myeloid","Ratio_CD16Mo_to_cMo","NK_ADCC_UCell","NK_ADT_CD16_mean",
    "NK_NFkB_UCell","Mye_Inflam_UCell","Mye_NFkB_UCell","CD8_Exhaust_UCell","CD8_NFkB_UCell","CD4_NFkB_UCell"
  ), colnames(paired14))

  dual14_specs <- list(
    Dual14_Tumor_Subclone_Only = tumor_cols14,
    Dual14_BME_Immune_Only     = bme_cols14,
    Dual14_Combined_Tumor_BME  = unique(c(tumor_cols14, bme_cols14))
  )
  dual_res_14 <- lapply(names(dual14_specs), function(mn) {
    r <- run_lopo(paired14, dual14_specs[[mn]], alpha = 0)
    r$metrics %>% mutate(cohort = "Dual_MMPC_BME_14pt", model = mn, n_features = length(dual14_specs[[mn]])) %>%
      select(cohort, model, n_features, everything())
  }) %>% bind_rows() %>% arrange(desc(lopocv_auc))
}

all_bme_bench <- bind_rows(bme_res_21, dual_res_14)
write_csv(all_bme_bench, "results/models/sbsst2098_full_bme_lopocv_benchmark.csv")
cat("\nFull-BM Immune (n=21) & Dual-Compartment (n=14) Strict LOPOCV Benchmark:\n")
print(as.data.frame(all_bme_bench))

# ==============================================================================
# PART 5: Publication-Grade 4-Panel Figure 6
# ==============================================================================
theme_pub <- function(base_size = 10.5) {
  theme_classic(base_size = base_size) +
    theme(
      plot.title = element_text(face = "bold", size = base_size + 1.2),
      plot.subtitle = element_text(color = "grey30", size = base_size - 0.8),
      axis.text = element_text(color = "black"),
      legend.title = element_text(face = "bold", size = base_size - 0.5)
    )
}

# Panel A: Top 16 BME Univariate Predictors across 21 patients (11 CR vs 10 NR)
top_bme_uni <- bme_uni %>%
  slice_head(n = 16) %>%
  mutate(
    signed_shift = auc_CR_vs_NR - 0.5,
    feat_clean = gsub("_", " ", feature)
  ) %>%
  arrange(signed_shift) %>%
  mutate(feat_clean = factor(feat_clean, levels = feat_clean))

p6a <- ggplot(top_bme_uni, aes(x = signed_shift, y = feat_clean, color = lineage)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey55") +
  geom_segment(aes(x = 0, xend = signed_shift, y = feat_clean, yend = feat_clean), linewidth = 0.8) +
  geom_point(aes(size = -log10(pmax(wilcox_p, 1e-4)))) +
  scale_x_continuous(limits = c(-0.48, 0.48), labels = function(x) sprintf("%.2f", x + 0.5)) +
  scale_color_manual(values = c(
    "NK Cell" = "#1B9E77", "Myeloid" = "#D95F02",
    "CD8 T Cell" = "#2980B9", "CD4 T Cell" = "#7570B3", "BM Composition" = "#E7298A"
  )) +
  labs(
    title = "A. Full-BM Single-Cell Immune Predictors (n=21: 11 CR vs 10 NR)",
    subtitle = "Right = Higher in CR | Left = Higher in NR (85,091 BM cells, RNA + 35-plex ADT)",
    x = "Univariate AUROC (CR vs NR)", y = NULL, color = "Lineage", size = "-log10(p)"
  ) +
  theme_pub() + theme(legend.position = "right")

# Panel B: Cellular Deconstruction Heatmap of Cross-Compartment Simpson's Paradox
hm_feats <- c("RNA_NFKB2", "RNA_RELB", "Bench_Cheng_NFkB34", "Tumor_NFkB_Inflammatory_Resistance",
              "Proliferation_MYC_HighRisk", "RNA_CD38", "RNA_S100A8", "RNA_FCGR3A")
hm_comps <- c("MMPC (Tumor)", "CD4 T", "CD8 T", "NK Cells", "Myeloid", "B Cells", "All-BM Pseudobulk", "Whole-BM Bulk (n=43)")

hm_df <- paradox_tbl %>%
  filter(feature %in% hm_feats, compartment %in% hm_comps) %>%
  mutate(
    compartment = factor(compartment, levels = hm_comps),
    feat_label = recode(feature,
      RNA_NFKB2 = "NFKB2 (RNA)",
      RNA_RELB = "RELB (RNA)",
      Bench_Cheng_NFkB34 = "Cheng NF-kB34",
      Tumor_NFkB_Inflammatory_Resistance = "NF-kB Resistance",
      Proliferation_MYC_HighRisk = "Proliferation / MYC",
      RNA_CD38 = "CD38 (RNA)",
      RNA_S100A8 = "S100A8 (RNA)",
      RNA_FCGR3A = "FCGR3A / CD16 (RNA)"
    ),
    feat_label = factor(feat_label, levels = rev(c(
      "NFKB2 (RNA)", "RELB (RNA)", "Cheng NF-kB34", "NF-kB Resistance",
      "Proliferation / MYC", "CD38 (RNA)", "FCGR3A / CD16 (RNA)", "S100A8 (RNA)"
    )))
  )

p6b <- ggplot(hm_df, aes(x = compartment, y = feat_label, fill = auc_CR_vs_NR)) +
  geom_tile(color = "white", linewidth = 0.6) +
  geom_text(aes(label = sprintf("%.2f", auc_CR_vs_NR)), size = 2.8,
            color = ifelse(abs(hm_df$auc_CR_vs_NR - 0.5) > 0.22, "white", "black")) +
  scale_fill_gradient2(low = "#C0392B", mid = "#F7F7F7", high = "#1B9E77", midpoint = 0.5, limits = c(0, 1)) +
  labs(
    title = "B. Mechanistic Resolution of the Cross-Compartment Simpson's Paradox",
    subtitle = "Green (>0.5) = Higher in CR | Red (<0.5) = Higher in NR (Opposite signs in MMPC vs Whole-BM!)",
    x = NULL, y = NULL, fill = "AUC\n(CR vs NR)"
  ) +
  theme_pub() +
  theme(axis.text.x = element_text(angle = 30, hjust = 1, size = 8.5))

# Panel C: Top BME Feature Boxplot + NK Surface CD16 Comparison
top_feat_name <- bme_uni$feature[1]
top_feat_p    <- bme_uni$wilcox_p[1]
top_feat_auc  <- bme_uni$abs_auc[1]

p6c <- ggplot(pt_bme, aes(x = Response, y = .data[[top_feat_name]], fill = Response)) +
  geom_boxplot(width = 0.45, alpha = 0.75, outlier.shape = NA) +
  geom_jitter(width = 0.12, size = 2.6) +
  scale_fill_manual(values = c("CR" = "#1B9E77", "NR" = "#D95F02")) +
  labs(
    title = sprintf("C. Top Immune Microenvironment Feature (n=%d)", nrow(pt_bme)),
    subtitle = sprintf("%s | |AUC| = %.3f, Wilcoxon p = %.4f",
                       gsub("_", " ", top_feat_name), top_feat_auc, top_feat_p),
    x = "IFM2017-03 Clinical Response",
    y = gsub("_", " ", top_feat_name)
  ) +
  theme_pub() + theme(legend.position = "none")

# Panel D: Strict LOPOCV Benchmark (21-pt BME + 14-pt Dual Fusion)
plot_bench <- all_bme_bench %>%
  mutate(
    model_clean = gsub("_", " ", model),
    grp = ifelse(cohort == "Dual_MMPC_BME_14pt", "14-pt Paired MMPC + BME", "21-pt Full-BM Immune (BME)")
  )

p6d <- ggplot(plot_bench, aes(x = lopocv_auc, y = reorder(model_clean, lopocv_auc), fill = grp)) +
  geom_vline(xintercept = 0.5, linetype = "dashed", color = "grey60") +
  geom_col(width = 0.65, alpha = 0.9) +
  geom_errorbarh(aes(xmin = auc_ci_low, xmax = auc_ci_high), height = 0.22, color = "grey25", linewidth = 0.45) +
  geom_text(aes(label = sprintf("%.3f", lopocv_auc), x = pmin(auc_ci_high + 0.02, 1.03)), hjust = 0, size = 2.9) +
  scale_fill_manual(values = c("14-pt Paired MMPC + BME" = "#8E44AD", "21-pt Full-BM Immune (BME)" = "#2980B9")) +
  scale_x_continuous(limits = c(0, 1.15), breaks = seq(0, 1, 0.25)) +
  labs(
    title = "D. Strict LOPOCV: 21-pt Full-BM Immune & 14-pt Dual Fusion",
    subtitle = "Bootstrap 95% CI error bars (Zero cross-patient leakage)",
    x = "LOPOCV AUROC", y = NULL, fill = NULL
  ) +
  theme_pub() + theme(legend.position = "bottom")

fig6 <- (p6a | p6b) / (p6c | p6d) + plot_layout(heights = c(1.15, 1.0))
ggsave("results/figures/Fig6_Full_BME_SingleCell_DualCompartment.png", fig6, width = 15, height = 10.5, dpi = 300)
ggsave("results/figures/Fig6_Full_BME_SingleCell_DualCompartment.pdf", fig6, width = 15, height = 10.5)
cat("Figure 6 saved cleanly to results/figures/Fig6_Full_BME_SingleCell_DualCompartment.{png,pdf}!\n")
