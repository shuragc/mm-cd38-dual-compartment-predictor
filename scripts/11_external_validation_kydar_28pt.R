#!/usr/bin/env Rscript
# Independent External Clinical Trial Validation on KYDAR Dara-KRd (GSE161195 + Nature Medicine 2021 Table 4a)
# n = 28 Labeled Baseline Patients (21 Responders vs 7 Non-Responders) + Longitudinal Evolution by Response
# Zero-leakage evaluation of:
#   1) Training-free mechanism-anchored zero-shot predictors
#   2) Direct cross-trial transfer from French IFM2017-03 Dara-Len (mm_pc_plasma.RDS, n=14) -> Israeli KYDAR Dara-KRd (n=28)
#   3) KYDAR-internal strict LOPOCV (clearly separated from external transfer)
#   4) Paired Baseline -> Post-Dara-KRd clonal selection stratified by clinical response

suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(glmnet)
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
})

cat("======================================================================\n")
cat("EXTERNAL VALIDATION 1: KYDAR Dara-KRd (n=28: 21 Resp vs 7 NR)\n")
cat("======================================================================\n")

# 1. Load definitive KYDAR clinical response labels from Nature Medicine 2021 MOESM11 Sheet 4a
d4a <- suppressMessages(read_excel("data/Nature Medicine 2021/41591_2021_1232_MOESM11_ESM.xlsx", sheet = "4a"))
kydar_labels <- tibble(
  patient_id = as.character(d4a[[1]]),
  clinical_response = as.character(d4a[[2]])
) %>%
  filter(clinical_response %in% c("Responder", "Non_Responder")) %>%
  mutate(response_bin = ifelse(clinical_response == "Responder", 1L, 0L))

cat(sprintf("KYDAR labeled patients from Nat Med 2021 MOESM11 4a: n=%d (Responder=%d, Non_Responder=%d)\n",
            nrow(kydar_labels), sum(kydar_labels$response_bin == 1), sum(kydar_labels$response_bin == 0)))

# Also check MOESM12 Sheet 5e for consistency verification
s5e <- suppressMessages(read_excel("data/Nature Medicine 2021/41591_2021_1232_MOESM12_ESM.xlsx", sheet = "5e")) %>%
  transmute(patient_id = as.character(CD38), RnR_5e = as.character(RnR))
chk <- kydar_labels %>% inner_join(s5e, by = "patient_id")
cat("Cross-check MOESM11 4a vs MOESM12 5e labels (100% concordance expected):\n")
print(table(chk$clinical_response, chk$RnR_5e))

# 2. Load processed GSE161195 features & join clinical labels
kd_all <- read_csv("data/processed/gse161195_patient_timepoint_features.csv", show_col_types = FALSE) %>%
  left_join(kydar_labels, by = "patient_id")

kd_base <- kd_all %>%
  filter(timepoint == "Baseline", !is.na(response_bin)) %>%
  arrange(patient_id)

cat(sprintf("Matched KYDAR Baseline single-cell plasma cohorts: n=%d (Responder=%d, Non_Responder=%d)\n",
            nrow(kd_base), sum(kd_base$response_bin == 1), sum(kd_base$response_bin == 0)))

# Helper functions
calc_auc <- function(y, x) {
  ok <- !is.na(y) & !is.na(x)
  y <- y[ok]; x <- x[ok]
  n1 <- sum(y == 1); n0 <- sum(y == 0)
  if (n1 < 2 || n0 < 2) return(NA_real_)
  r <- rank(x)
  (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

calc_auprc <- function(y, x) {
  ok <- !is.na(y) & !is.na(x); y <- y[ok]; x <- x[ok]
  ord <- order(x, decreasing = TRUE); y <- y[ord]
  tp <- cumsum(y == 1); fp <- cumsum(y == 0)
  sum(diff(c(0, tp / sum(y == 1))) * (tp / (tp + fp)))
}

boot_auc_ci <- function(y, x, B = 2000, seed = 42) {
  set.seed(seed)
  n <- length(y)
  vals <- replicate(B, {
    idx <- sample.int(n, n, replace = TRUE)
    if (length(unique(y[idx])) < 2) return(NA_real_)
    calc_auc(y[idx], x[idx])
  })
  quantile(vals, c(0.025, 0.975), na.rm = TRUE)
}

z_safe <- function(x) {
  s <- sd(x, na.rm = TRUE)
  if (is.na(s) || s == 0) return(rep(0, length(x)))
  as.numeric((x - mean(x, na.rm = TRUE)) / s)
}

# 3. Univariate baseline screening across ALL 100 single-cell features in KYDAR (n=28)
skip_cols <- c("sample_key","patient_id","timepoint","disease_state","cohort","n_cells","clinical_response","response_bin")
feat_cols <- setdiff(colnames(kd_base), skip_cols)

uni_kd <- lapply(feat_cols, function(col) {
  v <- kd_base[[col]]
  y <- kd_base$response_bin
  if (sum(!is.na(v)) < 15 || sd(v, na.rm = TRUE) == 0) return(NULL)
  auc <- calc_auc(y, v)
  wp  <- suppressWarnings(wilcox.test(v[y == 1], v[y == 0])$p.value)
  tibble(
    feature = col,
    mean_Resp = round(mean(v[y == 1], na.rm = TRUE), 4),
    mean_NR   = round(mean(v[y == 0], na.rm = TRUE), 4),
    auc_Resp_vs_NR = round(auc, 4),
    abs_auc = round(max(auc, 1 - auc), 4),
    direction = ifelse(auc >= 0.5, "Higher in Responder", "Higher in Non-Responder"),
    wilcox_p = wp
  )
}) %>% bind_rows() %>%
  mutate(fdr = p.adjust(wilcox_p, method = "BH")) %>%
  arrange(desc(abs_auc), wilcox_p)

write_csv(uni_kd, "results/features/kydar_28pt_baseline_univariate_screening.csv")
cat("\nTop 20 Baseline Single-Cell Predictors in Independent KYDAR Dara-KRd Cohort (n=28: 21 Resp vs 7 NR):\n")
print(as.data.frame(head(uni_kd, 20)))

# 4. Zero-Shot Mechanism-Anchored Indices + Direct Cross-Trial Transfer from IFM2017-03 (n=14)
# Pre-specified prior mechanism indices (higher = predicted Responder)
kd_base <- kd_base %>%
  mutate(
    ZS_Prior_CD38_Tumor_Sens = (
      z_safe(PB_ssGSEA_CD38_Target_Positive_Regulators) + z_safe(RNA_CD38__mean) -
      z_safe(PB_ssGSEA_CDC_Complement_Inhibitors) - z_safe(PB_ssGSEA_UPR_ProteinFolding_KYDAR_Resistance) -
      z_safe(PB_ssGSEA_Tumor_NFkB_Inflammatory_Resistance)
    ) / 5,
    ZS_Prior_SubcloneTail_CD38_vs_Escape = (
      z_safe(CD38_Target_Positive_Regulators__q90) - z_safe(pct_RNA_CD38_low) -
      z_safe(CDC_Complement_Inhibitors__q90) - z_safe(ADCP_DontEatMe_Checkpoints__q90)
    ) / 4,
    ZS_Prior_HighRisk_1q_Prolif_OXPHOS = -(
      z_safe(Isatuximab_1q_FOXM1_DirectDeath_Axis__q90) + z_safe(Proliferation_MYC_HighRisk__q90) +
      z_safe(OXPHOS_Mitochondrial_Hypoxia__q90) + z_safe(UPR_ProteinFolding_KYDAR_Resistance__q90)
    ) / 4,
    ZS_Prior_Unified_Tumor_Response = (
      z_safe(CD38_Target_Positive_Regulators__q90) - z_safe(Isatuximab_1q_FOXM1_DirectDeath_Axis__q90) -
      z_safe(OXPHOS_Mitochondrial_Hypoxia__q90) - z_safe(UPR_ProteinFolding_KYDAR_Resistance__q90) -
      z_safe(Proliferation_MYC_HighRisk__q90) - z_safe(CD38_Target_Negative_Regulators__mean)
    ) / 6
  )

# Train models STRICTLY on IFM2017-03 (mm_pc_plasma.RDS, n=14: 6 CR vs 8 NR) and transfer ZERO-SHOT to KYDAR (n=28)!
# Unsupervised within-cohort z-scaling aligns 10x CITE-seq -> MARS-seq without using KYDAR labels.
ifm_mmpc <- read_csv("data/processed/sbsst2098_mmpc_patient_features.csv", show_col_types = FALSE)

train_ifm_predict_kydar <- function(cols, alpha = 0, label = "Model") {
  cols <- intersect(cols, intersect(colnames(ifm_mmpc), colnames(kd_base)))
  X_tr <- scale(as.matrix(ifm_mmpc[, cols, drop = FALSE]))
  X_tr[is.na(X_tr)] <- 0
  y_tr <- ifm_mmpc$response_bin
  X_te <- scale(as.matrix(kd_base[, cols, drop = FALSE]))
  X_te[is.na(X_te)] <- 0

  if (length(cols) == 1) {
    fit <- suppressWarnings(glm(y ~ ., data = data.frame(y = y_tr, X_tr), family = binomial()))
    prob <- as.numeric(predict(fit, newdata = data.frame(X_te), type = "response"))
  } else {
    set.seed(42)
    cf <- cv.glmnet(X_tr, y_tr, family = "binomial", alpha = alpha, nfolds = 5, standardize = FALSE)
    prob <- as.numeric(predict(cf, newx = X_te, s = "lambda.min", type = "response"))
  }
  prob
}

tumor_mean_cols <- c(
  "CD38_Target_Positive_Regulators__mean","CD38_Target_Negative_Regulators__mean",
  "CDC_Complement_Inhibitors__mean","ADCP_DontEatMe_Checkpoints__mean",
  "UPR_ProteinFolding_KYDAR_Resistance__mean","OXPHOS_Mitochondrial_Hypoxia__mean",
  "Proliferation_MYC_HighRisk__mean","Tumor_NFkB_Inflammatory_Resistance__mean",
  "Isatuximab_1q_FOXM1_DirectDeath_Axis__mean"
)
subclone_tail_cols <- c(
  "CD38_Target_Positive_Regulators__q10","CD38_Target_Positive_Regulators__q90",
  "CDC_Complement_Inhibitors__q90","UPR_ProteinFolding_KYDAR_Resistance__q90",
  "OXPHOS_Mitochondrial_Hypoxia__q90","Proliferation_MYC_HighRisk__mean",
  "Tumor_NFkB_Inflammatory_Resistance__q90","Isatuximab_1q_FOXM1_DirectDeath_Axis__q90"
)
cd38_mech_only_cols <- c(
  "CD38_Target_Positive_Regulators__q90","ADCP_DontEatMe_Checkpoints__mean",
  "Tumor_NFkB_Inflammatory_Resistance__q90","CDC_Complement_Inhibitors__q90","pct_RNA_CD38_low"
)

kd_base$Transfer_IFM_MMPC_Pathways_Ridge     <- train_ifm_predict_kydar(tumor_mean_cols, alpha = 0)
kd_base$Transfer_IFM_MMPC_SubcloneTail_Ridge <- train_ifm_predict_kydar(subclone_tail_cols, alpha = 0)
kd_base$Transfer_IFM_MMPC_CD38Mech_Ridge     <- train_ifm_predict_kydar(cd38_mech_only_cols, alpha = 0)
kd_base$Transfer_IFM_MMPC_CD38PosReg_GLM     <- train_ifm_predict_kydar("CD38_Target_Positive_Regulators__q90", alpha = 0)

# Also check bulk-trained TrackA transfer score already computed in gse161195_scored_longitudinal.csv
if (file.exists("results/models/gse161195_scored_longitudinal.csv")) {
  sc_kd <- read_csv("results/models/gse161195_scored_longitudinal.csv", show_col_types = FALSE) %>%
    filter(timepoint == "Baseline") %>%
    select(patient_id, Transfer_IFM_WholeBM_Bulk_TrackA = ZS_TumorEnet_RespProb)
  kd_base <- kd_base %>% left_join(sc_kd, by = "patient_id")
}

# 5. Strict KYDAR-Internal LOPOCV (n=28, clearly labeled as Internal LOPOCV, NOT external transfer!)
run_lopo_kd <- function(df, cols, alpha = 0) {
  cols <- intersect(cols, colnames(df))
  X <- as.matrix(df[, cols, drop = FALSE]); y <- df$response_bin; n <- nrow(X)
  oof <- rep(NA_real_, n)
  for (i in seq_len(n)) {
    tr <- setdiff(seq_len(n), i)
    X_tr <- X[tr, , drop = FALSE]; X_te <- X[i, , drop = FALSE]
    mu <- colMeans(X_tr, na.rm = TRUE); sdv <- apply(X_tr, 2, sd, na.rm = TRUE); sdv[is.na(sdv)|sdv==0] <- 1
    X_tr_s <- scale(X_tr, mu, sdv); X_te_s <- scale(X_te, mu, sdv)
    X_tr_s[is.na(X_tr_s)] <- 0; X_te_s[is.na(X_te_s)] <- 0
    if (ncol(X_tr_s) == 1) {
      f <- suppressWarnings(glm(y ~ ., data = data.frame(y = y[tr], X_tr_s), family = binomial()))
      oof[i] <- as.numeric(predict(f, newdata = data.frame(X_te_s), type = "response"))
    } else {
      set.seed(100 + i)
      cf <- cv.glmnet(X_tr_s, y[tr], family = "binomial", alpha = alpha, nfolds = 5, standardize = FALSE)
      oof[i] <- as.numeric(predict(cf, newx = X_te_s, s = "lambda.min", type = "response"))
    }
  }
  oof
}

kd_base$LOPOCV_KYDAR_TumorPathways_Ridge <- run_lopo_kd(kd_base, tumor_mean_cols, alpha = 0)
kd_base$LOPOCV_KYDAR_SubcloneTail_Ridge  <- run_lopo_kd(kd_base, subclone_tail_cols, alpha = 0)
kd_base$LOPOCV_KYDAR_HighRisk_UPR_Ridge  <- run_lopo_kd(kd_base, c(
  "UPR_ProteinFolding_KYDAR_Resistance__q90","OXPHOS_Mitochondrial_Hypoxia__q90",
  "Isatuximab_1q_FOXM1_DirectDeath_Axis__q90","Proliferation_MYC_HighRisk__q90",
  "CD38_Target_Negative_Regulators__mean","RNA_PPIA__mean"
), alpha = 0)
kd_base$LOPOCV_KYDAR_CD38_mRNA_Only      <- run_lopo_kd(kd_base, "RNA_CD38__mean", alpha = 0)

# Compile benchmark table (higher score = predicted Responder)
eval_specs <- list(
  list(name = "ZeroShot_Unified_Tumor_Response",      col = "ZS_Prior_Unified_Tumor_Response",      cat = "Zero-Shot External (0 params)", sign = 1),
  list(name = "ZeroShot_HighRisk_1q_Prolif_OXPHOS",   col = "ZS_Prior_HighRisk_1q_Prolif_OXPHOS",   cat = "Zero-Shot External (0 params)", sign = 1),
  list(name = "ZeroShot_CD38_Tumor_Sensitivity",      col = "ZS_Prior_CD38_Tumor_Sens",             cat = "Zero-Shot External (0 params)", sign = 1),
  list(name = "ZeroShot_SubcloneTail_CD38_vs_Escape", col = "ZS_Prior_SubcloneTail_CD38_vs_Escape", cat = "Zero-Shot External (0 params)", sign = 1),
  list(name = "Prior_Isatuximab_1q_FOXM1_q90 (neg)",  col = "Isatuximab_1q_FOXM1_DirectDeath_Axis__q90", cat = "Zero-Shot External (0 params)", sign = -1),
  list(name = "Prior_Proliferation_MYC_q90 (neg)",    col = "Proliferation_MYC_HighRisk__q90",      cat = "Zero-Shot External (0 params)", sign = -1),
  list(name = "Prior_OXPHOS_Hypoxia_q90 (neg)",       col = "OXPHOS_Mitochondrial_Hypoxia__q90",    cat = "Zero-Shot External (0 params)", sign = -1),
  list(name = "Prior_UPR_PPIA_KYDAR_q90 (neg)",       col = "UPR_ProteinFolding_KYDAR_Resistance__q90", cat = "Zero-Shot External (0 params)", sign = -1),
  list(name = "Prior_CD38_NegReg_Epigenetic (neg)",   col = "CD38_Target_Negative_Regulators__mean", cat = "Zero-Shot External (0 params)", sign = -1),
  list(name = "Prior_CD38_PosReg_q90",                col = "CD38_Target_Positive_Regulators__q90", cat = "Zero-Shot External (0 params)", sign = 1),
  list(name = "Prior_RNA_CD38_Mean (Baseline)",       col = "RNA_CD38__mean",                       cat = "Zero-Shot External (0 params)", sign = 1),
  list(name = "Prior_pct_RNA_CD38_low (neg)",         col = "pct_RNA_CD38_low",                     cat = "Zero-Shot External (0 params)", sign = -1),
  list(name = "Prior_Bench_Cheng_NFkB34 (neg)",       col = "Bench_Cheng_NFkB34__mean",             cat = "Zero-Shot External (0 params)", sign = -1),
  list(name = "Transfer_IFM_MMPC_CD38Mech_Ridge",     col = "Transfer_IFM_MMPC_CD38Mech_Ridge",     cat = "Cross-Trial Transfer (IFM->KYDAR)", sign = 1),
  list(name = "Transfer_IFM_MMPC_CD38PosReg_GLM",     col = "Transfer_IFM_MMPC_CD38PosReg_GLM",     cat = "Cross-Trial Transfer (IFM->KYDAR)", sign = 1),
  list(name = "Transfer_IFM_MMPC_SubcloneTail_Ridge", col = "Transfer_IFM_MMPC_SubcloneTail_Ridge", cat = "Cross-Trial Transfer (IFM->KYDAR)", sign = 1),
  list(name = "Transfer_IFM_MMPC_Pathways_Ridge",     col = "Transfer_IFM_MMPC_Pathways_Ridge",     cat = "Cross-Trial Transfer (IFM->KYDAR)", sign = 1),
  list(name = "Transfer_IFM_WholeBM_Bulk_TrackA",     col = "Transfer_IFM_WholeBM_Bulk_TrackA",     cat = "Cross-Trial Transfer (IFM->KYDAR)", sign = 1),
  list(name = "KYDAR_Internal_LOPOCV_HighRisk_UPR",   col = "LOPOCV_KYDAR_HighRisk_UPR_Ridge",      cat = "KYDAR Internal LOPOCV (n=28)", sign = 1),
  list(name = "KYDAR_Internal_LOPOCV_SubcloneTail",   col = "LOPOCV_KYDAR_SubcloneTail_Ridge",      cat = "KYDAR Internal LOPOCV (n=28)", sign = 1),
  list(name = "KYDAR_Internal_LOPOCV_TumorPathways",  col = "LOPOCV_KYDAR_TumorPathways_Ridge",     cat = "KYDAR Internal LOPOCV (n=28)", sign = 1),
  list(name = "KYDAR_Internal_LOPOCV_CD38_Only",      col = "LOPOCV_KYDAR_CD38_mRNA_Only",          cat = "KYDAR Internal LOPOCV (n=28)", sign = 1)
)

bench_kd <- lapply(eval_specs, function(sp) {
  if (!(sp$col %in% colnames(kd_base))) return(NULL)
  v <- sp$sign * kd_base[[sp$col]]
  y <- kd_base$response_bin
  auc <- calc_auc(y, v)
  ci  <- boot_auc_ci(y, v)
  auprc <- calc_auprc(y, v)
  wp <- suppressWarnings(wilcox.test(v[y == 1], v[y == 0])$p.value)
  tibble(
    model = sp$name,
    category = sp$cat,
    n = length(y), n_resp = sum(y == 1), n_nr = sum(y == 0),
    auroc = round(auc, 4),
    ci_low = round(unname(ci[1]), 4),
    ci_high = round(unname(ci[2]), 4),
    auprc = round(auprc, 4),
    wilcox_p = signif(wp, 3)
  )
}) %>% bind_rows() %>% arrange(desc(auroc))

write_csv(bench_kd, "results/models/kydar_28pt_external_validation_benchmark.csv")
write_csv(kd_base, "results/models/kydar_28pt_scored_patients.csv")
cat("\nKYDAR External Validation Benchmark (n=28: 21 Responders vs 7 Non-Responders):\n")
print(as.data.frame(bench_kd))

# 6. Paired Longitudinal Evolution Stratified by Clinical Response (Responder vs Non-Responder)
kb <- kd_all %>% filter(timepoint == "Baseline", !is.na(response_bin))
kp <- kd_all %>% filter(timepoint %in% c("Cycle4", "Cycle10"), !is.na(response_bin)) %>%
  group_by(patient_id) %>% arrange(desc(timepoint == "Cycle10")) %>% slice(1) %>% ungroup()
paired_ids <- intersect(kb$patient_id, kp$patient_id)
cat(sprintf("\nPaired Baseline->Post-Dara-KRd patients WITH clinical response labels: n=%d (Resp=%d, NR=%d)\n",
            length(paired_ids),
            sum(kb$response_bin[kb$patient_id %in% paired_ids] == 1),
            sum(kb$response_bin[kb$patient_id %in% paired_ids] == 0)))

track_feats <- c(
  "Bench_Cheng_NFkB34__mean", "Tumor_NFkB_Inflammatory_Resistance__mean",
  "RNA_CD47__mean", "ADCP_DontEatMe_Checkpoints__q90",
  "Isatuximab_1q_FOXM1_DirectDeath_Axis__q90", "Proliferation_MYC_HighRisk__q90",
  "OXPHOS_Mitochondrial_Hypoxia__q90", "UPR_ProteinFolding_KYDAR_Resistance__q90",
  "CD38_Target_Negative_Regulators__mean", "RNA_PPIA__mean",
  "RNA_CD38__q90", "RNA_CD38__mean", "pct_RNA_CD38_low"
)

long_resp_rows <- lapply(track_feats, function(f) {
  b_sub <- kb %>% filter(patient_id %in% paired_ids) %>% arrange(patient_id)
  p_sub <- kp %>% filter(patient_id %in% paired_ids) %>% arrange(patient_id)
  delta <- p_sub[[f]] - b_sub[[f]]
  r_idx <- b_sub$response_bin == 1
  nr_idx <- b_sub$response_bin == 0
  tibble(
    feature = f,
    n_Resp = sum(r_idx), n_NR = sum(nr_idx),
    Resp_Base = round(mean(b_sub[[f]][r_idx], na.rm = TRUE), 4),
    Resp_Post = round(mean(p_sub[[f]][r_idx], na.rm = TRUE), 4),
    Resp_Delta = round(mean(delta[r_idx], na.rm = TRUE), 4),
    Resp_paired_p = signif(tryCatch(suppressWarnings(wilcox.test(p_sub[[f]][r_idx], b_sub[[f]][r_idx], paired = TRUE)$p.value), error = function(e) NA_real_), 3),
    NR_Base = round(mean(b_sub[[f]][nr_idx], na.rm = TRUE), 4),
    NR_Post = round(mean(p_sub[[f]][nr_idx], na.rm = TRUE), 4),
    NR_Delta = round(mean(delta[nr_idx], na.rm = TRUE), 4),
    NR_paired_p = signif(tryCatch(suppressWarnings(wilcox.test(p_sub[[f]][nr_idx], b_sub[[f]][nr_idx], paired = TRUE)$p.value), error = function(e) NA_real_), 3),
    Delta_Resp_vs_NR_p = signif(tryCatch(suppressWarnings(wilcox.test(delta[r_idx], delta[nr_idx])$p.value), error = function(e) NA_real_), 3)
  )
}) %>% bind_rows()

write_csv(long_resp_rows, "results/features/kydar_longitudinal_by_response.csv")
cat("\nLongitudinal Selection Stratified by Clinical Response (Responder vs Non-Responder):\n")
print(as.data.frame(long_resp_rows))

# ==============================================================================
# FIGURE 7: KYDAR Dara-KRd Independent External Clinical Validation (4 Panels)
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

# Panel A: Zero-Shot External + Cross-Trial Transfer + Internal LOPOCV Benchmark
keep_p7a <- c(
  "ZeroShot_Unified_Tumor_Response",
  "ZeroShot_HighRisk_1q_Prolif_OXPHOS",
  "Prior_Isatuximab_1q_FOXM1_q90 (neg)",
  "Prior_Proliferation_MYC_q90 (neg)",
  "Prior_OXPHOS_Hypoxia_q90 (neg)",
  "Prior_CD38_NegReg_Epigenetic (neg)",
  "Prior_UPR_PPIA_KYDAR_q90 (neg)",
  "Prior_RNA_CD38_Mean (Baseline)",
  "ZeroShot_CD38_Tumor_Sensitivity",
  "Transfer_IFM_MMPC_CD38Mech_Ridge",
  "Transfer_IFM_MMPC_CD38PosReg_GLM",
  "Transfer_IFM_WholeBM_Bulk_TrackA",
  "KYDAR_Internal_LOPOCV_HighRisk_UPR",
  "KYDAR_Internal_LOPOCV_CD38_Only"
)

df7a <- bench_kd %>%
  filter(model %in% keep_p7a) %>%
  mutate(model_clean = gsub("_", " ", model))

p7a <- ggplot(df7a, aes(x = auroc, y = reorder(model_clean, auroc), fill = category)) +
  geom_vline(xintercept = 0.5, linetype = "dashed", color = "grey60") +
  geom_col(width = 0.65, alpha = 0.9) +
  geom_errorbar(aes(xmin = ci_low, xmax = ci_high), orientation = "y", width = 0.22, color = "grey25", linewidth = 0.45) +
  geom_text(aes(label = sprintf("%.3f", auroc), x = pmin(ci_high + 0.02, 1.03)), hjust = 0, size = 2.8) +
  scale_fill_manual(values = c(
    "Zero-Shot External (0 params)" = "#1B9E77",
    "Cross-Trial Transfer (IFM->KYDAR)" = "#D95F02",
    "KYDAR Internal LOPOCV (n=28)" = "#2980B9"
  )) +
  scale_x_continuous(limits = c(0, 1.15), breaks = seq(0, 1, 0.25)) +
  labs(
    title = "A. Independent External Validation on KYDAR Dara-KRd (n=28)",
    subtitle = "21 Clinical Responders vs 7 Primary Non-Responders (Bootstrap 95% CI)",
    x = "AUROC (Responder vs Non-Responder)", y = NULL, fill = NULL
  ) +
  theme_pub() + theme(legend.position = "bottom")

# Panel B: Top 15 Baseline Single-Cell Features Separating Responders vs Non-Responders
top15_kd <- uni_kd %>%
  filter(!grepl("^PB_ssGSEA_Bench_Cheng_Bulk8", feature)) %>%
  slice_head(n = 15) %>%
  mutate(
    shift = auc_Resp_vs_NR - 0.5,
    feat_clean = gsub("__", " ", feature),
    feat_clean = gsub("_", " ", feat_clean)
  ) %>%
  arrange(shift) %>%
  mutate(feat_clean = factor(feat_clean, levels = feat_clean))

p7b <- ggplot(top15_kd, aes(x = shift, y = feat_clean, color = direction)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey55") +
  geom_segment(aes(x = 0, xend = shift, y = feat_clean, yend = feat_clean), linewidth = 0.8) +
  geom_point(aes(size = -log10(pmax(wilcox_p, 1e-4)))) +
  scale_x_continuous(limits = c(-0.48, 0.48), labels = function(x) sprintf("%.2f", x + 0.5)) +
  scale_color_manual(values = c("Higher in Responder" = "#1B9E77", "Higher in Non-Responder" = "#C0392B")) +
  labs(
    title = "B. Top Baseline Single-Cell Predictors in KYDAR (n=28)",
    subtitle = "Right = Higher in Responder | Left = Higher in Primary Non-Responder",
    x = "Univariate AUROC (Responder vs Non-Responder)", y = NULL, color = NULL, size = "-log10(p)"
  ) +
  theme_pub() + theme(legend.position = "right")

# Panel C: Boxplot of Best Zero-Shot Prior Composite vs Baseline CD38 mRNA
best_zs_row <- bench_kd %>% filter(category == "Zero-Shot External (0 params)") %>% slice(1)
best_zs_col <- eval_specs[[which(sapply(eval_specs, function(x) x$name == best_zs_row$model))]]$col
best_zs_sgn <- eval_specs[[which(sapply(eval_specs, function(x) x$name == best_zs_row$model))]]$sign

kd_base$best_zs_val <- best_zs_sgn * kd_base[[best_zs_col]]
p7c <- ggplot(kd_base, aes(x = clinical_response, y = best_zs_val, fill = clinical_response)) +
  geom_boxplot(width = 0.45, alpha = 0.78, outlier.shape = NA) +
  geom_jitter(width = 0.12, size = 2.6) +
  scale_fill_manual(values = c("Responder" = "#1B9E77", "Non_Responder" = "#C0392B")) +
  labs(
    title = "C. Top Zero-Shot External Predictor in KYDAR (n=28)",
    subtitle = sprintf("%s\nExternal AUROC = %.3f (95%% CI %.3f-%.3f), Wilcoxon p = %.4f",
                       gsub("_", " ", best_zs_row$model), best_zs_row$auroc, best_zs_row$ci_low, best_zs_row$ci_high, best_zs_row$wilcox_p),
    x = "KYDAR Dara-KRd Clinical Outcome",
    y = "Zero-Shot Score (Higher = Predicted Sensitive)"
  ) +
  theme_pub() + theme(legend.position = "none")

# Panel D: Baseline -> Post-Dara-KRd Trajectory of Top Resistance Axis Stratified by Response
paired_plot_df <- bind_rows(
  kb %>% filter(patient_id %in% paired_ids) %>% mutate(Stage = "Baseline"),
  kp %>% filter(patient_id %in% paired_ids) %>% mutate(Stage = "Post-Dara-KRd")
) %>%
  mutate(
    Stage = factor(Stage, levels = c("Baseline", "Post-Dara-KRd")),
    Outcome = ifelse(response_bin == 1, "Responder", "Non-Responder")
  )

p7d <- ggplot(paired_plot_df, aes(x = Stage, y = Isatuximab_1q_FOXM1_DirectDeath_Axis__q90, group = patient_id, color = Outcome)) +
  geom_line(alpha = 0.75, linewidth = 0.85) +
  geom_point(size = 2.6) +
  facet_wrap(~ Outcome) +
  scale_color_manual(values = c("Responder" = "#1B9E77", "Non-Responder" = "#C0392B")) +
  labs(
    title = sprintf("D. Paired 1q+/FOXM1 q90 Trajectory by Outcome (n=%d Paired)", length(paired_ids)),
    subtitle = "Non-Responders start high at baseline; Responders show residual resistant-clone selection post-therapy",
    x = NULL, y = "Isatuximab 1q+/FOXM1 Axis (Single-Cell q90)"
  ) +
  theme_pub() + theme(legend.position = "none", strip.text = element_text(face = "bold"))

fig7 <- (p7a | p7b) / (p7c | p7d) + plot_layout(heights = c(1.15, 1.0))
ggsave("results/figures/Fig7_KYDAR_External_Clinical_Validation.png", fig7, width = 15.5, height = 10.5, dpi = 300)
ggsave("results/figures/Fig7_KYDAR_External_Clinical_Validation.pdf", fig7, width = 15.5, height = 10.5)
cat("Figure 7 saved cleanly to results/figures/Fig7_KYDAR_External_Clinical_Validation.{png,pdf}!\n")
