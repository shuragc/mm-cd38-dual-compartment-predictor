#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(stringr)
  library(glmnet)
  library(ranger)
  library(survival)
  library(timeROC)
  library(broom)
})

dir.create("results/models", recursive = TRUE, showWarnings = FALSE)
set.seed(2026)

# ------------------------------------------------------------------------------
# Helper metrics (zero external pROC dependency, exact Mann-Whitney / PR / Brier)
# ------------------------------------------------------------------------------
calc_auc <- function(y, prob) {
  ok <- !is.na(y) & !is.na(prob)
  y <- as.integer(y[ok]); prob <- as.numeric(prob[ok])
  if (length(unique(y)) < 2) return(NA_real_)
  r <- rank(prob)
  n1 <- sum(y == 1); n0 <- sum(y == 0)
  (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

calc_auc_ci <- function(y, prob, n_boot = 1000) {
  ok <- !is.na(y) & !is.na(prob)
  y <- as.integer(y[ok]); prob <- as.numeric(prob[ok])
  auc0 <- calc_auc(y, prob)
  idx1 <- which(y == 1); idx0 <- which(y == 0)
  boots <- replicate(n_boot, {
    s1 <- sample(idx1, length(idx1), replace = TRUE)
    s0 <- sample(idx0, length(idx0), replace = TRUE)
    calc_auc(c(rep(1L, length(s1)), rep(0L, length(s0))), c(prob[s1], prob[s0]))
  })
  qs <- quantile(boots, c(0.025, 0.975), na.rm = TRUE)
  c(auc = auc0, ci_low = unname(qs[1]), ci_high = unname(qs[2]))
}

calc_auprc <- function(y, prob) {
  ok <- !is.na(y) & !is.na(prob)
  y <- as.integer(y[ok]); prob <- as.numeric(prob[ok])
  if (length(unique(y)) < 2) return(NA_real_)
  ord <- order(prob, decreasing = TRUE)
  y_ord <- y[ord]
  tp <- cumsum(y_ord == 1)
  prec <- tp / seq_along(y_ord)
  rec <- tp / sum(y_ord == 1)
  rec_diff <- c(rec[1], diff(rec))
  sum(prec * rec_diff)
}

calc_brier <- function(y, prob) {
  ok <- !is.na(y) & !is.na(prob)
  mean((as.numeric(y[ok]) - as.numeric(prob[ok]))^2)
}

make_stratified_folds <- function(y, k = 5, seed = 1) {
  set.seed(seed)
  folds <- integer(length(y))
  for (cls in unique(y)) {
    idx <- sample(which(y == cls))
    folds[idx] <- rep(seq_len(k), length.out = length(idx))
  }
  folds
}

# Strict leakage-free repeated nested 5-fold CV for glmnet / ranger / univariate logistic
run_repeated_nested_cv <- function(df, feature_cols, y_col = "response_binary",
                                   model_type = c("enet", "ridge", "lasso", "rf", "glm"),
                                   alpha = 0.5, k = 5, n_repeats = 5) {
  model_type <- match.arg(model_type)
  X_all <- as.matrix(df[, feature_cols, drop = FALSE])
  y_all <- as.integer(df[[y_col]])
  n <- nrow(X_all)

  oof_mat <- matrix(NA_real_, nrow = n, ncol = n_repeats)
  fold_aucs <- numeric(0)
  coef_mat <- matrix(0, nrow = length(feature_cols), ncol = k * n_repeats,
                     dimnames = list(feature_cols, NULL))
  run_i <- 0L

  for (rep_i in seq_len(n_repeats)) {
    folds <- make_stratified_folds(y_all, k = k, seed = 1000 + rep_i * 37)
    oof_rep <- rep(NA_real_, n)

    for (f in seq_len(k)) {
      run_i <- run_i + 1L
      tr <- which(folds != f)
      te <- which(folds == f)

      # Strictly inside training fold: impute any NA with train median & z-scale
      X_tr <- X_all[tr, , drop = FALSE]
      X_te <- X_all[te, , drop = FALSE]
      meds <- apply(X_tr, 2, median, na.rm = TRUE)
      meds[!is.finite(meds)] <- 0
      for (j in seq_len(ncol(X_tr))) {
        X_tr[is.na(X_tr[, j]), j] <- meds[j]
        X_te[is.na(X_te[, j]), j] <- meds[j]
      }
      mu <- colMeans(X_tr)
      sdv <- apply(X_tr, 2, sd)
      sdv[is.na(sdv) | sdv == 0] <- 1
      X_tr_s <- scale(X_tr, center = mu, scale = sdv)
      X_te_s <- scale(X_te, center = mu, scale = sdv)
      y_tr <- y_all[tr]

      prob_te <- rep(mean(y_tr), length(te))

      if (model_type == "glm" || ncol(X_tr_s) == 1) {
        fit_df <- data.frame(y = y_tr, X_tr_s)
        te_df  <- data.frame(X_te_s)
        fit <- suppressWarnings(glm(y ~ ., data = fit_df, family = binomial()))
        prob_te <- as.numeric(predict(fit, newdata = te_df, type = "response"))
        cc <- coef(fit)[-1]
        cc[is.na(cc)] <- 0
        coef_mat[, run_i] <- cc
      } else if (model_type %in% c("enet", "ridge", "lasso")) {
        a_use <- switch(model_type, enet = alpha, ridge = 0, lasso = 1)
        inner_k <- min(5L, sum(y_tr == 1), sum(y_tr == 0))
        inner_k <- max(3L, inner_k)
        cv_fit <- tryCatch(
          cv.glmnet(X_tr_s, y_tr, family = "binomial", alpha = a_use,
                    nfolds = inner_k, type.measure = "deviance", standardize = FALSE),
          error = function(e) NULL
        )
        if (!is.null(cv_fit)) {
          prob_te <- as.numeric(predict(cv_fit, newx = X_te_s, s = "lambda.min", type = "response"))
          cc <- as.numeric(coef(cv_fit, s = "lambda.min"))[-1]
          coef_mat[, run_i] <- cc
        }
      } else if (model_type == "rf") {
        fit_df <- data.frame(y = factor(y_tr, levels = c(0, 1)), X_tr_s)
        te_df  <- data.frame(X_te_s)
        rf_fit <- ranger(y ~ ., data = fit_df, probability = TRUE, num.trees = 500,
                         max.depth = 3, min.node.size = 5, importance = "permutation",
                         seed = 100 + run_i)
        prob_te <- as.numeric(predict(rf_fit, data = te_df)$predictions[, "1"])
        imp <- rf_fit$variable.importance
        coef_mat[names(imp), run_i] <- imp
      }

      oof_rep[te] <- prob_te
      fa <- calc_auc(y_all[te], prob_te)
      if (!is.na(fa)) fold_aucs <- c(fold_aucs, fa)
    }
    oof_mat[, rep_i] <- oof_rep
  }

  mean_oof <- rowMeans(oof_mat, na.rm = TRUE)
  ci <- calc_auc_ci(y_all, mean_oof, n_boot = 1000)

  # Fit final full-cohort model for external zero-shot transfer
  X_full <- X_all
  meds_f <- apply(X_full, 2, median, na.rm = TRUE); meds_f[!is.finite(meds_f)] <- 0
  for (j in seq_len(ncol(X_full))) X_full[is.na(X_full[, j]), j] <- meds_f[j]
  mu_f <- colMeans(X_full); sd_f <- apply(X_full, 2, sd); sd_f[is.na(sd_f) | sd_f == 0] <- 1
  X_full_s <- scale(X_full, center = mu_f, scale = sd_f)
  final_model <- NULL
  if (model_type %in% c("enet", "ridge", "lasso") && ncol(X_full_s) > 1) {
    a_use <- switch(model_type, enet = alpha, ridge = 0, lasso = 1)
    set.seed(42)
    final_model <- cv.glmnet(X_full_s, y_all, family = "binomial", alpha = a_use,
                             nfolds = 5, type.measure = "deviance", standardize = FALSE)
  } else if (model_type == "rf") {
    final_model <- ranger(y ~ ., data = data.frame(y = factor(y_all, levels = c(0, 1)), X_full_s),
                          probability = TRUE, num.trees = 1000, max.depth = 3, min.node.size = 5,
                          importance = "permutation", seed = 42)
  } else {
    final_model <- suppressWarnings(glm(y ~ ., data = data.frame(y = y_all, X_full_s), family = binomial()))
  }

  list(
    metrics = tibble(
      n = n,
      n_pos = sum(y_all == 1),
      n_neg = sum(y_all == 0),
      oof_auc = round(ci["auc"], 4),
      auc_ci_low = round(ci["ci_low"], 4),
      auc_ci_high = round(ci["ci_high"], 4),
      mean_fold_auc = round(mean(fold_aucs, na.rm = TRUE), 4),
      sd_fold_auc = round(sd(fold_aucs, na.rm = TRUE), 4),
      oof_auprc = round(calc_auprc(y_all, mean_oof), 4),
      oof_brier = round(calc_brier(y_all, mean_oof), 4)
    ),
    oof_prob = mean_oof,
    coef_summary = tibble(
      feature = feature_cols,
      mean_weight = rowMeans(coef_mat, na.rm = TRUE),
      sd_weight = apply(coef_mat, 1, sd, na.rm = TRUE),
      selection_freq = rowMeans(abs(coef_mat) > 1e-6, na.rm = TRUE)
    ) %>% arrange(desc(abs(mean_weight))),
    final_model = final_model,
    scaler = list(mu = mu_f, sd = sd_f, meds = meds_f, features = feature_cols)
  )
}

# Strict Leave-One-Patient-Out CV (for smaller scRNA-seq cohorts n=14)
run_lopocv <- function(df, feature_cols, y_col = "response_bin",
                       model_type = c("ridge", "enet", "glm"), alpha = 0.2) {
  model_type <- match.arg(model_type)
  X_all <- as.matrix(df[, feature_cols, drop = FALSE])
  y_all <- as.integer(df[[y_col]])
  n <- nrow(X_all)
  oof <- rep(NA_real_, n)

  for (i in seq_len(n)) {
    tr <- setdiff(seq_len(n), i)
    X_tr <- X_all[tr, , drop = FALSE]
    X_te <- X_all[i, , drop = FALSE]
    meds <- apply(X_tr, 2, median, na.rm = TRUE); meds[!is.finite(meds)] <- 0
    for (j in seq_len(ncol(X_tr))) {
      X_tr[is.na(X_tr[, j]), j] <- meds[j]
      X_te[is.na(X_te[, j]), j] <- meds[j]
    }
    mu <- colMeans(X_tr); sdv <- apply(X_tr, 2, sd); sdv[is.na(sdv) | sdv == 0] <- 1
    X_tr_s <- scale(X_tr, center = mu, scale = sdv)
    X_te_s <- scale(X_te, center = mu, scale = sdv)
    y_tr <- y_all[tr]

    if (model_type == "glm" || ncol(X_tr_s) == 1) {
      fit <- suppressWarnings(glm(y ~ ., data = data.frame(y = y_tr, X_tr_s), family = binomial()))
      oof[i] <- as.numeric(predict(fit, newdata = data.frame(X_te_s), type = "response"))
    } else {
      a_use <- if (model_type == "ridge") 0 else alpha
      set.seed(10 + i)
      cv_fit <- tryCatch(
        cv.glmnet(X_tr_s, y_tr, family = "binomial", alpha = a_use,
                  nfolds = min(5L, sum(y_tr == 1), sum(y_tr == 0)),
                  type.measure = "deviance", standardize = FALSE),
        error = function(e) NULL
      )
      oof[i] <- if (!is.null(cv_fit)) {
        as.numeric(predict(cv_fit, newx = X_te_s, s = "lambda.min", type = "response"))
      } else mean(y_tr)
    }
  }
  ci <- calc_auc_ci(y_all, oof, n_boot = 1000)
  list(
    metrics = tibble(
      n = n, n_pos = sum(y_all == 1), n_neg = sum(y_all == 0),
      lopocv_auc = round(ci["auc"], 4),
      auc_ci_low = round(ci["ci_low"], 4),
      auc_ci_high = round(ci["ci_high"], 4),
      lopocv_auprc = round(calc_auprc(y_all, oof), 4),
      lopocv_brier = round(calc_brier(y_all, oof), 4)
    ),
    oof_prob = oof
  )
}

cat("======================================================================\n")
cat("ANALYSIS 1: S-BSST2098 IFM2017-03 Dara-Len Bulk RNA-seq Nested 5x5 CV\n")
cat("======================================================================\n")

bulk_df <- read_csv("data/processed/sbsst2098_bulk_features.csv", show_col_types = FALSE)
lab_bulk <- bulk_df %>% filter(!is.na(response_binary))
strict_bulk <- bulk_df %>% filter(!is.na(response_strict))

tumor_feats <- intersect(c(
  "CD38_Target_Positive_Regulators", "CD38_Target_Negative_Regulators",
  "CDC_Complement_Inhibitors", "ADCP_DontEatMe_Checkpoints",
  "UPR_ProteinFolding_KYDAR_Resistance", "OXPHOS_Mitochondrial_Hypoxia",
  "Proliferation_MYC_HighRisk", "Tumor_NFkB_Inflammatory_Resistance",
  "Isatuximab_1q_FOXM1_DirectDeath_Axis",
  "Causal_CD38_Priming_Up", "Causal_CD38_Priming_Down", "Causal_CD38_Dependent_Program",
  "Gene_CD38", "Ratio_CD38_vs_CDC", "Ratio_CD38_vs_CD47"
), colnames(lab_bulk))

bme_feats <- intersect(c(
  "NK_CD16_Cytotoxic_ADCC", "NK_CD56bright_Dysfunctional_Exhausted",
  "Myeloid_Phagocytosis_ADCP_Competent", "Myeloid_Inflammatory_Immunosuppressive",
  "Tcell_Exhaustion_And_CD38_Treg",
  "Ratio_NK_ADCC_vs_Inflam", "Ratio_NK_ADCC_vs_NFkB",
  "Gene_FCGR3A", "Gene_NFKB1", "Gene_NFKB2", "Gene_RELB", "Gene_S100A8"
), colnames(lab_bulk))

dual_feats <- unique(c(tumor_feats, bme_feats))

model_specs <- list(
  Baseline_CD38_Only        = list(cols = "Gene_CD38", type = "glm"),
  Baseline_HighRisk_Prolif  = list(cols = "Bench_HighRisk_Prolif", type = "glm"),
  Baseline_Cheng_Bulk8      = list(cols = "Bench_Cheng_Bulk8", type = "glm"),
  Baseline_Cheng_NFkB34     = list(cols = "Bench_Cheng_NFkB34", type = "glm"),
  TrackA_Tumor_ElasticNet   = list(cols = tumor_feats, type = "enet"),
  TrackA_Tumor_Ridge        = list(cols = tumor_feats, type = "ridge"),
  TrackB_BME_ElasticNet     = list(cols = bme_feats, type = "enet"),
  TrackB_BME_Ridge          = list(cols = bme_feats, type = "ridge"),
  Dual_TumorBME_ElasticNet  = list(cols = dual_feats, type = "enet"),
  Dual_TumorBME_Ridge       = list(cols = dual_feats, type = "ridge"),
  Dual_TumorBME_RF          = list(cols = dual_feats, type = "rf")
)

bulk_results <- list()
bulk_summary_rows <- list()
oof_df_bulk <- lab_bulk %>% select(sample_id, prefix, response_binary, response_strict)

for (mname in names(model_specs)) {
  sp <- model_specs[[mname]]
  res <- run_repeated_nested_cv(lab_bulk, sp$cols, y_col = "response_binary",
                                model_type = sp$type, k = 5, n_repeats = 5)
  res_strict <- run_repeated_nested_cv(strict_bulk, sp$cols, y_col = "response_strict",
                                       model_type = sp$type, k = 5, n_repeats = 5)
  bulk_results[[mname]] <- res
  oof_df_bulk[[paste0("prob_", mname)]] <- res$oof_prob
  bulk_summary_rows[[mname]] <- res$metrics %>%
    mutate(
      model = mname,
      n_features = length(sp$cols),
      strict_CR_vs_NR_auc = res_strict$metrics$oof_auc
    ) %>%
    select(model, n_features, everything())
}

bulk_bench_tbl <- bind_rows(bulk_summary_rows) %>% arrange(desc(oof_auc))
write_csv(bulk_bench_tbl, "results/models/sbsst2098_bulk_nested_cv_benchmark.csv")
write_csv(oof_df_bulk, "results/models/sbsst2098_bulk_oof_predictions.csv")
write_csv(bulk_results$Dual_TumorBME_ElasticNet$coef_summary, "results/models/sbsst2098_dual_enet_feature_weights.csv")
write_csv(bulk_results$Dual_TumorBME_RF$coef_summary, "results/models/sbsst2098_dual_rf_importance.csv")

cat("\nS-BSST2098 IFM2017-03 Bulk RNA-seq Repeated Nested 5x5 CV Benchmark (Resp n=16 vs NR n=27):\n")
print(as.data.frame(bulk_bench_tbl))
cat("\nTop 12 Feature Weights in Dual_TumorBME_ElasticNet:\n")
print(as.data.frame(head(bulk_results$Dual_TumorBME_ElasticNet$coef_summary, 12)))

cat("\n======================================================================\n")
cat("ANALYSIS 2: S-BSST2098 Single-Cell MMPC (RNA + ADT + Subclone Tail) LOPOCV\n")
cat("======================================================================\n")

mmpc_df <- read_csv("data/processed/sbsst2098_mmpc_patient_features.csv", show_col_types = FALSE)

sc_specs <- list(
  SC_CD38_mRNA_Mean         = list(cols = "RNA_CD38__mean", type = "glm"),
  SC_CD38_Protein_ADT_Mean  = list(cols = "ADT_CD38__mean", type = "glm"),
  SC_CD38_Escape_Tail_ADT   = list(cols = c("ADT_CD38__q10", "pct_ADT_CD38_low"), type = "ridge"),
  SC_CD38_Regulators_Mean   = list(cols = "CD38_Target_Positive_Regulators__mean", type = "glm"),
  SC_Tumor_Pathways_Mean    = list(cols = intersect(paste0(c(
    "CD38_Target_Positive_Regulators","CD38_Target_Negative_Regulators","CDC_Complement_Inhibitors",
    "ADCP_DontEatMe_Checkpoints","UPR_ProteinFolding_KYDAR_Resistance","OXPHOS_Mitochondrial_Hypoxia",
    "Proliferation_MYC_HighRisk","Tumor_NFkB_Inflammatory_Resistance","Isatuximab_1q_FOXM1_DirectDeath_Axis"
  ), "__mean"), colnames(mmpc_df)), type = "ridge"),
  SC_Tumor_SubcloneTail_q10_q90 = list(cols = intersect(c(
    "CD38_Target_Positive_Regulators__q10","CD38_Target_Positive_Regulators__q90",
    "CDC_Complement_Inhibitors__q90","UPR_ProteinFolding_KYDAR_Resistance__q90",
    "OXPHOS_Mitochondrial_Hypoxia__q90","Proliferation_MYC_HighRisk__mean",
    "Tumor_NFkB_Inflammatory_Resistance__q90","Isatuximab_1q_FOXM1_DirectDeath_Axis__q90"
  ), colnames(mmpc_df)), type = "ridge"),
  SC_MultiModal_RNA_plus_ADT = list(cols = intersect(c(
    "CD38_Target_Positive_Regulators__q90","Proliferation_MYC_HighRisk__mean",
    "Tumor_NFkB_Inflammatory_Resistance__q90","UPR_ProteinFolding_KYDAR_Resistance__q90",
    "OXPHOS_Mitochondrial_Hypoxia__q90","Isatuximab_1q_FOXM1_DirectDeath_Axis__q90",
    "ADT_CD38__mean","ADT_CD38__q10","pct_ADT_CD38_low","ADT_CD138__mean","ADT_CD56__mean","ADT_CD27__mean"
  ), colnames(mmpc_df)), type = "ridge")
)

sc_rows <- list()
sc_oof <- mmpc_df %>% select(Patient, Response, response_bin, Age, Gender, SCISS, n_cells, RNA_CD38__mean, ADT_CD38__mean)
for (sn in names(sc_specs)) {
  sp <- sc_specs[[sn]]
  r <- run_lopocv(mmpc_df, sp$cols, y_col = "response_bin", model_type = sp$type)
  sc_oof[[paste0("prob_", sn)]] <- r$oof_prob
  sc_rows[[sn]] <- r$metrics %>% mutate(model = sn, n_features = length(sp$cols)) %>% select(model, n_features, everything())
}
sc_bench_tbl <- bind_rows(sc_rows) %>% arrange(desc(lopocv_auc))
write_csv(sc_bench_tbl, "results/models/sbsst2098_mmpc_lopocv_benchmark.csv")
write_csv(sc_oof, "results/models/sbsst2098_mmpc_lopocv_predictions.csv")

cat("\nS-BSST2098 Single-Cell MMPC Strict Leave-One-Patient-Out CV (6 CR vs 8 NR):\n")
print(as.data.frame(sc_bench_tbl))

cat("\n======================================================================\n")
cat("ANALYSIS 3: Build Universal Mechanism-Informed CD38 Response Index (Zero-Shot Cross-Cohort)\n")
cat("======================================================================\n")
# Mechanistically grounded, sign-anchored, training-free composite scores (100% zero leakage across ALL cohorts!):
# 1) CD38_Tumor_Sensitivity_Index (for CD138+ Bulk & Tumor scRNA-seq):
#    + z(CD38_Target_Positive_Regulators) + z(Gene_CD38) - z(CDC_Complement_Inhibitors)
#    - z(UPR_ProteinFolding_KYDAR_Resistance) - z(Tumor_NFkB_Inflammatory_Resistance)
# 2) CD38_Tumor_Resistance_Index = -CD38_Tumor_Sensitivity_Index (higher = resistant / worse survival)
# 3) CD38_BME_Competence_Index (for Whole-BM Bulk & BME scRNA-seq):
#    + z(NK_CD16_Cytotoxic_ADCC) - z(NK_CD56bright_Dysfunctional_Exhausted)
#    - z(Myeloid_Inflammatory_Immunosuppressive) - z(Tcell_Exhaustion_And_CD38_Treg)

z_safe <- function(x) {
  s <- sd(x, na.rm = TRUE)
  if (is.na(s) || s == 0) return(rep(0, length(x)))
  as.numeric((x - mean(x, na.rm = TRUE)) / s)
}

compute_universal_indices <- function(df, prefix = "") {
  get_col <- function(nm) {
    c1 <- paste0(prefix, nm)
    if (c1 %in% colnames(df)) return(z_safe(df[[c1]]))
    if (nm %in% colnames(df)) return(z_safe(df[[nm]]))
    rep(0, nrow(df))
  }
  cd38_g <- if ("Gene_CD38" %in% colnames(df)) z_safe(df$Gene_CD38) else if ("RNA_CD38__mean" %in% colnames(df)) z_safe(df$RNA_CD38__mean) else rep(0, nrow(df))
  df$CD38_Tumor_Sensitivity_Index <- (
    get_col("CD38_Target_Positive_Regulators") +
    cd38_g -
    get_col("CDC_Complement_Inhibitors") -
    get_col("UPR_ProteinFolding_KYDAR_Resistance") -
    get_col("Tumor_NFkB_Inflammatory_Resistance")
  ) / 5
  df$CD38_Tumor_Resistance_Index <- -df$CD38_Tumor_Sensitivity_Index
  df$CD38_Immune_ADCC_Index <- (
    get_col("NK_CD16_Cytotoxic_ADCC") -
    get_col("NK_CD56bright_Dysfunctional_Exhausted") -
    get_col("Myeloid_Inflammatory_Immunosuppressive") -
    get_col("Tcell_Exhaustion_And_CD38_Treg")
  ) / 4
  df$CD38_Dual_Composite_Index <- 0.5 * df$CD38_Tumor_Sensitivity_Index + 0.5 * df$CD38_Immune_ADCC_Index
  df
}

  # Zero-shot transfer of trained TrackA_Tumor_ElasticNet (from S-BSST2098 Bulk) onto external cohorts
  predict_from_saved <- function(res_obj, new_df, prefix = "") {
    feats <- res_obj$scaler$features
    X <- matrix(NA_real_, nrow = nrow(new_df), ncol = length(feats), dimnames = list(NULL, feats))
    for (j in seq_along(feats)) {
      f <- feats[j]
      c_pref <- paste0(prefix, f)
      if (f %in% colnames(new_df)) {
        X[, j] <- as.numeric(new_df[[f]])
      } else if (c_pref %in% colnames(new_df)) {
        X[, j] <- as.numeric(new_df[[c_pref]])
      } else {
        X[, j] <- res_obj$scaler$meds[j]
      }
      X[is.na(X[, j]), j] <- median(X[, j], na.rm = TRUE)
      X[is.na(X[, j]), j] <- 0
    }
    # Within-cohort z-scaling for platform-invariant zero-shot transfer
    X_s <- apply(X, 2, z_safe)
    if (!is.matrix(X_s)) X_s <- matrix(X_s, nrow = nrow(X))
    as.numeric(predict(res_obj$final_model, newx = X_s, s = "lambda.min", type = "response"))
  }

  # Zero-shot transfer to S-BSST2098 MMPC pseudobulk (14 patients)
  mmpc_df$ZS_TumorEnet_Prob <- predict_from_saved(bulk_results$TrackA_Tumor_ElasticNet, mmpc_df, prefix = "PB_ssGSEA_")
  mmpc_df <- compute_universal_indices(mmpc_df, prefix = "PB_ssGSEA_")
  cat(sprintf("ZERO-SHOT Transfer -> S-BSST2098 MMPC Pseudobulk (n=%d): Universal Tumor Sensitivity AUC=%.3f | Bulk-trained Tumor ElasticNet AUC=%.3f\n",
              nrow(mmpc_df),
              calc_auc(mmpc_df$response_bin, mmpc_df$CD38_Tumor_Sensitivity_Index),
              calc_auc(mmpc_df$response_bin, mmpc_df$ZS_TumorEnet_Prob)))

  if (file.exists("data/processed/gse161195_patient_timepoint_features.csv")) {
    kydar_df <- read_csv("data/processed/gse161195_patient_timepoint_features.csv", show_col_types = FALSE)
    kydar_df <- compute_universal_indices(kydar_df, prefix = "PB_ssGSEA_")
    kydar_df$ZS_TumorEnet_RespProb <- predict_from_saved(bulk_results$TrackA_Tumor_ElasticNet, kydar_df, prefix = "PB_ssGSEA_")
    write_csv(kydar_df, "results/models/gse161195_scored_longitudinal.csv")

    kb <- kydar_df %>% filter(timepoint == "Baseline")
    kp <- kydar_df %>% filter(timepoint %in% c("Cycle4", "Cycle10")) %>%
      group_by(patient_id) %>% arrange(desc(timepoint == "Cycle10")) %>% slice(1) %>% ungroup()
    pids <- intersect(kb$patient_id, kp$patient_id)
    if (length(pids) >= 5) {
      b_m <- kb %>% filter(patient_id %in% pids) %>% arrange(patient_id)
      p_m <- kp %>% filter(patient_id %in% pids) %>% arrange(patient_id)
      wt_res <- suppressWarnings(wilcox.test(p_m$CD38_Tumor_Resistance_Index, b_m$CD38_Tumor_Resistance_Index, paired = TRUE))
      wt_zs  <- suppressWarnings(wilcox.test(p_m$ZS_TumorEnet_RespProb, b_m$ZS_TumorEnet_RespProb, paired = TRUE))
      cat(sprintf("ZERO-SHOT GSE161195 KYDAR Longitudinal Dara-KRd (n=%d paired patients):\n", length(pids)))
      cat(sprintf("  CD38_Tumor_Resistance_Index: Baseline=%.3f -> Post-Dara-KRd=%.3f (%.1f%% increased, paired Wilcoxon p=%.4f)\n",
                  mean(b_m$CD38_Tumor_Resistance_Index), mean(p_m$CD38_Tumor_Resistance_Index),
                  100 * mean(p_m$CD38_Tumor_Resistance_Index > b_m$CD38_Tumor_Resistance_Index),
                  wt_res$p.value))
      cat(sprintf("  Bulk-Trained Tumor ElasticNet RespProb: Baseline=%.3f -> Post-Dara-KRd=%.3f (%.1f%% decreased, paired Wilcoxon p=%.4f)\n",
                  mean(b_m$ZS_TumorEnet_RespProb), mean(p_m$ZS_TumorEnet_RespProb),
                  100 * mean(p_m$ZS_TumorEnet_RespProb < b_m$ZS_TumorEnet_RespProb),
                  wt_zs$p.value))
    }
  }

cat("\n======================================================================\n")
cat("ANALYSIS 4: MMRF-COMMPASS Survival & Predictive vs Prognostic Interaction (Dara n=46 vs Matched Ctrl n=200)\n")
cat("======================================================================\n")

if (file.exists("data/processed/commpass_patient_level_features.csv")) {
  cp <- read_csv("data/processed/commpass_patient_level_features.csv", show_col_types = FALSE) %>%
    filter(!is.na(os_days), os_days > 0, !is.na(os_event)) %>%
    compute_universal_indices(prefix = "") %>%
    mutate(
      os_months = os_days / 30.4375,
      ttnt_months = dara_ttnt_days / 30.4375,
      post_dara_os_months = ifelse(!is.na(post_dara_os_days) & post_dara_os_days > 0, post_dara_os_days / 30.4375, NA_real_),
      iss_clean = factor(ifelse(is.na(iss_stage) | iss_stage == "Unknown", "Unknown", iss_stage),
                         levels = c("I", "II", "III", "Unknown")),
      dara_num = as.integer(has_dara),
      age_clean = ifelse(is.na(age_years), median(age_years, na.rm = TRUE), age_years)
    )

  # Standardize candidate risk predictors (positive = higher risk / resistance)
  eval_scores <- c(
    "CD38_Tumor_Resistance_Index",
    "Gene_CD38",
    "CD38_Target_Positive_Regulators",
    "CDC_Complement_Inhibitors",
    "ADCP_DontEatMe_Checkpoints",
    "UPR_ProteinFolding_KYDAR_Resistance",
    "OXPHOS_Mitochondrial_Hypoxia",
    "Proliferation_MYC_HighRisk",
    "Tumor_NFkB_Inflammatory_Resistance",
    "Isatuximab_1q_FOXM1_DirectDeath_Axis",
    "Ratio_CD38_vs_CDC",
    "Bench_Cheng_NFkB34",
    "Bench_HighRisk_Prolif"
  )
  eval_scores <- intersect(eval_scores, colnames(cp))

  cp_dara <- cp %>% filter(has_dara)
  cp_ctrl <- cp %>% filter(!has_dara)
  has_enough_ctrl <- nrow(cp_ctrl) >= 30 && sum(cp_ctrl$os_event == 1, na.rm = TRUE) >= 10
  cat(sprintf("CoMMpass analysis sample sizes: Dara=%d | Controls=%d (Ctrl Cox/Interaction enabled=%s)\n",
              nrow(cp_dara), nrow(cp_ctrl), has_enough_ctrl))

  cox_rows <- lapply(eval_scores, function(sc) {
    df_tmp <- cp %>% mutate(z_sc = z_safe(.data[[sc]]))
    d_sub <- df_tmp %>% filter(has_dara)
    c_sub <- df_tmp %>% filter(!has_dara)

    # 1) Dara OS (univariate)
    f_d_os <- tryCatch(coxph(Surv(os_months, os_event) ~ z_sc, data = d_sub), error = function(e) NULL)
    # 2) Dara TTNT (rwPFS proxy after Dara initiation!)
    d_ttnt <- d_sub %>% filter(!is.na(ttnt_months), ttnt_months > 0, !is.na(dara_ttnt_event))
    f_d_ttnt <- if (nrow(d_ttnt) >= 15 && sum(d_ttnt$dara_ttnt_event == 1) >= 5) {
      tryCatch(coxph(Surv(ttnt_months, dara_ttnt_event) ~ z_sc, data = d_ttnt), error = function(e) NULL)
    } else NULL
    # 3) Control OS & Formal Treatment x Score Interaction (only when >=30 controls downloaded)
    f_c_os <- if (has_enough_ctrl) tryCatch(coxph(Surv(os_months, os_event) ~ z_sc, data = c_sub), error = function(e) NULL) else NULL
    f_int  <- if (has_enough_ctrl) tryCatch(coxph(Surv(os_months, os_event) ~ z_sc * dara_num + iss_clean + age_clean, data = df_tmp), error = function(e) NULL) else NULL

    get_cox_stat <- function(fit, term = "z_sc") {
      if (is.null(fit)) return(c(hr = NA_real_, p = NA_real_, cidx = NA_real_))
      s <- summary(fit)
      if (!(term %in% rownames(s$coefficients))) return(c(hr = NA_real_, p = NA_real_, cidx = NA_real_))
      c(
        hr = unname(s$coefficients[term, "exp(coef)"]),
        p = unname(s$coefficients[term, "Pr(>|z|)"]),
        cidx = unname(s$concordance["C"])
      )
    }

    sd_os <- get_cox_stat(f_d_os, "z_sc")
    sd_tt <- get_cox_stat(f_d_ttnt, "z_sc")
    sc_os <- get_cox_stat(f_c_os, "z_sc")
    sint  <- get_cox_stat(f_int, "z_sc:dara_num")

    tibble(
      score = sc,
      Dara_TTNT_HR = round(sd_tt["hr"], 3),
      Dara_TTNT_p = signif(sd_tt["p"], 3),
      Dara_TTNT_C = round(sd_tt["cidx"], 3),
      Dara_OS_HR = round(sd_os["hr"], 3),
      Dara_OS_p = signif(sd_os["p"], 3),
      Dara_OS_C = round(sd_os["cidx"], 3),
      Ctrl_OS_HR = round(sc_os["hr"], 3),
      Ctrl_OS_p = signif(sc_os["p"], 3),
      Ctrl_OS_C = round(sc_os["cidx"], 3),
      Interaction_HR = round(sint["hr"], 3),
      Interaction_p = signif(sint["p"], 3)
    )
  }) %>% bind_rows() %>% arrange(Dara_TTNT_p)

  write_csv(cox_rows, "results/models/commpass_predictive_vs_prognostic_cox.csv")
  write_csv(cp, "results/models/commpass_scored_patients.csv")
  cat("\nMMRF-COMMPASS Predictive vs Prognostic Cox & Treatment Interaction Results:\n")
  print(as.data.frame(cox_rows))

  # Incremental C-index in Dara TTNT & OS over clinical baseline (ISS + Age + Gene_CD38)
  d_tt <- cp %>% filter(has_dara, !is.na(ttnt_months), ttnt_months > 0, !is.na(dara_ttnt_event))
  if (nrow(d_tt) >= 20 && sum(d_tt$dara_ttnt_event == 1) >= 5) {
    m_base <- coxph(Surv(ttnt_months, dara_ttnt_event) ~ iss_clean + age_clean, data = d_tt)
    m_cd38 <- coxph(Surv(ttnt_months, dara_ttnt_event) ~ iss_clean + age_clean + Gene_CD38, data = d_tt)
    m_full <- coxph(Surv(ttnt_months, dara_ttnt_event) ~ iss_clean + age_clean + CD38_Tumor_Resistance_Index + Proliferation_MYC_HighRisk, data = d_tt)
    cat(sprintf("\nIncremental C-index for Dara TTNT (rwPFS, n=%d, events=%d):\n  ISS+Age=%.3f | +CD38=%.3f | +CD38_Resistance+Prolif=%.3f\n",
                nrow(d_tt), sum(d_tt$dara_ttnt_event == 1),
                summary(m_base)$concordance["C"],
                summary(m_cd38)$concordance["C"],
                summary(m_full)$concordance["C"]))
  }
}

cat("\n======================================================================\n")
cat("ANALYSIS 5: Independent Pre-CD38 Era Negative Controls (GSE24080 n=559, GSE19784 n=328, GSE9782 n=264)\n")
cat("======================================================================\n")

if (file.exists("data/processed/gse24080_features.csv")) {
  g24 <- read_csv("data/processed/gse24080_features.csv", show_col_types = FALSE) %>%
    compute_universal_indices(prefix = "") %>%
    mutate(
      efs24_event = suppressWarnings(as.integer(str_extract(as.character(efs_milestone_outcome_24_months_), "[01]$"))),
      os24_event  = suppressWarnings(as.integer(str_extract(as.character(os_milestone_outcome_24_months_), "[01]$")))
    )
  check_cols <- intersect(c(
    "CD38_Tumor_Resistance_Index", "Gene_CD38", "CD38_Target_Positive_Regulators",
    "CDC_Complement_Inhibitors", "UPR_ProteinFolding_KYDAR_Resistance",
    "Proliferation_MYC_HighRisk", "Tumor_NFkB_Inflammatory_Resistance",
    "Isatuximab_1q_FOXM1_DirectDeath_Axis", "Bench_Cheng_NFkB34", "Bench_HighRisk_Prolif"
  ), colnames(g24))

  g24_res <- lapply(check_cols, function(sc) {
    auc_efs <- calc_auc(g24$efs24_event, g24[[sc]])
    auc_os  <- calc_auc(g24$os24_event, g24[[sc]])
    tibble(
      score = sc,
      GSE24080_EFS24_AUC = round(auc_efs, 4),
      GSE24080_OS24_AUC  = round(auc_os, 4),
      GSE24080_abs_OS24_AUC = round(max(auc_os, 1 - auc_os), 4)
    )
  }) %>% bind_rows() %>% arrange(desc(GSE24080_abs_OS24_AUC))
  write_csv(g24_res, "results/models/gse24080_precd38_negative_control.csv")
  cat("\nGSE24080 (UAMS Pre-CD38, n=559) 24-month EFS & OS Benchmark (Separates Prognostic vs CD38-Predictive):\n")
  print(as.data.frame(g24_res))
}

if (file.exists("data/processed/gse19784_features.csv")) {
  g19 <- read_csv("data/processed/gse19784_features.csv", show_col_types = FALSE) %>%
    compute_universal_indices(prefix = "")
  if ("cluster" %in% colnames(g19)) {
    sub_tbl <- g19 %>%
      filter(!is.na(cluster), nzchar(cluster)) %>%
      group_by(cluster) %>%
      summarise(
        n = n(),
        mean_CD38 = round(mean(Gene_CD38, na.rm = TRUE), 3),
        mean_Tumor_Sens = round(mean(CD38_Tumor_Sensitivity_Index, na.rm = TRUE), 3),
        mean_NFkB = round(mean(Tumor_NFkB_Inflammatory_Resistance, na.rm = TRUE), 3),
        mean_Isa_1q_FOXM1 = round(mean(Isatuximab_1q_FOXM1_DirectDeath_Axis, na.rm = TRUE), 3),
        .groups = "drop"
      ) %>% arrange(desc(mean_Tumor_Sens))
    write_csv(sub_tbl, "results/models/gse19784_subtype_cd38_landscape.csv")
    cat("\nGSE19784 (HOVON-65, n=328) CD38 Sensitivity Landscape Across MM Molecular Subtypes:\n")
    print(as.data.frame(sub_tbl))
  }
}

cat("\nALL MODELING & MULTI-COHORT VALIDATION ANALYSES COMPLETED!\n")
