#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(stringr)
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
  library(survival)
  library(survminer)
  library(pheatmap)
})

dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)

theme_pub <- function(base_size = 11) {
  theme_classic(base_size = base_size) +
    theme(
      plot.title = element_text(face = "bold", size = base_size + 1, hjust = 0),
      plot.subtitle = element_text(color = "grey30", size = base_size - 1),
      axis.title = element_text(face = "bold"),
      axis.text = element_text(color = "black"),
      legend.title = element_text(face = "bold"),
      strip.background = element_rect(fill = "grey95", color = NA),
      strip.text = element_text(face = "bold")
    )
}

compute_roc_curve <- function(y, prob) {
  ok <- !is.na(y) & !is.na(prob)
  y <- as.integer(y[ok]); prob <- as.numeric(prob[ok])
  ord <- order(prob, decreasing = TRUE)
  y <- y[ord]
  tpr <- c(0, cumsum(y == 1) / sum(y == 1))
  fpr <- c(0, cumsum(y == 0) / sum(y == 0))
  tibble(fpr = fpr, tpr = tpr)
}

# ==============================================================================
# FIGURE 1: S-BSST2098 Bulk Nested 5x5 CV Benchmark, ROC & Dual Feature Weights
# ==============================================================================
if (file.exists("results/models/sbsst2098_bulk_nested_cv_benchmark.csv")) {
  cat("Generating Figure 1 (S-BSST2098 Bulk Nested CV Benchmark)...\n")
  bench <- read_csv("results/models/sbsst2098_bulk_nested_cv_benchmark.csv", show_col_types = FALSE) %>%
    mutate(
      category = case_when(
        grepl("^Baseline", model) ~ "Baseline",
        grepl("^TrackA", model)   ~ "Tumor Axis Only",
        grepl("^TrackB", model)   ~ "BME Axis Only",
        TRUE                      ~ "Dual-Compartment"
      ),
      model_label = gsub("_", " ", model)
    ) %>%
    arrange(oof_auc) %>%
    mutate(model_label = factor(model_label, levels = model_label))

  p1a <- ggplot(bench, aes(x = oof_auc, y = model_label, color = category)) +
    geom_vline(xintercept = 0.5, linetype = "dashed", color = "grey60") +
    geom_errorbar(aes(xmin = auc_ci_low, xmax = auc_ci_high), width = 0.25, linewidth = 0.7, orientation = "y") +
    geom_point(size = 3.2) +
    geom_text(aes(label = sprintf("%.3f", oof_auc)), nudge_y = 0.32, size = 3, show.legend = FALSE) +
    scale_color_manual(values = c(
      "Baseline" = "#7F8C8D",
      "Tumor Axis Only" = "#2980B9",
      "BME Axis Only" = "#E67E22",
      "Dual-Compartment" = "#C0392B"
    )) +
    scale_x_continuous(limits = c(0.25, 1.02)) +
    labs(
      title = "A. Repeated Nested 5x5 CV (IFM2017-03 Bulk, n=43)",
      subtitle = "Strict in-fold scaling & tuning; 95% bootstrap CI",
      x = "Out-of-Fold AUROC (Resp vs NR)", y = NULL, color = "Model Track"
    ) +
    theme_pub() +
    theme(legend.position = "bottom")

  oof <- read_csv("results/models/sbsst2098_bulk_oof_predictions.csv", show_col_types = FALSE)
  roc_models <- c(
    "Dual_TumorBME_ElasticNet", "Dual_TumorBME_RF",
    "TrackB_BME_ElasticNet", "TrackA_Tumor_ElasticNet",
    "Baseline_Cheng_Bulk8", "Baseline_CD38_Only"
  )
  roc_df <- bind_rows(lapply(roc_models, function(m) {
    col <- paste0("prob_", m)
    if (!(col %in% colnames(oof))) return(NULL)
    auc_v <- bench$oof_auc[bench$model == m][1]
    compute_roc_curve(oof$response_binary, oof[[col]]) %>%
      mutate(Model = sprintf("%s (AUC=%.3f)", gsub("_", " ", m), auc_v))
  }))

  p1b <- ggplot(roc_df, aes(x = fpr, y = tpr, color = Model)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey65") +
    geom_path(linewidth = 0.95) +
    labs(
      title = "B. Out-of-Fold ROC Curves",
      x = "False Positive Rate (1 - Specificity)",
      y = "True Positive Rate (Sensitivity)"
    ) +
    theme_pub() +
    theme(legend.position = c(0.62, 0.28),
          legend.background = element_rect(fill = alpha("white", 0.85), color = "grey85"),
          legend.text = element_text(size = 8))

  wts <- read_csv("results/models/sbsst2098_dual_enet_feature_weights.csv", show_col_types = FALSE) %>%
    slice_head(n = 14) %>%
    mutate(
      direction = ifelse(mean_weight >= 0, "Associated with Response (CR)", "Associated with Resistance (NR)"),
      feature_clean = gsub("_", " ", feature)
    ) %>%
    arrange(mean_weight) %>%
    mutate(feature_clean = factor(feature_clean, levels = feature_clean))

  p1c <- ggplot(wts, aes(x = mean_weight, y = feature_clean, fill = direction)) +
    geom_vline(xintercept = 0, color = "black", linewidth = 0.4) +
    geom_col(width = 0.72) +
    geom_text(aes(label = sprintf("%.0f%%", 100 * selection_freq),
                  hjust = ifelse(mean_weight >= 0, -0.15, 1.15)), size = 2.8) +
    scale_fill_manual(values = c(
      "Associated with Response (CR)" = "#1B9E77",
      "Associated with Resistance (NR)" = "#D95F02"
    )) +
    labs(
      title = "C. Dual ElasticNet Feature Weights (% Fold Selection)",
      x = "Mean Standardized Weight Across 25 Nested Folds", y = NULL, fill = NULL
    ) +
    theme_pub() +
    theme(legend.position = "bottom")

  fig1 <- (p1a | p1b) / p1c + plot_layout(heights = c(1.1, 1.0))
  ggsave("results/figures/Fig1_S_BSST2098_Bulk_Benchmark_and_ROC.png", fig1, width = 13, height = 10.5, dpi = 300)
  ggsave("results/figures/Fig1_S_BSST2098_Bulk_Benchmark_and_ROC.pdf", fig1, width = 13, height = 10.5)
}

# ==============================================================================
# FIGURE 2: Single-Cell MMPC RNA + Surface CD38 ADT + Subclone Tail (n=14)
# ==============================================================================
if (file.exists("data/processed/sbsst2098_mmpc_patient_features.csv") &&
    file.exists("results/models/sbsst2098_mmpc_lopocv_benchmark.csv")) {
  cat("Generating Figure 2 (Single-Cell MMPC RNA+ADT & LOPOCV)...\n")
  mmpc <- read_csv("data/processed/sbsst2098_mmpc_patient_features.csv", show_col_types = FALSE)
  sc_b <- read_csv("results/models/sbsst2098_mmpc_lopocv_benchmark.csv", show_col_types = FALSE) %>%
    arrange(lopocv_auc) %>%
    mutate(model_label = factor(gsub("_", " ", model), levels = gsub("_", " ", model)))

  ct <- suppressWarnings(cor.test(mmpc$RNA_CD38__mean, mmpc$ADT_CD38__mean, method = "spearman"))
  p2a <- ggplot(mmpc, aes(x = RNA_CD38__mean, y = ADT_CD38__mean, color = Response)) +
    geom_smooth(method = "lm", se = TRUE, color = "grey45", fill = "grey88", linewidth = 0.7) +
    geom_point(aes(size = n_cells), alpha = 0.9) +
    geom_text_repel(aes(label = Patient), size = 2.8, max.overlaps = 20, box.padding = 0.35, show.legend = FALSE) +
    scale_color_manual(values = c("CR" = "#1B9E77", "NR" = "#D95F02")) +
    labs(
      title = "A. Surface CD38 Protein (ADT) vs CD38 mRNA in MMPC",
      subtitle = sprintf("n=14 IFM2017-03 patients (12,928 cells); Spearman rho=%.3f, p=%.3f", ct$estimate, ct$p.value),
      x = "Mean Single-Cell CD38 mRNA (log1p CP10K)",
      y = "Mean Surface CD38 Protein ADT (log1p)",
      size = "MMPC Cells"
    ) +
    theme_pub()

  p2b <- ggplot(sc_b, aes(x = lopocv_auc, y = model_label)) +
    geom_vline(xintercept = 0.5, linetype = "dashed", color = "grey60") +
    geom_errorbar(aes(xmin = auc_ci_low, xmax = auc_ci_high), width = 0.25, color = "#2C3E50", orientation = "y") +
    geom_point(size = 3.5, color = "#C0392B") +
    geom_text(aes(label = sprintf("%.3f", lopocv_auc)), nudge_y = 0.34, size = 3) +
    scale_x_continuous(limits = c(-0.02, 1.06)) +
    labs(
      title = "B. Single-Cell MMPC Strict LOPOCV (6 CR vs 8 NR)",
      subtitle = "Leave-One-Patient-Out CV; RNA + ADT + Subclone Tails",
      x = "LOPOCV AUROC", y = NULL
    ) +
    theme_pub()

  p2c <- ggplot(mmpc, aes(x = Response, y = CD38_Target_Positive_Regulators__q90, fill = Response)) +
    geom_boxplot(width = 0.48, alpha = 0.75, outlier.shape = NA) +
    geom_jitter(width = 0.12, size = 2.8) +
    scale_fill_manual(values = c("CR" = "#1B9E77", "NR" = "#D95F02")) +
    labs(
      title = "C. Zero-Shot CD38 Positive Regulators (q90 Tail)",
      subtitle = "Prior module AUROC = 0.917, Wilcoxon p = 0.008",
      x = "IFM2017-03 Clinical Response",
      y = "Single-Cell UCell Score (90th Percentile)"
    ) +
    theme_pub() +
    theme(legend.position = "none")

  p2d <- ggplot(mmpc, aes(x = Response, y = Tumor_NFkB_Inflammatory_Resistance__q90, fill = Response)) +
    geom_boxplot(width = 0.48, alpha = 0.75, outlier.shape = NA) +
    geom_jitter(width = 0.12, size = 2.8) +
    scale_fill_manual(values = c("CR" = "#1B9E77", "NR" = "#D95F02")) +
    labs(
      title = "D. Tumor NF-kB Resistance Program (q90 Tail)",
      x = "IFM2017-03 Clinical Response",
      y = "Single-Cell UCell Score (90th Percentile)"
    ) +
    theme_pub() +
    theme(legend.position = "none")

  fig2 <- (p2a | p2b) / (p2c | p2d)
  ggsave("results/figures/Fig2_SingleCell_MMPC_RNA_ADT_Subclone.png", fig2, width = 13, height = 9.5, dpi = 300)
  ggsave("results/figures/Fig2_SingleCell_MMPC_RNA_ADT_Subclone.pdf", fig2, width = 13, height = 9.5)
}

# ==============================================================================
# FIGURE 3: GSE161195 KYDAR Longitudinal Selection Under Dara-KRd
# ==============================================================================
if (file.exists("results/models/gse161195_scored_longitudinal.csv") &&
    file.exists("results/features/gse161195_longitudinal_dara_selection.csv")) {
  cat("Generating Figure 3 (GSE161195 KYDAR Longitudinal Dara-KRd Selection)...\n")
  kd <- read_csv("results/models/gse161195_scored_longitudinal.csv", show_col_types = FALSE)
  sel <- read_csv("results/features/gse161195_longitudinal_dara_selection.csv", show_col_types = FALSE)

  kb <- kd %>% filter(timepoint == "Baseline")
  kp <- kd %>% filter(timepoint %in% c("Cycle4", "Cycle10")) %>%
    group_by(patient_id) %>% arrange(desc(timepoint == "Cycle10")) %>% slice(1) %>% ungroup()
  pids <- intersect(kb$patient_id, kp$patient_id)

  paired_df <- bind_rows(
    kb %>% filter(patient_id %in% pids) %>% mutate(Stage = "Baseline"),
    kp %>% filter(patient_id %in% pids) %>% mutate(Stage = "Post-Dara-KRd")
  ) %>%
    mutate(Stage = factor(Stage, levels = c("Baseline", "Post-Dara-KRd")))

  b_ord <- paired_df %>% filter(Stage == "Baseline") %>% arrange(patient_id)
  p_ord <- paired_df %>% filter(Stage == "Post-Dara-KRd") %>% arrange(patient_id)
  p_nfkb <- suppressWarnings(wilcox.test(p_ord$Tumor_NFkB_Inflammatory_Resistance__mean, b_ord$Tumor_NFkB_Inflammatory_Resistance__mean, paired = TRUE)$p.value)
  p_cd47 <- suppressWarnings(wilcox.test(p_ord$RNA_CD47__mean, b_ord$RNA_CD47__mean, paired = TRUE)$p.value)

  p3a <- ggplot(paired_df, aes(x = Stage, y = Tumor_NFkB_Inflammatory_Resistance__mean, group = patient_id)) +
    geom_line(color = "grey65", alpha = 0.8) +
    geom_point(aes(color = Stage), size = 2.8) +
    geom_boxplot(aes(group = Stage, fill = Stage), width = 0.32, alpha = 0.25, outlier.shape = NA) +
    scale_color_manual(values = c("Baseline" = "#2980B9", "Post-Dara-KRd" = "#C0392B")) +
    scale_fill_manual(values = c("Baseline" = "#2980B9", "Post-Dara-KRd" = "#C0392B")) +
    labs(
      title = sprintf("A. Tumor NF-kB Selection (n=%d Paired, 82.6%% Up)", length(pids)),
      subtitle = sprintf("Paired Wilcoxon p = %.2e (FDR = 0.0014)", p_nfkb),
      x = NULL, y = "Single-Cell NF-kB Resistance UCell Score"
    ) +
    theme_pub() + theme(legend.position = "none")

  p3b <- ggplot(paired_df, aes(x = Stage, y = RNA_CD47__mean, group = patient_id)) +
    geom_line(color = "grey65", alpha = 0.8) +
    geom_point(aes(color = Stage), size = 2.8) +
    geom_boxplot(aes(group = Stage, fill = Stage), width = 0.32, alpha = 0.25, outlier.shape = NA) +
    scale_color_manual(values = c("Baseline" = "#2980B9", "Post-Dara-KRd" = "#C0392B")) +
    scale_fill_manual(values = c("Baseline" = "#2980B9", "Post-Dara-KRd" = "#C0392B")) +
    labs(
      title = sprintf("B. CD47 ADCP Escape Selection (n=%d Paired, 82.6%% Up)", length(pids)),
      subtitle = sprintf("Paired Wilcoxon p = %.2e (FDR = 0.0017)", p_cd47),
      x = NULL, y = "Mean Single-Cell CD47 (log1p CP10K)"
    ) +
    theme_pub() + theme(legend.position = "none")

  top_sel <- sel %>%
    filter(grepl("__mean$|pct_RNA_CD38_low", feature)) %>%
    slice_head(n = 15) %>%
    mutate(
      dir = ifelse(delta_Post_minus_Base >= 0, "Enriched Post-Dara-KRd", "Depleted Post-Dara-KRd"),
      feat_clean = trimws(gsub("__mean$", "", feature)),
      feat_clean = gsub("_", " ", feat_clean)
    ) %>%
    arrange(delta_Post_minus_Base) %>%
    mutate(feat_clean = factor(feat_clean, levels = feat_clean))

  p3c <- ggplot(top_sel, aes(x = delta_Post_minus_Base, y = feat_clean, color = dir)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey60") +
    geom_segment(aes(x = 0, xend = delta_Post_minus_Base, y = feat_clean, yend = feat_clean), linewidth = 0.8) +
    geom_point(aes(size = -log10(pmax(paired_wilcox_p, 1e-6)))) +
    scale_color_manual(values = c("Enriched Post-Dara-KRd" = "#C0392B", "Depleted Post-Dara-KRd" = "#2980B9")) +
    labs(
      title = "C. Paired Molecular Programs Selected Under Dara-KRd (KYDAR)",
      x = "Mean Paired Shift (Post-Dara-KRd minus Baseline)", y = NULL,
      color = NULL, size = "-log10(p)"
    ) +
    theme_pub() + theme(legend.position = "bottom")

  fig3 <- (p3a | p3b) / p3c + plot_layout(heights = c(1, 1.15))
  ggsave("results/figures/Fig3_GSE161195_KYDAR_Longitudinal_Evolution.png", fig3, width = 12.5, height = 9.5, dpi = 300)
  ggsave("results/figures/Fig3_GSE161195_KYDAR_Longitudinal_Evolution.pdf", fig3, width = 12.5, height = 9.5)
}

# ==============================================================================
# FIGURE 4: MMRF-COMMPASS Predictive vs Prognostic Cox & Survival Curves
# ==============================================================================
if (file.exists("results/models/commpass_predictive_vs_prognostic_cox.csv") &&
    file.exists("results/models/commpass_scored_patients.csv")) {
  cat("Generating Figure 4 (MMRF-COMMPASS Predictive vs Prognostic)...\n")
  cox_tbl <- read_csv("results/models/commpass_predictive_vs_prognostic_cox.csv", show_col_types = FALSE)
  td_tbl <- if (file.exists("results/models/commpass_timedep_iptw_interaction.csv")) {
    read_csv("results/models/commpass_timedep_iptw_interaction.csv", show_col_types = FALSE)
  } else NULL
  cp <- read_csv("results/models/commpass_scored_patients.csv", show_col_types = FALSE)

  fp_df <- cox_tbl %>%
    select(score, Dara_TTNT_HR, Dara_OS_HR, Ctrl_OS_HR, Interaction_p) %>%
    { if (!is.null(td_tbl)) left_join(., td_tbl %>% select(score, TD_Interaction_p, TD_IPTW_Int_p), by = "score") else mutate(., TD_Interaction_p = NA_real_, TD_IPTW_Int_p = NA_real_) } %>%
    pivot_longer(cols = c(Dara_TTNT_HR, Dara_OS_HR, Ctrl_OS_HR), names_to = "Cohort", values_to = "HR") %>%
    mutate(
      Cohort = recode(Cohort,
        Dara_TTNT_HR = "Dara Cohort (TTNT / rwPFS, n=46)",
        Dara_OS_HR   = "Dara Cohort (OS, n=46)",
        Ctrl_OS_HR   = "Matched Non-Dara Control (OS, n=200)"
      ),
      score_clean = gsub("_", " ", score),
      score_label = ifelse(
        !is.na(TD_Interaction_p) & TD_Interaction_p < 0.10,
        sprintf("%s  [TD p_int=%.3f]", score_clean, TD_Interaction_p),
        score_clean
      )
    ) %>%
    filter(!is.na(HR), HR > 0, HR < 15)

  ord_levels <- fp_df %>%
    group_by(score_label) %>%
    summarise(ord_val = mean(log2(HR), na.rm = TRUE), .groups = "drop") %>%
    arrange(ord_val) %>%
    pull(score_label)
  fp_df$score_label <- factor(fp_df$score_label, levels = ord_levels)

  p4a <- ggplot(fp_df, aes(x = log2(HR), y = score_label, color = Cohort, shape = Cohort)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey55") +
    geom_point(position = position_dodge(width = 0.55), size = 3.1) +
    scale_color_manual(values = c(
      "Dara Cohort (TTNT / rwPFS, n=46)" = "#C0392B",
      "Dara Cohort (OS, n=46)" = "#E67E22",
      "Matched Non-Dara Control (OS, n=200)" = "#2980B9"
    )) +
    labs(
      title = "A. MMRF-COMMPASS: Daratumumab (n=46) vs Matched Non-Dara Controls (n=200)",
      subtitle = "Per-1 SD log2(HR); brackets annotate Time-Dependent Cox treatment interaction p-values (zero immortal-time bias)",
      x = "log2(Hazard Ratio per SD)", y = NULL, color = NULL, shape = NULL
    ) +
    theme_pub() + theme(legend.position = "bottom")

  # KM plots for top real-world CoMMpass Daratumumab TTNT & OS predictors
  d_tt <- cp %>% filter(has_dara, !is.na(ttnt_months), ttnt_months > 0, !is.na(dara_ttnt_event)) %>%
    mutate(Risk_Group = ifelse(ADCP_DontEatMe_Checkpoints < median(ADCP_DontEatMe_Checkpoints, na.rm = TRUE),
                               "Low ADCP Checkpoint", "High ADCP Checkpoint"))
  fit_d <- survfit(Surv(ttnt_months, dara_ttnt_event) ~ Risk_Group, data = d_tt)
  lr_d  <- survdiff(Surv(ttnt_months, dara_ttnt_event) ~ Risk_Group, data = d_tt)
  pval_d <- 1 - pchisq(lr_d$chisq, df = 1)

  make_km_gg <- function(fit, title_txt, pval, xlab_txt, cols_vec) {
    df_s <- broom::tidy(fit) %>%
      mutate(strata = sub("^Risk_Group=", "", strata))
    ggplot(df_s, aes(x = time, y = estimate, color = strata)) +
      geom_step(linewidth = 1) +
      scale_color_manual(values = cols_vec) +
      scale_y_continuous(limits = c(0, 1.02)) +
      labs(
        title = title_txt,
        subtitle = sprintf("Log-rank p = %.4f", pval),
        x = xlab_txt, y = "Event-Free Probability", color = NULL
      ) +
      theme_pub() + theme(legend.position = "bottom")
  }

  p4b <- make_km_gg(fit_d, sprintf("B. Dara TTNT/rwPFS by ADCP Checkpoint (n=%d)", nrow(d_tt)),
                    pval_d, "Months from Daratumumab Start",
                    c("Low ADCP Checkpoint" = "#C0392B", "High ADCP Checkpoint" = "#1B9E77"))

  d_os_df <- cp %>% filter(has_dara, !is.na(os_months), os_months > 0, !is.na(os_event)) %>%
    mutate(Risk_Group = ifelse(Isatuximab_1q_FOXM1_DirectDeath_Axis >= median(Isatuximab_1q_FOXM1_DirectDeath_Axis, na.rm = TRUE),
                               "High 1q+/FOXM1 Axis", "Low 1q+/FOXM1 Axis"))
  fit_dos <- survfit(Surv(os_months, os_event) ~ Risk_Group, data = d_os_df)
  lr_dos  <- survdiff(Surv(os_months, os_event) ~ Risk_Group, data = d_os_df)
  pval_dos <- 1 - pchisq(lr_dos$chisq, df = 1)
  p4c <- make_km_gg(fit_dos, sprintf("C. Dara OS by 1q+/FOXM1 Axis (n=%d)", nrow(d_os_df)),
                    pval_dos, "Overall Survival (Months)",
                    c("High 1q+/FOXM1 Axis" = "#C0392B", "Low 1q+/FOXM1 Axis" = "#1B9E77"))

  fig4 <- p4a / (p4b | p4c) + plot_layout(heights = c(1.15, 1.0))
  ggsave("results/figures/Fig4_CoMMpass_Predictive_vs_Prognostic.png", fig4, width = 12.5, height = 10, dpi = 300)
  ggsave("results/figures/Fig4_CoMMpass_Predictive_vs_Prognostic.pdf", fig4, width = 12.5, height = 10)
}

# ==============================================================================
# FIGURE 5: Pre-CD38 Negative Control Quadrant + HOVON-65 Subtype Landscape
# ==============================================================================
if (file.exists("results/models/gse24080_precd38_negative_control.csv") &&
    file.exists("results/features/sbsst2098_bulk_univariate_screening.csv")) {
  cat("Generating Figure 5 (Predictive vs Prognostic Quadrant & MM Subtypes)...\n")
  g24 <- read_csv("results/models/gse24080_precd38_negative_control.csv", show_col_types = FALSE)
  sb_u <- read_csv("results/features/sbsst2098_bulk_univariate_screening.csv", show_col_types = FALSE) %>%
    select(score = feature, Dara_abs_AUC = abs_auc_Resp_vs_NR)
  mm_u <- if (file.exists("results/features/sbsst2098_mmpc_univariate_screening.csv")) {
    read_csv("results/features/sbsst2098_mmpc_univariate_screening.csv", show_col_types = FALSE) %>%
      filter(grepl("__mean$", feature)) %>%
      mutate(score = sub("__mean$", "", feature)) %>%
      select(score, Dara_MMPC_abs_AUC = abs_auc)
  } else tibble(score = character(0), Dara_MMPC_abs_AUC = numeric(0))

  quad <- g24 %>%
    left_join(sb_u, by = "score") %>%
    left_join(mm_u, by = "score") %>%
    mutate(
      Dara_Best_AUC = pmax(coalesce(Dara_abs_AUC, 0.5), coalesce(Dara_MMPC_abs_AUC, 0.5)),
      score_clean = gsub("_", " ", score),
      quad_type = case_when(
        Dara_Best_AUC >= 0.70 & GSE24080_abs_OS24_AUC < 0.60 ~ "CD38-Specific Predictive",
        Dara_Best_AUC >= 0.70 & GSE24080_abs_OS24_AUC >= 0.60 ~ "Shared High-Risk / Prognostic",
        TRUE ~ "Weak / Baseline"
      )
    )

  p5a <- ggplot(quad, aes(x = GSE24080_abs_OS24_AUC, y = Dara_Best_AUC, color = quad_type)) +
    geom_vline(xintercept = 0.60, linetype = "dashed", color = "grey60") +
    geom_hline(yintercept = 0.70, linetype = "dashed", color = "grey60") +
    geom_point(size = 3.6) +
    geom_text_repel(aes(label = score_clean), size = 2.8, max.overlaps = 20, box.padding = 0.45, point.padding = 0.3, show.legend = FALSE) +
    scale_color_manual(values = c(
      "CD38-Specific Predictive" = "#1B9E77",
      "Shared High-Risk / Prognostic" = "#D95F02",
      "Weak / Baseline" = "#7F8C8D"
    )) +
    scale_x_continuous(limits = c(0.47, 0.74)) +
    scale_y_continuous(limits = c(0.46, 1.07)) +
    labs(
      title = "A. Predictive vs Prognostic Specificity Quadrant",
      subtitle = "Pre-CD38 Era UAMS GSE24080 (n=559) vs Daratumumab IFM2017-03",
      x = "Pre-CD38 Era OS24 |AUROC| (General Prognosis)",
      y = "Daratumumab Response |AUROC| (IFM2017-03)",
      color = NULL
    ) +
    theme_pub() + theme(legend.position = "bottom")

  if (file.exists("results/models/gse19784_subtype_cd38_landscape.csv")) {
    sub_df <- read_csv("results/models/gse19784_subtype_cd38_landscape.csv", show_col_types = FALSE) %>%
      mutate(label = sprintf("%s (n=%d)", cluster, n))
    p5b <- ggplot(sub_df, aes(x = mean_Tumor_Sens, y = mean_Isa_1q_FOXM1)) +
      geom_vline(xintercept = 0, linetype = "dashed", color = "grey60") +
      geom_point(aes(size = n, color = mean_CD38), alpha = 0.9) +
      geom_text_repel(aes(label = label), size = 2.9, max.overlaps = 20, box.padding = 0.4, point.padding = 0.25) +
      scale_x_continuous(expand = expansion(mult = c(0.14, 0.14))) +
      scale_color_viridis_c(option = "plasma") +
      labs(
        title = "B. MM Subtype CD38 Priming vs Isatuximab 1q+/FOXM1 Axis",
        subtitle = "HOVON-65 GSE19784 (n=328)",
        x = "Mean CD38 Tumor Sensitivity Index",
        y = "Mean Isatuximab 1q+/FOXM1 Axis (ssGSEA)",
        color = "Mean CD38", size = "Subtype n"
      ) +
      theme_pub()
    fig5 <- p5a | p5b
  } else {
    fig5 <- p5a
  }
  ggsave("results/figures/Fig5_PreCD38_Specificity_and_MM_Subtypes.png", fig5, width = 13.5, height = 6.2, dpi = 300)
  ggsave("results/figures/Fig5_PreCD38_Specificity_and_MM_Subtypes.pdf", fig5, width = 13.5, height = 6.2)
}

cat("ALL FIGURES SAVED TO results/figures/!\n")
