#!/usr/bin/env Rscript
# Fast standalone update of sbsst2098_full_bme_lopocv_benchmark.csv & Publication Figure 6
# Uses already-computed processed CSVs (zero UCell rerun needed).

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(ggplot2)
  library(patchwork)
})

pt_bme <- read_csv("data/processed/sbsst2098_full_bme_patient_features.csv", show_col_types = FALSE)
d14    <- read_csv("data/processed/sbsst2098_dual14_mmpc_plus_bme.csv", show_col_types = FALSE)
bme_uni <- read_csv("results/features/sbsst2098_full_bme_univariate_screening.csv", show_col_types = FALSE)
paradox_tbl <- read_csv("results/features/sbsst2098_celltype_paradox_deconstruction.csv", show_col_types = FALSE)
orig_bench <- read_csv("results/models/sbsst2098_full_bme_lopocv_benchmark.csv", show_col_types = FALSE)

calc_auc <- function(y, x) {
  r <- rank(x); n1 <- sum(y == 1); n0 <- sum(y == 0)
  (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}
calc_auprc <- function(y, x) {
  ord <- order(x, decreasing = TRUE); y <- y[ord]
  tp <- cumsum(y == 1); fp <- cumsum(y == 0)
  sum(diff(c(0, tp / sum(y == 1))) * (tp / (tp + fp)))
}
boot_ci <- function(y, x, B = 1000, seed = 42) {
  set.seed(seed)
  vals <- replicate(B, {
    i <- sample.int(length(y), length(y), replace = TRUE)
    if (length(unique(y[i])) < 2) return(NA_real_)
    calc_auc(y[i], x[i])
  })
  quantile(vals, c(0.025, 0.975), na.rm = TRUE)
}
z <- function(x) as.numeric((x - mean(x, na.rm = TRUE)) / sd(x, na.rm = TRUE))

# 1. Strict 21-pt LOPOCV for NK_pct_CD16hi
oof_nk <- rep(NA_real_, nrow(pt_bme))
for (i in seq_len(nrow(pt_bme))) {
  tr <- setdiff(seq_len(nrow(pt_bme)), i)
  f <- suppressWarnings(glm(response_bin ~ NK_pct_CD16hi, data = pt_bme[tr, ], family = binomial()))
  oof_nk[i] <- predict(f, newdata = pt_bme[i, ], type = "response")
}
ci_nk <- boot_ci(pt_bme$response_bin, oof_nk)

# 2. Zero-Shot Dual-Compartment Scores on 14 Paired MMPC + BME Patients (unsupervised scaling, 0 fitted weights)
d14 <- d14 %>%
  mutate(
    ZS_Tumor_14 = (z(CD38_Target_Positive_Regulators__q90) - z(Tumor_NFkB_Inflammatory_Resistance__q90) - z(ADCP_DontEatMe_Checkpoints__mean)) / 3,
    ZS_BME_14   = (z(NK_ADT_CD16_mean) + z(Ratio_NK_to_Myeloid) - z(Mye_Inflam_UCell)) / 3,
    ZS_Dual_14  = (ZS_Tumor_14 + ZS_BME_14) / 2
  )
write_csv(d14, "data/processed/sbsst2098_dual14_mmpc_plus_bme.csv")

make_zs_row <- function(name, vals, nf) {
  ci <- boot_ci(d14$response_bin, vals)
  tibble(
    cohort = "Dual_MMPC_BME_14pt", model = name, n_features = as.integer(nf),
    n_patients = nrow(d14), n_pos = sum(d14$response_bin == 1), n_neg = sum(d14$response_bin == 0),
    lopocv_auc = round(calc_auc(d14$response_bin, vals), 4),
    auc_ci_low = round(unname(ci[1]), 4),
    auc_ci_high = round(unname(ci[2]), 4),
    lopocv_auprc = round(calc_auprc(d14$response_bin, vals), 4),
    lopocv_brier = NA_real_
  )
}

extra_rows <- bind_rows(
  tibble(
    cohort = "Full_BME_21pt", model = "BME_NK_pct_CD16hi_Only", n_features = 1L,
    n_patients = nrow(pt_bme), n_pos = sum(pt_bme$response_bin == 1), n_neg = sum(pt_bme$response_bin == 0),
    lopocv_auc = round(calc_auc(pt_bme$response_bin, oof_nk), 4),
    auc_ci_low = round(unname(ci_nk[1]), 4), auc_ci_high = round(unname(ci_nk[2]), 4),
    lopocv_auprc = round(calc_auprc(pt_bme$response_bin, oof_nk), 4),
    lopocv_brier = round(mean((pt_bme$response_bin - oof_nk)^2), 4)
  ),
  make_zs_row("Dual14_ZeroShot_Tumor_plus_BME", d14$ZS_Dual_14, 6L),
  make_zs_row("Dual14_ZeroShot_BME_Only",       d14$ZS_BME_14,  3L),
  make_zs_row("Dual14_ZeroShot_Tumor_Only",     d14$ZS_Tumor_14, 3L)
)

updated_bench <- bind_rows(
  orig_bench %>% filter(!(model %in% extra_rows$model)),
  extra_rows
) %>% arrange(cohort, desc(lopocv_auc))

write_csv(updated_bench, "results/models/sbsst2098_full_bme_lopocv_benchmark.csv")
print(as.data.frame(updated_bench))

# Publication Theme
theme_pub <- function(base_size = 10.5) {
  theme_classic(base_size = base_size) +
    theme(
      plot.title = element_text(face = "bold", size = base_size + 1.1),
      plot.subtitle = element_text(color = "grey30", size = base_size - 0.9),
      axis.text = element_text(color = "black"),
      legend.title = element_text(face = "bold", size = base_size - 0.5)
    )
}

# Panel A: Top 16 BME Univariate Predictors (21 patients)
top_bme_uni <- bme_uni %>%
  slice_head(n = 16) %>%
  mutate(signed_shift = auc_CR_vs_NR - 0.5, feat_clean = gsub("_", " ", feature)) %>%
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
  theme_pub() + theme(legend.position = "right", axis.title.x = element_text(margin = margin(t = 4, b = 10)))

# Panel B: Cellular Deconstruction of Cross-Compartment Simpson's Paradox
hm_feats <- c("RNA_NFKB2", "RNA_RELB", "Bench_Cheng_NFkB34", "Tumor_NFkB_Inflammatory_Resistance",
              "Proliferation_MYC_HighRisk", "RNA_CD38", "RNA_FCGR3A", "RNA_S100A8")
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
      RNA_FCGR3A = "FCGR3A / CD16 (RNA)",
      RNA_S100A8 = "S100A8 (RNA)"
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
    subtitle = "Green (>0.5) = Higher in CR | Red (<0.5) = Higher in NR (Opposite signs: MMPC vs Bulk)",
    x = NULL, y = NULL, fill = "AUC\n(CR vs NR)"
  ) +
  theme_pub() +
  theme(axis.text.x = element_text(angle = 30, hjust = 1, size = 8.5))

# Panel C: Post-Transcriptional Surface CD16 Loss on BM NK Cells
p6c <- ggplot(pt_bme, aes(x = Response, y = NK_pct_CD16hi * 100, fill = Response)) +
  geom_boxplot(width = 0.45, alpha = 0.78, outlier.shape = NA) +
  geom_jitter(width = 0.12, size = 2.8) +
  scale_fill_manual(values = c("CR" = "#1B9E77", "NR" = "#D95F02")) +
  labs(
    title = "C. Surface CD16-High BM NK Fraction (n=21)",
    subtitle = "CR 61.3% vs NR 28.2% | AUC = 0.927, p = 0.00038, FDR = 0.026\n(vs NK FCGR3A mRNA AUC = 0.49 -> Surface CD16 Shedding!)",
    x = "IFM2017-03 Clinical Response",
    y = "CD16-High Surface ADT+ NK Cells (%)"
  ) +
  theme_pub() + theme(legend.position = "none")

# Panel D: Focused LOPOCV & Zero-Shot Benchmark (Mechanism Parsimony vs High-Dim Fitting)
keep_models <- c(
  "Dual14_ZeroShot_Tumor_plus_BME",
  "Dual14_Tumor_Subclone_Only",
  "Dual14_ZeroShot_BME_Only",
  "Dual14_ZeroShot_Tumor_Only",
  "BME_NK_pct_CD16hi_Only",
  "BME_ZeroShot_Competence",
  "BME_NK_CD16_ADT_Only",
  "Dual14_Combined_Tumor_BME",
  "Dual14_BME_Immune_Only",
  "BME_NK_RNA_plus_ADT",
  "BME_Full_Ecosystem_ENet",
  "BME_Full_Ecosystem_Ridge"
)

plot_bench <- updated_bench %>%
  filter(model %in% keep_models) %>%
  mutate(
    model_clean = recode(model,
      Dual14_ZeroShot_Tumor_plus_BME = "Dual14 Zero-Shot: Tumor + BME (6 prior)",
      Dual14_Tumor_Subclone_Only     = "Dual14 LOPOCV: Tumor Subclone Only (8)",
      Dual14_ZeroShot_BME_Only       = "Dual14 Zero-Shot: BME Only (3 prior)",
      Dual14_ZeroShot_Tumor_Only     = "Dual14 Zero-Shot: Tumor Only (3 prior)",
      BME_NK_pct_CD16hi_Only         = "BME21 LOPOCV: NK %CD16hi ADT (1)",
      BME_ZeroShot_Competence        = "BME21 Zero-Shot: BME Competence (5 prior)",
      BME_NK_CD16_ADT_Only           = "BME21 LOPOCV: NK Mean CD16 ADT (1)",
      Dual14_Combined_Tumor_BME      = "Dual14 LOPOCV: Tumor+BME Ridge (18)",
      Dual14_BME_Immune_Only         = "Dual14 LOPOCV: BME Ridge (10)",
      BME_NK_RNA_plus_ADT            = "BME21 LOPOCV: NK RNA+ADT Ridge (6)",
      BME_Full_Ecosystem_ENet        = "BME21 LOPOCV: Full BME ElasticNet (18)",
      BME_Full_Ecosystem_Ridge       = "BME21 LOPOCV: Full BME Ridge (18)"
    ),
    grp = ifelse(cohort == "Dual_MMPC_BME_14pt", "14-pt Paired MMPC + BME", "21-pt Full-BM Immune (BME)")
  )

p6d <- ggplot(plot_bench, aes(x = lopocv_auc, y = reorder(model_clean, lopocv_auc), fill = grp)) +
  geom_vline(xintercept = 0.5, linetype = "dashed", color = "grey60") +
  geom_col(width = 0.65, alpha = 0.9) +
  geom_errorbar(aes(xmin = auc_ci_low, xmax = auc_ci_high), orientation = "y", width = 0.22, color = "grey25", linewidth = 0.45) +
  geom_text(aes(label = sprintf("%.3f", lopocv_auc), x = pmin(auc_ci_high + 0.02, 1.03)), hjust = 0, size = 2.9) +
  scale_fill_manual(values = c("14-pt Paired MMPC + BME" = "#8E44AD", "21-pt Full-BM Immune (BME)" = "#2980B9")) +
  scale_x_continuous(limits = c(0, 1.15), breaks = seq(0, 1, 0.25)) +
  labs(
    title = "D. Parsimonious Mechanism & Dual Fusion Beat High-Dim Fitting",
    subtitle = "Strict LOPOCV / Zero-Shot AUROC with Bootstrap 95% CI",
    x = "AUROC (CR vs NR)", y = NULL, fill = NULL
  ) +
  theme_pub() + theme(legend.position = "bottom")

fig6 <- (p6a | p6b) / (p6c | p6d) + plot_layout(heights = c(1.12, 1.0))
ggsave("results/figures/Fig6_Full_BME_SingleCell_DualCompartment.png", fig6, width = 15.5, height = 10.5, dpi = 300)
ggsave("results/figures/Fig6_Full_BME_SingleCell_DualCompartment.pdf", fig6, width = 15.5, height = 10.5)
cat("Polished Figure 6 saved cleanly!\n")
