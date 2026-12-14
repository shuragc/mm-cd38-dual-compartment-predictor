#!/usr/bin/env Rscript
# Fast re-render of Figure 8 with exact verified p-values and percentages in subtitles
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr); library(ggplot2); library(patchwork)
})

cluster_prof <- read_csv("results/features/mendeley_nk_cluster_profiles.csv", show_col_types = FALSE)
mm_vs_ctrl   <- read_csv("results/features/mendeley_nk_mm_vs_control_stats.csv", show_col_types = FALSE)
pt_nk        <- read_csv("data/processed/mendeley_nk_patient_features.csv", show_col_types = FALSE)

theme_pub <- function(base_size = 10.5) {
  theme_classic(base_size = base_size) +
    theme(
      plot.title = element_text(face = "bold", size = base_size + 1.1),
      plot.subtitle = element_text(color = "grey30", size = base_size - 0.8),
      axis.text = element_text(color = "black"),
      legend.title = element_text(face = "bold", size = base_size - 0.5)
    )
}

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
    subtitle = "Rotterdam Blood 2025: ADCC peaks in CD56dim/Terminal NK; Dysfunctional peaks in CD56bright",
    x = "Mean Single-Cell UCell Score", y = NULL, color = NULL, shape = NULL
  ) +
  theme_pub() + theme(legend.position = "bottom")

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
    subtitle = "Right = Enriched in NDMM | Left = Depleted in NDMM (9 features BH-FDR < 0.05)",
    x = "AUROC (NDMM vs Healthy Control)", y = NULL, color = NULL, size = "-log10(p)"
  ) +
  theme_pub() + theme(legend.position = "right")

pt_nk_plot <- pt_nk %>%
  mutate(gen_grp = factor(genetics, levels = c("Healthy_Control", "hyperdiploid", "t(11;14)", "normal", "del17p"))) %>%
  filter(!is.na(gen_grp))
kw_p <- kruskal.test(Frac_Cytotoxic_CD56dim_Total ~ gen_grp, data = pt_nk_plot)$p.value
mm_ctrl_p <- suppressWarnings(wilcox.test(
  pt_nk$Frac_Cytotoxic_CD56dim_Total[pt_nk$source == "myeloma"],
  pt_nk$Frac_Cytotoxic_CD56dim_Total[pt_nk$source == "control"]
)$p.value)

p8c <- ggplot(pt_nk_plot, aes(x = gen_grp, y = Frac_Cytotoxic_CD56dim_Total * 100, fill = gen_grp)) +
  geom_boxplot(width = 0.5, alpha = 0.78, outlier.shape = NA) +
  geom_jitter(width = 0.12, size = 2.6) +
  scale_fill_manual(values = c(
    "Healthy_Control" = "#1B9E77", "hyperdiploid" = "#2980B9",
    "t(11;14)" = "#7570B3", "normal" = "#E6AB02", "del17p" = "#C0392B"
  )) +
  labs(
    title = "C. Cytotoxic CD56dim/Terminal NK Fraction by Genetics (n=24)",
    subtitle = sprintf("NDMM vs Control p = %.1e (FDR = 0.0013) | Kruskal-Wallis p = %.3f (NK loss orthogonal to del17p)", mm_ctrl_p, kw_p),
    x = NULL, y = "Cytotoxic CD56dim + Terminal NK (%)"
  ) +
  theme_pub() + theme(legend.position = "none", axis.text.x = element_text(angle = 20, hjust = 1))

mm19 <- pt_nk %>% filter(source == "myeloma") %>% arrange(ZS_NK_ADCC_Competence)
n_imp <- sum(mm19$ZS_NK_ADCC_Competence < -0.35)
pct_imp <- round(100 * n_imp / nrow(mm19), 1)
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
    subtitle = sprintf("Identifies %d/%d (%.1f%%) baseline ADCC-impaired NDMM sub-cohort (Score < -0.35)", n_imp, nrow(mm19), pct_imp),
    x = "Untreated NDMM Patient (Rotterdam Cohort)", y = "Zero-Shot NK ADCC Competence Index", fill = NULL
  ) +
  theme_pub() + theme(legend.position = "bottom", axis.text.x = element_text(angle = 45, hjust = 1, size = 8.5))

fig8 <- (p8a | p8b) / (p8c | p8d) + plot_layout(heights = c(1.08, 1.0))
ggsave("results/figures/Fig8_Mendeley_Rotterdam_NK_External_Validation.png", fig8, width = 15.5, height = 10.5, dpi = 300)
ggsave("results/figures/Fig8_Mendeley_Rotterdam_NK_External_Validation.pdf", fig8, width = 15.5, height = 10.5)
cat("Polished Figure 8 saved cleanly!\n")
