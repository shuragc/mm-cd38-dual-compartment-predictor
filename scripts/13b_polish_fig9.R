suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
})

cat("Polishing Figure 9 from saved Moffitt tri-modal outputs...\n")

master   <- read_csv("data/processed/moffitt_trimodal_master_table.csv", show_col_types = FALSE)
spec_tbl <- read_csv("results/features/moffitt_emma_dara_vs_comparators_specificity.csv", show_col_types = FALSE)
dara_uni <- read_csv("results/features/moffitt_dara_emma_univariate_predictors.csv", show_col_types = FALSE)
drv_tbl  <- read_csv("results/features/moffitt_genomic_cytogenetic_cd38_drivers.csv", show_col_types = FALSE)

z_safe <- function(x) {
  s <- sd(x, na.rm = TRUE)
  if (is.na(s) || s == 0) return(rep(0, length(x)))
  as.numeric((x - mean(x, na.rm = TRUE)) / s)
}

theme_pub <- function(base_size = 10.0) {
  theme_classic(base_size = base_size) +
    theme(
      plot.title = element_text(face = "bold", size = base_size + 1.0),
      plot.subtitle = element_text(color = "grey30", size = base_size - 0.9),
      axis.text = element_text(color = "black"),
      legend.title = element_text(face = "bold", size = base_size - 0.6)
    )
}

# ------------------------------------------------------------------------------
# Panel A: MD5-Verified Ex Vivo Drug Specificity Matrix (with BCL2 & PPIA flips!)
# ------------------------------------------------------------------------------
drug_order <- intersect(
  c("DARATUMUMAB", "DARATUMUMAB_LEN", "DARATUMUMAB_BTZ", "DARATUMUMAB_ABT_199",
    "BTZ", "CFZ", "LEN", "POM", "DEX", "ABT_199", "PANOBINOSTAT", "KPT"),
  unique(spec_tbl$drug)
)
feat_order_a <- c(
  "Gene_CD38", "CD38_Target_Positive_Regulators", "CD38_Tumor_Sensitivity_Index",
  "ZS_Unified_Tumor_Response", "CD38_Target_Negative_Regulators", "CDC_Complement_Inhibitors",
  "ADCP_DontEatMe_Checkpoints", "Tumor_NFkB_Inflammatory_Resistance", "Bench_Cheng_NFkB34",
  "UPR_ProteinFolding_KYDAR_Resistance", "OXPHOS_Mitochondrial_Hypoxia",
  "Isatuximab_1q_FOXM1_DirectDeath_Axis", "Proliferation_MYC_HighRisk", "Gene_BCL2", "Gene_PPIA"
)

hm9a <- spec_tbl %>%
  filter(drug %in% drug_order, feature %in% feat_order_a) %>%
  mutate(
    drug_lbl = recode(drug,
      DARATUMUMAB = "DARA (Mono)",
      DARATUMUMAB_LEN = "DARA+LEN",
      DARATUMUMAB_BTZ = "DARA+BTZ",
      DARATUMUMAB_ABT_199 = "DARA+VEN",
      ABT_199 = "Venetoclax",
      PANOBINOSTAT = "Panobinostat",
      KPT = "Selinexor"
    ),
    drug_lbl = factor(drug_lbl, levels = c("DARA (Mono)","DARA+LEN","DARA+BTZ","DARA+VEN","BTZ","CFZ","LEN","POM","DEX","Venetoclax","Panobinostat","Selinexor")),
    feat_lbl = recode(feature,
      Gene_CD38 = "CD38 mRNA",
      CD38_Target_Positive_Regulators = "CD38 Pos Regulators",
      CD38_Tumor_Sensitivity_Index = "CD38 Tumor Sens Index",
      ZS_Unified_Tumor_Response = "Zero-Shot Unified Score",
      CD38_Target_Negative_Regulators = "CD38 Neg Reg (EZH2/PRC2)",
      CDC_Complement_Inhibitors = "CDC Complement Inhib",
      ADCP_DontEatMe_Checkpoints = "ADCP Checkpoints",
      Tumor_NFkB_Inflammatory_Resistance = "Tumor NF-kB Axis",
      Bench_Cheng_NFkB34 = "Cheng NF-kB34",
      UPR_ProteinFolding_KYDAR_Resistance = "UPR / KYDAR Axis",
      OXPHOS_Mitochondrial_Hypoxia = "OXPHOS / Hypoxia",
      Isatuximab_1q_FOXM1_DirectDeath_Axis = "1q+ / FOXM1 Axis",
      Proliferation_MYC_HighRisk = "Proliferation / MYC",
      Gene_BCL2 = "BCL2 mRNA",
      Gene_PPIA = "PPIA (KYDAR) mRNA"
    ),
    feat_lbl = factor(feat_lbl, levels = rev(c(
      "CD38 mRNA", "CD38 Pos Regulators", "CD38 Tumor Sens Index",
      "Zero-Shot Unified Score", "CD38 Neg Reg (EZH2/PRC2)", "CDC Complement Inhib",
      "ADCP Checkpoints", "Tumor NF-kB Axis", "Cheng NF-kB34",
      "UPR / KYDAR Axis", "OXPHOS / Hypoxia",
      "1q+ / FOXM1 Axis", "Proliferation / MYC", "BCL2 mRNA", "PPIA (KYDAR) mRNA"
    ))),
    sig_star = ifelse(p_value < 0.01, "**", ifelse(p_value < 0.05, "*", ""))
  )

p9a <- ggplot(hm9a, aes(x = drug_lbl, y = feat_lbl, fill = spearman_rho)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(aes(label = sprintf("%.2f%s", spearman_rho, sig_star)), size = 2.25,
            color = ifelse(abs(hm9a$spearman_rho) > 0.27, "white", "black")) +
  geom_vline(xintercept = 4.5, color = "grey25", linewidth = 0.65, linetype = "dashed") +
  scale_fill_gradient2(low = "#C0392B", mid = "#F7F7F7", high = "#1B9E77", midpoint = 0, limits = c(-0.45, 0.45), oob = scales::squish) +
  labs(
    title = "A. MD5-Verified Ex Vivo Drug Specificity (Dara n=54; 8 Drugs n=53-144)",
    subtitle = "Spearman rho with Killing AUC (* p<0.05, ** p<0.01) | BCL2 & PPIA flip from Dara-resistance to Ven/PI/IMiD sensitivity",
    x = NULL, y = NULL, fill = "Spearman\nrho"
  ) +
  theme_pub() +
  theme(axis.text.x = element_text(angle = 35, hjust = 1, size = 8.2))

# ------------------------------------------------------------------------------
# Panel B: Diverging Lollipop of Top Ex Vivo Single-Agent Dara Predictors (n=54)
# ------------------------------------------------------------------------------
keep_b <- c(
  "NK_CD56bright_Dysfunctional_Exhausted",
  "Myeloid_Phagocytosis_ADCP_Competent",
  "NK_CD16_Cytotoxic_ADCC",
  "Ratio_CD38_vs_CD47",
  "Gene_CD38",
  "Gene_CD46",
  "Gene_MYC",
  "Gene_IRF4",
  "Gene_PPIA",
  "Gene_BCL2",
  "Gene_CD47"
)

df9b <- dara_uni %>%
  filter(feature %in% keep_b) %>%
  mutate(
    feat_lbl = recode(feature,
      NK_CD56bright_Dysfunctional_Exhausted = "Residual NK Signature (CD56bright)",
      Myeloid_Phagocytosis_ADCP_Competent   = "Residual Myeloid ADCP Signature",
      NK_CD16_Cytotoxic_ADCC                = "Residual NK CD16 ADCC (96h p=0.027)",
      Ratio_CD38_vs_CD47                    = "Tumor CD38 / CD47 Ratio",
      Gene_CD38                             = "Tumor CD38 mRNA alone (NS)",
      Gene_CD46                             = "Tumor CD46 (CDC Inhibitor)",
      Gene_MYC                              = "Tumor MYC mRNA",
      Gene_IRF4                             = "Tumor IRF4 mRNA",
      Gene_PPIA                             = "Tumor PPIA (KYDAR Resistance)",
      Gene_BCL2                             = "Tumor BCL2 (Anti-Apoptotic)",
      Gene_CD47                             = "Tumor CD47 (ADCP 'Don't-Eat-Me')"
    ),
    compartment = case_when(
      feature %in% c("NK_CD56bright_Dysfunctional_Exhausted","Myeloid_Phagocytosis_ADCP_Competent","NK_CD16_Cytotoxic_ADCC") ~ "Residual Effector (Sensitizing)",
      feature %in% c("Ratio_CD38_vs_CD47","Gene_CD38") ~ "Target / Ratio",
      TRUE ~ "Tumor-Intrinsic Resistance"
    ),
    sig_lbl = case_when(
      p_KillAUC < 0.01 ~ sprintf("rho = %+.2f (p=%.4f)**", rho_KillAUC, p_KillAUC),
      p_KillAUC < 0.05 ~ sprintf("rho = %+.2f (p=%.3f)*", rho_KillAUC, p_KillAUC),
      TRUE             ~ sprintf("rho = %+.2f (p=%.2f)", rho_KillAUC, p_KillAUC)
    )
  ) %>%
  arrange(rho_KillAUC) %>%
  mutate(feat_lbl = factor(feat_lbl, levels = feat_lbl))

p9b <- ggplot(df9b, aes(x = rho_KillAUC, y = feat_lbl, color = compartment)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey45") +
  geom_segment(aes(x = 0, xend = rho_KillAUC, y = feat_lbl, yend = feat_lbl), linewidth = 1.15) +
  geom_point(size = 3.5) +
  geom_text(
    aes(label = sig_lbl,
        hjust = ifelse(rho_KillAUC >= 0, -0.08, 1.08)),
    size = 2.85, color = "grey15", show.legend = FALSE
  ) +
  scale_color_manual(values = c(
    "Residual Effector (Sensitizing)" = "#1B9E77",
    "Target / Ratio" = "#2980B9",
    "Tumor-Intrinsic Resistance" = "#C0392B"
  )) +
  scale_x_continuous(limits = c(-0.56, 0.68), breaks = seq(-0.4, 0.6, 0.2)) +
  labs(
    title = "B. Ex Vivo Single-Agent Daratumumab Predictors (n=54 Unique Patients)",
    subtitle = "Mono killing 4.7% (effector-dependent); 1q21+: 2.1% vs 6.5% | Rescued by +BTZ (45%) & +KPT (51%)",
    x = "Spearman rho with Ex Vivo Single-Agent Daratumumab Killing AUC",
    y = NULL, color = NULL
  ) +
  theme_pub() +
  theme(legend.position = "bottom", axis.text.y = element_text(size = 8.4))

# ------------------------------------------------------------------------------
# Panel C: Genomic & FISH Drivers of CD38 Axes (n=708 Unique Patients)
# ------------------------------------------------------------------------------
les_show <- c("amp_dup_1q21","t4_14","t11_14","t14_16","del_17p","del_1p","Mut_TP53","Mut_NFkB_Pathway","Mut_DIS3","Mut_KRAS","Mut_NRAS","Mut_KDM6A")
ax_show  <- c("Gene_CD38","CD38_Target_Positive_Regulators","CD38_Target_Negative_Regulators",
              "CDC_Complement_Inhibitors","ADCP_DontEatMe_Checkpoints","Tumor_NFkB_Inflammatory_Resistance",
              "Bench_Cheng_NFkB34","UPR_ProteinFolding_KYDAR_Resistance","Isatuximab_1q_FOXM1_DirectDeath_Axis","CD38_Tumor_Sensitivity_Index")

hm9c <- drv_tbl %>%
  filter(lesion %in% les_show, axis %in% ax_show) %>%
  mutate(
    les_lbl = recode(lesion,
      amp_dup_1q21 = "1q21+", t4_14 = "t(4;14)", t11_14 = "t(11;14)", t14_16 = "t(14;16)",
      del_17p = "del(17p)", del_1p = "del(1p)", Mut_TP53 = "TP53 mut",
      Mut_NFkB_Pathway = "NF-kB mut", Mut_DIS3 = "DIS3 mut", Mut_KRAS = "KRAS mut",
      Mut_NRAS = "NRAS mut", Mut_KDM6A = "KDM6A mut"
    ),
    les_lbl = factor(les_lbl, levels = c("1q21+","t(4;14)","t(11;14)","t(14;16)","del(17p)","del(1p)","TP53 mut","NF-kB mut","DIS3 mut","KRAS mut","NRAS mut","KDM6A mut")),
    ax_lbl = recode(axis,
      Gene_CD38 = "CD38 mRNA",
      CD38_Target_Positive_Regulators = "CD38 Pos Regulators",
      CD38_Target_Negative_Regulators = "CD38 Neg Reg (EZH2/PRC2)",
      CDC_Complement_Inhibitors = "CDC Complement Inhib",
      ADCP_DontEatMe_Checkpoints = "ADCP Checkpoints",
      Tumor_NFkB_Inflammatory_Resistance = "Tumor NF-kB Axis",
      Bench_Cheng_NFkB34 = "Cheng NF-kB34",
      UPR_ProteinFolding_KYDAR_Resistance = "UPR / KYDAR Axis",
      Isatuximab_1q_FOXM1_DirectDeath_Axis = "1q+ / FOXM1 Axis",
      CD38_Tumor_Sensitivity_Index = "CD38 Tumor Sens Index"
    ),
    ax_lbl = factor(ax_lbl, levels = rev(c(
      "CD38 mRNA","CD38 Pos Regulators","CD38 Neg Reg (EZH2/PRC2)","CDC Complement Inhib",
      "ADCP Checkpoints","Tumor NF-kB Axis","Cheng NF-kB34","UPR / KYDAR Axis",
      "1q+ / FOXM1 Axis","CD38 Tumor Sens Index"
    ))),
    sig_s = ifelse(fdr < 0.001, "***", ifelse(fdr < 0.01, "**", ifelse(fdr < 0.05, "*", "")))
  )

p9c <- ggplot(hm9c, aes(x = les_lbl, y = ax_lbl, fill = cohens_d)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(aes(label = sprintf("%.2f%s", cohens_d, sig_s)), size = 2.35,
            color = ifelse(abs(hm9c$cohens_d) > 0.45, "white", "black")) +
  geom_vline(xintercept = 6.5, color = "grey25", linewidth = 0.65, linetype = "dashed") +
  scale_fill_gradient2(low = "#2980B9", mid = "#F7F7F7", high = "#C0392B", midpoint = 0, limits = c(-1.0, 1.0), oob = scales::squish) +
  labs(
    title = "C. Genomic & FISH Drivers of CD38 Axes (n=708; FISH n=593, WES n=664)",
    subtitle = "Cohen's d (* FDR<0.05, ** <0.01, *** <0.001) | 1q+/FOXM1->1q21+ AUROC=0.750; KDM6A->EZH2/PRC2 d=+0.94*; t(4;14)->CDC d=+0.93***",
    x = NULL, y = NULL, fill = "Cohen's d"
  ) +
  theme_pub() +
  theme(axis.text.x = element_text(angle = 35, hjust = 1, size = 8.2))

# ------------------------------------------------------------------------------
# Panel D: Accurate Evolution Across MM Stages (n=805 Biopsies)
# ------------------------------------------------------------------------------
stage_levels <- c("MGUS", "SMOL", "NDMM", "ERMM", "LRMM")
prog_df <- master %>%
  filter(!is.na(Gene_CD38), disease_stage %in% stage_levels) %>%
  mutate(disease_stage = factor(disease_stage, levels = stage_levels))

prog_long <- prog_df %>%
  mutate(
    z_1qFOXM1 = z_safe(Isatuximab_1q_FOXM1_DirectDeath_Axis),
    z_CD38Neg = z_safe(CD38_Target_Negative_Regulators),
    z_CD38    = z_safe(Gene_CD38),
    z_Unified = z_safe(ZS_Unified_Tumor_Response)
  ) %>%
  group_by(disease_stage) %>%
  summarise(
    `1q+/FOXM1 Resistance Axis` = mean(z_1qFOXM1, na.rm = TRUE),
    `CD38 Epigenetic Repressors (EZH2/PRC2)` = mean(z_CD38Neg, na.rm = TRUE),
    `CD38 mRNA (Maintained / High)` = mean(z_CD38, na.rm = TRUE),
    `Zero-Shot Unified Response Score` = mean(z_Unified, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  pivot_longer(-disease_stage, names_to = "Program", values_to = "Mean_Z")

stage_counts <- prog_df %>% count(disease_stage)
x_labels <- setNames(paste0(stage_counts$disease_stage, "\n(n=", stage_counts$n, ")"), stage_counts$disease_stage)

p9d <- ggplot(prog_long, aes(x = disease_stage, y = Mean_Z, color = Program, group = Program)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey65") +
  geom_line(linewidth = 1.15) +
  geom_point(size = 3.2) +
  scale_x_discrete(labels = x_labels) +
  scale_color_manual(values = c(
    "1q+/FOXM1 Resistance Axis" = "#C0392B",
    "CD38 Epigenetic Repressors (EZH2/PRC2)" = "#8E44AD",
    "CD38 mRNA (Maintained / High)" = "#1B9E77",
    "Zero-Shot Unified Response Score" = "#2980B9"
  )) +
  labs(
    title = "D. Resistance Axis Evolution Across MM Stages (n=805 Biopsies)",
    subtitle = "CD38 mRNA stays high while 1q+/FOXM1 & EZH2/PRC2 surge, driving Unified Response Score down (SMOL -> LRMM)",
    x = "Disease Stage", y = "Mean Standardized Score (Z-score)", color = NULL
  ) +
  theme_pub() +
  theme(legend.position = "bottom") +
  guides(color = guide_legend(nrow = 2))

fig9 <- (p9a | p9b) / (p9c | p9d) + plot_layout(heights = c(1.08, 1.05), widths = c(1.06, 1.0))
ggsave("results/figures/Fig9_Synapse_Moffitt_TriModal_Validation.png", fig9, width = 17.5, height = 11.8, dpi = 300)
ggsave("results/figures/Fig9_Synapse_Moffitt_TriModal_Validation.pdf", fig9, width = 17.5, height = 11.8)
cat("Polished Figure 9 saved cleanly!\n")
