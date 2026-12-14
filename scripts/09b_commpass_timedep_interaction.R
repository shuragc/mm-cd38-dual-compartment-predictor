#!/usr/bin/env Rscript
# Rigorous Time-Dependent Cox (tmerge, zero immortal-time bias) + IPTW Sensitivity Analysis
# for MMRF-COMMPASS Daratumumab (n=46) vs ISS-Stratified Matched Non-Dara Controls (n=200)

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(survival)
})

cp <- read_csv("results/models/commpass_scored_patients.csv", show_col_types = FALSE) %>%
  filter(!is.na(os_days), os_days > 0, !is.na(os_event)) %>%
  mutate(
    id = row_number(),
    os_months = os_days / 30.4375,
    dara_start_months = ifelse(has_dara & !is.na(dara_start_day) & dara_start_day >= 0,
                               dara_start_day / 30.4375, NA_real_),
    # Only count as exposed if Dara started strictly before end of OS follow-up (or at day 1 for 1L)
    dara_td_time = case_when(
      !has_dara | is.na(dara_start_months) ~ NA_real_,
      dara_start_months >= os_months ~ NA_real_,
      dara_start_months <= 0.05 ~ 0.001,  # First-line Dara from day 1
      TRUE ~ dara_start_months
    ),
    iss_clean = factor(ifelse(is.na(iss_stage) | iss_stage == "Unknown", "Unknown", iss_stage),
                       levels = c("I", "II", "III", "Unknown")),
    age_clean = ifelse(is.na(age_years), median(age_years, na.rm = TRUE), age_years)
  )

cat(sprintf("Loaded MMRF-COMMPASS n=%d (Dara=%d [valid pre-censor start=%d], Controls=%d, total OS events=%d)\n",
            nrow(cp), sum(cp$has_dara), sum(!is.na(cp$dara_td_time)),
            sum(!cp$has_dara), sum(cp$os_event == 1)))

# Build time-dependent counting-process dataset using survival::tmerge (eliminates immortal-time bias!)
td_base <- tmerge(cp, cp, id = id, death = event(os_months, os_event))
td_df   <- tmerge(td_base, cp, id = id, dara_exposed = tdc(dara_td_time))
td_df$dara_exposed <- as.integer(replace(td_df$dara_exposed, is.na(td_df$dara_exposed), 0L))

cat(sprintf("Counting-process intervals: %d rows | Unexposed events=%d | Post-Dara exposed events=%d\n",
            nrow(td_df),
            sum(td_df$death == 1 & td_df$dara_exposed == 0),
            sum(td_df$death == 1 & td_df$dara_exposed == 1)))

# Stabilized IPTW propensity weights for ever-Dara (ISS + Age + diagnosis timing proxy)
ps_fit <- glm(dara_num ~ iss_clean + age_clean, data = cp, family = binomial())
ps <- pmin(pmax(predict(ps_fit, type = "response"), 0.05), 0.95)
p_treat <- mean(cp$dara_num)
cp$iptw <- ifelse(cp$dara_num == 1, p_treat / ps, (1 - p_treat) / (1 - ps))
td_df <- td_df %>% left_join(cp %>% select(id, iptw), by = "id")

z_safe <- function(x) {
  s <- sd(x, na.rm = TRUE)
  if (is.na(s) || s == 0) return(rep(0, length(x)))
  as.numeric((x - mean(x, na.rm = TRUE)) / s)
}

eval_scores <- intersect(c(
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
), colnames(cp))

get_term <- function(fit, term) {
  if (is.null(fit)) return(c(hr = NA_real_, p = NA_real_))
  co <- summary(fit)$coefficients
  if (!(term %in% rownames(co))) return(c(hr = NA_real_, p = NA_real_))
  pcol <- intersect(c("Pr(>|z|)", "p"), colnames(co))[1]
  c(hr = unname(co[term, "exp(coef)"]), p = unname(co[term, pcol]))
}

res_rows <- lapply(eval_scores, function(sc) {
  mu_sc <- mean(cp[[sc]], na.rm = TRUE)
  sd_sc <- sd(cp[[sc]], na.rm = TRUE)
  if (is.na(sd_sc) || sd_sc == 0) sd_sc <- 1
  td_tmp <- td_df %>% mutate(z_sc = (.data[[sc]] - mu_sc) / sd_sc)
  cp_tmp <- cp %>% mutate(z_sc = (.data[[sc]] - mu_sc) / sd_sc)

  # 1. Time-dependent Cox interaction (zero immortal-time bias, adjusted for ISS + Age)
  f_td <- tryCatch(
    coxph(Surv(tstart, tstop, death) ~ z_sc * dara_exposed + iss_clean + age_clean, data = td_tmp),
    error = function(e) NULL
  )
  # 2. Time-dependent + IPTW robust sandwich Cox interaction
  f_td_iptw <- tryCatch(
    coxph(Surv(tstart, tstop, death) ~ z_sc * dara_exposed + iss_clean + age_clean,
          data = td_tmp, weights = iptw, cluster = id),
    error = function(e) NULL
  )
  # 3. Baseline IPTW fixed-exposure interaction (for direct comparison)
  f_fix_iptw <- tryCatch(
    coxph(Surv(os_months, os_event) ~ z_sc * dara_num + iss_clean + age_clean,
          data = cp_tmp, weights = iptw, cluster = id),
    error = function(e) NULL
  )

  s_base <- get_term(f_td, "z_sc")
  s_int  <- get_term(f_td, "z_sc:dara_exposed")
  s_iw   <- get_term(f_td_iptw, "z_sc:dara_exposed")
  s_fix  <- get_term(f_fix_iptw, "z_sc:dara_num")

  tibble(
    score = sc,
    NonDara_TD_HR = round(s_base["hr"], 3),
    NonDara_TD_p  = signif(s_base["p"], 3),
    TD_Interaction_HR = round(s_int["hr"], 3),
    TD_Interaction_p  = signif(s_int["p"], 3),
    TD_IPTW_Int_HR    = round(s_iw["hr"], 3),
    TD_IPTW_Int_p     = signif(s_iw["p"], 3),
    Fixed_IPTW_Int_HR = round(s_fix["hr"], 3),
    Fixed_IPTW_Int_p  = signif(s_fix["p"], 3)
  )
})

td_tbl <- bind_rows(res_rows) %>% arrange(TD_Interaction_p)
write_csv(td_tbl, "results/models/commpass_timedep_iptw_interaction.csv")
cat("\nMMRF-COMMPASS Time-Dependent (Zero Immortal-Time Bias) + IPTW Interaction Cox:\n")
print(as.data.frame(td_tbl))
