#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
})

set.seed(42)
clin <- read_csv("data/processed/commpass_clinical_full_parsed.csv", show_col_types = FALSE)
manifest <- read_csv("data/raw/gdc_commpass/MMRF_COMMPASS_STAR_Counts_manifest.csv", show_col_types = FALSE)

# Eligible Non-Dara controls: primary BM RNA-seq + valid OS + non-Dara
eligible <- clin %>%
  filter(!has_dara, !is.na(primary_bm_file_id), !is.na(os_days), os_days > 0, !is.na(os_event))

# Target 200 controls stratified proportionally to Dara ISS distribution (preserving representative event rate)
dara_iss <- clin %>%
  filter(has_dara, has_rna, !is.na(os_days), !is.na(os_event)) %>%
  count(iss_stage) %>%
  mutate(prop = n / sum(n), target_n = round(prop * 200))

# Adjust rounding to exactly 200
diff_n <- 200 - sum(dara_iss$target_n)
if (diff_n != 0) dara_iss$target_n[1] <- dara_iss$target_n[1] + diff_n

cat("Target ISS-stratified control counts:\n")
print(dara_iss)

selected_list <- lapply(seq_len(nrow(dara_iss)), function(i) {
  st <- dara_iss$iss_stage[i]
  k <- dara_iss$target_n[i]
  pool <- eligible %>% filter(iss_stage == st)
  if (nrow(pool) <= k) return(pool)
  slice_sample(pool, n = k)
})
ctrl <- bind_rows(selected_list)

ctrl_manifest <- manifest %>%
  filter(file_id %in% ctrl$primary_bm_file_id) %>%
  left_join(ctrl %>% select(submitter_id, iss_stage, age_years, gender, os_days, os_event), by = "submitter_id")

cat(sprintf("Selected %d matched Non-Dara controls (events = %d, %.1f%%)\n",
            nrow(ctrl_manifest), sum(ctrl_manifest$os_event == 1),
            100 * mean(ctrl_manifest$os_event == 1)))
print(ctrl_manifest %>% count(iss_stage, os_event))

write_csv(ctrl_manifest, "data/raw/gdc_commpass/MMRF_COMMPASS_CONTROL_200_manifest.csv")
