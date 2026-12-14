#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(stringr)
  library(jsonlite)
  library(data.table)
})

dir.create("results/qc", recursive = TRUE, showWarnings = FALSE)
dir.create("data/processed", recursive = TRUE, showWarnings = FALSE)

cat("======================================================================\n")
cat("1. S-BSST2098: mm_pc_plasma.RDS (IFM2017-03 Dara-Len MMPC scRNA + ADT)\n")
cat("======================================================================\n")
pc <- readRDS("data/raw/biostudies_ifm/S-BSST2098/files/mm_pc_plasma.RDS")
cat("RNA dim:", paste(dim(pc[["RNA"]]), collapse = " x "), "\n")
if ("ADT" %in% Assays(pc)) {
  cat("ADT dim:", paste(dim(pc[["ADT"]]), collapse = " x "), "\n")
  cat("ADT features:\n")
  print(rownames(pc[["ADT"]]))
}
pt_meta <- pc@meta.data %>%
  group_by(Patient, Response, Age, Gender, SCISS) %>%
  summarise(n_cells = n(), .groups = "drop") %>%
  arrange(Response, Patient)
print(as.data.frame(pt_meta))
write_csv(pt_meta, "data/processed/sbsst2098_mmpc_patients.csv")
rm(pc); gc()

cat("\n======================================================================\n")
cat("2. S-BSST2098: TPM_values.csv (Bulk RNA-seq Sample Structure)\n")
cat("======================================================================\n")
hdr <- colnames(fread("data/raw/biostudies_ifm/S-BSST2098/files/TPM_values.csv", nrows = 1))
sample_cols <- setdiff(hdr, c("ID", "Gene"))
bulk_meta <- tibble(
  sample_id = sample_cols,
  prefix = str_extract(sample_cols, "^[A-Za-z]+"),
  num = str_extract(sample_cols, "[0-9]+$")
)
print(bulk_meta %>% count(prefix))
cat("Sample IDs per prefix (first 15 each):\n")
for (pf in unique(bulk_meta$prefix)) {
  cat(" ", pf, ":", paste(head(bulk_meta$sample_id[bulk_meta$prefix == pf], 15), collapse = ", "), "\n")
}
write_csv(bulk_meta, "data/processed/sbsst2098_bulk_samples.csv")

cat("\n======================================================================\n")
cat("3. GEO GSE161195 (KYDAR Dara-KRd scRNA-seq Clinical Mapping)\n")
cat("======================================================================\n")
parse_geo_series <- function(gz_path) {
  lines <- readLines(gzfile(gz_path), warn = FALSE)
  keep <- lines[grepl("^!Sample_(title|geo_accession|source_name_ch1|characteristics_ch1)", lines)]
  split_list <- lapply(keep, function(x) strsplit(x, "\t", fixed = TRUE)[[1]])
  max_len <- max(sapply(split_list, length))
  mat <- do.call(rbind, lapply(split_list, function(v) { length(v) <- max_len; v }))
  df <- as.data.frame(t(mat[, -1, drop = FALSE]), stringsAsFactors = FALSE)
  keys <- gsub("^!Sample_", "", mat[, 1])
  colnames(df) <- make.unique(keys)
  df[] <- lapply(df, function(col) gsub('^"|"$', "", col))
  # Parse key: value characteristics into clean columns
  char_cols <- grep("^characteristics_ch1", colnames(df), value = TRUE)
  out <- df[, c("title", "geo_accession", "source_name_ch1"), drop = FALSE]
  for (cc in char_cols) {
    vals <- df[[cc]]
    non_empty <- vals[!is.na(vals) & nzchar(vals) & grepl(":", vals)]
    if (length(non_empty) == 0) next
    k <- tolower(trimws(sub(":.*", "", non_empty[1])))
    k <- gsub("[^a-z0-9]+", "_", k)
    v <- ifelse(grepl(":", vals), trimws(sub("^[^:]+:", "", vals)), NA_character_)
    if (k %in% colnames(out)) {
      out[[k]] <- ifelse(is.na(out[[k]]) | !nzchar(out[[k]]), v, out[[k]])
    } else {
      out[[k]] <- v
    }
  }
  out
}

gse161_1 <- parse_geo_series("data/raw/geo/GSE161195/matrix/GSE161195-GPL18573_series_matrix.txt.gz")
gse161_2 <- parse_geo_series("data/raw/geo/GSE161195/matrix/GSE161195-GPL24676_series_matrix.txt.gz")
gse161_all <- bind_rows(
  mutate(gse161_1, platform = "GPL18573"),
  mutate(gse161_2, platform = "GPL24676")
)
write_csv(gse161_all, "data/processed/gse161195_plate_metadata.csv")
cat("Total plates:", nrow(gse161_all), "\n")
cat("Columns:", paste(colnames(gse161_all), collapse = ", "), "\n")
if (all(c("disease_state", "cohort", "time_point") %in% colnames(gse161_all))) {
  print(as_tibble(gse161_all %>% count(disease_state, cohort, time_point, sort = TRUE)), n = 30)
  pt_kydar <- gse161_all %>%
    filter(!is.na(disease_state)) %>%
    group_by(replicate_id, disease_state, cohort, time_point) %>%
    summarise(n_plates = n(), .groups = "drop")
  cat("\nUnique patient-timepoint pairs in GSE161195:\n")
  print(pt_kydar %>% count(disease_state, cohort, time_point))
  write_csv(pt_kydar, "data/processed/gse161195_patient_timepoints.csv")
}

cat("\n======================================================================\n")
cat("4. GDC MMRF-COMMPASS Full Clinical & Treatment Timeline Audit\n")
cat("======================================================================\n")
cases <- fromJSON("data/raw/gdc_commpass/MMRF_COMMPASS_cases_treatments.json", simplifyVector = FALSE)
manifest <- read_csv("data/raw/gdc_commpass/MMRF_COMMPASS_STAR_Counts_manifest.csv", show_col_types = FALSE)

extract_case <- function(cs) {
  sid <- cs$submitter_id %||% NA_character_
  demo <- cs$demographic
  vital <- if (!is.null(demo) && !is.null(demo$vital_status)) demo$vital_status else NA_character_
  dtd <- if (!is.null(demo) && !is.null(demo$days_to_death)) as.numeric(demo$days_to_death) else NA_real_
  gender <- if (!is.null(demo) && !is.null(demo$gender)) demo$gender else NA_character_
  race <- if (!is.null(demo) && !is.null(demo$race)) demo$race else NA_character_

  iss <- NA_character_
  age_days <- NA_real_
  dlfu <- NA_real_
  has_dara <- FALSE
  dara_line <- NA_character_
  dara_start_day <- NA_real_
  dara_end_day <- NA_real_
  next_line_after_dara_day <- NA_real_
  first_line_agents <- character(0)
  all_agents <- character(0)

  if (!is.null(cs$diagnoses) && length(cs$diagnoses) > 0) {
    dg <- cs$diagnoses[[1]]
    if (!is.null(dg$iss_stage)) iss <- as.character(dg$iss_stage)
    if (!is.null(dg$age_at_diagnosis)) age_days <- as.numeric(dg$age_at_diagnosis)
    if (!is.null(dg$days_to_last_follow_up)) dlfu <- as.numeric(dg$days_to_last_follow_up)

    if (!is.null(dg$treatments) && length(dg$treatments) > 0) {
      tr_rows <- lapply(dg$treatments, function(tr) {
        tibble(
          agent = as.character(tr$therapeutic_agents %||% ""),
          line = as.character(tr$regimen_or_line_of_therapy %||% ""),
          start_day = suppressWarnings(as.numeric(tr$days_to_treatment_start %||% NA)),
          end_day = suppressWarnings(as.numeric(tr$days_to_treatment_end %||% NA))
        )
      }) %>% bind_rows()

      all_agents <- unique(tr_rows$agent[nzchar(tr_rows$agent)])
      fl <- tr_rows %>% filter(grepl("First", line, ignore.case = TRUE))
      first_line_agents <- unique(fl$agent[nzchar(fl$agent)])

      dara_tr <- tr_rows %>% filter(grepl("daratumumab|darzalex|isatuximab|sarclisa", agent, ignore.case = TRUE))
      if (nrow(dara_tr) > 0) {
        has_dara <- TRUE
        dara_tr <- dara_tr %>% arrange(start_day)
        dara_start_day <- dara_tr$start_day[1]
        dara_end_day <- suppressWarnings(max(dara_tr$end_day, na.rm = TRUE))
        if (!is.finite(dara_end_day)) dara_end_day <- NA_real_
        dara_line <- paste(unique(dara_tr$line[nzchar(dara_tr$line)]), collapse = "; ")
        if (!is.na(dara_start_day)) {
          later <- tr_rows %>% filter(!is.na(start_day), start_day > dara_start_day + 14,
                                      !grepl("daratumumab|darzalex|dexamethasone", agent, ignore.case = TRUE))
          if (nrow(later) > 0) next_line_after_dara_day <- min(later$start_day, na.rm = TRUE)
        }
      }
    }
  }

  os_days <- ifelse(!is.na(dtd), dtd, dlfu)
  os_event <- ifelse(!is.na(vital) & tolower(vital) == "dead", 1L,
                     ifelse(!is.na(vital) & tolower(vital) == "alive", 0L, NA_integer_))
  tibble(
    submitter_id = sid,
    age_years = round(age_days / 365.25, 1),
    gender = gender,
    race = race,
    iss_stage = iss,
    vital_status = vital,
    os_days = os_days,
    os_event = os_event,
    days_to_death = dtd,
    days_to_last_follow_up = dlfu,
    has_dara = has_dara,
    dara_line = dara_line,
    dara_start_day = dara_start_day,
    dara_end_day = dara_end_day,
    next_line_after_dara_day = next_line_after_dara_day,
    post_dara_os_days = ifelse(has_dara & !is.na(dara_start_day) & !is.na(os_days), os_days - dara_start_day, NA_real_),
    first_line_agents = paste(sort(first_line_agents), collapse = "; "),
    n_agents = length(all_agents)
  )
}

`%||%` <- function(a, b) if (is.null(a)) b else a
clin_df <- bind_rows(lapply(cases, extract_case))

# Join RNA-seq primary BM availability
rna_primary <- manifest %>%
  filter(sample_type == "Primary Blood Derived Cancer - Bone Marrow") %>%
  group_by(submitter_id) %>%
  slice(1) %>%
  ungroup() %>%
  select(submitter_id, primary_bm_file_id = file_id, primary_bm_file_name = file_name, primary_bm_file_size = file_size)

rna_any <- manifest %>%
  group_by(submitter_id) %>%
  summarise(n_rna_files = n(), has_recurrent_rna = any(grepl("Recurrent", sample_type)), .groups = "drop")

clin_df <- clin_df %>%
  left_join(rna_any, by = "submitter_id") %>%
  left_join(rna_primary, by = "submitter_id") %>%
  mutate(has_rna = !is.na(n_rna_files) & n_rna_files > 0)

write_csv(clin_df, "data/processed/commpass_clinical_full_parsed.csv")

cat("Total cases:", nrow(clin_df), "| With RNA-seq:", sum(clin_df$has_rna), "\n")
cat("Dara cases total:", sum(clin_df$has_dara), "| Dara with RNA-seq:", sum(clin_df$has_dara & clin_df$has_rna), "\n")
cat("Dara with valid OS:", sum(clin_df$has_dara & clin_df$has_rna & !is.na(clin_df$os_days) & !is.na(clin_df$os_event)), "\n")
cat("Dara deaths (events):", sum(clin_df$has_dara & clin_df$has_rna & clin_df$os_event == 1, na.rm = TRUE), "\n")
cat("Dara lines distribution (with RNA):\n")
print(clin_df %>% filter(has_dara, has_rna) %>% count(dara_line, sort = TRUE))
cat("ISS stage distribution (Dara vs Non-Dara with Primary BM RNA & valid OS):\n")
print(clin_df %>% filter(!is.na(primary_bm_file_id), !is.na(os_days), !is.na(os_event)) %>% count(has_dara, iss_stage, os_event))

cat("\n======================================================================\n")
cat("5. Pre-CD38 Negative Control GEO Series Matrix Clinical Fields\n")
cat("======================================================================\n")
for (g in c("GSE9782-GPL96", "GSE19784", "GSE24080")) {
  f <- switch(g,
    "GSE9782-GPL96" = "data/raw/geo/GSE9782/matrix/GSE9782-GPL96_series_matrix.txt.gz",
    "GSE19784" = "data/raw/geo/GSE19784/matrix/GSE19784_series_matrix.txt.gz",
    "GSE24080" = "data/raw/geo/GSE24080/matrix/GSE24080_series_matrix.txt.gz"
  )
  m <- parse_geo_series(f)
  cat("\n", g, ": n =", nrow(m), "| cols:", paste(colnames(m), collapse = ", "), "\n")
  write_csv(m, paste0("data/processed/", tolower(gsub("-", "_", g)), "_clinical_meta.csv"))
}

cat("\n======================================================================\n")
cat("6. GSE181277 CD38 Perturbation File Preview\n")
cat("======================================================================\n")
g181_files <- list.files("data/raw/geo/GSE181277/suppl", pattern = "\\.xls\\.gz$", full.names = TRUE)
cat("Files:", length(g181_files), "\n")
f1 <- fread(g181_files[1], nrows = 5)
cat("Preview of", basename(g181_files[1]), "cols:", paste(colnames(f1), collapse = ", "), "\n")
print(head(f1, 3))
