#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(stringr)
  library(GSVA)
})

gene_sets <- readRDS("results/features/all_cd38_gene_modules.rds")
key_genes_all <- c("CD38","SDC1","CD46","CD55","CD59","CD47","FCGR3A","NCAM1","PPIA","FOXM1","MYC",
                   "NFKB1","NFKB2","RELB","RELA","BIRC3","S100A8","S100A9","KDM6A","EZH2","XBP1","IRF4","NEK2","UBE2T","CKS1B")

cat("======================================================================\n")
cat("Harmonize MMRF-COMMPASS Bulk RNA-seq (Dara n=46 + Matched Controls)\n")
cat("======================================================================\n")

clin <- read_csv("data/processed/commpass_clinical_full_parsed.csv", show_col_types = FALSE)
manifest_all <- read_csv("data/raw/gdc_commpass/MMRF_COMMPASS_STAR_Counts_manifest.csv", show_col_types = FALSE) %>%
  mutate(sample_key = paste0(submitter_id, "__", sample_submitter_id)) %>%
  group_by(sample_key) %>%
  slice(1) %>%
  ungroup()

filter_complete_tsv <- function(files) {
  if (length(files) == 0) return(character(0))
  finfo <- tibble(
    path = files,
    disk_size = as.numeric(file.info(files)$size),
    sample_key = sub("^([^_]+_[^_]+__[^_]+_[^_]+_[^_]+_[^_]+_[^_]+)__.*$", "\\1", basename(files)),
    file_name = sub("^.*__", "", basename(files))
  ) %>%
    left_join(manifest_all %>% select(file_name, expected_size = file_size) %>% distinct(), by = "file_name") %>%
    filter(!is.na(expected_size), disk_size == expected_size)
  finfo$path
}

dara_files <- filter_complete_tsv(list.files("data/raw/gdc_commpass/star_counts_cd38", pattern = "\\.tsv$", full.names = TRUE))
ctrl_files <- filter_complete_tsv(list.files("data/raw/gdc_commpass/star_counts_control", pattern = "\\.tsv$", full.names = TRUE))
all_tsv <- c(dara_files, ctrl_files)
cat(sprintf("Byte-verified complete STAR-Counts TSVs: Dara=%d, Control=%d, Total=%d\n",
            length(dara_files), length(ctrl_files), length(all_tsv)))

ref_dt <- fread(all_tsv[1], skip = 1)
ref_dt <- ref_dt[!grepl("^N_", gene_id)]
pc_idx <- which(ref_dt$gene_type == "protein_coding" & !is.na(ref_dt$gene_name) & nzchar(ref_dt$gene_name))
ref_genes <- ref_dt$gene_name[pc_idx]

tpm_mat <- matrix(NA_real_, nrow = length(pc_idx), ncol = length(all_tsv))
sample_ids <- character(length(all_tsv))
submitter_ids <- character(length(all_tsv))
cohort_src <- c(rep("Dara_Folder", length(dara_files)), rep("Ctrl_Folder", length(ctrl_files)))

for (i in seq_along(all_tsv)) {
  bn <- basename(all_tsv[i])
  parts <- strsplit(bn, "__", fixed = TRUE)[[1]]
  submitter_ids[i] <- parts[1]
  sample_ids[i] <- paste0(parts[1], "__", parts[2])
  dt <- fread(all_tsv[i], skip = 1, select = c("gene_id", "tpm_unstranded"))
  dt <- dt[!grepl("^N_", gene_id)]
  tpm_mat[, i] <- as.numeric(dt$tpm_unstranded[pc_idx])
}

colnames(tpm_mat) <- make.unique(sample_ids)
rmean <- rowMeans(tpm_mat, na.rm = TRUE)
ord <- order(rmean, decreasing = TRUE)
tpm_mat <- tpm_mat[ord, , drop = FALSE]
g_ord <- ref_genes[ord]
keep_g <- !duplicated(g_ord)
tpm_mat <- tpm_mat[keep_g, , drop = FALSE]
rownames(tpm_mat) <- g_ord[keep_g]
log2_tpm_cp <- log2(tpm_mat + 1)

cat("Unified MMRF-COMMPASS log2(TPM+1) dim:", paste(dim(log2_tpm_cp), collapse = " x "), "\n")
saveRDS(log2_tpm_cp, "data/processed/commpass_dara_and_ctrl_log2tpm.rds")

manifest_all <- read_csv("data/raw/gdc_commpass/MMRF_COMMPASS_STAR_Counts_manifest.csv", show_col_types = FALSE) %>%
  mutate(sample_key = paste0(submitter_id, "__", sample_submitter_id)) %>%
  group_by(sample_key) %>%
  slice(1) %>%
  ungroup()

cp_sample_meta <- tibble(
  sample_col = colnames(log2_tpm_cp),
  sample_key = sub("\\.[0-9]+$", "", colnames(log2_tpm_cp)),
  submitter_id = submitter_ids,
  folder_source = cohort_src
) %>%
  left_join(manifest_all %>% select(sample_key, sample_type), by = "sample_key") %>%
  left_join(clin, by = "submitter_id") %>%
  mutate(
    is_primary_bm = grepl("Primary.*Bone Marrow", sample_type),
    is_recurrent_bm = grepl("Recurrent.*Bone Marrow", sample_type),
    dara_ttnt_days = case_when(
      !has_dara | is.na(dara_start_day) ~ NA_real_,
      !is.na(next_line_after_dara_day) ~ pmax(next_line_after_dara_day - dara_start_day, 1),
      !is.na(os_days) ~ pmax(os_days - dara_start_day, 1),
      TRUE ~ NA_real_
    ),
    dara_ttnt_event = case_when(
      !has_dara | is.na(dara_start_day) ~ NA_integer_,
      !is.na(next_line_after_dara_day) ~ 1L,
      os_event == 1L ~ 1L,
      !is.na(os_days) ~ 0L,
      TRUE ~ NA_integer_
    )
  )

cat("Computing ssGSEA scores on MMRF-COMMPASS (", ncol(log2_tpm_cp), " samples)...\n")
cp_ssg <- gsva(ssgseaParam(exprData = log2_tpm_cp, geneSets = gene_sets, normalize = TRUE), verbose = FALSE)
cp_feat <- as_tibble(t(cp_ssg), rownames = "sample_col") %>%
  left_join(cp_sample_meta, by = "sample_col")

present_kg <- intersect(key_genes_all, rownames(log2_tpm_cp))
cp_single <- as_tibble(t(log2_tpm_cp[present_kg, , drop = FALSE]), rownames = "sample_col")
colnames(cp_single)[-1] <- paste0("Gene_", colnames(cp_single)[-1])

cp_feat <- cp_feat %>%
  left_join(cp_single, by = "sample_col") %>%
  mutate(
    Ratio_CD38_vs_CDC = Gene_CD38 - rowMeans(cbind(Gene_CD46, Gene_CD55, Gene_CD59), na.rm = TRUE),
    Ratio_CD38_vs_CD47 = Gene_CD38 - Gene_CD47
  )

write_csv(cp_feat, "data/processed/commpass_all_samples_features.csv")

cp_pt <- cp_feat %>%
  group_by(submitter_id) %>%
  arrange(desc(is_primary_bm), desc(is_recurrent_bm)) %>%
  slice(1) %>%
  ungroup()
write_csv(cp_pt, "data/processed/commpass_patient_level_features.csv")

# Also check longitudinal Primary vs Recurrent BM inside Dara-treated patients
dara_paired <- cp_feat %>%
  filter(has_dara, is_primary_bm | is_recurrent_bm) %>%
  group_by(submitter_id) %>%
  filter(any(is_primary_bm) & any(is_recurrent_bm)) %>%
  ungroup()
cat(sprintf("MMRF-COMMPASS patient-level table: %d patients (Dara=%d [TTNT events=%d, OS events=%d], Control=%d [OS events=%d])\n",
            nrow(cp_pt),
            sum(cp_pt$has_dara),
            sum(cp_pt$dara_ttnt_event == 1, na.rm = TRUE),
            sum(cp_pt$has_dara & cp_pt$os_event == 1, na.rm = TRUE),
            sum(!cp_pt$has_dara),
            sum(!cp_pt$has_dara & cp_pt$os_event == 1, na.rm = TRUE)))
cat(sprintf("Longitudinal Primary+Recurrent BM pairs within Dara patients: n = %d\n",
            length(unique(dara_paired$submitter_id))))
