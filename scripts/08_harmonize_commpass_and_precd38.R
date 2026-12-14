#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(stringr)
  library(GSVA)
})

dir.create("data/processed", recursive = TRUE, showWarnings = FALSE)
dir.create("results/features", recursive = TRUE, showWarnings = FALSE)

gene_sets <- readRDS("results/features/all_cd38_gene_modules.rds")
key_genes_all <- c("CD38","SDC1","CD46","CD55","CD59","CD47","FCGR3A","NCAM1","PPIA","FOXM1","MYC",
                   "NFKB1","NFKB2","RELB","RELA","BIRC3","S100A8","S100A9","KDM6A","EZH2","XBP1","IRF4","NEK2","UBE2T","CKS1B")

cat("======================================================================\n")
cat("PART 1: Harmonize MMRF-COMMPASS Bulk RNA-seq (Dara n=46 + Controls n=200)\n")
cat("======================================================================\n")

clin <- read_csv("data/processed/commpass_clinical_full_parsed.csv", show_col_types = FALSE)
dara_files <- list.files("data/raw/gdc_commpass/star_counts_cd38", pattern = "\\.tsv$", full.names = TRUE)
ctrl_files <- list.files("data/raw/gdc_commpass/star_counts_control", pattern = "\\.tsv$", full.names = TRUE)
all_tsv <- c(dara_files, ctrl_files)
cat(sprintf("Found STAR-Counts TSVs: Dara=%d, Control=%d, Total=%d\n",
            length(dara_files), length(ctrl_files), length(all_tsv)))

# Read first TSV to get protein-coding gene template
ref_dt <- fread(all_tsv[1], skip = 1)
ref_dt <- ref_dt[!grepl("^N_", gene_id)]
pc_idx <- which(ref_dt$gene_type == "protein_coding" & !is.na(ref_dt$gene_name) & nzchar(ref_dt$gene_name))
ref_genes <- ref_dt$gene_name[pc_idx]
cat("Protein-coding rows per STAR-Counts TSV:", length(pc_idx), "\n")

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
# Collapse duplicate HGNC symbols by max mean TPM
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

# Map sample metadata + primary vs recurrent + TTNT (rwPFS proxy after Dara start)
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
    # Real-world Time-to-Next-Treatment or Death after Daratumumab initiation (rwPFS proxy)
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

# Also create 1-row-per-patient Primary BM table (for clean survival & Predictive vs Prognostic interaction)
cp_pt <- cp_feat %>%
  group_by(submitter_id) %>%
  arrange(desc(is_primary_bm), desc(is_recurrent_bm)) %>%
  slice(1) %>%
  ungroup()
write_csv(cp_pt, "data/processed/commpass_patient_level_features.csv")
cat(sprintf("MMRF-COMMPASS patient-level table: %d patients (Dara=%d [TTNT events=%d, OS events=%d], Control=%d [OS events=%d])\n",
            nrow(cp_pt),
            sum(cp_pt$has_dara),
            sum(cp_pt$dara_ttnt_event == 1, na.rm = TRUE),
            sum(cp_pt$has_dara & cp_pt$os_event == 1, na.rm = TRUE),
            sum(!cp_pt$has_dara),
            sum(!cp_pt$has_dara & cp_pt$os_event == 1, na.rm = TRUE)))

cat("\n======================================================================\n")
cat("PART 2: Harmonize Pre-CD38 Negative Control Bulk Microarrays (GSE24080, GSE9782, GSE19784)\n")
cat("======================================================================\n")

parse_gpl_annot <- function(annot_gz) {
  lines <- readLines(gzfile(annot_gz), warn = FALSE)
  start_idx <- which(grepl("^!platform_table_begin", lines))[1] + 1
  end_idx <- which(grepl("^!platform_table_end", lines))[1] - 1
  dt <- fread(text = paste(lines[start_idx:end_idx], collapse = "\n"), sep = "\t", quote = "")
  sym_col <- grep("^Gene symbol$", colnames(dt), ignore.case = TRUE, value = TRUE)[1]
  dt %>%
    as_tibble() %>%
    transmute(
      probe_id = trimws(as.character(ID)),
      gene_symbol = trimws(sub("///.*$", "", as.character(.data[[sym_col]])))
    ) %>%
    filter(!is.na(probe_id), nzchar(probe_id), !is.na(gene_symbol), nzchar(gene_symbol), gene_symbol != "---")
}

parse_geo_expr_and_meta <- function(matrix_gz, gpl_map, cohort_name) {
  cat("Parsing", cohort_name, "...\n")
  lines <- readLines(gzfile(matrix_gz), warn = FALSE)
  begin_idx <- which(grepl("^!series_matrix_table_begin", lines))[1] + 1
  end_idx <- which(grepl("^!series_matrix_table_end", lines))[1] - 1
  expr_dt <- fread(text = paste(lines[begin_idx:end_idx], collapse = "\n"), sep = "\t", quote = '"')
  probes <- gsub('^"|"$', "", as.character(expr_dt[[1]]))
  mat <- as.matrix(expr_dt[, -1, with = FALSE])
  storage.mode(mat) <- "numeric"
  rownames(mat) <- probes
  colnames(mat) <- gsub('^"|"$', "", colnames(mat))

  # Auto log2 if linear Affymetrix MAS5 scale (99th percentile > 50)
  q99 <- quantile(mat, 0.99, na.rm = TRUE)
  if (is.finite(q99) && q99 > 50) {
    mat[mat < 0] <- 0
    mat <- log2(mat + 1)
    cat("  Applied log2(x+1) transform (raw 99th pct =", round(q99, 1), ")\n")
  }

  # Map probes to HGNC symbols (collapse duplicate symbols by max rowMean)
  m_idx <- match(rownames(mat), gpl_map$probe_id)
  keep_p <- !is.na(m_idx)
  mat <- mat[keep_p, , drop = FALSE]
  syms <- gpl_map$gene_symbol[m_idx[keep_p]]
  rmean <- rowMeans(mat, na.rm = TRUE)
  ord <- order(rmean, decreasing = TRUE)
  mat <- mat[ord, , drop = FALSE]
  syms <- syms[ord]
  keep_s <- !duplicated(syms)
  mat <- mat[keep_s, , drop = FALSE]
  rownames(mat) <- syms[keep_s]
  cat(sprintf("  %s gene-level matrix: %d genes x %d samples\n", cohort_name, nrow(mat), ncol(mat)))

  # Parse sample characteristics per row cleanly
  accs <- gsub('^"|"$', "", strsplit(lines[grepl("^!Sample_geo_accession\t", lines)][1], "\t")[[1]][-1])
  titles <- gsub('^"|"$', "", strsplit(lines[grepl("^!Sample_title\t", lines)][1], "\t")[[1]][-1])
  char_lines <- lines[grepl("^!Sample_characteristics_ch1\t", lines)]
  char_mat <- lapply(char_lines, function(l) strsplit(l, "\t")[[1]][-1])
  meta_rows <- lapply(seq_along(accs), function(i) {
    kv <- list(gsm = accs[i], title = titles[i])
    for (cl in char_mat) {
      if (i <= length(cl)) {
        val <- gsub('^"|"$', "", cl[i])
        if (grepl(":", val)) {
          k <- tolower(trimws(sub(":.*", "", val)))
          k <- gsub("[^a-z0-9]+", "_", k)
          v <- trimws(sub("^[^:]+:", "", val))
          kv[[k]] <- v
        }
      }
    }
    as_tibble(kv)
  })
  meta_df <- bind_rows(meta_rows)

  # Compute ssGSEA scores
  ssg <- gsva(ssgseaParam(exprData = mat, geneSets = gene_sets, normalize = TRUE), verbose = FALSE)
  feat_df <- as_tibble(t(ssg), rownames = "gsm") %>%
    left_join(meta_df, by = "gsm")

  pk <- intersect(key_genes_all, rownames(mat))
  s_df <- as_tibble(t(mat[pk, , drop = FALSE]), rownames = "gsm")
  colnames(s_df)[-1] <- paste0("Gene_", colnames(s_df)[-1])
  feat_df <- feat_df %>% left_join(s_df, by = "gsm")
  if (all(c("Gene_CD38","Gene_CD46","Gene_CD55","Gene_CD59") %in% colnames(feat_df))) {
    feat_df <- feat_df %>%
      mutate(Ratio_CD38_vs_CDC = Gene_CD38 - rowMeans(cbind(Gene_CD46, Gene_CD55, Gene_CD59), na.rm = TRUE))
  }
  if (all(c("Gene_CD38","Gene_CD47") %in% colnames(feat_df))) {
    feat_df <- feat_df %>% mutate(Ratio_CD38_vs_CD47 = Gene_CD38 - Gene_CD47)
  }

  saveRDS(mat, file.path("data/processed", paste0(tolower(cohort_name), "_expr.rds")))
  write_csv(feat_df, file.path("data/processed", paste0(tolower(cohort_name), "_features.csv")))
  cat("  Saved", cohort_name, "features. Clinical cols:", paste(colnames(meta_df), collapse = ", "), "\n")
}

gpl570 <- parse_gpl_annot("data/raw/geo/platforms/GPL570.annot.gz")
gpl96  <- parse_gpl_annot("data/raw/geo/platforms/GPL96.annot.gz")
cat("Loaded annotations: GPL570 =", nrow(gpl570), "probes | GPL96 =", nrow(gpl96), "probes\n")

parse_geo_expr_and_meta("data/raw/geo/GSE24080/matrix/GSE24080_series_matrix.txt.gz", gpl570, "GSE24080")
parse_geo_expr_and_meta("data/raw/geo/GSE9782/matrix/GSE9782-GPL96_series_matrix.txt.gz", gpl96, "GSE9782")
parse_geo_expr_and_meta("data/raw/geo/GSE19784/matrix/GSE19784_series_matrix.txt.gz", gpl570, "GSE19784")

cat("\nALL BULK COHORTS (COMMPASS + 3 PRE-CD38 CONTROLS) HARMONIZED SUCCESSFULLY!\n")
