#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(UCell)
  library(GSVA)
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(stringr)
})

dir.create("data/processed", recursive = TRUE, showWarnings = FALSE)
dir.create("results/features", recursive = TRUE, showWarnings = FALSE)

gene_sets <- readRDS("results/features/all_cd38_gene_modules.rds")
# Focus tumor-relevant + benchmark modules for plasma-cell scRNA-seq
tumor_sets <- gene_sets[c(
  "CD38_Target_Positive_Regulators",
  "CD38_Target_Negative_Regulators",
  "CDC_Complement_Inhibition" %in% names(gene_sets) %>% { if (.) "CDC_Complement_Inhibition" else "CDC_Complement_Inhibitors" },
  "ADCP_DontEatMe_Checkpoints",
  "UPR_ProteinFolding_KYDAR_Resistance",
  "OXPHOS_Mitochondrial_Hypoxia",
  "Proliferation_MYC_HighRisk",
  "Tumor_NFkB_Inflammatory_Resistance",
  "Isatuximab_1q_FOXM1_DirectDeath_Axis",
  "Causal_CD38_Priming_Up",
  "Causal_CD38_Priming_Down",
  "Causal_CD38_Dependent_Program",
  "Bench_Cheng_NFkB34",
  "Bench_Cheng_Bulk8",
  "Bench_HighRisk_Prolif"
)]
tumor_sets <- tumor_sets[!sapply(tumor_sets, is.null)]

calc_auc <- function(y, score) {
  ok <- !is.na(y) & !is.na(score)
  y <- y[ok]; score <- score[ok]
  if (length(unique(y)) < 2) return(NA_real_)
  r <- rank(score)
  n1 <- sum(y == 1); n0 <- sum(y == 0)
  (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

cat("======================================================================\n")
cat("PART 1: S-BSST2098 mm_pc_plasma.RDS (12,928 MMPC, 14 Patients, RNA+ADT)\n")
cat("======================================================================\n")

pc <- readRDS("data/raw/biostudies_ifm/S-BSST2098/files/mm_pc_plasma.RDS")
DefaultAssay(pc) <- "RNA"

# Get raw counts safely across Seurat v4/v5
get_counts_mat <- function(obj, assay = "RNA") {
  m <- tryCatch(LayerData(obj, assay = assay, layer = "counts"), error = function(e) NULL)
  if (is.null(m)) m <- tryCatch(GetAssayData(obj, assay = assay, slot = "counts"), error = function(e) NULL)
  if (is.null(m)) m <- tryCatch(GetAssayData(obj, assay = assay, slot = "data"), error = function(e) NULL)
  m
}

rna_counts <- get_counts_mat(pc, "RNA")
adt_counts <- get_counts_mat(pc, "ADT")
cat("Extracted RNA counts:", paste(dim(rna_counts), collapse = " x "),
    "| ADT counts:", paste(dim(adt_counts), collapse = " x "), "\n")

# Compute per-cell UCell scores directly on RNA expression
cat("Computing per-cell UCell scores on 12,928 MMPC cells...\n")
ucell_scores <- ScoreSignatures_UCell(rna_counts, features = tumor_sets, ncores = 1)
colnames(ucell_scores) <- sub("_UCell$", "", colnames(ucell_scores))

# Extract log1p-normalized RNA for key genes & CLR/log1p ADT surface proteins
lib_size <- Matrix::colSums(rna_counts)
sf <- 1e4 / pmax(lib_size, 1)
get_gene_norm <- function(g) {
  if (!(g %in% rownames(rna_counts))) return(rep(NA_real_, ncol(rna_counts)))
  log1p(as.numeric(rna_counts[g, ]) * sf)
}

adt_lib <- Matrix::colSums(adt_counts)
adt_sf <- 1e3 / pmax(adt_lib, 1)
get_adt_norm <- function(pattern) {
  hit <- grep(pattern, rownames(adt_counts), value = TRUE)[1]
  if (is.na(hit)) return(rep(NA_real_, ncol(adt_counts)))
  log1p(as.numeric(adt_counts[hit, ]) * adt_sf)
}

cell_df <- pc@meta.data %>%
  tibble::rownames_to_column("cell_id") %>%
  transmute(
    cell_id,
    Patient = as.character(Patient),
    Response = as.character(Response),
    response_bin = ifelse(Response == "CR", 1L, 0L),
    Age = suppressWarnings(as.numeric(Age)),
    Gender = as.character(Gender),
    SCISS = as.character(SCISS)
  ) %>%
  bind_cols(as_tibble(ucell_scores)) %>%
  mutate(
    RNA_CD38 = get_gene_norm("CD38"),
    RNA_SDC1 = get_gene_norm("SDC1"),
    RNA_CD55 = get_gene_norm("CD55"),
    RNA_CD59 = get_gene_norm("CD59"),
    RNA_CD47 = get_gene_norm("CD47"),
    RNA_PPIA = get_gene_norm("PPIA"),
    RNA_MYC  = get_gene_norm("MYC"),
    RNA_RELA = get_gene_norm("RELA"),
    RNA_NFKB1 = get_gene_norm("NFKB1"),
    RNA_FOXM1 = get_gene_norm("FOXM1"),
    ADT_CD38 = get_adt_norm("^CD38:"),
    ADT_CD138 = get_adt_norm("^CD138-"),
    ADT_CD56 = get_adt_norm("^CD56:"),
    ADT_CD27 = get_adt_norm("^CD27:"),
    ADT_CD28 = get_adt_norm("^CD28:"),
    ADT_CD24 = get_adt_norm("^CD24-"),
    ADT_HLADR = get_adt_norm("^HLA-DR"),
    ADT_CD45 = get_adt_norm("^CD45-PTPRC")
  )

# Cell-level correlation between CD38 mRNA and surface CD38 protein (ADT)
cell_cor <- suppressWarnings(cor.test(cell_df$RNA_CD38, cell_df$ADT_CD38, method = "spearman"))
cat(sprintf("Cell-level Spearman rho (CD38 mRNA vs CD38 surface ADT protein, n=%d cells): rho=%.3f, p=%.2e\n",
            nrow(cell_df), cell_cor$estimate, cell_cor$p.value))

# Define global 25th percentile threshold for CD38-low escape subclone fraction
cd38_adt_q25 <- quantile(cell_df$ADT_CD38, 0.25, na.rm = TRUE)
cd38_rna_q25 <- quantile(cell_df$RNA_CD38, 0.25, na.rm = TRUE)

# Patient-level aggregation: mean, q10 (low-tail), q90 (resistant high-tail), IQR (plasticity)
score_cols_sc <- c(names(tumor_sets), "RNA_CD38", "RNA_CD55", "RNA_CD59", "RNA_CD47", "RNA_PPIA", "ADT_CD38", "ADT_CD138", "ADT_CD56", "ADT_CD27", "ADT_CD24")

pt_sc_features <- cell_df %>%
  group_by(Patient, Response, response_bin, Age, Gender, SCISS) %>%
  summarise(
    n_cells = n(),
    pct_ADT_CD38_low = mean(ADT_CD38 <= cd38_adt_q25, na.rm = TRUE),
    pct_RNA_CD38_low = mean(RNA_CD38 <= cd38_rna_q25, na.rm = TRUE),
    across(
      all_of(score_cols_sc),
      list(
        mean = ~ mean(.x, na.rm = TRUE),
        q10  = ~ as.numeric(quantile(.x, 0.10, na.rm = TRUE)),
        q90  = ~ as.numeric(quantile(.x, 0.90, na.rm = TRUE)),
        iqr  = ~ IQR(.x, na.rm = TRUE)
      ),
      .names = "{.col}__{.fn}"
    ),
    .groups = "drop"
  )

pt_cor <- suppressWarnings(cor.test(pt_sc_features$RNA_CD38__mean, pt_sc_features$ADT_CD38__mean, method = "spearman"))
cat(sprintf("Patient-level Spearman rho (CD38 mRNA mean vs CD38 ADT protein mean, n=%d): rho=%.3f, p=%.4f\n",
            nrow(pt_sc_features), pt_cor$estimate, pt_cor$p.value))

# Build Patient-level Pseudobulk log2(CPM+1) matrix for direct cross-cohort transfer with Bulk RNA-seq!
pts <- sort(unique(cell_df$Patient))
pb_counts <- sapply(pts, function(p) {
  idx <- which(cell_df$Patient == p)
  Matrix::rowSums(rna_counts[, idx, drop = FALSE])
})
pb_cpm <- sweep(pb_counts, 2, pmax(colSums(pb_counts), 1), "/") * 1e6
pb_log2cpm <- log2(pb_cpm + 1)
saveRDS(pb_log2cpm, "data/processed/sbsst2098_mmpc_pseudobulk_log2cpm.rds")

# Also compute ssGSEA on pseudobulk (for exact bulk-compatible alignment!)
pb_ssg <- gsva(ssgseaParam(exprData = pb_log2cpm, geneSets = tumor_sets, normalize = TRUE), verbose = FALSE)
pb_ssg_df <- as_tibble(t(pb_ssg), rownames = "Patient")
colnames(pb_ssg_df)[-1] <- paste0("PB_ssGSEA_", colnames(pb_ssg_df)[-1])

pt_sc_features <- pt_sc_features %>% left_join(pb_ssg_df, by = "Patient")
write_csv(pt_sc_features, "data/processed/sbsst2098_mmpc_patient_features.csv")

# Univariate screening in MMPC scRNA+ADT (6 CR vs 8 NR)
feat_cols_mmpc <- setdiff(colnames(pt_sc_features), c("Patient","Response","response_bin","Age","Gender","SCISS","n_cells"))
mmpc_univ <- lapply(feat_cols_mmpc, function(fc) {
  v <- pt_sc_features[[fc]]
  if (all(is.na(v)) || sd(v, na.rm = TRUE) == 0) return(NULL)
  wt <- suppressWarnings(wilcox.test(v ~ pt_sc_features$response_bin))
  auc <- calc_auc(pt_sc_features$response_bin, v)
  tibble(
    feature = fc,
    mean_CR = round(mean(v[pt_sc_features$response_bin == 1], na.rm = TRUE), 4),
    mean_NR = round(mean(v[pt_sc_features$response_bin == 0], na.rm = TRUE), 4),
    auc_CR_vs_NR = round(auc, 4),
    abs_auc = round(max(auc, 1 - auc), 4),
    wilcox_p = wt$p.value
  )
}) %>% bind_rows() %>% arrange(wilcox_p)

write_csv(mmpc_univ, "results/features/sbsst2098_mmpc_univariate_screening.csv")
cat("\nTop 20 single-cell MMPC (RNA + ADT + Subclone Tail) features distinguishing CR (n=6) vs NR (n=8):\n")
print(as.data.frame(head(mmpc_univ, 20)))

rm(pc, rna_counts, adt_counts, ucell_scores, cell_df); gc()

cat("\n======================================================================\n")
cat("PART 2: GSE161195 (KYDAR Dara-KRd MARS-seq Longitudinal scRNA-seq)\n")
cat("======================================================================\n")

# Cleanly parse every key: value per sample row from GSE161195-GPL18573 series matrix
parse_geo_kv_strict <- function(gz_path) {
  lines <- readLines(gzfile(gz_path), warn = FALSE)
  titles <- strsplit(lines[grepl("^!Sample_title\t", lines)][1], "\t")[[1]][-1]
  accs   <- strsplit(lines[grepl("^!Sample_geo_accession\t", lines)][1], "\t")[[1]][-1]
  srcs   <- strsplit(lines[grepl("^!Sample_source_name_ch1\t", lines)][1], "\t")[[1]][-1]
  char_lines <- lines[grepl("^!Sample_characteristics_ch1\t", lines)]
  char_mat <- lapply(char_lines, function(l) strsplit(l, "\t")[[1]][-1])

  n <- length(titles)
  rows <- lapply(seq_len(n), function(i) {
    kv <- list(
      plate_id = gsub('^"|"$', "", titles[i]),
      gsm = gsub('^"|"$', "", accs[i]),
      source = gsub('^"|"$', "", srcs[i])
    )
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
  bind_rows(rows)
}

kydar_plates <- parse_geo_kv_strict("data/raw/geo/GSE161195/matrix/GSE161195-GPL18573_series_matrix.txt.gz") %>%
  mutate(
    patient_id = str_replace(replicate_id, "_Post2?$", ""),
    timepoint_clean = case_when(
      grepl("_Post2$", replicate_id) | grepl("Cycle 10", time_point, ignore.case = TRUE) ~ "Cycle10",
      grepl("_Post$", replicate_id)  | grepl("Cycle 4", time_point, ignore.case = TRUE)  ~ "Cycle4",
      grepl("Baseline", time_point, ignore.case = TRUE) ~ "Baseline",
      TRUE ~ time_point
    )
  )

write_csv(kydar_plates, "data/processed/gse161195_plates_clean.csv")
cat("Parsed GSE161195 GPL18573 plates:", nrow(kydar_plates), "\n")
print(as_tibble(kydar_plates %>% count(disease_state, cohort, timepoint_clean, sort = TRUE)))

# Untar GSE161195_RAW.tar into data/processed/gse161195_plates/
untar_dir <- "data/processed/gse161195_plates"
if (!dir.exists(untar_dir) || length(list.files(untar_dir, pattern = "\\.txt\\.gz$")) < 100) {
  dir.create(untar_dir, recursive = TRUE, showWarnings = FALSE)
  cat("Extracting GSE161195_RAW.tar ...\n")
  untar("data/raw/geo/GSE161195/suppl/GSE161195_RAW.tar", exdir = untar_dir)
}

# Read MARS-seq well metadata to keep valid single-cell wells (Number_of_cells == 1)
well_meta <- fread("data/raw/geo/GSE161195/suppl/GSE161195_metadata_s.txt.gz")
valid_wells <- well_meta %>%
  filter(Number_of_cells == 1) %>%
  pull(Well_ID) %>%
  unique()
cat("Valid single-cell wells in metadata_s:", length(valid_wells), "\n")

# Restrict to bone marrow patient plates (exclude Ex vivo / cell line)
bm_plates <- kydar_plates %>%
  filter(grepl("Bone marrow", source, ignore.case = TRUE),
         timepoint_clean %in% c("Baseline", "Cycle4", "Cycle10"))

plate_files <- list.files(untar_dir, pattern = "\\.txt\\.gz$", full.names = TRUE)
plate_map <- tibble(
  file_path = plate_files,
  gsm = str_extract(basename(plate_files), "^GSM[0-9]+")
) %>%
  inner_join(bm_plates, by = "gsm")

cat("Matched BM patient plate files:", nrow(plate_map), "across",
    length(unique(plate_map$patient_id)), "unique patients.\n")

# Load plates into sparse matrices + per-cell QC
umi_list <- vector("list", nrow(plate_map))
meta_list <- vector("list", nrow(plate_map))
common_genes <- NULL

for (idx in seq_len(nrow(plate_map))) {
  fp <- plate_map$file_path[idx]
  dt <- fread(fp)
  gnames <- dt[[1]]
  mat <- as.matrix(dt[, -1, with = FALSE])
  rownames(mat) <- gnames
  # Keep valid single cells if well IDs match metadata_s; otherwise keep all columns
  keep_w <- intersect(colnames(mat), valid_wells)
  if (length(keep_w) >= 10) mat <- mat[, keep_w, drop = FALSE]
  # MARS-seq QC: nUMI >= 500, nGene >= 250, pct_mt < 20%
  n_umi <- colSums(mat)
  n_gene <- colSums(mat > 0)
  mt_idx <- grep("^MT-", rownames(mat), ignore.case = TRUE)
  pct_mt <- if (length(mt_idx) > 0) 100 * colSums(mat[mt_idx, , drop = FALSE]) / pmax(n_umi, 1) else rep(0, ncol(mat))
  pass <- (n_umi >= 500) & (n_gene >= 250) & (pct_mt < 20)
  if (sum(pass) == 0) next
  mat <- mat[, pass, drop = FALSE]
  sp <- Matrix(mat, sparse = TRUE)
  if (is.null(common_genes)) {
    common_genes <- rownames(sp)
  } else {
    common_genes <- intersect(common_genes, rownames(sp))
  }
  umi_list[[idx]] <- sp
  meta_list[[idx]] <- tibble(
    cell_id = colnames(sp),
    gsm = plate_map$gsm[idx],
    plate_id = plate_map$plate_id[idx],
    patient_id = plate_map$patient_id[idx],
    disease_state = plate_map$disease_state[idx],
    cohort = plate_map$cohort[idx],
    timepoint = plate_map$timepoint_clean[idx],
    sample_key = paste0(plate_map$patient_id[idx], "__", plate_map$timepoint_clean[idx]),
    nUMI = n_umi[pass],
    nGene = n_gene[pass],
    pct_mt = pct_mt[pass]
  )
}

keep_idx <- which(!sapply(umi_list, is.null))
umi_list <- lapply(umi_list[keep_idx], function(m) m[common_genes, , drop = FALSE])
kydar_umi <- do.call(cbind, umi_list)
kydar_cell_meta <- bind_rows(meta_list[keep_idx])

# Ensure unique cell IDs
if (any(duplicated(colnames(kydar_umi)))) {
  new_ids <- make.unique(colnames(kydar_umi))
  colnames(kydar_umi) <- new_ids
  kydar_cell_meta$cell_id <- new_ids
}

cat(sprintf("Unified GSE161195 QC-passed BM plasma cells: %d genes x %d cells across %d patient-timepoint samples\n",
            nrow(kydar_umi), ncol(kydar_umi), length(unique(kydar_cell_meta$sample_key))))

# Compute per-cell UCell scores
cat("Computing per-cell UCell scores on GSE161195 cells...\n")
kydar_ucell <- ScoreSignatures_UCell(kydar_umi, features = tumor_sets, ncores = 1)
colnames(kydar_ucell) <- sub("_UCell$", "", colnames(kydar_ucell))

# Normalize key single genes
k_sf <- 1e4 / pmax(Matrix::colSums(kydar_umi), 1)
k_gene <- function(g) {
  if (!(g %in% rownames(kydar_umi))) return(rep(NA_real_, ncol(kydar_umi)))
  log1p(as.numeric(kydar_umi[g, ]) * k_sf)
}

kydar_cells_full <- kydar_cell_meta %>%
  bind_cols(as_tibble(kydar_ucell)) %>%
  mutate(
    RNA_CD38 = k_gene("CD38"),
    RNA_SDC1 = k_gene("SDC1"),
    RNA_CD55 = k_gene("CD55"),
    RNA_CD59 = k_gene("CD59"),
    RNA_CD47 = k_gene("CD47"),
    RNA_PPIA = k_gene("PPIA"),
    RNA_MYC  = k_gene("MYC"),
    RNA_FOXM1 = k_gene("FOXM1")
  )

# Aggregate per Patient x Timepoint (require >= 20 cells per sample)
k_score_cols <- c(names(tumor_sets), "RNA_CD38", "RNA_CD55", "RNA_CD59", "RNA_CD47", "RNA_PPIA", "RNA_MYC")
kydar_pt_tp <- kydar_cells_full %>%
  group_by(sample_key, patient_id, timepoint) %>%
  summarise(
    disease_state = first(na.omit(disease_state)),
    cohort = first(na.omit(cohort)),
    n_cells = n(),
    across(
      all_of(k_score_cols),
      list(
        mean = ~ mean(.x, na.rm = TRUE),
        q10  = ~ as.numeric(quantile(.x, 0.10, na.rm = TRUE)),
        q90  = ~ as.numeric(quantile(.x, 0.90, na.rm = TRUE))
      ),
      .names = "{.col}__{.fn}"
    ),
    .groups = "drop"
  ) %>%
  filter(n_cells >= 20)

# Build Pseudobulk log2(CPM+1) matrix for GSE161195 patient-timepoints
valid_keys <- kydar_pt_tp$sample_key
k_pb_counts <- sapply(valid_keys, function(sk) {
  idx <- which(kydar_cells_full$sample_key == sk)
  Matrix::rowSums(kydar_umi[, idx, drop = FALSE])
})
k_pb_cpm <- sweep(k_pb_counts, 2, pmax(colSums(k_pb_counts), 1), "/") * 1e6
k_pb_log2cpm <- log2(k_pb_cpm + 1)
saveRDS(k_pb_log2cpm, "data/processed/gse161195_pseudobulk_log2cpm.rds")

k_pb_ssg <- gsva(ssgseaParam(exprData = k_pb_log2cpm, geneSets = tumor_sets, normalize = TRUE), verbose = FALSE)
k_pb_ssg_df <- as_tibble(t(k_pb_ssg), rownames = "sample_key")
colnames(k_pb_ssg_df)[-1] <- paste0("PB_ssGSEA_", colnames(k_pb_ssg_df)[-1])

kydar_pt_tp <- kydar_pt_tp %>% left_join(k_pb_ssg_df, by = "sample_key")
write_csv(kydar_pt_tp, "data/processed/gse161195_patient_timepoint_features.csv")

# Longitudinal Paired Analysis: Baseline vs Post-Dara-KRd (Cycle 4 / Cycle 10) within the SAME patient!
base_pts <- kydar_pt_tp %>% filter(timepoint == "Baseline")
post_pts <- kydar_pt_tp %>%
  filter(timepoint %in% c("Cycle4", "Cycle10")) %>%
  group_by(patient_id) %>%
  arrange(desc(timepoint == "Cycle10")) %>% # take latest resistant/persistent timepoint
  slice(1) %>%
  ungroup()

paired_ids <- intersect(base_pts$patient_id, post_pts$patient_id)
cat(sprintf("\nPaired longitudinal KYDAR patients (Baseline + Post-Dara-KRd Cycle4/10, >=20 cells each): n = %d\n",
            length(paired_ids)))

if (length(paired_ids) >= 5) {
  b_sub <- base_pts %>% filter(patient_id %in% paired_ids) %>% arrange(patient_id)
  p_sub <- post_pts %>% filter(patient_id %in% paired_ids) %>% arrange(patient_id)
  test_cols <- c(paste0(k_score_cols, "__mean"), paste0(k_score_cols, "__q90"), paste0("PB_ssGSEA_", names(tumor_sets)))
  paired_res <- lapply(test_cols, function(tc) {
    bv <- b_sub[[tc]]; pv <- p_sub[[tc]]
    if (all(is.na(bv)) || all(is.na(pv))) return(NULL)
    wt <- suppressWarnings(wilcox.test(pv, bv, paired = TRUE))
    tibble(
      feature = tc,
      mean_Baseline = round(mean(bv, na.rm = TRUE), 4),
      mean_PostDaraKRd = round(mean(pv, na.rm = TRUE), 4),
      delta_Post_minus_Base = round(mean(pv - bv, na.rm = TRUE), 4),
      pct_increased = round(100 * mean(pv > bv, na.rm = TRUE), 1),
      paired_wilcox_p = wt$p.value
    )
  }) %>% bind_rows() %>% mutate(fdr = p.adjust(paired_wilcox_p, method = "BH")) %>% arrange(paired_wilcox_p)
  write_csv(paired_res, "results/features/gse161195_longitudinal_dara_selection.csv")
  cat("Top 20 longitudinal shifts selected under clinical Dara-KRd (Post vs Baseline, paired):\n")
  print(as.data.frame(head(paired_res, 20)))
}

# Also compare Baseline Refractory (primary refractory) vs Relapse vs NDMM in GSE161195
cat("\nGSE161195 Baseline cohort breakdown (>=20 cells):\n")
print(base_pts %>% count(disease_state, cohort))
