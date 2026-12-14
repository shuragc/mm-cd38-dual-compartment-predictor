#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(Matrix)
  library(UCell)
  library(GSVA)
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(stringr)
})

gene_sets <- readRDS("results/features/all_cd38_gene_modules.rds")
tumor_sets <- gene_sets[c(
  "CD38_Target_Positive_Regulators",
  "CD38_Target_Negative_Regulators",
  "CDC_Complement_Inhibitors",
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

cat("======================================================================\n")
cat("PART 2: GSE161195 (KYDAR Dara-KRd MARS-seq Longitudinal scRNA-seq)\n")
cat("======================================================================\n")

kydar_plates <- read_csv("data/processed/gse161195_plates_clean.csv", show_col_types = FALSE)
untar_dir <- "data/processed/gse161195_plates"

# Read MARS-seq well metadata cleanly (handles R write.table leading rownames column)
well_meta <- read.table(gzfile("data/raw/geo/GSE161195/suppl/GSE161195_metadata_s.txt.gz"),
                        header = TRUE, stringsAsFactors = FALSE, check.names = FALSE)
cat("well_meta dim:", paste(dim(well_meta), collapse = " x "),
    "| cols:", paste(colnames(well_meta), collapse = ", "), "\n")
valid_wells <- well_meta$Well_ID[well_meta$Number_of_cells == 1]
valid_wells <- unique(valid_wells[!is.na(valid_wells)])
cat("Valid single-cell wells (Number_of_cells == 1):", length(valid_wells), "\n")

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

umi_list <- vector("list", nrow(plate_map))
meta_list <- vector("list", nrow(plate_map))
common_genes <- NULL

for (idx in seq_len(nrow(plate_map))) {
  fp <- plate_map$file_path[idx]
  dt <- fread(fp)
  gnames <- as.character(dt[[1]])
  mat <- as.matrix(dt[, -1, with = FALSE])
  storage.mode(mat) <- "numeric"
  rownames(mat) <- gnames
  keep_w <- intersect(colnames(mat), valid_wells)
  if (length(keep_w) >= 10) mat <- mat[, keep_w, drop = FALSE]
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

if (any(duplicated(colnames(kydar_umi)))) {
  new_ids <- make.unique(colnames(kydar_umi))
  colnames(kydar_umi) <- new_ids
  kydar_cell_meta$cell_id <- new_ids
}

cat(sprintf("Unified GSE161195 QC-passed BM plasma cells: %d genes x %d cells across %d patient-timepoint samples\n",
            nrow(kydar_umi), ncol(kydar_umi), length(unique(kydar_cell_meta$sample_key))))

# Filter out non-plasma contaminating cells using SDC1/MZB1/IGKC/IGLC2/CD38 check or keep all sorted CD138+CD38+ plasma cells
cat("Computing per-cell UCell scores on GSE161195 cells...\n")
kydar_ucell <- ScoreSignatures_UCell(kydar_umi, features = tumor_sets, ncores = 1)
colnames(kydar_ucell) <- sub("_UCell$", "", colnames(kydar_ucell))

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
    RNA_CD46 = k_gene("CD46"),
    RNA_CD55 = k_gene("CD55"),
    RNA_CD59 = k_gene("CD59"),
    RNA_CD47 = k_gene("CD47"),
    RNA_PPIA = k_gene("PPIA"),
    RNA_MYC  = k_gene("MYC"),
    RNA_FOXM1 = k_gene("FOXM1"),
    RNA_NFKB1 = k_gene("NFKB1"),
    RNA_RELA  = k_gene("RELA")
  )

# Aggregate per Patient x Timepoint (require >= 20 cells per sample)
k_score_cols <- c(names(tumor_sets), "RNA_CD38", "RNA_CD55", "RNA_CD59", "RNA_CD47", "RNA_PPIA", "RNA_MYC")
cd38_q25_k <- quantile(kydar_cells_full$RNA_CD38, 0.25, na.rm = TRUE)

kydar_pt_tp <- kydar_cells_full %>%
  group_by(sample_key, patient_id, timepoint) %>%
  summarise(
    disease_state = first(na.omit(disease_state)),
    cohort = first(na.omit(cohort)),
    n_cells = n(),
    pct_RNA_CD38_low = mean(RNA_CD38 <= cd38_q25_k, na.rm = TRUE),
    across(
      all_of(k_score_cols),
      list(
        mean = ~ mean(.x, na.rm = TRUE),
        q10  = ~ as.numeric(quantile(.x, 0.10, na.rm = TRUE)),
        q90  = ~ as.numeric(quantile(.x, 0.90, na.rm = TRUE)),
        iqr  = ~ IQR(.x, na.rm = TRUE)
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

cat("\nGSE161195 Patient-Timepoint breakdown (>=20 cells):\n")
print(kydar_pt_tp %>% count(disease_state, cohort, timepoint))

# Paired Longitudinal Analysis: Baseline vs Post-Dara-KRd (Cycle 4 / Cycle 10) within the SAME patient!
base_pts <- kydar_pt_tp %>% filter(timepoint == "Baseline")
post_pts <- kydar_pt_tp %>%
  filter(timepoint %in% c("Cycle4", "Cycle10")) %>%
  group_by(patient_id) %>%
  arrange(desc(timepoint == "Cycle10")) %>%
  slice(1) %>%
  ungroup()

paired_ids <- intersect(base_pts$patient_id, post_pts$patient_id)
cat(sprintf("\nPaired longitudinal KYDAR patients (Baseline + Post-Dara-KRd Cycle4/10, >=20 cells each): n = %d\n",
            length(paired_ids)))

if (length(paired_ids) >= 5) {
  b_sub <- base_pts %>% filter(patient_id %in% paired_ids) %>% arrange(patient_id)
  p_sub <- post_pts %>% filter(patient_id %in% paired_ids) %>% arrange(patient_id)
  test_cols <- c("pct_RNA_CD38_low", paste0(k_score_cols, "__mean"), paste0(k_score_cols, "__q90"), paste0("PB_ssGSEA_", names(tumor_sets)))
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
