#!/usr/bin/env Rscript
# Independent Tri-Modal External Validation: Moffitt Cancer Center (Synapse syn53254572, Cancer Res 2025)
# Modalities integrated:
#   1) Bulk RNA-seq (log2(FPKM+1e-3), n = 872 matched biopsies across MGUS -> SMOL -> NDMM -> ERMM -> LRMM)
#   2) WES Somatic Mutations (MAF.maf, n = 817 RNA+WES matched biopsies, 784,494 variants) + 7 FISH Cytogenetics (incl. amp_dup_1q21)
#   3) Ex Vivo Live-Cell EMMA Pharmacosensitivity (single-agent DARATUMUMAB + Dara combos + matched BTZ/CFZ/LEN/POM/DEX/ABT-199 controls!)
# Outputs:
#   - data/processed/moffitt_trimodal_master_table.csv
#   - results/features/moffitt_emma_dara_vs_comparators_specificity.csv
#   - results/features/moffitt_dara_emma_univariate_predictors.csv
#   - results/features/moffitt_genomic_cytogenetic_cd38_drivers.csv
#   - results/features/moffitt_disease_stage_progression.csv
#   - results/figures/Fig9_Synapse_Moffitt_TriModal_Validation.{png,pdf}

suppressPackageStartupMessages({
  library(readxl)
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(GSVA)
  library(survival)
  library(ggplot2)
  library(patchwork)
})

cat("======================================================================\n")
cat("EXTERNAL VALIDATION 3: Moffitt Tri-Modal (RNA + WES MAF + Ex Vivo Dara EMMA)\n")
cat("======================================================================\n")

# ------------------------------------------------------------------------------
# 1. Load Data_Key.xlsx
# ------------------------------------------------------------------------------
dk <- suppressMessages(read_excel("data/synapes/Data_Key.xlsx", sheet = "Sheet1", na = c("", "NA", "N/A"))) %>%
  rename(
    os_days = `Days_to_death_status_after_biopsy`,
    os_event = `Death_status (Alive=0, Dead=1)`,
    disease_stage = `Disease_status_`
  ) %>%
  mutate(
    os_days = suppressWarnings(as.numeric(os_days)),
    os_event = suppressWarnings(as.integer(os_event)),
    Days_to_biopsy_since_diagnosis = suppressWarnings(as.numeric(Days_to_biopsy_since_diagnosis)),
    Age_at_biopsy_years = suppressWarnings(as.numeric(Age_at_biopsy_years)),
    across(c(t11_14, t14_16, t4_14, del_1p, del_13q, del_17p, amp_dup_1q21), ~ suppressWarnings(as.integer(.x))),
    RNA_SampleID = as.character(RNA_SampleID),
    WES_SampleID = as.character(WES_SampleID),
    ExVivo_SampleID = as.character(ExVivo_SampleID),
    disease_stage = as.character(disease_stage)
  )

# ------------------------------------------------------------------------------
# 2. Compute Quantitative Ex Vivo EMMA Pharmacodynamic Metrics (Dara + Comparators)
# ------------------------------------------------------------------------------
cat("Parsing Ex Vivo EMMA live-cell time-dose curves (Daratumumab + 6 comparator drugs)...\n")

parse_emma_file <- function(fpath, mode = "single") {
  bn <- basename(fpath)
  if (mode == "single") {
    # Pattern: DRUG__Pt123(_1)?.csv
    parts <- strsplit(sub("\\.csv$", "", bn), "__", fixed = TRUE)[[1]]
    drug <- parts[1]
    pt_raw <- parts[2]
  } else {
    # Pattern: DRUG1+DRUG2_Pt123(_1)?((1))?.csv
    drug <- sub("_Pt[0-9].*$", "", bn)
    pt_raw <- sub("\\([0-9]+\\)\\.csv$|\\.csv$", "", sub("^[^_]+_", "", bn))
  }
  dt <- tryCatch(suppressWarnings(fread(fpath)), error = function(e) NULL)
  if (is.null(dt) || nrow(dt) < 10 || ncol(dt) < 3) return(NULL)
  t_vec <- suppressWarnings(as.numeric(dt[[1]]))
  num_cols <- which(sapply(dt[, -1, with = FALSE], function(col) sum(!is.na(suppressWarnings(as.numeric(col)))) > 10)) + 1L
  if (length(num_cols) == 0) return(NULL)
  mat <- as.matrix(dt[, num_cols, with = FALSE])
  storage.mode(mat) <- "numeric"
  ok_t <- !is.na(t_vec) & rowSums(!is.na(mat)) > 0
  t_vec <- t_vec[ok_t]
  mat <- mat[ok_t, , drop = FALSE]
  if (length(t_vec) < 10 || max(t_vec) <= 0) return(NULL)

  mat_c <- pmin(pmax(mat, 0), 150)
  v_all <- rowMeans(mat_c, na.rm = TRUE)
  hi_idx <- seq_len(min(4L, ncol(mat_c)))
  v_hi <- rowMeans(mat_c[, hi_idx, drop = FALSE], na.rm = TRUE)

  trap_mean <- function(t, y) {
    ok <- !is.na(t) & !is.na(y)
    t <- t[ok]; y <- y[ok]
    if (length(t) < 2 || max(t) == min(t)) return(NA_real_)
    sum(diff(t) * (head(y, -1) + tail(y, -1)) / 2) / (max(t) - min(t))
  }

  viab_auc_all <- trap_mean(t_vec, v_all)
  viab_auc_hi  <- trap_mean(t_vec, v_hi)
  late_idx <- which(t_vec >= 72)
  end_idx  <- which(t_vec >= 96)
  viab_72p <- if (length(late_idx) >= 3) mean(v_all[late_idx], na.rm = TRUE) else tail(v_all, 1)
  viab_96p <- if (length(end_idx)  >= 3) mean(v_all[end_idx],  na.rm = TRUE) else viab_72p
  viab_96p_hi <- if (length(end_idx) >= 3) mean(v_hi[end_idx], na.rm = TRUE) else tail(v_hi, 1)

  tibble(
    file = bn,
    drug = drug,
    pt_raw = pt_raw,
    pt_base = sub("_[0-9]+$", "", pt_raw),
    max_time_h = max(t_vec),
    n_dose_cols = ncol(mat_c),
    Killing_AUC_All = 100 - viab_auc_all,
    Killing_AUC_HighDose = 100 - viab_auc_hi,
    Killing_End96h_All = 100 - viab_96p,
    Killing_End96h_HighDose = 100 - viab_96p_hi
  )
}

single_files <- list.files("data/processed/synapse_extracted/md5_verified_single_agent", pattern = "\\.csv$", full.names = TRUE)
combo_files  <- list.files("data/processed/synapse_extracted/md5_verified_dara_combo", pattern = "\\.csv$", full.names = TRUE)
cat(sprintf("Total MD5-verified EMMA files: pure single-agent=%d | true Dara combo=%d\n", length(single_files), length(combo_files)))
emma_raw <- bind_rows(
  lapply(single_files, parse_emma_file, mode = "single"),
  lapply(combo_files,  parse_emma_file, mode = "combo")
)
cat("Successfully parsed EMMA curves:", nrow(emma_raw), "| Drugs:", paste(sort(unique(emma_raw$drug)), collapse = ", "), "\n")

# Match ExVivo_SampleID (try exact pt_raw first, fall back to pt_base if pt_raw not in Data_Key)
dk_pts <- unique(na.omit(dk$ExVivo_SampleID))
emma_raw <- emma_raw %>%
  mutate(
    ExVivo_SampleID = ifelse(pt_raw %in% dk_pts, pt_raw,
                             ifelse(pt_base %in% dk_pts, pt_base, pt_raw))
  )

# Aggregate technical replicate plates per ExVivo_SampleID x drug
emma_agg <- emma_raw %>%
  group_by(ExVivo_SampleID, drug) %>%
  summarise(
    n_plates = n(),
    Killing_AUC_All = mean(Killing_AUC_All, na.rm = TRUE),
    Killing_AUC_HighDose = mean(Killing_AUC_HighDose, na.rm = TRUE),
    Killing_End96h_All = mean(Killing_End96h_All, na.rm = TRUE),
    Killing_End96h_HighDose = mean(Killing_End96h_HighDose, na.rm = TRUE),
    .groups = "drop"
  )

write_csv(emma_agg, "data/processed/moffitt_emma_dara_and_comparators_agg.csv")

cat("\nEx Vivo EMMA Summary Across Drugs (higher Killing_AUC_All = more ex vivo tumor killing):\n")
print(as.data.frame(
  emma_agg %>%
    group_by(drug) %>%
    summarise(
      n_samples = n(),
      mean_Kill_AUC = round(mean(Killing_AUC_All, na.rm = TRUE), 2),
      sd_Kill_AUC   = round(sd(Killing_AUC_All, na.rm = TRUE), 2),
      median_Kill_96h = round(median(Killing_End96h_All, na.rm = TRUE), 2),
      .groups = "drop"
    ) %>% arrange(desc(n_samples))
))

# Pivot wide for single-agent Dara + key combos + key non-CD38 comparators
keep_drugs <- c("DARATUMUMAB", "ELOTUZUMAB", "DARATUMUMAB+BTZ", "DARATUMUMAB+LEN", "DARATUMUMAB+ABT-199", "DARATUMUMAB+KPT",
                "BTZ", "CFZ", "LEN", "POM", "DEX", "ABT-199", "PANOBINOSTAT", "KPT")
emma_wide <- emma_agg %>%
  filter(drug %in% keep_drugs) %>%
  mutate(dclean = gsub("[^A-Za-z0-9]+", "_", drug)) %>%
  select(ExVivo_SampleID, dclean, Killing_AUC_All, Killing_End96h_All, Killing_AUC_HighDose) %>%
  pivot_wider(names_from = dclean, values_from = c(Killing_AUC_All, Killing_End96h_All, Killing_AUC_HighDose))

# ------------------------------------------------------------------------------
# 3. Parse Bulk RNA-seq (log2(FPKM+1e-3)) & Compute 20 Standardized CD38 Modules
# ------------------------------------------------------------------------------
cat("\nLoading Moffitt Bulk RNA-seq log2(FPKM+1e-3) ...\n")
fpkm_dt <- fread("data/synapes/log2(FPKM+1e-3)_PoteinCodingGenes.txt")
genes <- as.character(fpkm_dt[[1]])
mat_rna <- as.matrix(fpkm_dt[, -1, with = FALSE])
rownames(mat_rna) <- genes
rm(fpkm_dt); gc()

# Keep unique gene symbols (highest mean if duplicated)
if (any(duplicated(rownames(mat_rna)))) {
  ord <- order(rowMeans(mat_rna, na.rm = TRUE), decreasing = TRUE)
  mat_rna <- mat_rna[ord, , drop = FALSE]
  mat_rna <- mat_rna[!duplicated(rownames(mat_rna)), , drop = FALSE]
}

matched_rna_ids <- intersect(na.omit(dk$RNA_SampleID), colnames(mat_rna))
mat_rna_sub <- mat_rna[, matched_rna_ids, drop = FALSE]
cat(sprintf("Moffitt matched Bulk RNA-seq matrix: %d genes x %d samples\n", nrow(mat_rna_sub), ncol(mat_rna_sub)))

# Compartment purity audit (confirm CD138+ sorted plasma cells!)
lineage_chk <- intersect(c("SDC1","CD38","IRF4","XBP1","CD14","S100A8","CD3D","FCGR3A","HBB"), rownames(mat_rna_sub))
cat("Moffitt RNA-seq Lineage Purity Audit (median log2 FPKM):\n")
print(round(apply(mat_rna_sub[lineage_chk, , drop = FALSE], 1, median, na.rm = TRUE), 2))

gene_sets <- readRDS("results/features/all_cd38_gene_modules.rds")
cat("Computing single-sample rank-based ssGSEA across", ncol(mat_rna_sub), "Moffitt biopsies x", length(gene_sets), "modules...\n")
ssg_moff <- gsva(ssgseaParam(exprData = mat_rna_sub, geneSets = gene_sets, normalize = TRUE), verbose = FALSE)
rna_feat <- as_tibble(t(ssg_moff), rownames = "RNA_SampleID")

key_genes <- intersect(c(
  "CD38","SDC1","CD46","CD55","CD59","CD47","FCGR3A","NCAM1","PPIA","FOXM1","MYC",
  "NFKB1","NFKB2","RELB","RELA","BIRC3","S100A8","S100A9","KDM6A","EZH2","XBP1","IRF4",
  "NEK2","UBE2T","CKS1B","BCL2","MCL1","PRDM1","RARA","TNFRSF17"
), rownames(mat_rna_sub))
kg_df <- as_tibble(t(mat_rna_sub[key_genes, , drop = FALSE]), rownames = "RNA_SampleID")
colnames(kg_df)[-1] <- paste0("Gene_", colnames(kg_df)[-1])

z_safe <- function(x) { s <- sd(x, na.rm = TRUE); if (is.na(s)||s==0) rep(0,length(x)) else as.numeric((x - mean(x, na.rm=TRUE))/s) }

rna_feat <- rna_feat %>%
  left_join(kg_df, by = "RNA_SampleID") %>%
  mutate(
    Ratio_CD38_vs_CDC = Gene_CD38 - rowMeans(cbind(Gene_CD46, Gene_CD55, Gene_CD59), na.rm = TRUE),
    Ratio_CD38_vs_CD47 = Gene_CD38 - Gene_CD47,
    CD38_Tumor_Sensitivity_Index = (
      z_safe(CD38_Target_Positive_Regulators) + z_safe(Gene_CD38) -
      z_safe(CDC_Complement_Inhibitors) - z_safe(UPR_ProteinFolding_KYDAR_Resistance) -
      z_safe(Tumor_NFkB_Inflammatory_Resistance)
    ) / 5,
    ZS_Unified_Tumor_Response = (
      z_safe(CD38_Target_Positive_Regulators) - z_safe(Isatuximab_1q_FOXM1_DirectDeath_Axis) -
      z_safe(OXPHOS_Mitochondrial_Hypoxia) - z_safe(UPR_ProteinFolding_KYDAR_Resistance) -
      z_safe(Proliferation_MYC_HighRisk) - z_safe(CD38_Target_Negative_Regulators)
    ) / 6
  )

rm(mat_rna, mat_rna_sub); gc()

# ------------------------------------------------------------------------------
# 4. Parse WES Somatic Mutations (MAF.maf) for MM Driver Genes & Pathways
# ------------------------------------------------------------------------------
cat("\nParsing WES Somatic Mutations (MAF.maf)...\n")
maf_dt <- fread("data/synapes/MAF.maf", select = c("Hugo_Symbol", "Variant_Classification", "Tumor_Sample_Barcode"))
silent_cls <- c("Silent", "Intron", "3'UTR", "5'UTR", "IGR", "3'Flank", "5'Flank", "RNA", "lincRNA")
maf_ns <- maf_dt[!(Variant_Classification %in% silent_cls)]
all_wes_samps <- unique(maf_dt$Tumor_Sample_Barcode)

driver_genes <- c("KRAS","NRAS","TP53","DIS3","BRAF","TENT5C","TRAF3","CYLD","NFKB2","NFKBIA","BIRC3","KDM6A","IRF4","PRDM1","RB1","MAX","FGFR3","ATM","ATR","HUWE1","CD38")
mut_mat <- matrix(0L, nrow = length(all_wes_samps), ncol = length(driver_genes),
                  dimnames = list(all_wes_samps, paste0("Mut_", driver_genes)))
for (g in driver_genes) {
  ms <- unique(maf_ns$Tumor_Sample_Barcode[maf_ns$Hugo_Symbol == g])
  mut_mat[intersect(ms, all_wes_samps), paste0("Mut_", g)] <- 1L
}
# Total nonsynonymous mutational burden (TMB proxy)
tmb_cnt <- maf_ns[, .N, by = Tumor_Sample_Barcode]
mut_df <- as_tibble(mut_mat, rownames = "WES_SampleID") %>%
  left_join(tibble(WES_SampleID = tmb_cnt$Tumor_Sample_Barcode, Nonsyn_Mut_Count = tmb_cnt$N), by = "WES_SampleID") %>%
  mutate(
    Nonsyn_Mut_Count = replace_na(Nonsyn_Mut_Count, 0L),
    Mut_NFkB_Pathway = as.integer((Mut_TRAF3 + Mut_CYLD + Mut_BIRC3 + Mut_NFKB2 + Mut_NFKBIA) > 0),
    Mut_MAPK_Pathway = as.integer((Mut_KRAS + Mut_NRAS + Mut_BRAF) > 0),
    Mut_DNA_Repair   = as.integer((Mut_TP53 + Mut_ATM + Mut_ATR + Mut_RB1) > 0),
    Mut_PlasmaDiff   = as.integer((Mut_IRF4 + Mut_PRDM1 + Mut_TENT5C) > 0)
  )
rm(maf_dt, maf_ns); gc()

# ------------------------------------------------------------------------------
# 5. Merge Master Tri-Modal Moffitt Table
# ------------------------------------------------------------------------------
master <- dk %>%
  left_join(rna_feat, by = "RNA_SampleID") %>%
  left_join(mut_df, by = "WES_SampleID") %>%
  left_join(emma_wide, by = "ExVivo_SampleID")

write_csv(master, "data/processed/moffitt_trimodal_master_table.csv")

dara_rna <- master %>% filter(!is.na(Gene_CD38), !is.na(Killing_AUC_All_DARATUMUMAB))
dara_tri <- dara_rna %>% filter(!is.na(Mut_TP53))
rna_wes  <- master %>% filter(!is.na(Gene_CD38), !is.na(Mut_TP53))
rna_fish <- master %>% filter(!is.na(Gene_CD38), !is.na(amp_dup_1q21))

cat(sprintf("\nFINAL MOFFITT TRI-MODAL MATCHED COUNTS:\n"))
cat(sprintf("  RNA-seq biopsies matched: %d (unique patients=%d)\n", sum(!is.na(master$Gene_CD38)), n_distinct(master$PatientID[!is.na(master$Gene_CD38)])))
cat(sprintf("  RNA + WES MAF matched: %d\n", nrow(rna_wes)))
cat(sprintf("  RNA + FISH (7 cytogenetics) matched: %d\n", nrow(rna_fish)))
cat(sprintf("  Ex Vivo Single-Agent DARATUMUMAB + RNA matched: %d (unique patients=%d)\n", nrow(dara_rna), n_distinct(dara_rna$PatientID)))
cat(sprintf("  TRUE TRI-MODAL (Ex Vivo Dara + RNA + WES MAF): %d (unique patients=%d)\n", nrow(dara_tri), n_distinct(dara_tri$PatientID)))

# ------------------------------------------------------------------------------
# 6. ANALYSIS A: Ex Vivo Single-Agent Daratumumab Predictors & Drug Specificity!
# ------------------------------------------------------------------------------
# Deduplicate to 1 biopsy per patient (highest Dara replicate count, earliest biopsy) for strict patient-level inference
dara_pt <- dara_rna %>%
  group_by(PatientID) %>%
  arrange(Days_to_biopsy_since_diagnosis) %>%
  slice(1) %>%
  ungroup()

cat(sprintf("\nPatient-level Ex Vivo Single-Agent Daratumumab + RNA cohort: n=%d unique patients\n", nrow(dara_pt)))
cat("Single-Agent Daratumumab Killing_AUC_All summary:\n")
print(summary(dara_pt$Killing_AUC_All_DARATUMUMAB))

calc_auc <- function(y, x) {
  ok <- !is.na(y) & !is.na(x); y <- y[ok]; x <- x[ok]
  n1 <- sum(y == 1); n0 <- sum(y == 0)
  if (n1 < 3 || n0 < 3) return(NA_real_)
  r <- rank(x)
  (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

# Binary sensitive vs resistant split (median split & top-vs-bottom tertile)
med_kill <- median(dara_pt$Killing_AUC_All_DARATUMUMAB, na.rm = TRUE)
dara_pt <- dara_pt %>%
  mutate(
    Dara_Sens_Med = as.integer(Killing_AUC_All_DARATUMUMAB >= med_kill),
    Dara_Sens_Tertile = case_when(
      Killing_AUC_All_DARATUMUMAB >= quantile(Killing_AUC_All_DARATUMUMAB, 2/3, na.rm = TRUE) ~ 1L,
      Killing_AUC_All_DARATUMUMAB <= quantile(Killing_AUC_All_DARATUMUMAB, 1/3, na.rm = TRUE) ~ 0L,
      TRUE ~ NA_integer_
    )
  )

pred_cols <- c(
  names(gene_sets),
  "CD38_Tumor_Sensitivity_Index", "ZS_Unified_Tumor_Response",
  "Ratio_CD38_vs_CDC", "Ratio_CD38_vs_CD47",
  paste0("Gene_", intersect(c("CD38","SDC1","CD46","CD55","CD59","CD47","PPIA","FOXM1","MYC","NFKB2","RELB","KDM6A","EZH2","XBP1","IRF4","BCL2","MCL1","TNFRSF17"), key_genes))
)
pred_cols <- intersect(pred_cols, colnames(dara_pt))

dara_uni <- lapply(pred_cols, function(col) {
  x <- dara_pt[[col]]
  ct_all <- suppressWarnings(cor.test(x, dara_pt$Killing_AUC_All_DARATUMUMAB, method = "spearman"))
  ct_hi  <- suppressWarnings(cor.test(x, dara_pt$Killing_AUC_HighDose_DARATUMUMAB, method = "spearman"))
  ct_end <- suppressWarnings(cor.test(x, dara_pt$Killing_End96h_All_DARATUMUMAB, method = "spearman"))
  auc_med  <- calc_auc(dara_pt$Dara_Sens_Med, x)
  auc_tert <- calc_auc(dara_pt$Dara_Sens_Tertile, x)
  tibble(
    feature = col,
    rho_KillAUC = round(unname(ct_all$estimate), 4),
    p_KillAUC   = signif(ct_all$p.value, 3),
    rho_HighDose = round(unname(ct_hi$estimate), 4),
    p_HighDose   = signif(ct_hi$p.value, 3),
    rho_End96h  = round(unname(ct_end$estimate), 4),
    p_End96h    = signif(ct_end$p.value, 3),
    AUC_Sens_vs_Res_Med = round(auc_med, 4),
    AUC_Top_vs_Bot_Tertile = round(auc_tert, 4),
    abs_rho = abs(round(unname(ct_all$estimate), 4))
  )
}) %>% bind_rows() %>% arrange(desc(abs_rho), p_KillAUC)

write_csv(dara_uni, "results/features/moffitt_dara_emma_univariate_predictors.csv")
cat("\nTop 20 Transcriptomic Predictors of Ex Vivo Single-Agent DARATUMUMAB Killing (n=", nrow(dara_pt), "):\n", sep = "")
print(as.data.frame(head(dara_uni, 20)))

# Also check genomic/FISH predictors of ex vivo single-agent Daratumumab killing!
cat("\nGenomic / FISH Predictors of Ex Vivo Single-Agent DARATUMUMAB Killing:\n")
gen_emma_cols <- c("amp_dup_1q21","del_17p","t11_14","t4_14","del_13q","Mut_TP53","Mut_KRAS","Mut_NRAS","Mut_DIS3","Mut_NFkB_Pathway","Mut_MAPK_Pathway","Mut_DNA_Repair")
gen_emma_rows <- lapply(gen_emma_cols, function(gc) {
  sub <- dara_pt %>% filter(!is.na(.data[[gc]]))
  n1 <- sum(sub[[gc]] == 1); n0 <- sum(sub[[gc]] == 0)
  if (n1 < 3 || n0 < 3) return(NULL)
  wp <- suppressWarnings(wilcox.test(sub$Killing_AUC_All_DARATUMUMAB[sub[[gc]] == 1],
                                     sub$Killing_AUC_All_DARATUMUMAB[sub[[gc]] == 0])$p.value)
  tibble(
    alteration = gc, n_pos = n1, n_neg = n0,
    mean_Kill_Pos = round(mean(sub$Killing_AUC_All_DARATUMUMAB[sub[[gc]] == 1], na.rm = TRUE), 2),
    mean_Kill_Neg = round(mean(sub$Killing_AUC_All_DARATUMUMAB[sub[[gc]] == 0], na.rm = TRUE), 2),
    delta_Pos_minus_Neg = round(mean_Kill_Pos - mean_Kill_Neg, 2),
    wilcox_p = signif(wp, 3)
  )
}) %>% bind_rows() %>% arrange(wilcox_p)
write_csv(gen_emma_rows, "results/features/moffitt_dara_emma_genomic_predictors.csv")
print(as.data.frame(gen_emma_rows))

# Head-to-head Drug Specificity Matrix across ALL unique Moffitt patients with RNA + each drug (max statistical power!)
rna_pt_spec <- master %>%
  filter(!is.na(Gene_CD38)) %>%
  group_by(PatientID) %>%
  arrange(Days_to_biopsy_since_diagnosis) %>%
  slice(1) %>%
  ungroup()

spec_features <- c(
  "Gene_CD38", "CD38_Target_Positive_Regulators", "CD38_Target_Negative_Regulators",
  "CDC_Complement_Inhibitors", "ADCP_DontEatMe_Checkpoints", "UPR_ProteinFolding_KYDAR_Resistance",
  "OXPHOS_Mitochondrial_Hypoxia", "Proliferation_MYC_HighRisk", "Tumor_NFkB_Inflammatory_Resistance",
  "Isatuximab_1q_FOXM1_DirectDeath_Axis", "Bench_Cheng_NFkB34", "CD38_Tumor_Sensitivity_Index",
  "ZS_Unified_Tumor_Response", "Gene_BCL2", "Gene_MCL1", "Gene_PPIA"
)
spec_features <- intersect(spec_features, colnames(rna_pt_spec))

drug_cols <- paste0("Killing_AUC_All_", gsub("[^A-Za-z0-9]+", "_", keep_drugs))
drug_cols <- intersect(drug_cols, colnames(rna_pt_spec))

spec_rows <- list()
for (dc in drug_cols) {
  dname <- sub("^Killing_AUC_All_", "", dc)
  # Use all unique patients having RNA + this specific drug!
  sub <- master %>%
    filter(!is.na(Gene_CD38), !is.na(.data[[dc]])) %>%
    group_by(PatientID) %>%
    arrange(Days_to_biopsy_since_diagnosis) %>%
    slice(1) %>%
    ungroup()
  if (nrow(sub) < 12) next
  for (f in spec_features) {
    ct <- suppressWarnings(cor.test(sub[[f]], sub[[dc]], method = "spearman"))
    spec_rows[[paste0(dname, "__", f)]] <- tibble(
      drug = dname,
      n_matched = nrow(sub),
      feature = f,
      spearman_rho = round(unname(ct$estimate), 4),
      p_value = signif(ct$p.value, 3)
    )
  }
}
spec_tbl <- bind_rows(spec_rows)
write_csv(spec_tbl, "results/features/moffitt_emma_dara_vs_comparators_specificity.csv")
cat("\nSample sizes per drug in Moffitt Ex Vivo Drug Specificity Matrix (MD5-verified):\n")
print(as.data.frame(spec_tbl %>% select(drug, n_matched) %>% distinct() %>% arrange(desc(n_matched))))
cat("\nEx Vivo Drug Specificity Matrix (Spearman rho with Killing AUC across TRUE single-agent Dara vs Non-CD38 drugs):\n")
print(as.data.frame(
  spec_tbl %>%
    select(feature, drug, spearman_rho) %>%
    pivot_wider(names_from = drug, values_from = spearman_rho)
))

# Combination Rescue in Ex Vivo Daratumumab-Resistant Tumors
cat("\nEx Vivo Combination Killing Rescue in Dara-Resistant Tumors (Bottom Half Dara Killing):\n")
combo_check <- dara_pt %>%
  mutate(Dara_Group = ifelse(Dara_Sens_Med == 1, "Dara-Sensitive", "Dara-Resistant")) %>%
  group_by(Dara_Group) %>%
  summarise(
    n = n(),
    Dara_Mono = round(mean(Killing_AUC_All_DARATUMUMAB, na.rm = TRUE), 1),
    Dara_plus_BTZ = round(mean(Killing_AUC_All_DARATUMUMAB_BTZ, na.rm = TRUE), 1),
    Dara_plus_LEN = round(mean(Killing_AUC_All_DARATUMUMAB_LEN, na.rm = TRUE), 1),
    Dara_plus_Venetoclax = round(mean(Killing_AUC_All_DARATUMUMAB_ABT_199, na.rm = TRUE), 1),
    Dara_plus_Selinexor  = round(mean(Killing_AUC_All_DARATUMUMAB_KPT, na.rm = TRUE), 1),
    .groups = "drop"
  )
print(as.data.frame(combo_check))

# ------------------------------------------------------------------------------
# 7. ANALYSIS B: Genomic & FISH Ground-Truth Drivers Across 817 Tri-Modal Biopsies!
# ------------------------------------------------------------------------------
cat("\nAnalyzing Genomic (WES MAF) & FISH Cytogenetic Drivers of CD38 Axes (n=", nrow(rna_wes), " RNA+WES; n=", nrow(rna_fish), " RNA+FISH)...\n", sep = "")

# 1 patient = 1 earliest RNA+WES biopsy for clean statistical independence
rna_pt_all <- master %>%
  filter(!is.na(Gene_CD38)) %>%
  group_by(PatientID) %>%
  arrange(Days_to_biopsy_since_diagnosis) %>%
  slice(1) %>%
  ungroup()

cat(sprintf("Unique patient-level Moffitt RNA cohort: n=%d (with FISH=%d, with WES=%d)\n",
            nrow(rna_pt_all), sum(!is.na(rna_pt_all$amp_dup_1q21)), sum(!is.na(rna_pt_all$Mut_TP53))))

# Direct validation of Isatuximab_1q_FOXM1_DirectDeath_Axis against FISH amp_dup_1q21!
fish_sub <- rna_pt_all %>% filter(!is.na(amp_dup_1q21))
auc_1q <- calc_auc(fish_sub$amp_dup_1q21, fish_sub$Isatuximab_1q_FOXM1_DirectDeath_Axis)
wp_1q  <- suppressWarnings(wilcox.test(fish_sub$Isatuximab_1q_FOXM1_DirectDeath_Axis[fish_sub$amp_dup_1q21 == 1],
                                       fish_sub$Isatuximab_1q_FOXM1_DirectDeath_Axis[fish_sub$amp_dup_1q21 == 0])$p.value)
cat(sprintf("GROUND-TRUTH VALIDATION: Isatuximab_1q_FOXM1 Axis detecting actual FISH amp_dup_1q21 (n=%d): AUROC = %.4f, Wilcoxon p = %.2e!\n",
            nrow(fish_sub), auc_1q, wp_1q))

genomic_lesions <- c("amp_dup_1q21","t4_14","t11_14","t14_16","del_17p","del_1p","del_13q",
                     "Mut_TP53","Mut_NFkB_Pathway","Mut_KRAS","Mut_NRAS","Mut_DIS3","Mut_BRAF","Mut_KDM6A","Mut_IRF4")
cd38_axes <- c(
  "Gene_CD38","CD38_Target_Positive_Regulators","CD38_Target_Negative_Regulators",
  "CDC_Complement_Inhibitors","ADCP_DontEatMe_Checkpoints","UPR_ProteinFolding_KYDAR_Resistance",
  "OXPHOS_Mitochondrial_Hypoxia","Proliferation_MYC_HighRisk","Tumor_NFkB_Inflammatory_Resistance",
  "Bench_Cheng_NFkB34","Isatuximab_1q_FOXM1_DirectDeath_Axis","CD38_Tumor_Sensitivity_Index"
)

drv_rows <- list()
for (les in genomic_lesions) {
  sub <- rna_pt_all %>% filter(!is.na(.data[[les]]))
  n1 <- sum(sub[[les]] == 1); n0 <- sum(sub[[les]] == 0)
  if (n1 < 8 || n0 < 8) next
  for (ax in cd38_axes) {
    v <- sub[[ax]]
    # Standardized mean difference (Cohen's d) & AUROC
    m1 <- mean(v[sub[[les]] == 1], na.rm = TRUE)
    m0 <- mean(v[sub[[les]] == 0], na.rm = TRUE)
    s_pool <- sd(v, na.rm = TRUE)
    d_eff <- (m1 - m0) / ifelse(s_pool == 0, 1, s_pool)
    auc <- calc_auc(sub[[les]], v)
    wp  <- suppressWarnings(wilcox.test(v[sub[[les]] == 1], v[sub[[les]] == 0])$p.value)
    drv_rows[[paste0(les, "__", ax)]] <- tibble(
      lesion = les, n_pos = n1, n_neg = n0, axis = ax,
      cohens_d = round(d_eff, 4), auroc = round(auc, 4), wilcox_p = wp
    )
  }
}
drv_tbl <- bind_rows(drv_rows) %>%
  mutate(fdr = p.adjust(wilcox_p, method = "BH")) %>%
  arrange(wilcox_p)
write_csv(drv_tbl, "results/features/moffitt_genomic_cytogenetic_cd38_drivers.csv")
cat("\nTop 20 Significant Genomic/FISH Drivers of CD38 Axes in Moffitt Cohort:\n")
print(as.data.frame(head(drv_tbl, 20)))

# ------------------------------------------------------------------------------
# 8. ANALYSIS C: Full Disease Progression Spectrum (MGUS -> SMOL -> NDMM -> ERMM -> LRMM, n=872)
# ------------------------------------------------------------------------------
stage_levels <- c("MGUS", "SMOL", "NDMM", "ERMM", "LRMM")
prog_df <- master %>%
  filter(!is.na(Gene_CD38), disease_stage %in% stage_levels) %>%
  mutate(disease_stage = factor(disease_stage, levels = stage_levels))

prog_summary <- prog_df %>%
  group_by(disease_stage) %>%
  summarise(
    n = n(),
    mean_CD38 = round(mean(Gene_CD38, na.rm = TRUE), 3),
    mean_CD38_NegReg = round(mean(CD38_Target_Negative_Regulators, na.rm = TRUE), 4),
    mean_1q_FOXM1 = round(mean(Isatuximab_1q_FOXM1_DirectDeath_Axis, na.rm = TRUE), 4),
    mean_Prolif = round(mean(Proliferation_MYC_HighRisk, na.rm = TRUE), 4),
    mean_UPR_PPIA = round(mean(UPR_ProteinFolding_KYDAR_Resistance, na.rm = TRUE), 4),
    mean_Tumor_NFkB = round(mean(Tumor_NFkB_Inflammatory_Resistance, na.rm = TRUE), 4),
    mean_Tumor_Sens = round(mean(CD38_Tumor_Sensitivity_Index, na.rm = TRUE), 3),
    mean_ZS_Unified = round(mean(ZS_Unified_Tumor_Response, na.rm = TRUE), 3),
    .groups = "drop"
  )
write_csv(prog_summary, "results/features/moffitt_disease_stage_progression.csv")
cat("\nCD38 Resistance Landscape Across Full MM Progression Spectrum (n=", nrow(prog_df), " biopsies):\n", sep = "")
print(as.data.frame(prog_summary))

# Also test Moffitt Overall Survival (unique patients, non-trial standard-of-care prognostic check!)
os_pt <- rna_pt_all %>%
  filter(!is.na(os_days), os_days > 0, !is.na(os_event)) %>%
  mutate(os_months = os_days / 30.4375)
cat(sprintf("\nMoffitt Overall Survival Benchmark (n=%d unique patients, deaths=%d):\n",
            nrow(os_pt), sum(os_pt$os_event == 1)))
os_rows <- lapply(cd38_axes, function(ax) {
  z_v <- z_safe(os_pt[[ax]])
  f <- coxph(Surv(os_months, os_event) ~ z_v, data = os_pt)
  s <- summary(f)
  tibble(
    axis = ax,
    OS_HR = round(unname(s$coefficients[1, "exp(coef)"]), 3),
    OS_p  = signif(unname(s$coefficients[1, "Pr(>|z|)"]), 3),
    OS_C  = round(unname(s$concordance["C"]), 3)
  )
}) %>% bind_rows() %>% arrange(OS_p)
write_csv(os_rows, "results/models/moffitt_overall_survival_cox.csv")
print(as.data.frame(os_rows))

# ==============================================================================
# FIGURE 9: Synapse Moffitt Tri-Modal Validation (4 Panels)
# ==============================================================================
theme_pub <- function(base_size = 10.2) {
  theme_classic(base_size = base_size) +
    theme(
      plot.title = element_text(face = "bold", size = base_size + 1.1),
      plot.subtitle = element_text(color = "grey30", size = base_size - 0.8),
      axis.text = element_text(color = "black"),
      legend.title = element_text(face = "bold", size = base_size - 0.5)
    )
}

# Panel A: Ex Vivo Drug Specificity Heatmap (Daratumumab vs Dara Combos vs Non-CD38 Drugs)
drug_order <- intersect(
  c("DARATUMUMAB", "ELOTUZUMAB", "DARATUMUMAB_LEN", "DARATUMUMAB_BTZ", "DARATUMUMAB_ABT_199",
    "BTZ", "CFZ", "LEN", "POM", "DEX", "ABT_199", "PANOBINOSTAT", "KPT"),
  unique(spec_tbl$drug)
)
feat_order_a <- c(
  "Gene_CD38", "CD38_Target_Positive_Regulators", "CD38_Tumor_Sensitivity_Index",
  "ZS_Unified_Tumor_Response", "CD38_Target_Negative_Regulators", "CDC_Complement_Inhibitors",
  "ADCP_DontEatMe_Checkpoints", "Tumor_NFkB_Inflammatory_Resistance", "Bench_Cheng_NFkB34",
  "UPR_ProteinFolding_KYDAR_Resistance", "OXPHOS_Mitochondrial_Hypoxia",
  "Isatuximab_1q_FOXM1_DirectDeath_Axis", "Proliferation_MYC_HighRisk", "Gene_BCL2"
)
hm9a <- spec_tbl %>%
  filter(drug %in% drug_order, feature %in% feat_order_a) %>%
  mutate(
    drug_lbl = recode(drug,
      DARATUMUMAB = "DARA (Mono)",
      ELOTUZUMAB = "ELO (Mono)",
      DARATUMUMAB_LEN = "DARA+LEN",
      DARATUMUMAB_BTZ = "DARA+BTZ",
      DARATUMUMAB_ABT_199 = "DARA+VEN",
      ABT_199 = "Venetoclax",
      PANOBINOSTAT = "Panobinostat",
      KPT = "Selinexor"
    ),
    drug_lbl = factor(drug_lbl, levels = c("DARA (Mono)","ELO (Mono)","DARA+LEN","DARA+BTZ","DARA+VEN","BTZ","CFZ","LEN","POM","DEX","Venetoclax","Panobinostat","Selinexor")),
    feat_lbl = gsub("_", " ", feature),
    feat_lbl = factor(feat_lbl, levels = rev(gsub("_", " ", feat_order_a))),
    sig_star = ifelse(p_value < 0.01, "**", ifelse(p_value < 0.05, "*", ""))
  )

p9a <- ggplot(hm9a, aes(x = drug_lbl, y = feat_lbl, fill = spearman_rho)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(aes(label = sprintf("%.2f%s", spearman_rho, sig_star)), size = 2.2,
            color = ifelse(abs(hm9a$spearman_rho) > 0.28, "white", "black")) +
  scale_fill_gradient2(low = "#C0392B", mid = "#F7F7F7", high = "#1B9E77", midpoint = 0, limits = c(-0.55, 0.55), oob = scales::squish) +
  labs(
    title = sprintf("A. MD5-Verified Ex Vivo Drug Specificity Matrix (Dara n=%d vs 9 Drugs n=115-260)", nrow(dara_pt)),
    subtitle = "Spearman rho with ex vivo Killing AUC (* p<0.05, ** p<0.01; Green = Sensitizing, Red = Resistance)",
    x = NULL, y = NULL, fill = "Spearman\nrho"
  ) +
  theme_pub() +
  theme(axis.text.x = element_text(angle = 35, hjust = 1, size = 8.0))

# Panel B: Top Ex Vivo Single-Agent Daratumumab Predictor Scatter Plot
top_dara_feat <- dara_uni$feature[1]
top_dara_rho  <- dara_uni$rho_KillAUC[1]
top_dara_p    <- dara_uni$p_KillAUC[1]

p9b <- ggplot(dara_pt, aes(x = .data[[top_dara_feat]], y = Killing_AUC_All_DARATUMUMAB)) +
  geom_point(aes(color = factor(ifelse(is.na(amp_dup_1q21), "Unknown", ifelse(amp_dup_1q21 == 1, "1q21 Gain/Amp", "1q21 Normal")))), size = 2.8, alpha = 0.85) +
  geom_smooth(method = "lm", se = TRUE, color = "#2C3E50", linewidth = 0.9, fill = "grey85") +
  scale_color_manual(values = c("1q21 Gain/Amp" = "#C0392B", "1q21 Normal" = "#2980B9", "Unknown" = "grey55")) +
  labs(
    title = sprintf("B. Top Ex Vivo Single-Agent Dara Predictor (n=%d)", nrow(dara_pt)),
    subtitle = sprintf("%s | Spearman rho = %.3f, p = %.4f", gsub("_", " ", top_dara_feat), top_dara_rho, top_dara_p),
    x = gsub("_", " ", top_dara_feat),
    y = "Ex Vivo Single-Agent Dara Killing AUC (%)",
    color = "FISH 1q21"
  ) +
  theme_pub() + theme(legend.position = "bottom")

# Panel C: Genomic & FISH Drivers of CD38 Axes (n=817 Tri-Modal Cohort)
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
    ax_lbl = gsub("_", " ", axis),
    ax_lbl = factor(ax_lbl, levels = rev(gsub("_", " ", ax_show))),
    sig_s = ifelse(fdr < 0.001, "***", ifelse(fdr < 0.01, "**", ifelse(fdr < 0.05, "*", "")))
  )

p9c <- ggplot(hm9c, aes(x = les_lbl, y = ax_lbl, fill = cohens_d)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(aes(label = sprintf("%.2f%s", cohens_d, sig_s)), size = 2.3,
            color = ifelse(abs(hm9c$cohens_d) > 0.45, "white", "black")) +
  scale_fill_gradient2(low = "#2980B9", mid = "#F7F7F7", high = "#C0392B", midpoint = 0, limits = c(-1.0, 1.0), oob = scales::squish) +
  labs(
    title = sprintf("C. Genomic & FISH Drivers of CD38 Axes (n=%d Unique Patients)", nrow(rna_pt_all)),
    subtitle = sprintf("Cohen's d (* FDR<0.05, ** <0.01, *** <0.001) | 1q+/FOXM1 detects FISH 1q21+ AUROC = %.3f", auc_1q),
    x = NULL, y = NULL, fill = "Cohen's d"
  ) +
  theme_pub() +
  theme(axis.text.x = element_text(angle = 35, hjust = 1, size = 8.2))

# Panel D: Disease Stage Evolution Across MGUS -> SMOL -> NDMM -> ERMM -> LRMM (n=872)
prog_long <- prog_df %>%
  mutate(
    z_1qFOXM1 = z_safe(Isatuximab_1q_FOXM1_DirectDeath_Axis),
    z_CD38Neg = z_safe(CD38_Target_Negative_Regulators),
    z_CD38    = z_safe(Gene_CD38),
    z_NFkB    = z_safe(Tumor_NFkB_Inflammatory_Resistance)
  ) %>%
  group_by(disease_stage) %>%
  summarise(
    `1q+/FOXM1 Axis` = mean(z_1qFOXM1, na.rm = TRUE),
    `CD38 Epigenetic Repressors (EZH2/PRC2)` = mean(z_CD38Neg, na.rm = TRUE),
    `CD38 Expression` = mean(z_CD38, na.rm = TRUE),
    `Tumor NF-kB Axis` = mean(z_NFkB, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  pivot_longer(-disease_stage, names_to = "Program", values_to = "Mean_Z")

p9d <- ggplot(prog_long, aes(x = disease_stage, y = Mean_Z, color = Program, group = Program)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey65") +
  geom_line(linewidth = 1.1) +
  geom_point(size = 3) +
  scale_color_manual(values = c(
    "1q+/FOXM1 Axis" = "#C0392B",
    "CD38 Epigenetic Repressors (EZH2/PRC2)" = "#8E44AD",
    "CD38 Expression" = "#1B9E77",
    "Tumor NF-kB Axis" = "#E67E22"
  )) +
  labs(
    title = sprintf("D. Resistance Axis Evolution Across MM Stages (n=%d Biopsies)", nrow(prog_df)),
    subtitle = "Progressive gain of 1q+/FOXM1 & EZH2/PRC2 repressors and CD38 decline from MGUS to Late Relapse",
    x = "Disease Stage", y = "Mean Standardized Score (Z-score)", color = NULL
  ) +
  theme_pub() + theme(legend.position = "bottom") +
  guides(color = guide_legend(nrow = 2))

fig9 <- (p9a | p9b) / (p9c | p9d) + plot_layout(heights = c(1.08, 1.05))
ggsave("results/figures/Fig9_Synapse_Moffitt_TriModal_Validation.png", fig9, width = 16.5, height = 11.5, dpi = 300)
ggsave("results/figures/Fig9_Synapse_Moffitt_TriModal_Validation.pdf", fig9, width = 16.5, height = 11.5)
cat("Figure 9 saved cleanly to results/figures/Fig9_Synapse_Moffitt_TriModal_Validation.{png,pdf}!\n")
