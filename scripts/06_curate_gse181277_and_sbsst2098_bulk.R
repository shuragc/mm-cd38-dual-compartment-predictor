#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(stringr)
  library(jsonlite)
  library(GSVA)
})

dir.create("results/features", recursive = TRUE, showWarnings = FALSE)
dir.create("data/processed", recursive = TRUE, showWarnings = FALSE)

cat("======================================================================\n")
cat("PART 1: Derive Data-Driven Causal CD38 Perturbation Signatures (GSE181277)\n")
cat("======================================================================\n")

g181_dir <- "data/raw/geo/GSE181277/suppl"
read_deseq <- function(fname) {
  fpath <- file.path(g181_dir, fname)
  dt <- fread(fpath)
  lfc_col <- grep("^log2FoldChange", colnames(dt), value = TRUE)[1]
  dt %>%
    as_tibble() %>%
    transmute(
      symbol = trimws(as.character(Symbol)),
      log2fc = suppressWarnings(as.numeric(.data[[lfc_col]])),
      padj = suppressWarnings(as.numeric(Padj)),
      pvalue = suppressWarnings(as.numeric(Pvalue))
    ) %>%
    filter(!is.na(symbol), nzchar(symbol), !is.na(log2fc), !is.na(padj)) %>%
    group_by(symbol) %>%
    slice_min(order_by = padj, n = 1, with_ties = FALSE) %>%
    ungroup()
}

# 1A. CD38 knockdown across 3 MM cell lines (AMO, K12, RPMI8266)
kd_files <- c(
  AMO = "GSE181277_AMO_scri-VS-AMO_CD38i.DEseq2_Method.GeneDiffExp.xls.gz",
  K12 = "GSE181277_K12_scri-VS-K12_CD38i.DEseq2_Method.GeneDiffExp.xls.gz",
  RPMI = "GSE181277_RPMI8266_scri-VS-RPMI8266_CD38i.DEseq2_Method.GeneDiffExp.xls.gz",
  POOLED = "GSE181277_Scri-VS-CD38i.DEseq2_Method.GeneDiffExp.xls.gz"
)
kd_list <- lapply(names(kd_files), function(nm) read_deseq(kd_files[[nm]]) %>% mutate(contrast = nm))
kd_all <- bind_rows(kd_list)

cat("Check CD38 log2FC in CD38i knockdown contrasts:\n")
print(kd_all %>% filter(symbol == "CD38"))

# 1B. Pharmacological CD38 upregulators (ATRA, Azacitidine, Panobinostat in RPMI8266)
drug_files <- c(
  ATRA = "GSE181277_RPMI8266_GSE181277_DMSO4ATRA-VS-RPMI8266_ATRA.DEseq2_Method.GeneDiffExp.xls.gz",
  AZA = "GSE181277_RPMI8266_GSE181277_DMSO4Aza-VS-RPMI8266_Aza.DEseq2_Method.GeneDiffExp.xls.gz",
  PANO = "GSE181277_RPMI8266_GSE181277_DMSO4ATRA-VS-RPMI8266_Pano.DEseq2_Method.GeneDiffExp.xls.gz",
  POOLED_DRUG = "GSE181277_DMSO-VS-Treated.DEseq2_Method.GeneDiffExp.xls.gz"
)
drug_list <- lapply(names(drug_files), function(nm) read_deseq(drug_files[[nm]]) %>% mutate(contrast = nm))
drug_all <- bind_rows(drug_list)

cat("\nCheck CD38 log2FC in CD38-priming drug contrasts (ATRA / AZA / PANO):\n")
print(drug_all %>% filter(symbol == "CD38"))

# Note: verify sign convention of log2FC(Treated/DMSO) by checking CD38!
cd38_drug_sign <- sign(mean(drug_all$log2fc[drug_all$symbol == "CD38" & drug_all$contrast %in% c("ATRA", "AZA", "PANO")], na.rm = TRUE))
if (is.na(cd38_drug_sign) || cd38_drug_sign == 0) cd38_drug_sign <- 1
cat("Detected CD38 direction in drug contrasts (positive means Treated > DMSO):", cd38_drug_sign, "\n")

drug_3 <- drug_all %>%
  filter(contrast %in% c("ATRA", "AZA", "PANO")) %>%
  mutate(signed_lfc = log2fc * cd38_drug_sign)

drug_summary <- drug_3 %>%
  group_by(symbol) %>%
  summarise(
    n_up = sum(signed_lfc > 0.75 & padj < 0.05),
    n_down = sum(signed_lfc < -0.75 & padj < 0.05),
    mean_lfc = mean(signed_lfc),
    min_padj = min(padj),
    .groups = "drop"
  )

causal_drug_up <- drug_summary %>%
  filter(n_up >= 2) %>%
  arrange(desc(n_up), desc(mean_lfc)) %>%
  slice_head(n = 50) %>%
  pull(symbol)

causal_drug_down <- drug_summary %>%
  filter(n_down >= 2) %>%
  arrange(desc(n_down), mean_lfc) %>%
  slice_head(n = 50) %>%
  pull(symbol)

kd_3 <- kd_all %>% filter(contrast %in% c("AMO", "K12", "RPMI"))
cd38_kd_sign <- sign(mean(kd_3$log2fc[kd_3$symbol == "CD38"], na.rm = TRUE))
if (is.na(cd38_kd_sign) || cd38_kd_sign == 0) cd38_kd_sign <- -1

kd_summary <- kd_3 %>%
  mutate(kd_down = (log2fc * (-cd38_kd_sign) < -0.4) & (padj < 0.1)) %>%
  group_by(symbol) %>%
  summarise(
    n_kd_down = sum(kd_down),
    mean_lfc = mean(log2fc),
    min_padj = min(padj),
    .groups = "drop"
  )

# Also check pooled CD38i contrast
kd_pooled <- kd_all %>% filter(contrast == "POOLED")
causal_cd38_dep <- kd_pooled %>%
  filter((log2fc * (-cd38_kd_sign)) < -0.5, padj < 0.05) %>%
  arrange(padj) %>%
  slice_head(n = 40) %>%
  pull(symbol)

if (length(causal_cd38_dep) < 10) {
  causal_cd38_dep <- kd_summary %>%
    filter(n_kd_down >= 1) %>%
    arrange(desc(n_kd_down), min_padj) %>%
    slice_head(n = 30) %>%
    pull(symbol)
}

cat(sprintf("Derived GSE181277 causal signatures: Drug_Up=%d, Drug_Down=%d, CD38_Dep=%d\n",
            length(causal_drug_up), length(causal_drug_down), length(causal_cd38_dep)))
cat("Top 15 Drug_Up genes:", paste(head(causal_drug_up, 15), collapse = ", "), "\n")
cat("Top 15 Drug_Down genes:", paste(head(causal_drug_down, 15), collapse = ", "), "\n")

write_csv(drug_summary %>% filter(n_up >= 2 | n_down >= 2) %>% arrange(desc(abs(mean_lfc))),
          "results/features/gse181277_causal_drug_genes.csv")

# Combine curated modules + causal GSE181277 modules + published benchmarks
curated_json <- fromJSON("scripts/03_curated_cd38_gene_modules.json")
gene_sets <- c(
  lapply(curated_json$tumor_intrinsic_modules, function(x) unique(x$genes)),
  lapply(curated_json$microenvironment_bme_modules, function(x) unique(x$genes)),
  list(
    Causal_CD38_Priming_Up = unique(c("CD38", causal_drug_up)),
    Causal_CD38_Priming_Down = unique(causal_drug_down),
    Causal_CD38_Dependent_Program = unique(c("CD38", causal_cd38_dep)),
    # Exact 34-gene NF-kB benchmark from Cheng et al. Biomarker Res 2026
    Bench_Cheng_NFkB34 = unique(c(
      "CLEC7A","CCR7","TRIM8","CARD9","SLC44A2","MAP3K3","FLOT1","TLR2",
      "BCL10","NOD2","ALPK1","RIPK1","MAP3K14","CFLAR","RELA",
      "RPS3","EDN1","SPHK1","CD27","PELI1","BIRC3","F2R","TSPAN6","CD74",
      "RHOA","LAPTM5","TERF2IP","PDCD4","EEF1D","CD40","TMEM9B","BIRC2","VAPA","TIFA"
    )),
    # Exact 8-gene bulk-derived core from Cheng et al. 2026
    Bench_Cheng_Bulk8 = c("CLEC7A","CCR7","TRIM8","CARD9","SLC44A2","MAP3K3","FLOT1","TLR2"),
    # Classic high-risk proliferation / UAMS-related prognostic genes
    Bench_HighRisk_Prolif = c("CKS1B","MKI67","TOP2A","BIRC5","TYMS","CCNB1","CCNB2","AURKA","RRM2","NEK2","UBE2T","PSMD4","FOXM1","BUB1B","CENPF","ZWINT")
  )
)

saveRDS(gene_sets, "results/features/all_cd38_gene_modules.rds")
write_json(gene_sets, "results/features/all_cd38_gene_modules.json", pretty = TRUE, auto_unbox = TRUE)

cat("\n======================================================================\n")
cat("PART 2: Harmonize & Score S-BSST2098 Bulk RNA-seq (IFM2017-03 Dara-Len)\n")
cat("======================================================================\n")

tpm_dt <- fread("data/raw/biostudies_ifm/S-BSST2098/files/TPM_values.csv")
cat("Raw TPM_values.csv dim:", paste(dim(tpm_dt), collapse = " x "), "\n")
gene_col <- grep("^Gene", colnames(tpm_dt), value = TRUE)[1]
id_col <- colnames(tpm_dt)[1]
sample_cols <- setdiff(colnames(tpm_dt), c(id_col, gene_col))

genes <- trimws(as.character(tpm_dt[[gene_col]]))
mat <- as.matrix(tpm_dt[, ..sample_cols])
storage.mode(mat) <- "numeric"
mat[is.na(mat)] <- 0

# Keep valid non-empty symbols; collapse duplicate symbols by max rowMean
valid <- !is.na(genes) & nzchar(genes)
mat <- mat[valid, , drop = FALSE]
genes <- genes[valid]
rmean <- rowMeans(mat)
ord <- order(rmean, decreasing = TRUE)
mat <- mat[ord, , drop = FALSE]
genes <- genes[ord]
keep_first <- !duplicated(genes)
mat <- mat[keep_first, , drop = FALSE]
rownames(mat) <- genes[keep_first]

log2_tpm <- log2(mat + 1)
cat("Clean unique gene log2(TPM+1) dim:", paste(dim(log2_tpm), collapse = " x "), "\n")
saveRDS(log2_tpm, "data/processed/sbsst2098_bulk_log2tpm.rds")

# Characterize tissue composition of CRP / NRP / ResponseP / NCP / P via lineage markers
lineage_markers <- intersect(c("SDC1","CD38","MZB1","TNFRSF17","FCGR3A","FCGR3B","CD14","CD3D","MS4A1","HBB","S100A8","NFKB1","PPIA"), rownames(log2_tpm))
sample_meta <- tibble(
  sample_id = colnames(log2_tpm),
  prefix = str_extract(colnames(log2_tpm), "^[A-Za-z]+"),
  sample_num = suppressWarnings(as.integer(str_extract(colnames(log2_tpm), "[0-9]+$"))),
  response_binary = case_when(
    prefix %in% c("CRP", "ResponseP") ~ 1L,
    prefix == "NRP" ~ 0L,
    TRUE ~ NA_integer_
  ),
  response_strict = case_when(
    prefix == "CRP" ~ 1L,
    prefix == "NRP" ~ 0L,
    TRUE ~ NA_integer_
  )
)

marker_df <- as_tibble(t(log2_tpm[lineage_markers, , drop = FALSE]), rownames = "sample_id") %>%
  left_join(sample_meta, by = "sample_id")

cat("\nMedian log2(TPM+1) lineage markers by sample prefix (identifies Whole-BM vs PB vs CD138+):\n")
print(
  marker_df %>%
    group_by(prefix) %>%
    summarise(
      n = n(),
      across(all_of(intersect(c("SDC1","CD38","MZB1","FCGR3A","FCGR3B","CD14","CD3D","HBB","S100A8","NFKB1"), lineage_markers)),
             ~ round(median(.x, na.rm = TRUE), 2)),
      .groups = "drop"
    )
)

# Compute rank-based ssGSEA scores (platform-invariant!)
cat("\nComputing platform-invariant ssGSEA scores across 116 S-BSST2098 Bulk samples...\n")
ssg_param <- ssgseaParam(exprData = log2_tpm, geneSets = gene_sets, normalize = TRUE)
ssg_mat <- gsva(ssg_param, verbose = FALSE)

feat_df <- as_tibble(t(ssg_mat), rownames = "sample_id") %>%
  left_join(sample_meta, by = "sample_id")

# Add key single-gene & ratio features (log2 TPM & rank-normalized)
key_genes <- intersect(c("CD38","SDC1","CD46","CD55","CD59","CD47","FCGR3A","NCAM1","PPIA","FOXM1","MYC","NFKB1","NFKB2","RELB","RELA","BIRC3","S100A8","S100A9","KDM6A","EZH2","XBP1","IRF4"), rownames(log2_tpm))
single_df <- as_tibble(t(log2_tpm[key_genes, , drop = FALSE]), rownames = "sample_id")
colnames(single_df)[-1] <- paste0("Gene_", colnames(single_df)[-1])

feat_df <- feat_df %>%
  left_join(single_df, by = "sample_id") %>%
  mutate(
    Ratio_CD38_vs_CDC = Gene_CD38 - rowMeans(cbind(Gene_CD46, Gene_CD55, Gene_CD59), na.rm = TRUE),
    Ratio_CD38_vs_CD47 = Gene_CD38 - Gene_CD47,
    Ratio_NK_ADCC_vs_Inflam = NK_CD16_Cytotoxic_ADCC - Myeloid_Inflammatory_Immunosuppressive,
    Ratio_NK_ADCC_vs_NFkB = NK_CD16_Cytotoxic_ADCC - Tumor_NFkB_Inflammatory_Resistance
  )

write_csv(feat_df, "data/processed/sbsst2098_bulk_features.csv")

# Univariate association table in labeled IFM2017-03 Bulk cohort (CRP+ResponseP n=16 vs NRP n=27, and strict CRP n=13 vs NRP n=27)
calc_auc <- function(y, score) {
  ok <- !is.na(y) & !is.na(score)
  y <- y[ok]; score <- score[ok]
  if (length(unique(y)) < 2) return(NA_real_)
  r <- rank(score)
  n1 <- sum(y == 1); n0 <- sum(y == 0)
  (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

labeled <- feat_df %>% filter(!is.na(response_binary))
strict_lab <- feat_df %>% filter(!is.na(response_strict))
score_cols <- c(names(gene_sets), paste0("Gene_", key_genes),
                "Ratio_CD38_vs_CDC", "Ratio_CD38_vs_CD47", "Ratio_NK_ADCC_vs_Inflam", "Ratio_NK_ADCC_vs_NFkB")

univ_res <- lapply(score_cols, function(sc) {
  wt <- suppressWarnings(wilcox.test(labeled[[sc]] ~ labeled$response_binary))
  auc_all <- calc_auc(labeled$response_binary, labeled[[sc]])
  auc_strict <- calc_auc(strict_lab$response_strict, strict_lab[[sc]])
  m1 <- mean(labeled[[sc]][labeled$response_binary == 1], na.rm = TRUE)
  m0 <- mean(labeled[[sc]][labeled$response_binary == 0], na.rm = TRUE)
  tibble(
    feature = sc,
    mean_Resp = round(m1, 4),
    mean_NR = round(m0, 4),
    diff_Resp_minus_NR = round(m1 - m0, 4),
    auc_Resp_vs_NR = round(auc_all, 4),
    abs_auc_Resp_vs_NR = round(max(auc_all, 1 - auc_all), 4),
    auc_strict_CR_vs_NR = round(auc_strict, 4),
    wilcox_p = wt$p.value
  )
}) %>%
  bind_rows() %>%
  mutate(fdr = p.adjust(wilcox_p, method = "BH")) %>%
  arrange(wilcox_p)

write_csv(univ_res, "results/features/sbsst2098_bulk_univariate_screening.csv")
cat("\nTop 20 univariate predictors in S-BSST2098 IFM2017-03 Bulk RNA-seq (Resp n=16 vs NR n=27):\n")
print(as.data.frame(head(univ_res, 20)))
