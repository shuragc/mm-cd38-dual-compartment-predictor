#!/usr/bin/env Rscript
# ==============================================================================
# Phase 1 Bulk RNA-seq Pipeline: Download Open-Access MMRF-COMMPASS from GDC
# and identify Daratumumab-treated patients vs matched non-Daratumumab controls.
#
# Requirements (install once if missing):
#   install.packages(c("BiocManager", "dplyr", "readr", "tidyr", "stringr"))
#   BiocManager::install(c("TCGAbiolinks", "SummarizedExperiment"))
#
# Run:
#   Rscript scripts/02_download_commpass_gdc.R
# ==============================================================================

suppressPackageStartupMessages({
  library(TCGAbiolinks)
  library(SummarizedExperiment)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(stringr)
})

out_dir <- file.path("data", "raw", "gdc_commpass")
proc_dir <- file.path("data", "processed")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(proc_dir, recursive = TRUE, showWarnings = FALSE)

message("[1/4] Downloading MMRF-COMMPASS clinical & treatment tables from GDC ...")
clin_query <- GDCquery_clinic(project = "MMRF-COMMPASS", type = "clinical")
write_csv(clin_query, file.path(out_dir, "MMRF_COMMPASS_clinical_indexed.csv"))

# Download full clinical BCR/JSON supplement to ensure complete multi-line treatment records
query_clin_full <- GDCquery(
  project = "MMRF-COMMPASS",
  data.category = "Clinical",
  data.type = "Clinical Supplement"
)
GDCdownload(query_clin_full, directory = file.path(out_dir, "GDCdata"))

# Also pull indexed treatments directly via TCGAbiolinks helper when available
message("[2/4] Scanning clinical tables for anti-CD38 (Daratumumab / Isatuximab) exposure ...")
dara_pattern <- "(?i)daratumumab|darzalex|isatuximab|sarclisa|anti[- ]?cd38"

# Search across all character columns of indexed clinical data
char_cols <- names(clin_query)[sapply(clin_query, is.character)]
dara_hits <- clin_query %>%
  mutate(
    has_cd38_mab_indexed = apply(
      select(., all_of(char_cols)),
      1,
      function(row) any(str_detect(replace_na(row, ""), dara_pattern))
    )
  )

message(sprintf(
  "  Indexed clinical table cases: %d | Flagged anti-CD38 mAb (indexed): %d",
  nrow(dara_hits),
  sum(dara_hits$has_cd38_mab_indexed, na.rm = TRUE)
))
message("  NOTE: For complete 1L/2L/3L+ regimen timelines and response dates, also")
message("        download MMRF CoMMpass IA22 clinical treatment tables via")
message("        https://research.themmrf.org/ and merge by submitter_id (MMRF_XXXX).")

write_csv(dara_hits, file.path(proc_dir, "commpass_clinical_cd38_flags.csv"))

message("[3/4] Querying open-access STAR - Counts RNA-seq for MMRF-COMMPASS ...")
query_rna <- GDCquery(
  project = "MMRF-COMMPASS",
  data.category = "Transcriptome Profiling",
  data.type = "Gene Expression Quantification",
  workflow.type = "STAR - Counts",
  access = "open"
)

rna_meta <- getResults(query_rna)
write_csv(rna_meta, file.path(out_dir, "MMRF_COMMPASS_rna_manifest.csv"))
message(sprintf("  Found %d open-access RNA-seq files across %d unique cases.",
                nrow(rna_meta), length(unique(rna_meta$cases.submitter_id))))

# Set DOWNLOAD_RNA <- TRUE once ready to pull all STAR-Counts (~2-4 GB total)
DOWNLOAD_RNA <- TRUE
if (DOWNLOAD_RNA) {
  message("[4/4] Downloading & preparing SummarizedExperiment (STAR - Counts) ...")
  GDCdownload(
    query_rna,
    method = "api",
    files.per.chunk = 50,
    directory = file.path(out_dir, "GDCdata")
  )
  se <- GDCprepare(query_rna, directory = file.path(out_dir, "GDCdata"))
  saveRDS(se, file.path(proc_dir, "MMRF_COMMPASS_STAR_Counts_SE.rds"))

  # Export lightweight log2(TPM + 1) matrix with HGNC gene symbols for Python modeling
  tpm_mat <- assay(se, "tpm_unstranded")
  gene_info <- as.data.frame(rowData(se))
  keep_genes <- !is.na(gene_info$gene_name) & gene_info$gene_name != "" &
    gene_info$gene_type == "protein_coding"
  tpm_pc <- tpm_mat[keep_genes, , drop = FALSE]
  rownames(tpm_pc) <- make.unique(gene_info$gene_name[keep_genes])
  log2_tpm <- log2(tpm_pc + 1)
  saveRDS(log2_tpm, file.path(proc_dir, "MMRF_COMMPASS_protein_coding_log2TPM.rds"))

  message("Done! Saved SummarizedExperiment and protein-coding log2(TPM+1) to data/processed/.")
}
