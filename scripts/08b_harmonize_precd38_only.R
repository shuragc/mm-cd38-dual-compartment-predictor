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

  q99 <- quantile(mat, 0.99, na.rm = TRUE)
  if (is.finite(q99) && q99 > 50) {
    mat[mat < 0] <- 0
    mat <- log2(mat + 1)
    cat("  Applied log2(x+1) transform (raw 99th pct =", round(q99, 1), ")\n")
  }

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
cat("PRE-CD38 NEGATIVE CONTROLS HARMONIZED!\n")
