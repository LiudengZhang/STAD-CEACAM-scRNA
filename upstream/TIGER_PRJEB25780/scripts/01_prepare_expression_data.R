#!/usr/bin/env Rscript
# Paths below refer to the upstream processing pipeline that produced the
# deposited intermediates; it is not part of this release's run path. This
# file is included as a record of how the input was produced; it is not
# called by _run_all_panels.sh or ./run.

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
})

BASE_DIR <- Sys.getenv("TIGER_BASE_DIR")
if (BASE_DIR == "") stop("set TIGER_BASE_DIR; see PROVENANCE.md")
INPUT_DIR <- file.path(BASE_DIR, "00_Input")
OUTPUT_DIR <- file.path(BASE_DIR, "02_Tumor_Purity_Analysis/01_ESTIMATE_Results")
LOG_DIR <- file.path(BASE_DIR, "03_Logs")

dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(LOG_DIR, recursive = TRUE, showWarnings = FALSE)

log_file <- file.path(LOG_DIR, "01_data_preparation.log")
log_con <- file(log_file, open = "wt")
sink(log_con, type = "output")
sink(log_con, type = "message")

cat("============================================================\n")
cat("TUMOR PURITY ANALYSIS - DATA PREPARATION\n")
cat("============================================================\n\n")
cat("Start time:", as.character(Sys.time()), "\n\n")

cat("Step 1: Loading expression data...\n")
expr_file <- file.path(INPUT_DIR, "STAD-PRJEB25780.Response.Rds")
expr_data <- readRDS(expr_file)

cat("  - Expression data dimensions:", nrow(expr_data), "genes x", ncol(expr_data)-1, "samples\n")
cat("  - First few genes:\n")
print(head(expr_data[, 1:5]))

cat("\nStep 2: Loading metadata...\n")
meta_file <- file.path(INPUT_DIR, "STAD-PRJEB25780.Response-2.Rds")
metadata <- readRDS(meta_file)

cat("  - Metadata dimensions:", nrow(metadata), "samples x", ncol(metadata), "variables\n")
cat("  - Sample distribution:\n")
cat("    Response status (R/NR):", table(metadata$response_NR), "\n")
cat("    Response categories:", table(metadata$response), "\n")

cat("\nStep 3: Formatting data for ESTIMATE...\n")

gene_symbols <- expr_data$GENE_SYMBOL

expr_matrix <- as.matrix(expr_data[, -1, with = FALSE])
rownames(expr_matrix) <- gene_symbols

cat("  - Expression matrix dimensions:", nrow(expr_matrix), "genes x", ncol(expr_matrix), "samples\n")

cat("\nStep 4: Filtering genes...\n")

zero_genes <- rowSums(expr_matrix) == 0
cat("  - Genes with zero expression:", sum(zero_genes), "\n")

na_genes <- apply(expr_matrix, 1, function(x) any(is.na(x)))
cat("  - Genes with NA values:", sum(na_genes), "\n")

expr_matrix_filtered <- expr_matrix[!zero_genes & !na_genes, ]
cat("  - Filtered matrix dimensions:", nrow(expr_matrix_filtered), "genes x",
    ncol(expr_matrix_filtered), "samples\n")

cat("\nStep 5: Quality control checks...\n")

dup_genes <- duplicated(rownames(expr_matrix_filtered))
if (sum(dup_genes) > 0) {
  cat("  WARNING: Found", sum(dup_genes), "duplicate gene names\n")
  cat("  - Removing duplicates by keeping first occurrence\n")
  expr_matrix_filtered <- expr_matrix_filtered[!dup_genes, ]
}

sample_order_match <- all(colnames(expr_matrix_filtered) == metadata$sample_id)
if (sample_order_match) {
  cat("  - Sample order matches metadata: YES\n")
} else {
  cat("  WARNING: Sample order does not match metadata\n")
  cat("  - Reordering expression matrix to match metadata\n")
  expr_matrix_filtered <- expr_matrix_filtered[, metadata$sample_id]
}

cat("\nExpression data summary:\n")
cat("  - Min expression:", min(expr_matrix_filtered), "\n")
cat("  - Max expression:", max(expr_matrix_filtered), "\n")
cat("  - Mean expression:", mean(expr_matrix_filtered), "\n")
cat("  - Median expression:", median(expr_matrix_filtered), "\n")

cat("\nStep 6: Saving prepared data...\n")

output_rds <- file.path(OUTPUT_DIR, "expression_matrix_for_estimate.rds")
saveRDS(expr_matrix_filtered, output_rds)
cat("  - Saved RDS:", output_rds, "\n")

output_txt <- file.path(OUTPUT_DIR, "expression_matrix_for_estimate.txt")
write.table(expr_matrix_filtered, output_txt, sep = "\t", quote = FALSE,
            row.names = TRUE, col.names = NA)
cat("  - Saved TXT:", output_txt, "\n")

output_meta <- file.path(OUTPUT_DIR, "metadata.rds")
saveRDS(metadata, output_meta)
cat("  - Saved metadata:", output_meta, "\n")

cat("\n============================================================\n")
cat("DATA PREPARATION SUMMARY\n")
cat("============================================================\n")
cat("Input files:\n")
cat("  - Expression data:", expr_file, "\n")
cat("  - Metadata:", meta_file, "\n\n")
cat("Output files:\n")
cat("  - Expression matrix (RDS):", output_rds, "\n")
cat("  - Expression matrix (TXT):", output_txt, "\n")
cat("  - Metadata:", output_meta, "\n\n")
cat("Data characteristics:\n")
cat("  - Number of genes:", nrow(expr_matrix_filtered), "\n")
cat("  - Number of samples:", ncol(expr_matrix_filtered), "\n")
cat("  - Response status distribution:\n")
print(table(metadata$response_NR))
cat("\nEnd time:", as.character(Sys.time()), "\n")
cat("============================================================\n")

sink(type = "message")
sink(type = "output")
close(log_con)

cat("Data preparation completed successfully!\n")
cat("Log file:", log_file, "\n")
