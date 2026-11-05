#!/usr/bin/env Rscript
# Paths below refer to the upstream processing pipeline that produced the
# deposited intermediates; it is not part of this release's run path. This
# file is included as a record of how the input was produced; it is not
# called by _run_all_panels.sh or ./run.

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
})

BASE_DIR <- Sys.getenv("TIGER_BASE_DIR")
if (BASE_DIR == "") stop("set TIGER_BASE_DIR; see PROVENANCE.md")
ESTIMATE_DIR <- file.path(BASE_DIR, "02_Tumor_Purity_Analysis/01_ESTIMATE_Results")
LOG_DIR <- file.path(BASE_DIR, "03_Logs")

log_file <- file.path(LOG_DIR, "02_estimate_analysis.log")
log_con <- file(log_file, open = "wt")
sink(log_con, type = "output")
sink(log_con, type = "message")

cat("============================================================\n")
cat("TUMOR PURITY ANALYSIS - ESTIMATE\n")
cat("============================================================\n\n")
cat("Start time:", as.character(Sys.time()), "\n\n")

cat("Step 1: Checking ESTIMATE package...\n")

estimate_installed <- "estimate" %in% rownames(installed.packages())

if (!estimate_installed) {
  cat("  - ESTIMATE package not found\n")
  cat("  - Attempting to install ESTIMATE...\n")

  estimate_url <- "https://sourceforge.net/projects/estimateproject/files/estimate_1.0.13.tar.gz/download"
  temp_file <- tempfile(fileext = ".tar.gz")

  tryCatch({
    download.file(estimate_url, temp_file, mode = "wb")
    install.packages(temp_file, repos = NULL, type = "source")
    cat("  - ESTIMATE installed successfully\n")
  }, error = function(e) {
    cat("  ERROR: Could not install ESTIMATE automatically\n")
    cat("  Please install manually from: https://sourceforge.net/projects/estimateproject/\n")
    cat("  Error message:", conditionMessage(e), "\n")
    stop("ESTIMATE package installation failed")
  })
} else {
  cat("  - ESTIMATE package found\n")
}

library(estimate)

cat("\nStep 2: Loading prepared data...\n")

expr_file <- file.path(ESTIMATE_DIR, "expression_matrix_for_estimate.rds")
expr_matrix <- readRDS(expr_file)
cat("  - Expression matrix:", nrow(expr_matrix), "genes x", ncol(expr_matrix), "samples\n")

meta_file <- file.path(ESTIMATE_DIR, "metadata.rds")
metadata <- readRDS(meta_file)
cat("  - Metadata:", nrow(metadata), "samples\n")

cat("\nStep 3: Preparing input file for ESTIMATE...\n")

gct_file <- file.path(ESTIMATE_DIR, "expression_for_estimate.gct")

cat("#1.2\n", file = gct_file)
cat(nrow(expr_matrix), "\t", ncol(expr_matrix), "\n", file = gct_file, append = TRUE)

gct_data <- data.frame(
  NAME = rownames(expr_matrix),
  Description = rownames(expr_matrix),
  expr_matrix,
  check.names = FALSE
)

write.table(gct_data, gct_file, sep = "\t", quote = FALSE,
            row.names = FALSE, col.names = TRUE, append = TRUE)

cat("  - GCT file created:", gct_file, "\n")

cat("\nStep 4: Running ESTIMATE algorithm...\n")
cat("  This may take several minutes...\n\n")

estimate_output <- file.path(ESTIMATE_DIR, "estimate_scores.gct")

tryCatch({
  estimateScore(
    input.ds = gct_file,
    output.ds = estimate_output,
    platform = "illumina"
  )
  cat("  - ESTIMATE completed successfully\n")
}, error = function(e) {
  cat("  ERROR in ESTIMATE calculation:\n")
  cat("  ", conditionMessage(e), "\n")
  stop("ESTIMATE calculation failed")
})

cat("\nStep 5: Parsing ESTIMATE results...\n")

estimate_lines <- readLines(estimate_output)
estimate_data <- read.table(text = estimate_lines[3:length(estimate_lines)],
                           header = TRUE, sep = "\t", stringsAsFactors = FALSE)

cat("  - ESTIMATE output dimensions:", nrow(estimate_data), "x", ncol(estimate_data), "\n")

score_names <- estimate_data$NAME

scores_df <- data.frame(
  sample_id = colnames(estimate_data)[3:ncol(estimate_data)],
  stringsAsFactors = FALSE
)

for (score_type in score_names) {
  score_values <- as.numeric(estimate_data[estimate_data$NAME == score_type, 3:ncol(estimate_data)])
  scores_df[[score_type]] <- score_values
}

scores_df$TumorPurity <- cos(0.6049872018 + 0.0001467884 * scores_df$ESTIMATEScore)

cat("\nScore summary:\n")
cat("  - Stromal Score range:", range(scores_df$StromalScore), "\n")
cat("  - Immune Score range:", range(scores_df$ImmuneScore), "\n")
cat("  - ESTIMATE Score range:", range(scores_df$ESTIMATEScore), "\n")
cat("  - Tumor Purity range:", range(scores_df$TumorPurity), "\n")

cat("\nStep 6: Merging scores with metadata...\n")

metadata_with_scores <- merge(metadata, scores_df, by = "sample_id", all.x = TRUE)

cat("  - Merged data dimensions:", nrow(metadata_with_scores), "x", ncol(metadata_with_scores), "\n")

missing_scores <- sum(is.na(metadata_with_scores$TumorPurity))
if (missing_scores > 0) {
  cat("  WARNING:", missing_scores, "samples have missing purity scores\n")
} else {
  cat("  - All samples have purity scores\n")
}

cat("\nStep 7: Saving results...\n")

scores_file <- file.path(ESTIMATE_DIR, "tumor_purity_scores.tsv")
write.table(scores_df, scores_file, sep = "\t", quote = FALSE,
            row.names = FALSE)
cat("  - Scores table:", scores_file, "\n")

scores_rds <- file.path(ESTIMATE_DIR, "tumor_purity_scores.rds")
saveRDS(scores_df, scores_rds)
cat("  - Scores RDS:", scores_rds, "\n")

metadata_scores_file <- file.path(ESTIMATE_DIR, "metadata_with_purity_scores.tsv")
write.table(metadata_with_scores, metadata_scores_file, sep = "\t",
            quote = FALSE, row.names = FALSE)
cat("  - Metadata with scores:", metadata_scores_file, "\n")

metadata_scores_rds <- file.path(ESTIMATE_DIR, "metadata_with_purity_scores.rds")
saveRDS(metadata_with_scores, metadata_scores_rds)
cat("  - Metadata RDS:", metadata_scores_rds, "\n")

cat("\n============================================================\n")
cat("ESTIMATE ANALYSIS SUMMARY\n")
cat("============================================================\n\n")

cat("Overall statistics:\n")
cat("  Number of samples:", nrow(scores_df), "\n\n")

cat("Stromal Score:\n")
print(summary(scores_df$StromalScore))
cat("\n")

cat("Immune Score:\n")
print(summary(scores_df$ImmuneScore))
cat("\n")

cat("ESTIMATE Score:\n")
print(summary(scores_df$ESTIMATEScore))
cat("\n")

cat("Tumor Purity:\n")
print(summary(scores_df$TumorPurity))
cat("\n")

cat("Scores by response status:\n")
by_response <- metadata_with_scores %>%
  group_by(response_NR) %>%
  summarise(
    n = n(),
    mean_purity = mean(TumorPurity, na.rm = TRUE),
    sd_purity = sd(TumorPurity, na.rm = TRUE),
    mean_stromal = mean(StromalScore, na.rm = TRUE),
    mean_immune = mean(ImmuneScore, na.rm = TRUE),
    .groups = 'drop'
  )
print(by_response)

cat("\nEnd time:", as.character(Sys.time()), "\n")
cat("============================================================\n")

sink(type = "message")
sink(type = "output")
close(log_con)

cat("ESTIMATE analysis completed successfully!\n")
cat("Log file:", log_file, "\n")
