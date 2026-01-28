########################################################################
# Script: step1_methylation_QC.R
# Purpose: Quality control and visualization of methylation data
# Author: Arby Abood
# Date: 2025-11-06
# Input: Methylation coverage files from Bismark
# Output: QC plots and statistics
########################################################################

# =============================================================================
# 0. Environment Setup
# =============================================================================

# Source configuration (adjust path as needed)
config_path <- file.path(dirname(sys.frame(1)$ofile), "../../config/config.R")
if (file.exists(config_path)) {
  source(config_path)
} else {
  message("Config file not found, using default settings")
  config <- list(
    methylkit = list(
      pipeline = "bismarkCoverage",
      context = "CpG",
      mincov = 5,
      header = FALSE
    ),
    genome_assembly = "canfam4",
    plots_dir = "./plots",
    rds_dir = "./rds_objects"
  )
}

# Load required packages
required_packages <- c("methylKit", "ggplot2", "dplyr", "gridExtra")
for (pkg in required_packages) {
  if (!require(pkg, character.only = TRUE, quietly = TRUE)) {
    stop(paste("Required package not installed:", pkg))
  }
}

# =============================================================================
# 1. Load Methylation Data
# =============================================================================

# Check if methylation object exists from step0
myobj_path <- file.path(config$rds_dir, "myobj_raw.rds")

if (file.exists(myobj_path)) {
  message("Loading methylation object from: ", myobj_path)
  myobj <- readRDS(myobj_path)
} else {
  # If not, attempt to load from coverage files
  message("Methylation object not found. Please run step0 first or provide coverage files.")
  message("Looking for coverage files...")

  # Find coverage files
  cov_files <- list.files(
    path = config$coverage_files_dir,
    pattern = config$coverage_file_pattern,
    full.names = TRUE
  )

  if (length(cov_files) == 0) {
    stop("No coverage files found. Please check your configuration.")
  }

  # Extract sample names from filenames
  sample_names <- gsub("_R1.*", "", basename(cov_files))

  message("Found ", length(cov_files), " coverage files")
  message("Sample names: ", paste(head(sample_names), collapse = ", "), "...")

  # Create methylation object
  myobj <- methRead(
    location = as.list(cov_files),
    sample.id = as.list(sample_names),
    pipeline = config$methylkit$pipeline,
    assembly = config$genome_assembly,
    treatment = rep(0, length(cov_files)),  # Placeholder - update with actual treatment info
    context = config$methylkit$context,
    header = config$methylkit$header,
    mincov = config$methylkit$mincov
  )
}

message("Loaded ", length(myobj), " samples")

# =============================================================================
# 2. Basic Methylation Statistics
# =============================================================================

message("\n=== Generating Methylation Statistics ===")

# Create output directory for plots
dir.create(config$plots_dir, recursive = TRUE, showWarnings = FALSE)

# Generate methylation stats for each sample
methylation_stats <- lapply(seq_along(myobj), function(i) {
  sample_id <- myobj[[i]]@sample.id
  message("Processing sample: ", sample_id)

  # Get basic stats
  stats <- data.frame(
    sample = sample_id,
    total_cpgs = nrow(myobj[[i]]),
    mean_coverage = mean(myobj[[i]]$coverage),
    median_coverage = median(myobj[[i]]$coverage),
    mean_methylation = mean(myobj[[i]]$numCs / myobj[[i]]$coverage * 100),
    median_methylation = median(myobj[[i]]$numCs / myobj[[i]]$coverage * 100)
  )

  return(stats)
})

# Combine into data frame
stats_df <- do.call(rbind, methylation_stats)
message("\n=== Sample Statistics Summary ===")
print(stats_df)

# Save statistics
stats_file <- file.path(config$tables_dir %||% ".", "methylation_qc_stats.tsv")
dir.create(dirname(stats_file), recursive = TRUE, showWarnings = FALSE)
write.table(stats_df, stats_file, sep = "\t", row.names = FALSE, quote = FALSE)
message("Statistics saved to: ", stats_file)

# =============================================================================
# 3. Methylation Distribution Plots
# =============================================================================

message("\n=== Generating Methylation Distribution Plots ===")

# Plot methylation percentage histograms for each sample
pdf(file.path(config$plots_dir, "methylation_histograms.pdf"), width = 12, height = 10)

# Set up multi-panel plot
n_samples <- length(myobj)
n_cols <- min(4, n_samples)
n_rows <- ceiling(n_samples / n_cols)
par(mfrow = c(n_rows, n_cols), mar = c(4, 4, 2, 1))

for (i in seq_along(myobj)) {
  getMethylationStats(myobj[[i]], plot = TRUE, both.strands = FALSE)
}

dev.off()
message("Methylation histograms saved")

# =============================================================================
# 4. Coverage Distribution Plots
# =============================================================================

message("\n=== Generating Coverage Distribution Plots ===")

pdf(file.path(config$plots_dir, "coverage_histograms.pdf"), width = 12, height = 10)
par(mfrow = c(n_rows, n_cols), mar = c(4, 4, 2, 1))

for (i in seq_along(myobj)) {
  getCoverageStats(myobj[[i]], plot = TRUE, both.strands = FALSE)
}

dev.off()
message("Coverage histograms saved")

# =============================================================================
# 5. Combined Coverage Plot with ggplot2
# =============================================================================

message("\n=== Generating Combined Coverage Plot ===")

# Extract coverage data from all samples
coverage_data <- lapply(seq_along(myobj), function(i) {
  data.frame(
    sample = myobj[[i]]@sample.id,
    coverage = myobj[[i]]$coverage
  )
})
coverage_df <- do.call(rbind, coverage_data)

# Create coverage distribution plot
coverage_plot <- ggplot(coverage_df, aes(x = coverage)) +
  geom_histogram(binwidth = 1, fill = "steelblue", color = "black", alpha = 0.7) +
  scale_x_continuous(limits = c(0, 50)) +
  facet_wrap(~sample, scales = "free_y") +
  labs(
    title = "Coverage Distribution Across Samples",
    x = "Coverage (X)",
    y = "Number of CpGs"
  ) +
  theme_minimal() +
  theme(
    strip.text = element_text(size = 8),
    axis.text = element_text(size = 7)
  )

ggsave(
  file.path(config$plots_dir, "coverage_distribution_combined.pdf"),
  coverage_plot,
  width = 14,
  height = 10
)
message("Combined coverage plot saved")

# =============================================================================
# 6. Summary Box Plots
# =============================================================================

message("\n=== Generating Summary Box Plots ===")

# Methylation percentage box plot
meth_data <- lapply(seq_along(myobj), function(i) {
  meth_pct <- myobj[[i]]$numCs / myobj[[i]]$coverage * 100
  data.frame(
    sample = myobj[[i]]@sample.id,
    methylation = meth_pct
  )
})
meth_df <- do.call(rbind, meth_data)

# Subsample for plotting efficiency
set.seed(42)
if (nrow(meth_df) > 100000) {
  meth_df_sample <- meth_df[sample(nrow(meth_df), 100000), ]
} else {
  meth_df_sample <- meth_df
}

meth_boxplot <- ggplot(meth_df_sample, aes(x = sample, y = methylation, fill = sample)) +
  geom_boxplot(outlier.size = 0.5, outlier.alpha = 0.3) +
  labs(
    title = "Methylation Distribution by Sample",
    x = "Sample",
    y = "Methylation (%)"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 7),
    legend.position = "none"
  )

ggsave(
  file.path(config$plots_dir, "methylation_boxplot.pdf"),
  meth_boxplot,
  width = 12,
  height = 6
)
message("Methylation box plot saved")

# =============================================================================
# 7. QC Summary Report
# =============================================================================

message("\n=== Generating QC Summary ===")

# Calculate overall QC metrics
qc_summary <- list(
  n_samples = length(myobj),
  total_cpgs = sum(sapply(myobj, nrow)),
  mean_cpgs_per_sample = mean(sapply(myobj, nrow)),
  overall_mean_coverage = mean(stats_df$mean_coverage),
  overall_median_coverage = median(stats_df$median_coverage),
  overall_mean_methylation = mean(stats_df$mean_methylation),
  samples_with_low_coverage = sum(stats_df$mean_coverage < 10),
  samples_with_high_methylation = sum(stats_df$mean_methylation > 80)
)

# Print QC summary
cat("\n========================================\n")
cat("         METHYLATION QC SUMMARY         \n")
cat("========================================\n")
cat(sprintf("Number of samples:          %d\n", qc_summary$n_samples))
cat(sprintf("Total CpG sites:            %s\n", format(qc_summary$total_cpgs, big.mark = ",")))
cat(sprintf("Mean CpGs per sample:       %s\n", format(round(qc_summary$mean_cpgs_per_sample), big.mark = ",")))
cat(sprintf("Overall mean coverage:      %.2f X\n", qc_summary$overall_mean_coverage))
cat(sprintf("Overall median coverage:    %.2f X\n", qc_summary$overall_median_coverage))
cat(sprintf("Overall mean methylation:   %.2f %%\n", qc_summary$overall_mean_methylation))
cat(sprintf("Samples with low coverage:  %d (< 10X)\n", qc_summary$samples_with_low_coverage))
cat("========================================\n")

# Save QC summary
qc_file <- file.path(config$results_dir %||% ".", "qc_summary.txt")
sink(qc_file)
cat("METHYLATION QC SUMMARY\n")
cat("======================\n\n")
cat("Date:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n\n")
print(qc_summary)
cat("\n\nPer-sample statistics:\n")
print(stats_df)
sink()
message("QC summary saved to: ", qc_file)

# =============================================================================
# 8. Save Processed Object for Next Step
# =============================================================================

# Save the methylation object for step2
rds_output <- file.path(config$rds_dir %||% ".", "myobj_qc.rds")
dir.create(dirname(rds_output), recursive = TRUE, showWarnings = FALSE)
saveRDS(myobj, rds_output)
message("\nMethylation object saved to: ", rds_output)

message("\n=== Step 1 QC Complete ===")
message("Proceed to step2_methylation_filtering.R for filtering and normalization")

########################################################################
# End of Script
########################################################################
