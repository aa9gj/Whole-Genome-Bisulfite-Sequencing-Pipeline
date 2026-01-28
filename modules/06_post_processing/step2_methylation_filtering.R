########################################################################
# Script: step2_methylation_filtering.R
# Purpose: Filter, normalize, and prepare methylation data for analysis
# Author: Arby Abood
# Date: 2025-11-06
# Input: methylKit object from step0/step1
# Output: Filtered and normalized methylation matrix, tiles for DMR analysis
########################################################################

# =============================================================================
# 0. Environment Setup
# =============================================================================

# Source configuration
config_path <- file.path(dirname(sys.frame(1)$ofile %||% "."), "../../config/config.R")
if (file.exists(config_path)) {
  source(config_path)
  message("Configuration loaded from: ", config_path)
} else {
  message("Using default configuration...")
  config <- list(
    filtering = list(
      lo_count = NULL,
      lo_perc = NULL,
      hi_count = NULL,
      hi_perc = 99.9,
      sd_threshold = 2,
      min_per_group = 10L
    ),
    tiling = list(
      win_size = 1000,
      step_size = 1000,
      cov_bases = 5
    ),
    snp_file = NULL,
    rds_dir = "./rds_objects",
    plots_dir = "./plots",
    results_dir = "./results"
  )
}

# Load required packages
required_packages <- c("methylKit", "GenomicRanges", "data.table", "matrixStats", "ggplot2")
for (pkg in required_packages) {
  if (!require(pkg, character.only = TRUE, quietly = TRUE)) {
    stop("Required package not installed: ", pkg)
  }
}

# =============================================================================
# 1. Load Methylation Data
# =============================================================================

message("\n=== Loading Methylation Data ===")

myobj_path <- file.path(config$rds_dir, "myobj_qc.rds")
if (!file.exists(myobj_path)) {
  myobj_path <- file.path(config$rds_dir, "myobj_raw.rds")
}

if (!file.exists(myobj_path)) {
  stop("Methylation object not found. Please run step0 and step1 first.")
}

myobj <- readRDS(myobj_path)
message("Loaded methylation object with ", length(myobj), " samples")

# =============================================================================
# 2. Filter by Coverage
# =============================================================================

message("\n=== Filtering by Coverage ===")
message("Parameters:")
message("  - High percentile filter: ", config$filtering$hi_perc, "%")

myobj.filt <- tryCatch({
  filterByCoverage(
    myobj,
    lo.count = config$filtering$lo_count,
    lo.perc = config$filtering$lo_perc,
    hi.count = config$filtering$hi_count,
    hi.perc = config$filtering$hi_perc
  )
}, error = function(e) {
  stop("Coverage filtering failed: ", e$message)
})

message("Coverage filtering complete")

# =============================================================================
# 3. Normalize Coverage
# =============================================================================

message("\n=== Normalizing Coverage ===")

normalized_obj <- tryCatch({
  normalizeCoverage(myobj.filt)
}, error = function(e) {
  stop("Coverage normalization failed: ", e$message)
})

message("Coverage normalization complete")

# =============================================================================
# 4. Unite Loci Across Samples
# =============================================================================

message("\n=== Uniting CpG Loci ===")
message("Minimum samples per group: ", config$filtering$min_per_group)

meth <- tryCatch({
  unite(normalized_obj, destrand = FALSE, min.per.group = config$filtering$min_per_group)
}, error = function(e) {
  stop("Unite operation failed: ", e$message)
})

message("CpG sites after unite: ", format(nrow(meth), big.mark = ","))

# =============================================================================
# 5. Filter by Methylation Variability
# =============================================================================

message("\n=== Filtering by Methylation Variability ===")
message("SD threshold: ", config$filtering$sd_threshold, "%")

# Calculate percent methylation
pm <- percMethylation(meth)
pm[is.na(pm)] <- 0

# Calculate row-wise standard deviations
sds <- matrixStats::rowSds(pm)

# Save SD histogram
dir.create(config$plots_dir, recursive = TRUE, showWarnings = FALSE)
pdf(file.path(config$plots_dir, "methylation_sd_histogram.pdf"), width = 8, height = 6)
hist(sds, breaks = 100,
     main = "CpG Methylation Standard Deviation Distribution",
     xlab = "Standard Deviation (%)",
     col = "steelblue",
     border = "white")
abline(v = config$filtering$sd_threshold, col = "red", lwd = 2, lty = 2)
legend("topright", legend = paste("Threshold:", config$filtering$sd_threshold, "%"),
       col = "red", lty = 2, lwd = 2)
dev.off()
message("SD histogram saved to: ", file.path(config$plots_dir, "methylation_sd_histogram.pdf"))

# Apply SD filter
cpg_before <- nrow(meth)
meth <- meth[sds > config$filtering$sd_threshold]
cpg_after <- nrow(meth)

message("CpGs before SD filter: ", format(cpg_before, big.mark = ","))
message("CpGs after SD filter: ", format(cpg_after, big.mark = ","))
message("CpGs removed: ", format(cpg_before - cpg_after, big.mark = ","),
        " (", round((cpg_before - cpg_after) / cpg_before * 100, 1), "%)")

# =============================================================================
# 6. Remove CpGs Overlapping Known SNPs (Optional)
# =============================================================================

if (!is.null(config$snp_file) && file.exists(config$snp_file)) {
  message("\n=== Removing SNP-overlapping CpGs ===")
  message("SNP file: ", config$snp_file)

  tryCatch({
    c_to_t_snps <- data.table::fread(config$snp_file, col.names = c("seqnames", "start"))
    c_to_t_snps$end <- c_to_t_snps$start
    c_to_t_snps_grange <- GRanges(c_to_t_snps)

    cpg_before <- nrow(meth)
    meth <- meth[!as(meth, "GRanges") %over% c_to_t_snps_grange, ]
    cpg_after <- nrow(meth)

    message("CpGs removed due to SNP overlap: ", format(cpg_before - cpg_after, big.mark = ","))
    message("CpGs remaining: ", format(cpg_after, big.mark = ","))

  }, error = function(e) {
    warning("SNP filtering failed: ", e$message, "\nContinuing without SNP filter.")
  })
} else {
  message("\n=== SNP Filtering Skipped ===")
  message("No SNP file configured or file not found")
}

# =============================================================================
# 7. Save Filtered Methylation Matrix
# =============================================================================

message("\n=== Saving Filtered Data ===")

dir.create(config$rds_dir, recursive = TRUE, showWarnings = FALSE)
meth_path <- file.path(config$rds_dir, "meth_filtered.rds")
saveRDS(meth, meth_path)
message("Filtered methylation data saved to: ", meth_path)

# =============================================================================
# 8. Generate Tiles for DMR Analysis
# =============================================================================

message("\n=== Generating Tiles for DMR Analysis ===")
message("Window size: ", config$tiling$win_size, " bp")
message("Step size: ", config$tiling$step_size, " bp")
message("Min covered bases: ", config$tiling$cov_bases)

tiles <- tryCatch({
  tileMethylCounts(meth,
                   win.size = config$tiling$win_size,
                   step.size = config$tiling$step_size,
                   cov.bases = config$tiling$cov_bases)
}, error = function(e) {
  stop("Tiling failed: ", e$message)
})

message("Tiling complete")
message("Example tiled regions:")
print(head(tiles[[1]], 3))

# Save tiles
tiles_path <- file.path(config$rds_dir, "meth_tiles.rds")
saveRDS(tiles, tiles_path)
message("Tiles saved to: ", tiles_path)

# =============================================================================
# 9. Quality Check and Statistics
# =============================================================================

message("\n=== Quality Statistics ===")

# Correlation plot
pdf(file.path(config$plots_dir, "sample_correlation.pdf"), width = 10, height = 10)
tryCatch({
  getCorrelation(meth, plot = TRUE)
}, error = function(e) {
  warning("Correlation plot failed: ", e$message)
})
dev.off()
message("Correlation plot saved")

# Clustering
pdf(file.path(config$plots_dir, "sample_clustering.pdf"), width = 10, height = 8)
tryCatch({
  clusterSamples(meth, dist = "correlation", method = "ward", plot = TRUE)
}, error = function(e) {
  warning("Clustering plot failed: ", e$message)
})
dev.off()
message("Clustering plot saved")

# PCA
pdf(file.path(config$plots_dir, "sample_pca.pdf"), width = 10, height = 8)
tryCatch({
  PCASamples(meth)
}, error = function(e) {
  warning("PCA plot failed: ", e$message)
})
dev.off()
message("PCA plot saved")

# Calculate methylation statistics
df <- getData(meth)
coverage_cols <- grep("^coverage", colnames(df), value = TRUE)
numCs_cols <- grep("^numCs", colnames(df), value = TRUE)

if (length(coverage_cols) > 0 && length(numCs_cols) > 0) {
  coverage_matrix <- as.matrix(df[, coverage_cols])
  numCs_matrix <- as.matrix(df[, numCs_cols])
  meth_percent_matrix <- (numCs_matrix / coverage_matrix) * 100

  cat("\n=== Methylation Summary Statistics ===\n")
  cat(sprintf("  Median methylation: %.2f%%\n", median(meth_percent_matrix, na.rm = TRUE)))
  cat(sprintf("  Mean methylation:   %.2f%%\n", mean(meth_percent_matrix, na.rm = TRUE)))
  cat(sprintf("  Min methylation:    %.2f%%\n", min(meth_percent_matrix, na.rm = TRUE)))
  cat(sprintf("  Max methylation:    %.2f%%\n", max(meth_percent_matrix, na.rm = TRUE)))
}

message("\n=== Step 2 Complete ===")
message("Filtered methylation data: ", meth_path)
message("Tiles for DMR analysis: ", tiles_path)
message("Proceed to step3_annotate_cpgs.R for annotation")

########################################################################
# End of Script
########################################################################
