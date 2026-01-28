########################################################################
# WGBS Pipeline R Configuration File
# Purpose: Centralized configuration for all R analysis scripts
# Usage: source("config/config.R") at the beginning of each R script
########################################################################

# =============================================================================
# ENVIRONMENT SETUP
# =============================================================================

# Custom library path (modify if needed, or comment out to use default)
# .libPaths("/software/R/4.5.0/lib64/R/library")

# Global options
options(
  stringsAsFactors = FALSE,
  scipen = 999,
  warn = 1  # Show warnings immediately
)

# =============================================================================
# PROJECT PATHS - MODIFY THESE FOR YOUR ENVIRONMENT
# =============================================================================

config <- list()

# Base directories
config$project_dir <- "/path/to/your/project"
config$output_dir <- file.path(config$project_dir, "output")
config$data_dir <- file.path(config$project_dir, "data")

# Methylation data paths
config$methylation_dir <- file.path(config$output_dir, "methylation")
config$coverage_files_dir <- file.path(config$methylation_dir, "bismark_cov_files")

# Results output paths
config$results_dir <- file.path(config$output_dir, "differential_methylation")
config$plots_dir <- file.path(config$results_dir, "plots")
config$tables_dir <- file.path(config$results_dir, "tables")
config$rds_dir <- file.path(config$results_dir, "rds_objects")

# =============================================================================
# REFERENCE FILES - MODIFY THESE FOR YOUR ORGANISM
# =============================================================================

# Reference genome assembly name
config$genome_assembly <- "canfam4"  # e.g., "hg38", "mm10", "canfam4"

# GTF annotation file
config$gtf_file <- "/path/to/reference/annotation.gtf"

# SNP file for filtering (optional, set to NULL if not available)
config$snp_file <- NULL  # "/path/to/c_to_t_positions.txt"

# Metadata files
config$sample_sheet <- file.path(config$data_dir, "sample_sheet.txt")
config$metadata_file <- file.path(config$data_dir, "metadata.tsv")

# =============================================================================
# SAMPLE CONFIGURATION
# =============================================================================

# File pattern for coverage files
config$coverage_file_pattern <- "*_R1_combined_val_1_bismark_hisat2_pe.deduplicated.bismark.cov.gz"

# Treatment groups
config$treatment_groups <- list(
  control = 0,  # Young samples
  treated = 1   # Old samples
)

# Age threshold for young/old classification (in years)
config$age_threshold <- 7

# Reference date for age calculation
config$reference_date <- as.Date("2023-06-01")

# =============================================================================
# METHYLKIT PARAMETERS
# =============================================================================

# methRead parameters
config$methylkit <- list(
  pipeline = "bismarkCoverage",
  context = "CpG",
  mincov = 5,          # Minimum coverage
  header = FALSE
)

# Coverage filtering
config$filtering <- list(
  lo_count = NULL,     # Minimum coverage count (NULL = no filter)
  lo_perc = NULL,      # Minimum coverage percentile
  hi_count = NULL,     # Maximum coverage count
  hi_perc = 99.9,      # Maximum coverage percentile (filter PCR artifacts)
  sd_threshold = 2,    # Standard deviation threshold (%)
  min_per_group = 10L  # Minimum samples per group for unite()
)

# Tiling parameters for DMR analysis
config$tiling <- list(
  win_size = 1000,     # Window size (bp)
  step_size = 1000,    # Step size (bp)
  cov_bases = 5        # Minimum covered bases per tile
)

# =============================================================================
# DIFFERENTIAL METHYLATION PARAMETERS
# =============================================================================

config$diff_meth <- list(
  difference = 25,     # Minimum methylation difference (%)
  qvalue = 0.01,       # FDR threshold
  method = "qvalue",   # p-value adjustment method
  overdispersion = "MN",  # Overdispersion model: "none", "MN", "shrinkage"
  test = "Chisq"       # Statistical test: "Chisq", "F"
)

# =============================================================================
# ANNOTATION PARAMETERS
# =============================================================================

config$annotation <- list(
  tss_upstream = 1500,    # TSS upstream distance (bp)
  tss_downstream = 500,   # TSS downstream distance (bp)
  proximal_distance = 500000  # Distance for proximal vs distal intergenic (bp)
)

# =============================================================================
# PARALLEL PROCESSING
# =============================================================================

config$parallel <- list(
  enabled = TRUE,
  cores = parallel::detectCores() - 1  # Leave one core free
)

# =============================================================================
# REQUIRED PACKAGES
# =============================================================================

config$required_packages <- c(
  "data.table",
  "methylKit",
  "genomation",
  "GenomicRanges",
  "tidyverse",
  "dplyr",
  "tidyr",
  "lubridate",
  "ggplot2",
  "matrixStats",
  "rtracklayer"
)

# =============================================================================
# HELPER FUNCTIONS
# =============================================================================

#' Load required packages with error handling
#' @param packages Character vector of package names
#' @return Invisible NULL, stops with error if package missing
load_packages <- function(packages = config$required_packages) {
  missing_packages <- c()

  for (pkg in packages) {
    if (!suppressWarnings(require(pkg, character.only = TRUE, quietly = TRUE))) {
      missing_packages <- c(missing_packages, pkg)
    }
  }

  if (length(missing_packages) > 0) {
    stop(paste(
      "Missing required packages:",
      paste(missing_packages, collapse = ", "),
      "\nInstall with: BiocManager::install(c('",
      paste(missing_packages, collapse = "', '"), "'))"
    ))
  }

  invisible(NULL)
}

#' Create output directories if they don't exist
#' @return Invisible NULL
create_output_dirs <- function() {
  dirs <- c(
    config$results_dir,
    config$plots_dir,
    config$tables_dir,
    config$rds_dir
  )

  for (dir in dirs) {
    if (!dir.exists(dir)) {
      dir.create(dir, recursive = TRUE, showWarnings = FALSE)
      message("Created directory: ", dir)
    }
  }

  invisible(NULL)
}

#' Check if required input files exist
#' @param files Character vector of file paths
#' @return Invisible NULL, stops with error if files missing
check_input_files <- function(files) {
  missing <- files[!file.exists(files)]

  if (length(missing) > 0) {
    stop(paste(
      "Missing input files:\n",
      paste("  -", missing, collapse = "\n")
    ))
  }

  invisible(NULL)
}

#' Validate configuration
#' @return TRUE if valid, stops with error otherwise
validate_config <- function() {
  errors <- c()

  if (config$project_dir == "/path/to/your/project") {
    errors <- c(errors, "config$project_dir has not been configured")
  }

  if (config$gtf_file == "/path/to/reference/annotation.gtf") {
    errors <- c(errors, "config$gtf_file has not been configured")
  }

  if (length(errors) > 0) {
    stop(paste(
      "Configuration validation failed:\n",
      paste("  -", errors, collapse = "\n"),
      "\nPlease update config/config.R with your paths."
    ))
  }

  message("Configuration validated successfully")
  return(TRUE)
}

#' Save session info for reproducibility
#' @param output_file Path to save session info
save_session_info <- function(output_file = file.path(config$results_dir, "session_info.txt")) {
  sink(output_file)
  cat("Session Info\n")
  cat("============\n\n")
  cat("Date:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n\n")
  cat("Configuration:\n")
  print(config[c("genome_assembly", "methylkit", "filtering", "diff_meth")])
  cat("\n")
  print(sessionInfo())
  sink()
  message("Session info saved to: ", output_file)
}

#' Log message with timestamp
#' @param level Log level (INFO, WARNING, ERROR)
#' @param message Message to log
log_message <- function(level, message) {
  timestamp <- format(Sys.time(), "%Y-%m-%d %H:%M:%S")
  cat(sprintf("[%s] [%s] %s\n", timestamp, level, message))
}

# =============================================================================
# VALIDATION ON LOAD (Optional - uncomment to enable)
# =============================================================================

# Uncomment the following line to validate config on source
# validate_config()

message("WGBS Pipeline configuration loaded successfully")
message("Run validate_config() to check paths before analysis")
