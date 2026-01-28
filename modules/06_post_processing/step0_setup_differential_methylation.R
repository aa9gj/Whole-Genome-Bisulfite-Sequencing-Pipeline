########################################################################
# Script: step0_setup_differential_methylation.R
# Purpose: Prepares inputs for methylKit CpG methylation analysis
# Author: Arby Abood
# Date: 2025-11-06
# Output: Sample metadata and methylation object for downstream analysis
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
  message("Config file not found at: ", config_path)
  message("Using default configuration...")

  config <- list(
    project_dir = getwd(),
    coverage_files_dir = getwd(),
    coverage_file_pattern = "*.cov.gz",
    sample_sheet = "sample_sheet.txt",
    metadata_file = "metadata.tsv",
    reference_date = as.Date("2023-06-01"),
    age_threshold = 7,
    genome_assembly = "canfam4",
    rds_dir = "./rds_objects",
    methylkit = list(
      pipeline = "bismarkCoverage",
      context = "CpG",
      mincov = 5,
      header = FALSE
    )
  )
}

options(stringsAsFactors = FALSE, scipen = 999)

# =============================================================================
# 1. Load Dependencies
# =============================================================================

required_packages <- c(
  "data.table", "methylKit", "genomation", "GenomicRanges",
  "tidyverse", "dplyr", "tidyr", "lubridate", "ggplot2"
)

missing_packages <- c()
for (pkg in required_packages) {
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

message("All required packages loaded successfully")

# =============================================================================
# 2. Configuration Validation
# =============================================================================

project_dir <- config$coverage_files_dir

if (!dir.exists(project_dir)) {
  stop("Project directory does not exist: ", project_dir,
       "\nPlease update config$coverage_files_dir in config/config.R")
}

message("Working directory: ", project_dir)

# =============================================================================
# 3. Input File Handling
# =============================================================================

file_pattern <- config$coverage_file_pattern
message("Searching for files matching: ", file_pattern)

file_list <- list.files(
  path = project_dir,
  pattern = file_pattern,
  full.names = TRUE
)

if (length(file_list) == 0) {
  stop("No coverage files found matching pattern: ", file_pattern,
       "\nIn directory: ", project_dir)
}

message("Found ", length(file_list), " coverage files")

# Check for duplicate files
dup_files <- file_list[duplicated(basename(file_list))]
if (length(dup_files) > 0) {
  warning("Duplicated file names found: ", paste(basename(dup_files), collapse = ", "))
}

# Validate files exist and are readable
files_exist <- file.exists(file_list)
if (!all(files_exist)) {
  missing <- file_list[!files_exist]
  warning("Some files do not exist:\n", paste("  -", missing, collapse = "\n"))
  file_list <- file_list[files_exist]
}

# Check file sizes
file_sizes <- file.info(file_list)$size
empty_files <- file_list[file_sizes == 0]
if (length(empty_files) > 0) {
  warning("Empty files found:\n", paste("  -", empty_files, collapse = "\n"))
  file_list <- file_list[file_sizes > 0]
}

message("Valid coverage files: ", length(file_list))

# =============================================================================
# 4. Load Sample Metadata (Optional)
# =============================================================================

sample_info <- NULL
canine_metadata <- NULL

# Try to load metadata files if they exist
if (file.exists(config$sample_sheet)) {
  tryCatch({
    sample_info <- read.table(config$sample_sheet, header = FALSE)
    message("Sample sheet loaded: ", nrow(sample_info), " entries")
  }, error = function(e) {
    warning("Could not load sample sheet: ", e$message)
  })
}

if (file.exists(config$metadata_file)) {
  tryCatch({
    canine_metadata <- data.table::fread(config$metadata_file)
    message("Metadata loaded: ", nrow(canine_metadata), " entries")
  }, error = function(e) {
    warning("Could not load metadata file: ", e$message)
  })
}

# =============================================================================
# 5. Process Metadata (if available)
# =============================================================================

if (!is.null(canine_metadata) && !is.null(sample_info)) {
  message("Processing metadata...")

  # Clean and combine metadata fields
  if ("animal_name" %in% colnames(canine_metadata)) {
    canine_metadata$animal_name <- gsub(" ", "-", canine_metadata$animal_name)
  }

  if ("tattoo_number" %in% colnames(canine_metadata)) {
    canine_metadata <- canine_metadata %>%
      tidyr::unite("combined_column", animal_name, tattoo_number, sep = "-")
  }

  # Join metadata with sample info
  tryCatch({
    animal_metadata_full <- dplyr::inner_join(
      canine_metadata,
      sample_info,
      by = c("combined_column" = "V2")
    ) %>%
      dplyr::select(combined_column, gender, birth_date, V1, V3)

    colnames(animal_metadata_full) <- c("animal", "sex", "dob", "test_number", "eremid_id")
    animal_metadata_full <- animal_metadata_full %>% dplyr::arrange(eremid_id)

    # Calculate age and assign treatment
    reference_date <- config$reference_date
    animal_metadata_full$age_at_collection <- round(
      as.numeric(difftime(reference_date, animal_metadata_full$dob, units = "days")) / 365.25
    )
    animal_metadata_full$treatment <- ifelse(
      animal_metadata_full$age_at_collection < config$age_threshold, 0, 1
    )

    # Create labelled sample IDs
    sample_metadata <- animal_metadata_full %>%
      dplyr::group_by(treatment) %>%
      dplyr::mutate(sample.id = paste0(
        dplyr::if_else(treatment == 0, "young_", "old_"),
        dplyr::row_number()
      )) %>%
      dplyr::ungroup()

    message("Metadata processing complete")
    message("  Young samples: ", sum(sample_metadata$treatment == 0))
    message("  Old samples: ", sum(sample_metadata$treatment == 1))

  }, error = function(e) {
    warning("Metadata processing failed: ", e$message)
    sample_metadata <- NULL
  })

} else {
  message("Metadata files not found - generating sample IDs from filenames")

  # Generate sample IDs from file names
  sample_ids <- gsub("_R1.*", "", basename(file_list))
  sample_metadata <- data.frame(
    sample.id = sample_ids,
    treatment = rep(0, length(sample_ids)),  # Default treatment
    stringsAsFactors = FALSE
  )

  message("Generated ", nrow(sample_metadata), " sample entries")
  message("NOTE: All samples assigned treatment=0 (control). Update manually if needed.")
}

# =============================================================================
# 6. Validate File-Sample Matching
# =============================================================================

message("\n=== File-Sample Mapping ===")

# Create mapping table
mapping_table <- data.frame(
  file = basename(file_list),
  sample_id = if (exists("sample_metadata") && !is.null(sample_metadata)) {
    sample_metadata$sample.id[1:min(nrow(sample_metadata), length(file_list))]
  } else {
    gsub("_R1.*", "", basename(file_list))
  }
)

print(head(mapping_table, 10))
if (nrow(mapping_table) > 10) {
  message("... and ", nrow(mapping_table) - 10, " more files")
}

# =============================================================================
# 7. Create methylKit Object
# =============================================================================

message("\n=== Creating methylKit Object ===")

# Prepare sample.id and treatment vectors
if (exists("sample_metadata") && !is.null(sample_metadata) && nrow(sample_metadata) >= length(file_list)) {
  sample_ids <- sample_metadata$sample.id[1:length(file_list)]
  treatment <- sample_metadata$treatment[1:length(file_list)]
} else {
  sample_ids <- paste0("sample_", seq_along(file_list))
  treatment <- rep(0, length(file_list))
  warning("Using default sample IDs and treatment assignment")
}

tryCatch({
  myobj <- methylKit::methRead(
    location = as.list(file_list),
    sample.id = as.list(sample_ids),
    pipeline = config$methylkit$pipeline,
    assembly = config$genome_assembly,
    treatment = treatment,
    context = config$methylkit$context,
    header = config$methylkit$header,
    mincov = config$methylkit$mincov
  )

  message("methylKit object created successfully")
  message("  Samples: ", length(myobj))
  message("  Control (0): ", sum(treatment == 0))
  message("  Treatment (1): ", sum(treatment == 1))

}, error = function(e) {
  stop("Failed to create methylKit object: ", e$message)
})

# =============================================================================
# 8. Save Objects for Next Steps
# =============================================================================

# Create output directory
dir.create(config$rds_dir, recursive = TRUE, showWarnings = FALSE)

# Save methylation object
myobj_path <- file.path(config$rds_dir, "myobj_raw.rds")
saveRDS(myobj, myobj_path)
message("Methylation object saved to: ", myobj_path)

# Save sample metadata
if (exists("sample_metadata") && !is.null(sample_metadata)) {
  metadata_path <- file.path(config$rds_dir, "sample_metadata.rds")
  saveRDS(sample_metadata, metadata_path)
  message("Sample metadata saved to: ", metadata_path)
}

# Save file list
filelist_path <- file.path(config$rds_dir, "file_list.rds")
saveRDS(file_list, filelist_path)
message("File list saved to: ", filelist_path)

message("\n=== Step 0 Complete ===")
message("Proceed to step1_methylation_QC.R for quality control")

########################################################################
# End of Script
########################################################################
