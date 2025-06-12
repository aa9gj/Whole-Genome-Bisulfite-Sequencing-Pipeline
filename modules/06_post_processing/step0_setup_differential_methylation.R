########################################################################
# Script: step0_setup_differential_methylation_analysis.R
# Purpose: Prepares inputs for methylKit CpG methylation analysis
# Author: Arby Abood
# Date: 2025-11-06
########################################################################

# ========================
# 0. Environment & Options
# ========================
.libPaths("/software/R/4.5.0/lib64/R/library")
options(stringsAsFactors = FALSE, scipen = 999)

# ====================
# 1. Load Dependencies
# ====================
required_packages <- c(
  "data.table", "methylKit", "genomation", "GenomicRanges",
  "tidyverse", "dplyr", "tidyr", "lubridate", "ggplot2"
)

# Load installed packages or stop with meaningful error
invisible(lapply(required_packages, function(pkg) {
  if (!suppressWarnings(require(pkg, character.only = TRUE))) {
    stop(paste("Package", pkg, "is not installed."))
  }
}))

# ================
# 2. Configuration
# ================
# User-defined paths
project_dir <- "/home/arbya/wrk/dna_methylation/bismark_run_UCSC_canfam4/meth_extractor_res/bismark_cov_files/"
setwd(project_dir)

# =====================
# 3. Input File Handling
# =====================
# Dynamically find all cov files (recommended if filenames conform)
file_pattern <- "*_R1_combined_val_1_bismark_hisat2_pe.deduplicated.bismark.cov.gz"
file_list <- list.files(
  path = project_dir, 
  pattern = file_pattern, 
  full.names = TRUE
)

# Optionally: Check for duplicate files and warn
dup_files <- file_list[duplicated(basename(file_list))]
if (length(dup_files) > 0) {
  warning("Duplicated files found: ", paste(dup_files, collapse = ", "))
}

# Check that files exist
files_exist <- file.exists(file_list)
if (!all(files_exist)) {
  warning("Some files do not exist:\n", paste(file_list[!files_exist], collapse = "\n"))
}

# ============================
# 4. Load Sample Metadata Info
# ============================
sample_info_path <- "/home/arbya/wrk/dna_methylation/differential_methylation_analysis/dna_methylation_sample_sheet.txt"
meta_path <- file.path(project_dir, "canine_metadata.tsv")

# Load tables
sample_info <- read.table(sample_info_path)
canine_metadata <- fread(meta_path)
# Clean and combine metadata fields
canine_metadata$animal_name <- gsub(" ", "-", canine_metadata$animal_name)
canine_metadata <- canine_metadata %>%
  unite("combined_column", animal_name, tattoo_number, sep = "-")

# Join metadata with sample info
animal_metadata_full <- inner_join(canine_metadata, sample_info, by = c("combined_column" = "V2")) %>%
  select(combined_column, gender, birth_date, V1, V3)
colnames(animal_metadata_full) <- c("animal", "sex", "dob", "test_number", "eremid_id")
animal_metadata_full <- animal_metadata_full %>% arrange(eremid_id)

# =======================
# 5. Derive Age & Labels
# =======================
# Calculate age at fixed reference
reference_date <- as.Date("2023-06-01")
animal_metadata_full$age_at_collection <- round(as.numeric(difftime(reference_date, animal_metadata_full$dob, units = "days")) / 365.25)
animal_metadata_full$treatment <- ifelse(animal_metadata_full$age_at_collection < 7, 0, 1)

# Create labelled sample IDs
df <- animal_metadata_full %>%
  group_by(treatment) %>%
  mutate(sample.id = paste0(if_else(treatment == 0, "young_", "old_"), row_number())) %>%
  ungroup()

# ============================
# 6. Confirm File-Sample Match
# ============================
files <- list.files(pattern = "*.cov")
sample_ids <- df$eremid_id
sample_cat <- df$sample.id
treatment <- df$treatment

# Sanity check match
for (i in seq_along(files)) {
  cat("File:", files[i], "Sample_id:", sample_ids[i], "Cat:", sample_cat[i], "Treatment:", treatment[i], "\n")
}

########################################################################
# End of Script
########################################################################
