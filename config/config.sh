#!/bin/bash
########################################################################
# WGBS Pipeline Configuration File
# Purpose: Centralized configuration for all SLURM pipeline scripts
# Usage: Source this file at the beginning of each SLURM script
#        source /path/to/config/config.sh
########################################################################

# =============================================================================
# PROJECT PATHS - MODIFY THESE FOR YOUR ENVIRONMENT
# =============================================================================

# Base project directory
export PROJECT_DIR="/path/to/your/project"

# Reference genome directory (containing FASTA files)
export GENOME_REF_DIR="/path/to/reference/genome"

# Output directories
export OUTPUT_DIR="${PROJECT_DIR}/output"
export QC_OUTPUT_DIR="${OUTPUT_DIR}/qc"
export ALIGNMENT_OUTPUT_DIR="${OUTPUT_DIR}/alignment"
export DEDUP_OUTPUT_DIR="${OUTPUT_DIR}/deduplicated"
export METHYLATION_OUTPUT_DIR="${OUTPUT_DIR}/methylation"
export REPORTS_OUTPUT_DIR="${OUTPUT_DIR}/reports"

# =============================================================================
# TOOL PATHS - MODIFY IF NOT IN PATH
# =============================================================================

# TrimGalore path (leave empty if in PATH)
export TRIM_GALORE_PATH=""

# Bismark path (leave empty if in PATH)
export BISMARK_PATH=""

# MultiQC path (leave empty if using module system)
export MULTIQC_PATH=""

# =============================================================================
# SLURM ARRAY CONFIGURATION
# =============================================================================

# Number of samples to process (adjust based on your dataset)
export NUM_SAMPLES=40

# Maximum concurrent jobs for memory-intensive steps
export MAX_CONCURRENT_ALIGNMENT=4
export MAX_CONCURRENT_DEDUP=8
export MAX_CONCURRENT_EXTRACTION=4

# =============================================================================
# RESOURCE ALLOCATION
# =============================================================================

# Default memory allocation
export DEFAULT_MEM="64G"
export LOW_MEM="16G"
export HIGH_MEM="128G"

# Default CPU allocation
export DEFAULT_CPUS=28
export LOW_CPUS=4
export HIGH_CPUS=56

# Default time limits
export SHORT_TIME="24:00:00"
export MEDIUM_TIME="7-00:00:00"
export LONG_TIME="21-00:00:00"

# =============================================================================
# BISMARK PARAMETERS
# =============================================================================

# Alignment parameters
export BISMARK_PARALLEL=14
export BISMARK_THREADS=2
export BISMARK_ALIGNER="hisat2"  # Options: hisat2, bowtie2

# Methylation extraction parameters
export METH_EXTRACT_PARALLEL=14
export IGNORE_R2=2  # Bases to ignore from 5' of read 2

# =============================================================================
# TRIMGALORE PARAMETERS
# =============================================================================

export TRIM_QUALITY=20
export TRIM_LENGTH=20
export TRIM_STRINGENCY=1
export TRIM_POLYA="--polyA"  # Set to "" to disable

# =============================================================================
# INPUT FILE LISTS
# =============================================================================

# These should be relative to the module directory or absolute paths
export R1_FILE_LIST="R1_files.txt"
export R2_FILE_LIST="R2_files.txt"
export BAM_FILE_LIST="bismark_files_bam.txt"
export DEDUP_FILE_LIST="dedup_bam_files.txt"

# =============================================================================
# LOGGING CONFIGURATION
# =============================================================================

export LOG_DIR="${PROJECT_DIR}/logs"
export ENABLE_VERBOSE_LOGGING=true

# =============================================================================
# HELPER FUNCTIONS
# =============================================================================

# Function to check if required files exist
check_file_exists() {
    local file="$1"
    if [[ ! -f "$file" ]]; then
        echo "ERROR: Required file not found: $file" >&2
        return 1
    fi
    return 0
}

# Function to check if required directories exist
check_dir_exists() {
    local dir="$1"
    if [[ ! -d "$dir" ]]; then
        echo "ERROR: Required directory not found: $dir" >&2
        return 1
    fi
    return 0
}

# Function to create output directories
create_output_dirs() {
    mkdir -p "${QC_OUTPUT_DIR}" \
             "${ALIGNMENT_OUTPUT_DIR}" \
             "${DEDUP_OUTPUT_DIR}" \
             "${METHYLATION_OUTPUT_DIR}" \
             "${REPORTS_OUTPUT_DIR}" \
             "${LOG_DIR}"
}

# Function to log messages with timestamp
log_message() {
    local level="$1"
    local message="$2"
    echo "[$(date '+%Y-%m-%d %H:%M:%S')] [${level}] ${message}"
}

# Function to validate configuration
validate_config() {
    local errors=0

    if [[ "${PROJECT_DIR}" == "/path/to/your/project" ]]; then
        log_message "ERROR" "PROJECT_DIR has not been configured"
        ((errors++))
    fi

    if [[ "${GENOME_REF_DIR}" == "/path/to/reference/genome" ]]; then
        log_message "ERROR" "GENOME_REF_DIR has not been configured"
        ((errors++))
    fi

    if [[ $errors -gt 0 ]]; then
        log_message "ERROR" "Configuration validation failed with $errors error(s)"
        return 1
    fi

    log_message "INFO" "Configuration validated successfully"
    return 0
}

# Export functions
export -f check_file_exists
export -f check_dir_exists
export -f create_output_dirs
export -f log_message
export -f validate_config
