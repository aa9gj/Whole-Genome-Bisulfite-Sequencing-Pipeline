#!/bin/bash
#SBATCH --job-name=meth_extract
#SBATCH --output=meth_extract_%A_%a.out
#SBATCH --error=meth_extract_%A_%a.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=28
#SBATCH --mem=64G
#SBATCH --time=21-00:00:00
#SBATCH --array=1-40%4

########################################################################
# Script: extract_methylation.slurm
# Purpose: Extract methylation information from deduplicated BAM files
# Dependencies: Bismark (bismark_methylation_extractor)
########################################################################

set -euo pipefail

# Source configuration
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
CONFIG_FILE="${SCRIPT_DIR}/../../config/config.sh"

if [[ -f "${CONFIG_FILE}" ]]; then
    source "${CONFIG_FILE}"
    log_message "INFO" "Configuration loaded from ${CONFIG_FILE}"
else
    echo "[WARNING] Config file not found, using defaults"
    METHYLATION_OUTPUT_DIR="./methylation"
fi

# Input file list
DEDUP_LIST="${DEDUP_FILE_LIST:-dedup_bam_files.txt}"

if [[ ! -f "${DEDUP_LIST}" ]]; then
    echo "[ERROR] Deduplicated BAM file list not found: ${DEDUP_LIST}"
    echo "[INFO] Please create ${DEDUP_LIST} with one deduplicated BAM file per line"
    exit 1
fi

# Get file for this task
DEDUP_FILE=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "${DEDUP_LIST}")

if [[ -z "${DEDUP_FILE}" ]]; then
    echo "[ERROR] No file found for task ${SLURM_ARRAY_TASK_ID}"
    exit 1
fi

if [[ ! -f "${DEDUP_FILE}" ]]; then
    echo "[ERROR] Deduplicated BAM file not found: ${DEDUP_FILE}"
    exit 1
fi

echo "[INFO] Processing task ${SLURM_ARRAY_TASK_ID}"
echo "[INFO] Input: ${DEDUP_FILE}"

# Create output directory
OUTPUT_DIR="${METHYLATION_OUTPUT_DIR:-./methylation}"
mkdir -p "${OUTPUT_DIR}"

# Build extractor command
if [[ -n "${BISMARK_PATH:-}" ]]; then
    EXTRACT_CMD="${BISMARK_PATH}/bismark_methylation_extractor"
else
    EXTRACT_CMD="bismark_methylation_extractor"
fi

if ! command -v "${EXTRACT_CMD}" &> /dev/null; then
    echo "[ERROR] bismark_methylation_extractor not found"
    exit 1
fi

# Determine if paired-end
if [[ "${DEDUP_FILE}" == *"_pe."* ]] || [[ "${DEDUP_FILE}" == *"_paired"* ]]; then
    PE_FLAG="-p"
else
    PE_FLAG="-s"
fi

# Run methylation extraction
echo "[INFO] Starting methylation extraction..."
${EXTRACT_CMD} \
    ${PE_FLAG} \
    --gzip \
    --bedGraph \
    --parallel ${METH_EXTRACT_PARALLEL:-14} \
    --ignore_r2 ${IGNORE_R2:-2} \
    --cytosine_report \
    --genome_folder "${GENOME_REF_DIR:-./reference}" \
    --output "${OUTPUT_DIR}" \
    "${DEDUP_FILE}"

echo "[INFO] Methylation extraction completed for task ${SLURM_ARRAY_TASK_ID}"

# List output files
echo "[INFO] Generated files:"
BASENAME=$(basename "${DEDUP_FILE}" .bam)
ls -lh "${OUTPUT_DIR}/${BASENAME}"* 2>/dev/null || echo "[WARNING] No output files found"
