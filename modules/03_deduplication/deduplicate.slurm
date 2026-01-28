#!/bin/bash
#SBATCH --job-name=dedup_bismark
#SBATCH --output=dedup_%A_%a.out
#SBATCH --error=dedup_%A_%a.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=28
#SBATCH --mem=64G
#SBATCH --time=21-00:00:00
#SBATCH --array=1-40%8

########################################################################
# Script: deduplicate.slurm
# Purpose: Remove PCR duplicates from Bismark BAM files
# Dependencies: Bismark (deduplicate_bismark), samtools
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
    DEDUP_OUTPUT_DIR="./deduplicated"
fi

# Input file list
BAM_LIST="${BAM_FILE_LIST:-bismark_files_bam.txt}"

if [[ ! -f "${BAM_LIST}" ]]; then
    echo "[ERROR] BAM file list not found: ${BAM_LIST}"
    exit 1
fi

# Get BAM file for this task
BAM_FILE=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "${BAM_LIST}")

if [[ -z "${BAM_FILE}" ]]; then
    echo "[ERROR] No BAM file found for task ${SLURM_ARRAY_TASK_ID}"
    exit 1
fi

if [[ ! -f "${BAM_FILE}" ]]; then
    echo "[ERROR] BAM file not found: ${BAM_FILE}"
    exit 1
fi

echo "[INFO] Processing task ${SLURM_ARRAY_TASK_ID}"
echo "[INFO] Input BAM: ${BAM_FILE}"

# Create output directory
OUTPUT_DIR="${DEDUP_OUTPUT_DIR:-./deduplicated}"
mkdir -p "${OUTPUT_DIR}"

# Build deduplication command
if [[ -n "${BISMARK_PATH:-}" ]]; then
    DEDUP_CMD="${BISMARK_PATH}/deduplicate_bismark"
else
    DEDUP_CMD="deduplicate_bismark"
fi

if ! command -v "${DEDUP_CMD}" &> /dev/null; then
    echo "[ERROR] deduplicate_bismark not found"
    exit 1
fi

# Detect paired-end data
if [[ "${BAM_FILE}" == *"_pe."* ]] || [[ "${BAM_FILE}" == *"_paired"* ]]; then
    PE_FLAG="-p"
else
    PE_FLAG="-s"
fi

# Run deduplication
echo "[INFO] Starting deduplication..."
${DEDUP_CMD} \
    ${PE_FLAG} \
    --output_dir "${OUTPUT_DIR}" \
    "${BAM_FILE}"

echo "[INFO] Deduplication completed for task ${SLURM_ARRAY_TASK_ID}"
