#!/bin/bash
#SBATCH --job-name=bismark_align
#SBATCH --output=bismark_%A_%a.out
#SBATCH --error=bismark_%A_%a.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=28
#SBATCH --mem=64G
#SBATCH --time=21-00:00:00
#SBATCH --array=1-40%4

########################################################################
# Script: bismark_align.slurm
# Purpose: Align bisulfite-converted reads using Bismark
# Dependencies: Bismark, HISAT2 or Bowtie2, samtools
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
    GENOME_REF_DIR=""
    ALIGNMENT_OUTPUT_DIR="./alignment"
fi

# Validate genome folder
GENOME_FOLDER="${GENOME_REF_DIR:-}"

if [[ -z "${GENOME_FOLDER}" ]] || [[ "${GENOME_FOLDER}" == "/path/to/reference/genome" ]]; then
    echo "[ERROR] GENOME_REF_DIR is not configured"
    exit 1
fi

if [[ ! -d "${GENOME_FOLDER}/Bisulfite_Genome" ]]; then
    echo "[ERROR] Bismark index not found in ${GENOME_FOLDER}"
    echo "[INFO] Please run index_reference.slurm first"
    exit 1
fi

# Input file lists
R1_LIST="${R1_FILE_LIST:-R1_bismark.txt}"
R2_LIST="${R2_FILE_LIST:-R2_bismark.txt}"

if [[ ! -f "${R1_LIST}" ]]; then
    echo "[ERROR] R1 file list not found: ${R1_LIST}"
    exit 1
fi

if [[ ! -f "${R2_LIST}" ]]; then
    echo "[ERROR] R2 file list not found: ${R2_LIST}"
    exit 1
fi

# Get input files for this task
R1_FILE=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "${R1_LIST}")
R2_FILE=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "${R2_LIST}")

# Validate input files
if [[ ! -f "${R1_FILE}" ]]; then
    echo "[ERROR] R1 file not found: ${R1_FILE}"
    exit 1
fi

if [[ ! -f "${R2_FILE}" ]]; then
    echo "[ERROR] R2 file not found: ${R2_FILE}"
    exit 1
fi

echo "[INFO] Processing task ${SLURM_ARRAY_TASK_ID}"
echo "[INFO] R1: ${R1_FILE}"
echo "[INFO] R2: ${R2_FILE}"
echo "[INFO] Genome: ${GENOME_FOLDER}"

# Create output directory
OUTPUT_DIR="${ALIGNMENT_OUTPUT_DIR:-./alignment}"
mkdir -p "${OUTPUT_DIR}"

# Build Bismark command
if [[ -n "${BISMARK_PATH:-}" ]]; then
    BISMARK_CMD="${BISMARK_PATH}/bismark"
else
    BISMARK_CMD="bismark"
fi

if ! command -v "${BISMARK_CMD}" &> /dev/null; then
    echo "[ERROR] Bismark not found"
    exit 1
fi

# Determine aligner flag
ALIGNER="${BISMARK_ALIGNER:-hisat2}"
if [[ "${ALIGNER}" == "hisat2" ]]; then
    ALIGNER_FLAG="--hisat2"
else
    ALIGNER_FLAG=""
fi

# Run Bismark alignment
echo "[INFO] Starting Bismark alignment..."
${BISMARK_CMD} \
    ${ALIGNER_FLAG} \
    --parallel ${BISMARK_PARALLEL:-14} \
    -p ${BISMARK_THREADS:-2} \
    --genome_folder "${GENOME_FOLDER}" \
    --output_dir "${OUTPUT_DIR}" \
    -1 "${R1_FILE}" \
    -2 "${R2_FILE}"

echo "[INFO] Bismark alignment completed for task ${SLURM_ARRAY_TASK_ID}"
