#!/bin/bash
#SBATCH --job-name=trim_galore
#SBATCH --output=trimgalore_%A_%a.out
#SBATCH --error=trimgalore_%A_%a.err
#SBATCH --array=1-40
#SBATCH --time=100:00:00
#SBATCH --mem=16G
#SBATCH --cpus-per-task=4

########################################################################
# Script: trimgalore.slurm
# Purpose: Quality trim paired-end reads using TrimGalore with FastQC
# Dependencies: TrimGalore, FastQC, cutadapt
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
    TRIM_GALORE_PATH=""
    QC_OUTPUT_DIR="./trimmed"
fi

# Validate required input files
R1_LIST="${R1_FILE_LIST:-R1_files.txt}"
R2_LIST="${R2_FILE_LIST:-R2_files.txt}"

if [[ ! -f "${R1_LIST}" ]]; then
    echo "[ERROR] R1 file list not found: ${R1_LIST}"
    exit 1
fi

if [[ ! -f "${R2_LIST}" ]]; then
    echo "[ERROR] R2 file list not found: ${R2_LIST}"
    exit 1
fi

# Get file paths for this array task
FILE1=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "${R1_LIST}")
FILE2=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "${R2_LIST}")

# Validate input files exist
if [[ ! -f "${FILE1}" ]]; then
    echo "[ERROR] R1 file not found: ${FILE1}"
    exit 1
fi

if [[ ! -f "${FILE2}" ]]; then
    echo "[ERROR] R2 file not found: ${FILE2}"
    exit 1
fi

echo "[INFO] Processing task ${SLURM_ARRAY_TASK_ID}"
echo "[INFO] R1: ${FILE1}"
echo "[INFO] R2: ${FILE2}"

# Create output directory
OUTPUT_DIR="${QC_OUTPUT_DIR:-./trimmed}"
mkdir -p "${OUTPUT_DIR}"

# Build TrimGalore command
if [[ -n "${TRIM_GALORE_PATH:-}" ]]; then
    TRIM_CMD="${TRIM_GALORE_PATH}/trim_galore"
else
    TRIM_CMD="trim_galore"
fi

# Verify TrimGalore is available
if ! command -v "${TRIM_CMD}" &> /dev/null; then
    echo "[ERROR] TrimGalore not found. Please set TRIM_GALORE_PATH in config."
    exit 1
fi

# Run TrimGalore with paired-end mode
echo "[INFO] Starting TrimGalore..."
${TRIM_CMD} \
    --paired \
    ${TRIM_POLYA:---polyA} \
    --fastqc \
    --quality ${TRIM_QUALITY:-20} \
    --length ${TRIM_LENGTH:-20} \
    --stringency ${TRIM_STRINGENCY:-1} \
    --cores ${SLURM_CPUS_PER_TASK:-4} \
    --output_dir "${OUTPUT_DIR}" \
    "${FILE1}" "${FILE2}"

echo "[INFO] TrimGalore completed successfully for task ${SLURM_ARRAY_TASK_ID}"
