#!/bin/bash
#SBATCH --job-name=multiqc
#SBATCH --output=multiqc_%j.out
#SBATCH --error=multiqc_%j.err
#SBATCH --time=01:00:00
#SBATCH --mem=4G
#SBATCH --cpus-per-task=1

########################################################################
# Script: multiqc.slurm
# Purpose: Aggregate FastQC reports using MultiQC
# Dependencies: MultiQC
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
    QC_OUTPUT_DIR="./trimmed"
    REPORTS_OUTPUT_DIR="./reports"
fi

# Define directories
FASTQC_DIR="${QC_OUTPUT_DIR:-./trimmed}"
OUTPUT_DIR="${REPORTS_OUTPUT_DIR:-./reports}/multiqc"

# Create output directory
mkdir -p "${OUTPUT_DIR}"

# Check if FastQC results exist
if [[ ! -d "${FASTQC_DIR}" ]] || [[ -z "$(ls -A ${FASTQC_DIR}/*fastqc* 2>/dev/null)" ]]; then
    echo "[ERROR] No FastQC results found in ${FASTQC_DIR}"
    echo "[INFO] Please run trimgalore.slurm first"
    exit 1
fi

echo "[INFO] Running MultiQC on: ${FASTQC_DIR}"
echo "[INFO] Output directory: ${OUTPUT_DIR}"

# Try loading module if available
if command -v module &> /dev/null; then
    module load multiqc 2>/dev/null || true
fi

# Check MultiQC is available
if ! command -v multiqc &> /dev/null; then
    echo "[ERROR] MultiQC not found. Please install or load the module."
    exit 1
fi

# Run MultiQC
multiqc "${FASTQC_DIR}" \
    --outdir "${OUTPUT_DIR}" \
    --filename "wgbs_qc_report" \
    --title "WGBS Pipeline QC Report" \
    --force

echo "[INFO] MultiQC report generated successfully"
echo "[INFO] Report location: ${OUTPUT_DIR}/wgbs_qc_report.html"
