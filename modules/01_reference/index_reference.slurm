#!/bin/bash
#SBATCH --job-name=bismark_genome_prep
#SBATCH --output=bismark_prep_%j.out
#SBATCH --error=bismark_prep_%j.err
#SBATCH --time=24:00:00
#SBATCH --mem=64G
#SBATCH --cpus-per-task=8

########################################################################
# Script: index_reference.slurm
# Purpose: Prepare bisulfite-aware reference genome index with Bismark
# Dependencies: Bismark, HISAT2 or Bowtie2
########################################################################

set -euo pipefail

# Source configuration
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
CONFIG_FILE="${SCRIPT_DIR}/../../config/config.sh"

if [[ -f "${CONFIG_FILE}" ]]; then
    source "${CONFIG_FILE}"
    log_message "INFO" "Configuration loaded from ${CONFIG_FILE}"
else
    echo "[WARNING] Config file not found"
    echo "[ERROR] Please set GENOME_REF_DIR in config/config.sh"
    exit 1
fi

# Validate genome reference directory
GENOME_DIR="${GENOME_REF_DIR:-}"

if [[ -z "${GENOME_DIR}" ]] || [[ "${GENOME_DIR}" == "/path/to/reference/genome" ]]; then
    echo "[ERROR] GENOME_REF_DIR is not configured"
    echo "[INFO] Please update config/config.sh with your reference genome path"
    exit 1
fi

if [[ ! -d "${GENOME_DIR}" ]]; then
    echo "[ERROR] Genome directory does not exist: ${GENOME_DIR}"
    exit 1
fi

# Check for FASTA files
FASTA_COUNT=$(find "${GENOME_DIR}" -maxdepth 1 \( -name "*.fa" -o -name "*.fasta" -o -name "*.fa.gz" \) | wc -l)
if [[ ${FASTA_COUNT} -eq 0 ]]; then
    echo "[ERROR] No FASTA files found in ${GENOME_DIR}"
    exit 1
fi

echo "[INFO] Found ${FASTA_COUNT} FASTA file(s) in ${GENOME_DIR}"

# Build Bismark command
if [[ -n "${BISMARK_PATH:-}" ]]; then
    BISMARK_PREP="${BISMARK_PATH}/bismark_genome_preparation"
else
    BISMARK_PREP="bismark_genome_preparation"
fi

if ! command -v "${BISMARK_PREP}" &> /dev/null; then
    echo "[ERROR] bismark_genome_preparation not found"
    exit 1
fi

# Determine aligner
ALIGNER="${BISMARK_ALIGNER:-hisat2}"
echo "[INFO] Using aligner: ${ALIGNER}"

if [[ "${ALIGNER}" == "hisat2" ]]; then
    ALIGNER_FLAG="--hisat2"
elif [[ "${ALIGNER}" == "bowtie2" ]]; then
    ALIGNER_FLAG="--bowtie2"
else
    echo "[ERROR] Unknown aligner: ${ALIGNER}"
    exit 1
fi

echo "[INFO] Starting Bismark genome preparation..."
echo "[INFO] Genome directory: ${GENOME_DIR}"

# Run bismark_genome_preparation
${BISMARK_PREP} \
    "${ALIGNER_FLAG}" \
    --parallel ${SLURM_CPUS_PER_TASK:-8} \
    --verbose \
    "${GENOME_DIR}"

echo "[INFO] Bismark genome preparation completed successfully"
