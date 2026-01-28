#!/bin/bash
#SBATCH --job-name=coverage_report
#SBATCH --output=coverage_report_%j.out
#SBATCH --error=coverage_report_%j.err
#SBATCH --time=04:00:00
#SBATCH --mem=16G
#SBATCH --cpus-per-task=4

########################################################################
# Script: coverage_report.slurm
# Purpose: Generate coverage statistics from Bismark methylation extraction
# Dependencies: samtools, bedtools, awk
########################################################################

set -euo pipefail

# Source configuration
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
CONFIG_FILE="${SCRIPT_DIR}/../../config/config.sh"

if [[ -f "${CONFIG_FILE}" ]]; then
    source "${CONFIG_FILE}"
else
    echo "WARNING: Config file not found at ${CONFIG_FILE}, using defaults"
    METHYLATION_OUTPUT_DIR="./methylation"
    REPORTS_OUTPUT_DIR="./reports"
fi

# Create output directory
mkdir -p "${REPORTS_OUTPUT_DIR:-./reports}"

# Define input and output paths
COV_DIR="${METHYLATION_OUTPUT_DIR:-./methylation}"
OUTPUT_FILE="${REPORTS_OUTPUT_DIR:-./reports}/coverage_summary.tsv"
DETAILED_OUTPUT="${REPORTS_OUTPUT_DIR:-./reports}/coverage_detailed.tsv"

log_message() {
    echo "[$(date '+%Y-%m-%d %H:%M:%S')] $1"
}

log_message "Starting coverage report generation"
log_message "Input directory: ${COV_DIR}"
log_message "Output file: ${OUTPUT_FILE}"

# Initialize output files with headers
echo -e "Sample\tTotal_CpGs\tCpGs_1x\tCpGs_5x\tCpGs_10x\tCpGs_15x\tCpGs_30x\tMean_Coverage\tMedian_Coverage" > "${OUTPUT_FILE}"
echo -e "Sample\tChromosome\tCpG_Count\tMean_Coverage\tMean_Methylation" > "${DETAILED_OUTPUT}"

# Find all coverage files
COV_FILES=$(find "${COV_DIR}" -name "*.cov.gz" -o -name "*.cov" 2>/dev/null | sort)

if [[ -z "${COV_FILES}" ]]; then
    log_message "ERROR: No coverage files found in ${COV_DIR}"
    exit 1
fi

# Process each coverage file
for cov_file in ${COV_FILES}; do
    # Extract sample name from filename
    sample_name=$(basename "${cov_file}" | sed 's/_R1.*//; s/\.bismark\.cov\.gz$//; s/\.bismark\.cov$//')
    log_message "Processing: ${sample_name}"

    # Decompress if needed and calculate statistics
    if [[ "${cov_file}" == *.gz ]]; then
        CAT_CMD="zcat"
    else
        CAT_CMD="cat"
    fi

    # Calculate coverage statistics
    # Coverage file format: chr, start, end, methylation%, count_methylated, count_unmethylated
    stats=$($CAT_CMD "${cov_file}" | awk -v sample="${sample_name}" '
    BEGIN {
        total = 0
        cov1 = 0
        cov5 = 0
        cov10 = 0
        cov15 = 0
        cov30 = 0
        sum_cov = 0
    }
    {
        # Coverage = methylated + unmethylated reads
        coverage = $5 + $6
        total++
        sum_cov += coverage
        coverages[NR] = coverage

        if (coverage >= 1) cov1++
        if (coverage >= 5) cov5++
        if (coverage >= 10) cov10++
        if (coverage >= 15) cov15++
        if (coverage >= 30) cov30++
    }
    END {
        mean_cov = (total > 0) ? sum_cov / total : 0

        # Calculate median
        n = asort(coverages)
        if (n % 2 == 1) {
            median = coverages[(n + 1) / 2]
        } else {
            median = (coverages[n / 2] + coverages[n / 2 + 1]) / 2
        }

        printf "%s\t%d\t%d\t%d\t%d\t%d\t%d\t%.2f\t%.2f\n",
            sample, total, cov1, cov5, cov10, cov15, cov30, mean_cov, median
    }')

    echo "${stats}" >> "${OUTPUT_FILE}"

    # Generate per-chromosome statistics
    $CAT_CMD "${cov_file}" | awk -v sample="${sample_name}" '
    {
        chr = $1
        coverage = $5 + $6
        meth_pct = $4

        chr_count[chr]++
        chr_cov_sum[chr] += coverage
        chr_meth_sum[chr] += meth_pct
    }
    END {
        for (chr in chr_count) {
            mean_cov = chr_cov_sum[chr] / chr_count[chr]
            mean_meth = chr_meth_sum[chr] / chr_count[chr]
            printf "%s\t%s\t%d\t%.2f\t%.2f\n", sample, chr, chr_count[chr], mean_cov, mean_meth
        }
    }' | sort -k2,2V >> "${DETAILED_OUTPUT}"

done

log_message "Coverage report complete"
log_message "Summary: ${OUTPUT_FILE}"
log_message "Detailed: ${DETAILED_OUTPUT}"

# Print summary statistics
echo ""
echo "=== Coverage Summary ==="
column -t -s $'\t' "${OUTPUT_FILE}"
