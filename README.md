# WGBS Analysis Pipeline

A modular, step-by-step Slurm-based workflow for whole-genome bisulfite sequencing (WGBS) analysis using Bismark and MethylKit. This pipeline is designed to be flexible, reproducible, and easy to extend.

## Table of Contents

- [Overview](#overview)
- [Requirements](#requirements)
- [Installation](#installation)
- [Quick Start](#quick-start)
- [Configuration](#configuration)
- [Pipeline Stages](#pipeline-stages)
- [Usage](#usage)
- [Output Files](#output-files)
- [Troubleshooting](#troubleshooting)
- [Citation](#citation)

## Overview

This pipeline processes bisulfite-converted sequencing reads through multiple analysis stages:

```
Raw Reads -> QC/Trimming -> Alignment -> Deduplication -> Methylation Extraction -> Differential Analysis
```

### Key Features

- Modular design with independent SLURM job scripts
- Centralized configuration management
- Comprehensive error handling and logging
- Support for HISAT2 or Bowtie2 aligners
- Parallel processing with SLURM job arrays
- Differential methylation analysis with MethylKit

## Requirements

### Software Dependencies

| Tool | Version | Purpose |
|------|---------|---------|
| TrimGalore | >= 0.6.0 | Read quality trimming |
| FastQC | >= 0.11.0 | Quality control |
| MultiQC | >= 1.0 | QC report aggregation |
| Bismark | >= 0.23.0 | Alignment & methylation extraction |
| HISAT2 | >= 2.2.0 | Splice-aware alignment (or Bowtie2) |
| Samtools | >= 1.10 | BAM file handling |
| R | >= 4.0.0 | Statistical analysis |

### R Packages

```r
# Bioconductor packages
BiocManager::install(c(
  "methylKit",
  "genomation",
  "GenomicRanges",
  "rtracklayer"
))

# CRAN packages
install.packages(c(
  "data.table",
  "tidyverse",
  "ggplot2",
  "matrixStats"
))
```

## Installation

1. Clone the repository:
```bash
git clone https://github.com/yourusername/Whole-Genome-Bisulfite-Sequencing-Pipeline.git
cd Whole-Genome-Bisulfite-Sequencing-Pipeline
```

2. Configure the pipeline:
```bash
# Edit the configuration files with your paths
nano config/config.sh
nano config/config.R
```

3. Prepare your reference genome:
```bash
sbatch modules/01_reference/index_reference.slurm
```

## Quick Start

```bash
# 1. Configure paths in config/config.sh
nano config/config.sh

# 2. Create input file lists
ls /path/to/reads/*_R1*.fastq.gz > R1_files.txt
ls /path/to/reads/*_R2*.fastq.gz > R2_files.txt

# 3. Run the pipeline stages sequentially
sbatch modules/00_QC/trimgalore.slurm
# Wait for completion, then...
sbatch modules/00_QC/multiqc.slurm
sbatch modules/02_alignment/bismark_align.slurm
# Continue with subsequent stages...
```

## Configuration

### Shell Configuration (`config/config.sh`)

Key variables to configure:

```bash
# Project paths
PROJECT_DIR="/path/to/your/project"
GENOME_REF_DIR="/path/to/reference/genome"

# Tool paths (if not in PATH)
TRIM_GALORE_PATH=""
BISMARK_PATH=""

# SLURM settings
NUM_SAMPLES=40
MAX_CONCURRENT_ALIGNMENT=4
```

### R Configuration (`config/config.R`)

Key variables to configure:

```r
# Project paths
config$project_dir <- "/path/to/your/project"
config$gtf_file <- "/path/to/annotation.gtf"

# Analysis parameters
config$genome_assembly <- "canfam4"  # or hg38, mm10, etc.
config$filtering$sd_threshold <- 2   # SD filter threshold (%)
config$diff_meth$qvalue <- 0.01      # FDR threshold
```

## Pipeline Stages

### Stage 0: Quality Control (`modules/00_QC/`)

| Script | Description |
|--------|-------------|
| `trimgalore.slurm` | Trim adapters and low-quality bases, run FastQC |
| `multiqc.slurm` | Aggregate QC reports |

### Stage 1: Reference Preparation (`modules/01_reference/`)

| Script | Description |
|--------|-------------|
| `index_reference.slurm` | Build Bismark genome index |

### Stage 2: Alignment (`modules/02_alignment/`)

| Script | Description |
|--------|-------------|
| `bismark_align.slurm` | Align reads with Bismark |

### Stage 3: Deduplication (`modules/03_deduplication/`)

| Script | Description |
|--------|-------------|
| `deduplicate.slurm` | Remove PCR duplicates |

### Stage 4: Methylation Extraction (`modules/04_methylation/`)

| Script | Description |
|--------|-------------|
| `extract_methylation.slurm` | Extract CpG methylation calls |

### Stage 5: Reporting (`modules/05_reports/`)

| Script | Description |
|--------|-------------|
| `coverage_report.slurm` | Generate coverage statistics |

### Stage 6: Differential Methylation (`modules/06_post_processing/`)

| Script | Description |
|--------|-------------|
| `step0_setup_differential_methylation.R` | Data preparation and metadata |
| `step1_methylation_QC.R` | Quality control plots |
| `step2_methylation_filtering.R` | Filtering and normalization |
| `step3_annotate_cpgs.R` | Genomic annotation |
| `step3b_alt_analysis_dmrs.R` | DMR-focused analysis |

## Usage

### Running Individual Stages

```bash
# Quality control
sbatch modules/00_QC/trimgalore.slurm

# Check job status
squeue -u $USER

# After trimming completes
sbatch modules/00_QC/multiqc.slurm
```

### Running R Analysis Scripts

```bash
# Interactive R session
cd modules/06_post_processing
Rscript step0_setup_differential_methylation.R
Rscript step1_methylation_QC.R
Rscript step2_methylation_filtering.R
```

### Creating Input File Lists

```bash
# For trimming (raw FASTQ files)
ls /path/to/raw/*_R1_*.fastq.gz > R1_files.txt
ls /path/to/raw/*_R2_*.fastq.gz > R2_files.txt

# For alignment (trimmed files)
ls /path/to/trimmed/*_val_1.fq.gz > R1_bismark.txt
ls /path/to/trimmed/*_val_2.fq.gz > R2_bismark.txt

# For deduplication
ls /path/to/alignment/*.bam > bismark_files_bam.txt

# For methylation extraction
ls /path/to/deduplicated/*.deduplicated.bam > dedup_bam_files.txt
```

## Output Files

### Directory Structure

```
output/
├── qc/                     # TrimGalore and FastQC output
├── alignment/              # Bismark BAM files
├── deduplicated/           # Deduplicated BAM files
├── methylation/            # Methylation calls (.cov.gz, .bedGraph)
├── reports/                # Coverage and QC reports
└── differential_methylation/
    ├── plots/              # QC and analysis plots
    ├── tables/             # Statistical results
    └── rds_objects/        # R data objects
```

### Key Output Files

| File | Description |
|------|-------------|
| `*.bismark.cov.gz` | Per-CpG methylation calls |
| `*_report.txt` | Bismark alignment reports |
| `coverage_summary.tsv` | Sample coverage statistics |
| `meth_filtered.rds` | Filtered methylation matrix |
| `meth_tiles.rds` | Tiled data for DMR analysis |

## Troubleshooting

### Common Issues

**1. Jobs fail immediately**
- Check that config paths are correct
- Verify input file lists exist and contain valid paths

**2. Out of memory errors**
- Reduce `MAX_CONCURRENT_ALIGNMENT` in config
- Increase `--mem` in SLURM scripts

**3. Missing packages in R**
```r
# Install missing Bioconductor packages
if (!require("BiocManager", quietly = TRUE))
    install.packages("BiocManager")
BiocManager::install("methylKit")
```

**4. Permission denied errors**
```bash
# Ensure scripts are executable
chmod +x modules/*/*.slurm
```

### Logging

All SLURM jobs produce log files:
- `<jobname>_<jobid>.out` - Standard output
- `<jobname>_<jobid>.err` - Standard error

Check these files for detailed error messages.

## File Descriptions

| File | Purpose |
|------|---------|
| `config/config.sh` | Shell script configuration |
| `config/config.R` | R analysis configuration |
| `modules/` | Pipeline stage scripts |
| `legacy/` | Archived scripts (for reference) |

## Citation

If you use this pipeline, please cite:

- Bismark: Krueger F, Andrews SR. Bismark: a flexible aligner and methylation caller for Bisulfite-Seq applications. Bioinformatics. 2011.
- MethylKit: Akalin A, et al. methylKit: a comprehensive R package for the analysis of genome-wide DNA methylation profiles. Genome Biology. 2012.

## License

This project is licensed under the MIT License - see the LICENSE file for details.

## Contributing

Contributions are welcome! Please feel free to submit a Pull Request.

## Acknowledgments

- Arby Abood - Initial development
