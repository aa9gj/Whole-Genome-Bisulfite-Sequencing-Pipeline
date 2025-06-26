# WGBS Analysis Pipeline

This repository provides a modular, step-by-step Slurm-based workflow for whole‑genome bisulfite sequencing (WGBS) analysis using Bismark and MethylKit. It is designed to be flexible, reproducible, and easy to extend.

## Core Steps & Modules

0. QC
   - Trimgalore
   - multiQC

2. Reference Genome Preparation (modules/01_reference)
  - index_reference.sh: Prepare bisulfite-aware reference index with Bismark and HISAT2.
    - Builds FASTA index, constructs HISAT2 indexes.

2. Read Alignment & Read Groups (modules/02_alignment)
  - bismark_align.sh: Align bisulfite-converted reads with Bismark/HISAT2 and output sorted BAM files.

3. Deduplication (modules/03_deduplication)
  - deduplicate.sh: Detect and remove PCR duplicates using Bismark’s deduplication utility.

4. Methylation Extraction (modules/04_methylation)
  - extract_methylation.sh: Extract cytosine methylation context reports, BedGraph, and coverage files.

5. Reporting (modules/05_reports)
  - coverage_report.sh: Summarize per-sample coverage statistics (e.g., count of CpG sites ≥10×).

6. Differential Methylation Analysis (modules/06_diff_methylation)
  - step0: Setup differential methylation
  - step1: Methylation QC
  - step2: Methylation filtering
  - step3: Annotate CpGs
  - step3b: Alternative analysis with DMRs

