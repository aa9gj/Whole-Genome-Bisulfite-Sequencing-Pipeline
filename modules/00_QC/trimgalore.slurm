#!/bin/bash
#SBATCH --job-name=trim_galore
#SBATCH --output=out
#SBATCH --error=err
#SBATCH --array=1-40
#SBATCH --time=100:00:00
#SBATCH --mem=16G

FILE1=$(sed -n "${SLURM_ARRAY_TASK_ID}p" R1_files.txt) #list of read 1
FILE2=$(sed -n "${SLURM_ARRAY_TASK_ID}p" R2_files.txt) #list of read2
# Path to TrimGalore
TRIM_GALORE_PATH=<Path-to-TrimGalore>

# Execute TrimGalore
$TRIM_GALORE_PATH/trim_galore --paired --polyA --fastqc "$FILE1" "$FILE2"
