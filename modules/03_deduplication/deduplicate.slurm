#!/bin/bash
#SBATCH --job-name=dedup_bismark_array
#SBATCH --output=out   
#SBATCH --error=err    
#SBATCH --ntasks=1                 
#SBATCH --cpus-per-task=28         
#SBATCH --mem=64G                
#SBATCH -t 21-00:00:00
#SBATCH --array=1-40%8              # Create a job array with 24 tasks (one per file) and run 8 at a time

BAM_FILE_LIST="bismark_files_bam.txt"
BAM_FILE=$(sed -n "${SLURM_ARRAY_TASK_ID}p" ${BAM_FILE_LIST})

deduplicate_bismark -p ${BAM_FILE}
