#!/bin/bash
#SBATCH --job-name=meth_extract
#SBATCH --output=out   
#SBATCH --error=err    
#SBATCH --ntasks=1                 
#SBATCH --cpus-per-task=28          
#SBATCH --mem=64G                
#SBATCH -t 21-00:00:00
#SBATCH --array=0-40%4      

DEDUP_FILE_LIST="dedup_bam_files.txt"
DEDUP_FILE=$(sed -n "${SLURM_ARRAY_TASK_ID}p" ${DEDUP_FILE_LIST})

bismark_methylation_extractor --gzip --bedGraph --parallel 14 --ignore_r2 2 -o ./meth_extractor_res ${DEDUP_FILE}
