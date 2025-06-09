#!/bin/bash
#SBATCH --job-name=bismark
#SBATCH --output=out  
#SBATCH --error=err   
#SBATCH --ntasks=1                
#SBATCH --cpus-per-task=28     
#SBATCH --mem=64G              
#SBATCH -t 21-00:00:00
#SBATCH --array=1-40%4  #run 4 files at a time as it takes a lot of mem

# Define the genome folder
GENOME_FOLDER="PATH-to-Ref"

# Define the input files containing the file names
R1_FILE_LIST="R1_bismark.txt"
R2_FILE_LIST="R2_bismark.txt"

# Get the specific R1 and R2 file names for this task
R1_FILE=$(sed -n "${SLURM_ARRAY_TASK_ID}p" ${R1_FILE_LIST})
R2_FILE=$(sed -n "${SLURM_ARRAY_TASK_ID}p" ${R2_FILE_LIST})

# Run Bismark with HISAT2 for the specified files
bismark --hisat2 --parallel 14 -p 2 --genome_folder $GENOME_FOLDER -1 ${R1_FILE} -2 ${R2_FILE}
