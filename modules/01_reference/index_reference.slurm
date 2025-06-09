#!/bin/bash
#SBATCH --job-name=bismark_genome_prep
#SBATCH --output=out
#SBATCH --error=err
#SBATCH --time=24:00:00
#SBATCH --mem=64G

bismark_genome_preparation <Path-to-genome-ref> --hisat2
