#!/bin/bash
#SBATCH --partition=long
#SBATCH --output=job_run_sediment_metagenome_analysis_%j.out
#SBATCH --error=job_run_sediment_metagenome_analysis_%j.err
#SBATCH --mem-per-cpu=4G
#SBATCH --cpus-per-task=1

/home/owhite/apps/nextflow_latest/nextflow \
   sediment_metagenome_analysis.nf \
   -profile test,cropdiversityhpc \
   -resume

echo Complete!
