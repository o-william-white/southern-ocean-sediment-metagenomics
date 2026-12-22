#!/bin/bash
#SBATCH --partition=long
#SBATCH --output=job_run_plastid_assembly_%j.out
#SBATCH --error=job_run_plastid_assembly_%j.err
#SBATCH --mem-per-cpu=4G
#SBATCH --cpus-per-task=1

/home/owhite/apps/nextflow_latest/nextflow \
   plastid_assembly.nf \
   -profile cropdiversityhpc \
   -resume

echo Complete!
