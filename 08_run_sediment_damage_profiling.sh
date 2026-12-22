#!/bin/bash
#SBATCH --partition=long
#SBATCH --output=job_run_sediment_damage_profiling_%j.out
#SBATCH --error=job_run_sediment_damage_profiling_%j.err
#SBATCH --mem-per-cpu=4G
#SBATCH --cpus-per-task=1

/home/owhite/apps/nextflow_latest/nextflow \
   sediment_damage_profiling.nf \
   -profile cropdiversityhpc \
   -resume

echo Complete!
