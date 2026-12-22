#!/bin/bash
#SBATCH --partition=long
#SBATCH --output=job_build_damage_reference_%j.out
#SBATCH --error=job_build_damage_reference_%j.err
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G

# Builds the references for the final ancient DNA damage analysis (sediment_damage_profiling.nf)
# from the pass-1 reference made by 03_download_damage_references.sh.
#
# ONE combined reference with the chosen target for each taxon (see 05_check_mapping_stats.ipynb).
# One combined reference makes the targets compete, so each read goes to its best hit and is
# counted once. Separate references would let one read count towards several taxa.
# Decoys for the failed relatives were tested and left out: they moved few reads, and the damage
# measure (excess over the baseline further along the read) already absorbs the extra mismatches
# of divergent reads. There is no human negative control: only about 40-550 human reads per
# sample are assigned by Kraken2, too few for a meaningful damage profile.

set -euo pipefail

# The tools live in separate conda envs, so put their bin directories on PATH
ENVS=/mnt/apps/users/owhite/conda/envs
export PATH=$ENVS/seqkit/bin:$ENVS/bwa/bin:$ENVS/samtools/bin:$PATH

SOURCE=$PWD/results/bwa_index_damage/combined_targets.fa
OUTDIR=$PWD/results/bwa_index_damage_selected

# 1. Selected targets, renamed to "<label>|<accession>"
# The pipeline reports damage per label.
mkdir -p "$OUTDIR"
: > "$OUTDIR/selected_targets.fa"

# <contig in pass-1 reference> <new label>
while read -r contig label; do
    acc=${contig#*|}
    seqkit grep -p "$contig" "$SOURCE" | seqkit replace -p '^.+$' -r "$label|$acc" > "$OUTDIR/tmp.fa"
    # seqkit grep silently returns nothing for a contig that is not there
    [ -s "$OUTDIR/tmp.fa" ] || { echo "ERROR: $contig not found in $SOURCE" >&2; exit 1; }
    cat "$OUTDIR/tmp.fa" >> "$OUTDIR/selected_targets.fa"
done <<'EOF'
chaetoceros|MT896718.1 Chaetoceros_gelidus_plastid
phaeocystis|JN117275.2 Phaeocystis_antarctica_plastid
phaeocystis|PX586060.1 Phaeocystis_antarctica_mitochondrion
ascoseira|OR757060.1 Ascoseira_mirabilis_plastid
fragilariopsis|MK217824.1 Fragilariopsis_cylindrus_plastid
EOF
rm "$OUTDIR/tmp.fa"

# bwa needs its index; DamageProfiler needs the .fai
bwa index "$OUTDIR/selected_targets.fa"
samtools faidx "$OUTDIR/selected_targets.fa"
seqkit stats "$OUTDIR/selected_targets.fa"

echo "Selected references: $OUTDIR/selected_targets.fa"
