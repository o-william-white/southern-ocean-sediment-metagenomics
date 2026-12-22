#!/bin/bash
#SBATCH --partition=long
#SBATCH --output=job_build_malt_silva_db_%j.out
#SBATCH --error=job_build_malt_silva_db_%j.err
#SBATCH --cpus-per-task=8
#SBATCH --mem=96G

# Downloads SILVA SSU + LSU NR99 (fasta + accession->NCBI taxid maps) and builds

set -euo pipefail

source activate malt

RELEASE=138.2
BASE=https://ftp.arb-silva.de/release_${RELEASE//./_}/Exports
OUTDIR=silva_${RELEASE}_malt
THREADS=${SLURM_CPUS_PER_TASK:-1}

mkdir -p "$OUTDIR"
cd "$OUTDIR"

fetch() {  # download a file and verify its md5
    local url=$1 f
    f=$(basename "$url")
    curl -fSL -o "$f" "$url"
    curl -fsSL "$url.md5" | awk -v f="$f" '{print $1"  "f}' | md5sum -c -
}

for t in SSU LSU; do
    lower=${t,,}
    fetch "$BASE/SILVA_${RELEASE}_${t}Ref_NR99_tax_silva.fasta.gz"
    fetch "$BASE/taxonomy/tax_slv_${lower}_${RELEASE}.acc_taxid.gz"
done

# Combine SSU + LSU; MALT needs DNA, SILVA fasta is RNA (U -> T, sequence lines only)
for t in SSU LSU; do
    zcat "SILVA_${RELEASE}_${t}Ref_NR99_tax_silva.fasta.gz" | sed '/^>/! s/U/T/g'
done > silva_ssu_lsu_nr99.fasta

# Accession (first word of fasta header) -> NCBI taxid
zcat tax_slv_ssu_${RELEASE}.acc_taxid.gz tax_slv_lsu_${RELEASE}.acc_taxid.gz > silva_ssu_lsu.acc2taxid

malt-build \
    --input silva_ssu_lsu_nr99.fasta \
    --sequenceType DNA \
    --acc2taxa silva_ssu_lsu.acc2taxid \
    --index silva_ssu_lsu_nr99_index \
    --threads "$THREADS" \
    --verbose

# remove intermediate files
rm SILVA_${RELEASE}_SSURef_NR99_tax_silva.fasta.gz \
    SILVA_${RELEASE}_LSURef_NR99_tax_silva.fasta.gz \
    tax_slv_ssu_${RELEASE}.acc_taxid.gz \
    tax_slv_lsu_${RELEASE}.acc_taxid.gz

echo "MALT index: $PWD/silva_ssu_lsu_nr99_index"
