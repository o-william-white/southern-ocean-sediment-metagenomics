#!/bin/bash
#SBATCH --partition=short
#SBATCH --output=job_download_damage_references_%j.out
#SBATCH --error=job_download_damage_references_%j.err
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G

# Downloads reference genomes for the ancient DNA damage analysis and builds one combined
# BWA index for a first, competitive mapping step.
#
# Why a combined reference: close relatives (e.g. the ~30 Chaetoceros plastids, which are
# 90-99% similar) compete for each read, so a read is counted once, against its best hit,
# instead of once per reference. Contigs are named "<taxon>|<accession> ..." so the BAM
# can later be split per taxon with samtools.
#
# After this step: map the AdapterRemoval *.collapsed* reads to combined_targets.fa, pick the
# best reference per taxon, re-map to that single reference and run the damage tool there
# (competitive mapping lowers MAPQ for near-identical references, which a MAPQ filter would
# otherwise discard).
#
# Output: results/bwa_index_damage/combined_targets.fa (+ BWA index files)

set -euo pipefail

# The tools live in separate conda envs, so put their bin directories on PATH
ENVS=/mnt/apps/users/owhite/conda/envs
export PATH=$ENVS/entrez-direct/bin:$ENVS/ncbi-datasets-cli/bin:$ENVS/seqkit/bin:$ENVS/bwa/bin:$PATH

OUTDIR=results/bwa_index_damage
mkdir -p "$OUTDIR"
cd "$OUTDIR"

# Every reference is appended to one FASTA, which is indexed at the end
: > combined_targets.fa

# 1. Organelle genomes from NCBI nuccore
# Genus-level queries are used where reads can only be placed at genus level, because many
# of the species Kraken names are nearest-relative assignments, not true detections (e.g.
# Thalassiosira nordenskioeldii and Desmarestia aculeata are northern species). Including
# all congeners lets the closest relative win the mapping.
#   - "complete genome"[Title] excludes partial genomes and single-gene records
#   - NOT UNVERIFIED[Title] excludes records flagged as unverified by NCBI
#   - seqkit rmdup -s drops identical sequences, since GenBank and RefSeq both list the same
#     genome (e.g. KJ958479 and NC_025310)
#   - seqkit replace adds the taxon prefix used to split the BAM later
fetch_organelle() {  # $1 = organism or genus, $2 = contig prefix
    esearch -db nuccore -query "\"$1\"[Organism] AND (plastid[filter] OR chloroplast[filter] OR mitochondrion[filter]) AND \"complete genome\"[Title] AND biomol_genomic[PROP] NOT UNVERIFIED[Title]" \
        | efetch -format fasta \
        | seqkit rmdup -s \
        | seqkit replace -p '^' -r "$2|" > "$2.tmp"
    # a silent empty download would leave a taxon missing from the combined reference
    [ -s "$2.tmp" ] || { echo "ERROR: no sequences downloaded for $1" >&2; exit 1; }
    echo "$2: $(grep -c '>' "$2.tmp") sequences"
    cat "$2.tmp" >> combined_targets.fa
    rm "$2.tmp"
}

# Main signals in the data (Kraken organelle DB and nt)
fetch_organelle "Chaetoceros"       chaetoceros      # dominant eukaryote; ~30 plastids + 1 mitochondrion
fetch_organelle "Phaeocystis"       phaeocystis      # P. antarctica plus congeners (globosa, rex) so the best species wins

# Antarctic / marine sediment taxa that passed the stricter filters
fetch_organelle "Ascoseira"         ascoseira        # Antarctic endemic brown alga
fetch_organelle "Desmarestia"       desmarestia      # reads probably an Antarctic congener (D. aculeata is northern)
fetch_organelle "Fragilariopsis"    fragilariopsis   # F. cylindrus is bipolar; few references exist
fetch_organelle "Hemiaulus"         hemiaulus        # Kraken calls it H. chinensis; NCBI genomes are under H. sinensis
fetch_organelle "Thalassiosira"     thalassiosira    # reads probably a Southern Ocean congener of T. nordenskioeldii (northern)

# Competitor only: Hapterophycus appears in all 43 samples and has no Southern Hemisphere
# records, so it is probably a stand-in for an unsequenced brown alga. Keeping it in the
# reference lets the brown alga reads show where they really map best.
fetch_organelle "Hapterophycus"     hapterophycus

# Animals from the Southern Ocean species list that Kraken2 assigns reads to. Mitochondrial
# genomes only: the nuclear genomes are too big (krill ~48 Gb) and the reads Kraken2 sees are
# few, so organelle reads are the practical authentication target. Whole families or genera are
# used so that congeners compete and a read is not forced onto the species Kraken2 named.
# The nt signal for penguins and fish is almost absent from the organelle database, so for
# these taxa an empty or near-empty mapping is an informative result, not a failure.
fetch_organelle "Euphausia"         euphausia        # krill: E. superba plus E. crystallorophias and E. pacifica
fetch_organelle "Spheniscidae"      spheniscidae     # penguins: Pygoscelis, Aptenodytes, Eudyptes, Spheniscus, ...
fetch_organelle "Balaenoptera"      balaenoptera     # blue whale plus the other rorquals (fin, sei, minke, ...)

# 2. Human mitochondrion (rCRS), used as a modern-DNA control
# Also a decoy so conserved mitochondrial reads do not map to other taxa.
efetch -db nuccore -id NC_012920.1 -format fasta \
    | seqkit replace -p '^' -r 'human_mt|' >> combined_targets.fa

# 3. Nitrosopumilus (an archaeon, no organelles): complete RefSeq genomes
# The most abundant prokaryote in the data. It lives in the water column and the sediment,
# so its damage level is a comparison point, not a clean modern control. Sediment
# Nitrosopumilus is diverse, so all genomes go in and each read keeps its best hit.
datasets download genome taxon Nitrosopumilus \
    --assembly-source RefSeq --assembly-level complete \
    --include genome --filename nitrosopumilus.zip
unzip -oq nitrosopumilus.zip
cat ncbi_dataset/data/GCF_*/*.fna | seqkit replace -p '^' -r 'nitrosopumilus|' >> combined_targets.fa
rm -rf ncbi_dataset nitrosopumilus.zip README.md

# 4. BWA index of the combined reference
bwa index combined_targets.fa

seqkit stats combined_targets.fa
echo "Combined reference: $PWD/combined_targets.fa"
