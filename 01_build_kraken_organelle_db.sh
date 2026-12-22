#!/bin/bash
#SBATCH --partition=long
#SBATCH --output=job_build_kraken_organelle_db_%j.out
#SBATCH --error=job_build_kraken_organelle_db_%j.err
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G

# Downloads NCBI RefSeq mitochondrion + plastid genomes and builds a Kraken2 database.

set -euo pipefail

source activate kraken2

RELEASE_URL=https://ftp.ncbi.nlm.nih.gov/refseq/release
ACC2TAX_URL=https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/accession2taxid
TAXDUMP_URL=https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump.tar.gz
OUTDIR=kraken2_refseq_organelle
THREADS=${SLURM_CPUS_PER_TASK:-1}

mkdir -p "$OUTDIR"
cd "$OUTDIR"

# Download all genomic fasta files of each organelle division
for d in mitochondrion plastid; do
    files=$(curl -fsSL "$RELEASE_URL/$d/" | grep -o "href=\"$d\.[0-9.]*genomic\.fna\.gz\"" | cut -d'"' -f2)
    for f in $files; do
        curl -fSL -o "$f" "$RELEASE_URL/$d/$f"
        gzip -t "$f"
    done
    zcat $files > "$d.fna"
    rm $files
done

# Accession.version -> taxid, streamed and filtered so the ~9 GB NCBI maps are not stored
cat mitochondrion.fna plastid.fna | grep '^>' | cut -c2- | cut -d' ' -f1 | sort -u > accessions.txt

lookup() {  # $1 = map file name, $2 = accessions still needed
    curl -fsSL "$ACC2TAX_URL/$1" | zcat \
        | awk -F'\t' 'NR==FNR{need[$1]=1; next} ($2 in need){print $2"\t"$3}' "$2" -
}
lookup nucl_gb.accession2taxid.gz accessions.txt > acc2taxid.txt

# RefSeq WGS-derived scaffolds (NW_) are only in the wgs map
cut -f1 acc2taxid.txt | sort -u | comm -23 accessions.txt - > unresolved.txt
if [ -s unresolved.txt ]; then
    lookup nucl_wgs.accession2taxid.gz unresolved.txt >> acc2taxid.txt
fi

# Tag headers with the taxid for Kraken2 (>acc|kraken:taxid|ID description); drop sequences without a taxid
cat mitochondrion.fna plastid.fna \
    | awk 'BEGIN{while((getline l < "acc2taxid.txt")>0){split(l,a,"\t"); tax[a[1]]=a[2]}}
           /^>/{split(substr($0,2),h," "); acc=h[1]; keep=(acc in tax)
                if(keep){rest=substr($0,length(acc)+2); print ">"acc"|kraken:taxid|"tax[acc] rest} else skipped++; next}
           keep
           END{if(skipped) print skipped" sequences without taxid skipped" > "/dev/stderr"}' \
    > organelle_taxid.fna

# Fetch taxonomy over HTTPS (kraken2-build --download-taxonomy uses rsync, which is blocked here)
mkdir -p db/taxonomy
curl -fSL "$TAXDUMP_URL" | tar -xz -C db/taxonomy names.dmp nodes.dmp
kraken2-build --add-to-library organelle_taxid.fna --db db
kraken2-build --build --threads "$THREADS" --db db
kraken2-build --clean --db db

# remove intermediate files
rm mitochondrion.fna plastid.fna accessions.txt unresolved.txt acc2taxid.txt organelle_taxid.fna

echo "Kraken2 database: $PWD/db"
