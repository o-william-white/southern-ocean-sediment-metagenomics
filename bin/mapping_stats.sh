#!/bin/bash
# Summarise a BAM mapped to combined_targets.fa.
# Contigs are named "<genus>|<accession> ..." (see 03_download_damage_references.sh), so the
# text before "|" is the genus.
#
# usage: mapping_stats.sh <sample> <bam>
# writes <sample>_contig_stats.tsv and <sample>_genus_stats.tsv
set -euo pipefail

sample=$1
bam=$2

# Edit distance (NM tag) and read length per contig. -F 2308 keeps primary mapped reads only.
samtools view -F 2308 "$bam" | awk -F'\t' '
    {
        nm = 0
        for (i = 12; i <= NF; i++) if ($i ~ /^NM:i:/) nm = substr($i, 6)
        reads[$3]++; edits[$3] += nm; bases[$3] += length($10)
    }
    END { for (c in reads) printf "%s\t%d\t%d\t%d\n", c, reads[c], edits[c], bases[c] }
' > edits.tmp

# Breadth of coverage per contig (columns: rname startpos endpos numreads covbases coverage meandepth ...)
samtools coverage "$bam" > coverage.tmp

# Per contig, only contigs with at least one read.
# mean_identity_pct = 100 * (1 - edits / read bases), so it includes any damage mismatches.
printf 'sample\tgenus\tcontig\tcontig_length\tmapped_reads\tcovered_bases\tbreadth_pct\tmean_depth\tmean_edit_distance\tmean_identity_pct\n' > "${sample}_contig_stats.tsv"
awk -F'\t' -v OFS='\t' -v s="$sample" '
    NR == FNR { n[$1] = $2; edits[$1] = $3; bases[$1] = $4; next }
    FNR == 1 { next }
    ($1 in n) {
        split($1, g, "|")
        print s, g[1], $1, $3, n[$1], $5, $6, $7, edits[$1] / n[$1], 100 * (1 - edits[$1] / bases[$1])
    }
' edits.tmp coverage.tmp | sort -k2,2 -k5,5nr >> "${sample}_contig_stats.tsv"

# Per genus: reads summed over contigs, edit distance and identity weighted by reads,
# and the breadth of the contig with the most reads (a single genome, not summed over genomes).
printf 'sample\tgenus\tmapped_reads\tmean_edit_distance\tmean_identity_pct\tbest_contig\tbest_contig_breadth_pct\n' > "${sample}_genus_stats.tsv"
awk -F'\t' -v OFS='\t' -v s="$sample" '
    NR == 1 { next }
    {
        g = $2
        reads[g] += $5; edit_sum[g] += $9 * $5; id_sum[g] += $10 * $5
        if ($5 > best[g]) { best[g] = $5; best_contig[g] = $3; best_breadth[g] = $7 }
    }
    END { for (g in reads) print s, g, reads[g], edit_sum[g] / reads[g], id_sum[g] / reads[g], best_contig[g], best_breadth[g] }
' "${sample}_contig_stats.tsv" | sort -k2,2 >> "${sample}_genus_stats.tsv"

rm edits.tmp coverage.tmp
