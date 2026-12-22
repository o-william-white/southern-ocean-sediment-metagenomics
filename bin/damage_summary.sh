#!/bin/bash
# Summarise DamageProfiler output for one sample and taxon.
#
# usage: damage_summary.sh <sample> <taxon> <damageprofiler_output_dir>
# writes <sample>.<taxon>_damage_summary.tsv
#
# Damage is the C>T frequency at the 5' end and the G>A frequency at the 3' end.
# The excess is position 1 minus the baseline (mean of positions 21-25, far from the read
# ends), because some mismatches are not damage. Several percent above the baseline at
# position 1 that decays along the read is the ancient DNA signal.
set -euo pipefail

sample=$1
taxon=$2
dir=$3

# reads and mean length from the length distribution (columns: strand, length, occurrences)
read -r reads mean_length < <(awk -F'\t' '$1 ~ /^[+-]$/ { n += $3; l += $2 * $3 } END { printf "%d %.1f\n", n, (n ? l / n : 0) }' "$dir/lgdistribution.txt")

# positions 1, 2 and the baseline from a DamageProfiler frequency table (columns: position, frequency)
frequencies() {
    awk -F'\t' '$1 ~ /^[0-9]+$/ { f[$1] = $2 } END { b = 0; for (i = 21; i <= 25; i++) b += f[i]; printf "%.5f\t%.5f\t%.5f", f[1], f[2], b / 5 }' "$1"
}
ct=$(frequencies "$dir/5pCtoT_freq.txt")
ga=$(frequencies "$dir/3pGtoA_freq.txt")

printf 'sample\ttaxon\treads\tmean_length\tct5_pos1\tct5_pos2\tct5_baseline\tga3_pos1\tga3_pos2\tga3_baseline\tct5_excess\tga3_excess\n' > "${sample}.${taxon}_damage_summary.tsv"
awk -F'\t' -v OFS='\t' -v s="$sample" -v t="$taxon" -v r="$reads" -v m="$mean_length" -v ct="$ct" -v ga="$ga" 'BEGIN {
    split(ct, c, "\t"); split(ga, g, "\t")
    print s, t, r, m, c[1], c[2], c[3], g[1], g[2], g[3], c[1] - c[3], g[1] - g[3]
}' >> "${sample}.${taxon}_damage_summary.tsv"
