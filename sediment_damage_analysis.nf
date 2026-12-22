#!/usr/bin/env nextflow

// Module INCLUDE statements
include { FILTER_COLLAPSED } from './modules/filter_collapsed.nf'
include { BWA_ALN } from './modules/bwa_aln.nf'
include { MAPPING_STATS } from './modules/mapping_stats.nf'

/*
 * Pass 1 of the ancient DNA analysis: map the collapsed reads to the combined reference
 * (results/bwa_index_damage, built by 03_download_damage_references.sh) and summarise
 * mapped reads, breadth of coverage and edit distance per genus.
 * Inputs are the complexity filtered, deduplicated reads from the main pipeline.
 */

workflow {

    main:

    // One tuple per sample: the sample name is the file name without "_dedup.fq.gz"
    reads_ch = channel.fromPath("${params.dedup_dir}/*_dedup.fq.gz")
            .map { reads -> tuple(reads.name.replace('_dedup.fq.gz', ''), reads) }

    // The reference fasta and its bwa index files all start with the same name
    reference_name = file(params.reference, checkIfExists: true).name
    reference_ch = channel.fromPath("${params.reference}*").collect()

    FILTER_COLLAPSED(reads_ch)

    BWA_ALN(FILTER_COLLAPSED.out.reads_collapsed, reference_ch, reference_name)

    MAPPING_STATS(BWA_ALN.out.bam)

    // One table with all samples
    contig_stats_summary = MAPPING_STATS.out.contig_stats
            .collectFile(name: 'contig_stats.tsv', keepHeader: true, skip: 1, sort: true)
    genus_stats_summary = MAPPING_STATS.out.genus_stats
            .collectFile(name: 'genus_stats.tsv', keepHeader: true, skip: 1, sort: true)

    publish:
    bam                  = BWA_ALN.out.bam.map { _sample, bam -> bam }
    bai                  = BWA_ALN.out.bai
    contig_stats_summary = contig_stats_summary
    genus_stats_summary  = genus_stats_summary
}

output {
    bam                  { path 'damage_mapping'; mode 'copy' }
    bai                  { path 'damage_mapping'; mode 'copy' }
    contig_stats_summary { path 'damage_mapping'; mode 'copy' }
    genus_stats_summary  { path 'damage_mapping'; mode 'copy' }
}
