#!/usr/bin/env nextflow

// Module INCLUDE statements
include { FILTER_COLLAPSED } from './modules/filter_collapsed.nf'
include { BWA_ALN_DAMAGE } from './modules/bwa_aln_damage.nf'
include { SPLIT_BAM } from './modules/split_bam.nf'
include { DAMAGEPROFILER } from './modules/damageprofiler.nf'

/*
 * Final step of the ancient DNA analysis: damage patterns per taxon and sample.
 * The collapsed reads are mapped to the selected references (results/bwa_index_damage_selected),
 * split by taxon and profiled with DamageProfiler. Duplicates are not removed again: the reads
 * were deduplicated by BBMAP_DEDUPE in the main pipeline (DeDup found about 1% more in a test).
 * The reference is built by 06_build_damage_reference.sh.
 */

workflow {

    main:

    // One tuple per sample: the sample name is the file name without "_dedup.fq.gz"
    reads_ch = channel.fromPath("${params.dedup_dir}/*_dedup.fq.gz")
            .map { reads -> tuple(reads.name.replace('_dedup.fq.gz', ''), reads) }

    // The reference fasta and its index files all start with the same name
    target_name = file(params.damage_reference, checkIfExists: true).name
    target_ch = channel.fromPath("${params.damage_reference}*").collect()

    FILTER_COLLAPSED(reads_ch)

    BWA_ALN_DAMAGE(FILTER_COLLAPSED.out.reads_collapsed, target_ch, target_name)

    // One BAM per sample and taxon, as a separate tuple each
    SPLIT_BAM(BWA_ALN_DAMAGE.out.bam)
    // a single BAM arrives as a file, several as a list
    taxon_bams = SPLIT_BAM.out.split_bams
            .flatMap { sample, bams ->
                (bams instanceof Collection ? bams : [bams]).collect { bam -> tuple(sample, bam.name.replace("${sample}.", '').replace('.bam', ''), bam) }
            }

    DAMAGEPROFILER(taxon_bams, target_ch, target_name)

    // One table with all samples and taxa
    damage_summary = DAMAGEPROFILER.out.summary
            .collectFile(name: 'damage_summary.tsv', keepHeader: true, skip: 1, sort: true)
    idxstats_summary = SPLIT_BAM.out.idxstats
            .collectFile(name: 'reads_per_contig.tsv', sort: true)

    publish:
    damage_bam       = taxon_bams.map { _sample, _taxon, bam -> bam }
    damageprofiler   = DAMAGEPROFILER.out.results.map { _sample, _taxon, dir -> dir }
    damage_summary   = damage_summary
    idxstats_summary = idxstats_summary
}

output {
    damage_bam       { path 'damage_profiling/bam'; mode 'copy' }
    damageprofiler   { path 'damage_profiling/damageprofiler'; mode 'copy' }
    damage_summary   { path 'damage_profiling'; mode 'copy' }
    idxstats_summary { path 'damage_profiling'; mode 'copy' }
}
