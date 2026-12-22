#!/usr/bin/env nextflow

// Module INCLUDE statements
include { CAT_FASTQ } from './modules/cat_fastq.nf'
include { FASTQC_RAW } from './modules/fastqc_raw.nf'
include { ADAPTERREMOVAL } from './modules/adapterremoval.nf'
include { MULTIQC } from './modules/multiqc.nf'
include { KOMPLEXITY } from './modules/komplexity.nf'
include { BBMAP_DEDUPE } from './modules/bbmap_dedupe.nf'
include { COUNT_READS } from './modules/counts_reads.nf'
include { KRAKEN2 as KRAKEN2_NT } from './modules/kraken2.nf'
include { KRAKEN2 as KRAKEN2_ORG } from './modules/kraken2.nf'
include { MALT } from './modules/malt.nf'
include { MALT_RMA2INFO } from './modules/malt_rma2info.nf'
include { MALT_TAXA_MULTIQC } from './modules/malt_taxa_multiqc.nf'

/*
 * Pipeline parameters
 */

workflow {

    main:

    // Each row emits a single tuple keeping sample name and reads linked,
    // then rows are grouped by sample so lanes for the same sample are merged
    sample_ch = channel.fromPath(params.input)
            .splitCsv(header: true)
            .map { row -> tuple(row.sample, file(row.forward), file(row.reverse)) }
            .groupTuple()

    CAT_FASTQ(sample_ch)
    
    FASTQC_RAW(CAT_FASTQ.out.reads)

    ADAPTERREMOVAL(CAT_FASTQ.out.reads)
    
    KOMPLEXITY(ADAPTERREMOVAL.out.reads)
    
    BBMAP_DEDUPE(KOMPLEXITY.out.reads_komplexity)

    // Join every stage by sample name so counts line up per sample.
    // Collapsed/collapsed_truncated/pair1/pair2 are kept (not discarded) so
    // COUNT_READS can report the AdapterRemoval category breakdown.
    count_ch = CAT_FASTQ.out.reads
            .join(ADAPTERREMOVAL.out.reads)
            .join(KOMPLEXITY.out.reads_komplexity)
            .join(BBMAP_DEDUPE.out.reads_dedupe)
            .map { sample, r1, r2, collapsed, collapsed_trunc, pair1, pair2, merged, kz, dedup ->
                tuple(sample, r1, r2, collapsed, collapsed_trunc, pair1, pair2, merged, kz, dedup)
            }

    COUNT_READS(count_ch)

    read_counts_summary = COUNT_READS.out.counts
            .collectFile(name: 'read_counts.tsv', keepHeader: true, skip: 1, sort: true)

    KRAKEN2_NT(BBMAP_DEDUPE.out.reads_dedupe, file(params.kraken_nt, checkIfExists: true), 'nt')
    KRAKEN2_ORG(BBMAP_DEDUPE.out.reads_dedupe, file(params.kraken_org, checkIfExists: true), 'organelle')

    MALT(BBMAP_DEDUPE.out.reads_dedupe, file(params.malt_silva, checkIfExists: true))

    MALT_RMA2INFO(MALT.out.rma6_sample)

    MALT_TAXA_MULTIQC(
        MALT_RMA2INFO.out.taxa.map { _sample, f -> f }.collect(),
        params.malt_rank,
        params.malt_top_taxa
    )

    // Only the kraken reports, MALT logs and MALT composition table are needed by MultiQC (not the large per-read output files)
    multiqc_inputs = FASTQC_RAW.out.forward_zip.collect()
                .mix(FASTQC_RAW.out.reverse_zip.collect())
                .mix(ADAPTERREMOVAL.out.settings.collect())
                .mix(KRAKEN2_NT.out.report.collect())
                .mix(KRAKEN2_ORG.out.report.collect())
                .mix(MALT.out.log.collect())
                .mix(MALT_TAXA_MULTIQC.out.mqc)
                .collect()

    multiqc_config = Channel.fromPath("${projectDir}/multiqc_config.yaml")

    MULTIQC(multiqc_inputs, multiqc_config)

    publish:
    fastqc_forward_html     = FASTQC_RAW.out.forward_html
    fastqc_forward_zip      = FASTQC_RAW.out.forward_zip
    fastqc_reverse_html     = FASTQC_RAW.out.reverse_html
    fastqc_reverse_zip      = FASTQC_RAW.out.reverse_zip
    adapterremoval_collapsed_fastq = ADAPTERREMOVAL.out.collapsed_fastq
    adapterremoval_collapsed_truncated_fastq = ADAPTERREMOVAL.out.collapsed_truncated_fastq
    adapterremoval_forward_fastq = ADAPTERREMOVAL.out.forward_truncated_fastq
    adapterremoval_reverse_fastq = ADAPTERREMOVAL.out.reverse_truncated_fastq
    adapterremoval_singleton_fastq = ADAPTERREMOVAL.out.singleton_truncated_fastq
    adapterremoval_discarded = ADAPTERREMOVAL.out.discarded
    adapterremoval_settings = ADAPTERREMOVAL.out.settings
    adapterremoval_merged_fastq = ADAPTERREMOVAL.out.merged_fastq
    multiqc_html            = MULTIQC.out.html
    multiqc_data            = MULTIQC.out.data
    komplexity_out          = KOMPLEXITY.out.komplexity_out
    dedupe_out              = BBMAP_DEDUPE.out.dedupe_out
    read_counts             = read_counts_summary
    kraken2_nt_output       = KRAKEN2_NT.out.output
    kraken2_nt_report       = KRAKEN2_NT.out.report
    kraken2_org_output      = KRAKEN2_ORG.out.output
    kraken2_org_report      = KRAKEN2_ORG.out.report
    malt_rma6               = MALT.out.rma6
    malt_log                = MALT.out.log
    malt_taxa               = MALT_RMA2INFO.out.taxa.map { _sample, f -> f }
    malt_composition        = MALT_TAXA_MULTIQC.out.mqc
}

output {
    fastqc_forward_html                      { path 'fastqc';           mode 'copy' }
    fastqc_forward_zip                       { path 'fastqc';           mode 'copy' }
    fastqc_reverse_html                      { path 'fastqc';           mode 'copy' }
    fastqc_reverse_zip                       { path 'fastqc';           mode 'copy' }
    adapterremoval_collapsed_fastq           { path 'adapterremoval';   mode 'copy' }
    adapterremoval_collapsed_truncated_fastq { path 'adapterremoval';   mode 'copy' }
    adapterremoval_forward_fastq             { path 'adapterremoval';   mode 'copy' }
    adapterremoval_reverse_fastq             { path 'adapterremoval';   mode 'copy' }
    adapterremoval_singleton_fastq           { path 'adapterremoval';   mode 'copy' }
    adapterremoval_discarded                 { path 'adapterremoval';   mode 'copy' }
    adapterremoval_settings                  { path 'adapterremoval';   mode 'copy' }
    adapterremoval_merged_fastq              { path 'adapterremoval';   mode 'copy' }
    komplexity_out                           { path 'komplexity';       mode 'copy' }
    dedupe_out                               { path 'bbmap_dedupe';     mode 'copy' }
    read_counts                              { path 'read_counts';      mode 'copy' }
    multiqc_html                             { path 'multiqc';          mode 'copy' }
    multiqc_data                             { path 'multiqc';          mode 'copy' }
    kraken2_nt_output                        { path 'kraken2';          mode 'copy' }
    kraken2_nt_report                        { path 'kraken2';          mode 'copy' }
    kraken2_org_output                       { path 'kraken2';          mode 'copy' }
    kraken2_org_report                       { path 'kraken2';          mode 'copy' }
    malt_rma6                                { path 'malt';             mode 'copy' }
    malt_log                                 { path 'malt';             mode 'copy' }
    malt_taxa                                { path 'malt';             mode 'copy' }
    malt_composition                         { path 'malt';             mode 'copy' }
}
