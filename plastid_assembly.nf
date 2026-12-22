#!/usr/bin/env nextflow

include { GETORGANELLE } from './modules/getorganelle.nf'

/*
 * Assembles the plastid genome of each sample with GetOrganelle from the deduplicated reads
 * of the main pipeline. The seed and gene files are built by 10_go_fetch.sh.
 * The annotation is done manually (online) from the assembled fasta.
 */

workflow {

    main:

    // One tuple per sample: the sample name is the file name without "_dedup.fq.gz"
    reads_ch = channel.fromPath("${params.dedup_dir}/*_dedup.fq.gz")
            .map { reads -> tuple(reads.name.replace('_dedup.fq.gz', ''), reads) }

    seed = file("${params.go_fetch_dir}/seed.fasta", checkIfExists: true)
    genes = file("${params.go_fetch_dir}/gene.fasta", checkIfExists: true)

    GETORGANELLE(reads_ch, seed, genes)

    publish:
    getorganelle = GETORGANELLE.out.results.map { _sample, dir -> dir }
}

output {
    getorganelle { path 'plastid/getorganelle'; mode 'copy' }
}
