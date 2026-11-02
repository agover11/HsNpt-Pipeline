#!/usr/bin/env nextflow

process REFERENCE_INDEX {
    label 'process_medium'
    conda 'envs/reference_index_env.yml'

    input:
    path fasta

    output:
    tuple path(fasta), path("${fasta}.*"), emit: ref

    script:
    """
    bwa index $fasta
    samtools faidx $fasta
    """

    stub:
    """
    touch ${fasta}.amb ${fasta}.ann ${fasta}.bwt ${fasta}.pac ${fasta}.sa ${fasta}.fai
    """

}