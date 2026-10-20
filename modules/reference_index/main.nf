#!/usr/bin/env nextflow

process REFERENCE_INDEX {
    label 'process_medium'
    conda 'envs/reference_index_env.yml'

    input:
    path fasta

    output:
    tuple path(fasta), path("${fasta}.*"), path("${fasta.baseName}.dict"), emit: ref

    script:
    """
    bwa index $fasta
    samtools faidx $fasta
    gatk CreateSequenceDictionary -R $fasta -O ${fasta.baseName}.dict
    """

    stub:
    """
    touch ${fasta}.amb ${fasta}.ann ${fasta}.bwt ${fasta}.pac ${fasta}.sa ${fasta}.fai
    touch ${fasta.baseName}.dict
    """

}