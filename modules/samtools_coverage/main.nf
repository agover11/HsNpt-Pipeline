#!/usr/bin/env nextflow

// Mean depth per chromosome: this answers the high vs low coverage question
process SAMTOOLS_COVERAGE {
    label 'process_single'
    conda 'envs/samtools_env.yml'
    publishDir params.outdir, mode:'copy'

    input:
    tuple val(meta), path(bam), path(bai)

    output:
    path("${meta.id}.coverage.txt"), emit: coverage

    script:
    """
    samtools coverage $bam > ${meta.id}.coverage.txt
    """

    stub:
    """
    touch ${meta.id}.coverage.txt
    """

}