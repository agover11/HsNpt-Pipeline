#!/usr/bin/env nextflow

// Coverage track for genome browsers (tutorial Step 11 on ngs101)
process BEDTOOLS_GENOMECOV {
    label 'process_single'
    conda 'envs/bedtools_env.yml'
    publishDir params.outdir, mode:'copy'

    input:
    tuple val(meta), path(bam), path(bai)

    output:
    path("${meta.id}.coverage.bedgraph.gz"), emit: bedgraph

    script:
    """
    bedtools genomecov -ibam $bam -bg | gzip > ${meta.id}.coverage.bedgraph.gz
    """

    stub:
    """
    touch ${meta.id}.coverage.bedgraph.gz
    """

}