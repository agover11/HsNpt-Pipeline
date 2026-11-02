#!/usr/bin/env nextflow

//Alignment summary and insert size (samtools stats) and flagstat
process SAMTOOLS_STATS {
    label 'process_low'
    conda 'envs/samtools_env.yml'
    publishDir params.outdir, mode:'copy'

    input:
    tuple val(meta), path(bam), path(bai)

    output:
    path("${meta.id}.stats.txt"), emit: stats
    path("${meta.id}.flagstat.txt"), emit: flagstat

    script:
    """
    samtools stats -@ ${task.cpus} $bam > ${meta.id}.stats.txt
    samtools flagstat -@ ${task.cpus} $bam > ${meta.id}.flagstat.txt
    """

    stub:
    """
    touch ${meta.id}.stats.txt ${meta.id}.flagstat.txt
    """

}