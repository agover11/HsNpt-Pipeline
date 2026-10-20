#!/usr/bin/env nextflow

include { jmem } from '../functions.nf'

process MARKDUP {
    label 'process_high'
    conda 'envs/gatk_env.yml'
    publishDir params.outdir, mode:'copy', pattern: "*.metrics.txt"

    input:
    tuple val(meta), path(bam)

    output:
    tuple val(meta), path("${meta.id}.md.bam"), path("${meta.id}.md.bam.bai"), emit: bam
    path("${meta.id}.metrics.txt"), emit: metrics

    script:
    """
    gatk --java-options "-Xmx${jmem(task)}g" MarkDuplicates \\
        -I $bam 
        -O ${meta.id}.md.bam 
        -M ${meta.id}.metrics.txt
    samtools index ${meta.id}.md.bam
    """

    stub:
    """
    touch ${meta.id}.md.bam ${meta.id}.md.bam.bai ${meta.id}.metrics.txt
    """

}