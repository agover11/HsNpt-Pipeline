#!/usr/bin/env nextflow

process MARKDUP {
    label 'process_high'
    conda 'envs/samtools_env.yml'
    publishDir params.outdir, mode:'copy', pattern: "*.markdup_stats.txt"

    input:
    tuple val(meta), path(bam)

    output:
    tuple val(meta), path("${meta.id}.md.bam"), path("${meta.id}.md.bam.bai"), emit: bam
    path("${meta.id}.markdup_stats.txt"), emit: metrics

    script:
    """
    samtools sort -n -@ ${task.cpus} -u $bam \\
      | samtools fixmate -m -@ ${task.cpus} -u - - \\
      | samtools sort -@ ${task.cpus} -u - \\
      | samtools markdup -@ ${task.cpus} -f ${meta.id}.markdup_stats.txt - ${meta.id}.md.bam
    samtools index ${meta.id}.md.bam
    """

    stub:
    """
    touch ${meta.id}.md.bam ${meta.id}.md.bam.bai ${meta.id}.markdup_stats.txt
    """

}