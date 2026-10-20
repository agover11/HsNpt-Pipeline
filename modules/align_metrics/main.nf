#!/usr/bin/env nextflow

include { jmem } from '../functions.nf'

process ALIGN_METRICS {
    label 'process_medium'
    conda 'envs/align_metrics_env.yml'
    publishDir params.outdir, mode:'copy'

    input:
    tuple val(meta), path(bam), path(bai), path(fasta), path(idx), path(dict)

    output:
    path("${meta.id}.alignment_summary.txt"), emit: summary
    path("${meta.id}.insert_size_metrics.txt"), emit: insert
    path("${meta.id}.insert_size_histogram.pdf")

    script:
    """
    gatk --java-options "-Xmx${jmem(task)}g" CollectAlignmentSummaryMetrics \\
        -R $fasta 
        -I $bam 
        -O ${meta.id}.alignment_summary.txt
    gatk --java-options "-Xmx${jmem(task)}g" CollectInsertSizeMetrics \\
        -I $bam 
        -O ${meta.id}.insert_size_metrics.txt 
        -H ${meta.id}.insert_size_histogram.pdf
    """

    stub:
    """
    touch ${meta.id}.alignment_summary.txt ${meta.id}.insert_size_metrics.txt ${meta.id}.insert_size_histogram.pdf
    """

}