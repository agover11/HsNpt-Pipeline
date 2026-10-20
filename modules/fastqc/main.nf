#!/usr/bin/env nextflow

process FASTQC {
    label 'process_single'
    conda 'envs/fastqc_env.yml'
    publishDir params.outdir, mode:'copy', pattern: "*_fastqc.{zip,html}"

    input:
    tuple val(meta), path(read1), path(read2)

    output:
    path("*_fastqc.{zip,html}"), emit: reports

    script:
    """
    fastqc -t ${task.cpus} $read1 $read2
    """

    stub:
    """
    touch ${meta.id}_R1_fastqc.zip ${meta.id}_R1_fastqc.html
    """

}