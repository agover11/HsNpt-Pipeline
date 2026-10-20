#!/usr/bin/env nextflow

// Adapter trimming, bases below Q20 trimmed, reads shorter than 50 bp dropped (tutorial settings)
process TRIM_GALORE {
    label 'process_medium'
    conda 'envs/trim_galore_env.yml'
    publishDir params.outdir, mode:'copy', pattern: "*trimming_report.txt"

    input:
    tuple val(meta), path(read1), path(read2)

    output:
    tuple val(meta), path("${meta.id}_val_1.fq.gz"), path("${meta.id}_val_2.fq.gz"), emit: reads
    path("*trimming_report.txt"), emit: reports

    script:
    """
    trim_galore --paired --quality 20 --length 50 --fastqc \\
        --cores ${Math.min(task.cpus, 4)} --basename ${meta.id} $read1 $read2
    """

    stub:
    """
    touch ${meta.id}_val_1.fq.gz ${meta.id}_val_2.fq.gz ${meta.id}_R1_trimming_report.txt
    """

}