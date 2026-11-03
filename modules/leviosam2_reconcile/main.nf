#!/usr/bin/env nextflow

//Keep the best of the two lifted alignments for each read (mapping quality, alignment score)
//the leviosam2 reconcile flags below are a placeholder, make sure to check `leviosam2 reconcile -h`
process LEVIOSAM2_RECONCILE {
    label 'process_medium'
    conda 'envs/leviosam2_env.yml'
    publishDir "${params.outdir}/lifted", mode:'copy', pattern: "*.mm10.bam*"

    input:
    tuple val(meta), path(bams)

    output:
    tuple val(meta), path("${meta.id}.mm10.bam"), path("${meta.id}.mm10.bam.bai"), emit: bam

    script:
    """
    leviosam2 reconcile ${bams} -o ${meta.id}.reconciled.bam
    samtools sort -@ ${task.cpus} -o ${meta.id}.mm10.bam ${meta.id}.reconciled.bam
    samtools index ${meta.id}.mm10.bam
    """

    stub:
    """
    touch ${meta.id}.mm10.bam ${meta.id}.mm10.bam.bai
    """

}