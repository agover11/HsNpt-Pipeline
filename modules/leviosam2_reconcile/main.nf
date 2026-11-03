#!/usr/bin/env nextflow

//Keep the best of the two lifted alignments for each read (mapping quality, alignment score)
process LEVIOSAM2_RECONCILE {
    label 'process_medium'
    conda 'envs/leviosam2_env.yml'
    publishDir "${params.outdir}/lifted", mode:'copy', pattern: "*.mm10.bam*"

    input:
    tuple val(meta), path(bams)

    output:
    tuple val(meta), path("${meta.id}.mm10.bam"), path("${meta.id}.mm10.bam.bai"), emit: bam

    script:
    // each input is passed as -s label:file, with the label (hap1/hap2) taken from the file name
    def inputs = bams.collect { b -> "-s ${(b.name =~ /\.(hap\d)\./)[0][1]}:${b}" }.join(' ')
    """
    leviosam2 reconcile ${inputs} -o ${meta.id}.reconciled.bam
    samtools sort -@ ${task.cpus} -o ${meta.id}.mm10.bam ${meta.id}.reconciled.bam
    samtools index ${meta.id}.mm10.bam
    """

    stub:
    """
    touch ${meta.id}.mm10.bam ${meta.id}.mm10.bam.bai
    """

}