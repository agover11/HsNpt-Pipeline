#!/usr/bin/env nextflow

process BWA_MEM {
    label 'process_high'
    conda 'envs/bwa_env.yml'

    input:
    tuple val(meta), path(read1), path(read2), path(fasta), path(idx), path(dict)

    output:
    tuple val(meta), path("${meta.id}.sorted.bam"), emit: bam

    script:
    def rg = "@RG\\tID:${meta.flowcell}.${meta.id}\\tSM:${meta.id}\\tPL:ILLUMINA\\tLB:${meta.id}_lib"
    """
    bwa mem -t ${task.cpus} -M -R '${rg}' $fasta $read1 $read2 \\
      | samtools sort -@ ${task.cpus} -o ${meta.id}.sorted.bam -
    samtools index ${meta.id}.sorted.bam
    """

    stub:
    """
    touch ${meta.id}.sorted.bam
    """

}