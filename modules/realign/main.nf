#!/usr/bin/env nextflow

// BWA-MEM alignment of the full read set to one haplotype genome of one mouse
process REALIGN {
    label 'process_high'
    conda 'envs/bwa_env.yml'

    input:
    tuple val(meta), val(hap), path(read1), path(read2), path(genome), path(chain)

    output:
    tuple val(meta), val(hap), path("${meta.id}.hap${hap}.bam"), path(chain), emit: bam

    script:
    def rg = "@RG\\tID:${meta.flowcell}.${meta.id}\\tSM:${meta.id}\\tPL:ILLUMINA\\tLB:${meta.id}_lib"
    """
    bwa index $genome
    bwa mem -t ${task.cpus} -M -R '${rg}' $genome $read1 $read2 \\
      | samtools sort -@ ${task.cpus} -o ${meta.id}.hap${hap}.bam -
    samtools index ${meta.id}.hap${hap}.bam
    """

    stub:
    """
    touch ${meta.id}.hap${hap}.bam
    """

}