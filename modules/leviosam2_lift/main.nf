#!/usr/bin/env nextflow

//Lift one haplotype's alignments back to mm10 coordinates using the bcftools consensus chain
process LEVIOSAM2_LIFT {
    label 'process_medium'
    conda 'envs/leviosam2_env.yml'

    input:
    tuple val(meta), val(hap), path(bam), path(chain), path(fasta), path(idx)

    output:
    tuple val(meta), val(hap), path("${meta.id}.hap${hap}.lifted.bam"), emit: bam

    script:
    """
    leviosam2 index -c $chain -p ${meta.id}.hap${hap} -F ${fasta}.fai
    leviosam2 lift -C ${meta.id}.hap${hap}.clft -a $bam -p ${meta.id}.hap${hap}.lift -O bam -t ${task.cpus}
    samtools sort -@ ${task.cpus} -o ${meta.id}.hap${hap}.lifted.bam ${meta.id}.hap${hap}.lift.bam
    """

    stub:
    """
    touch ${meta.id}.hap${hap}.lifted.bam
    """

}