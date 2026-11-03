#!/usr/bin/env nextflow

//Lift one haplotype's alignments back to mm10 coordinates using the bcftools consensus chain
//bcftools writes the chain as reference -> haplotype; LevioSAM2 needs the reverse, so it is swapped first
process LEVIOSAM2_LIFT {
    label 'process_medium'
    conda 'envs/leviosam2_env.yml'

    input:
    tuple val(meta), val(hap), path(bam), path(chain), path(fasta), path(idx)

    output:
    tuple val(meta), val(hap), path("${meta.id}.hap${hap}.lifted.bam"), emit: bam

    script:
    """
    chainSwap $chain ${meta.id}.hap${hap}.swapped.chain
    leviosam2 index -c ${meta.id}.hap${hap}.swapped.chain -p ${meta.id}.hap${hap} -F ${fasta}.fai
    leviosam2 lift -C ${meta.id}.hap${hap}.clft -a $bam -p ${meta.id}.hap${hap}.lift -O bam -t ${task.cpus} -m -f $fasta
    # reconcile needs both haplotype BAMs in the same (read name) order
    samtools sort -n -@ ${task.cpus} -o ${meta.id}.hap${hap}.lifted.bam ${meta.id}.hap${hap}.lift.bam
    """

    stub:
    """
    touch ${meta.id}.hap${hap}.lifted.bam
    """

}