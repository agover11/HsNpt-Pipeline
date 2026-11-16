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
    # reconcile compares the two haplotype BAMs record by record, so both need the same records in the same (read name) order.
    # Secondary and supplementary alignments (flags 256 and 2048) differ between haplotypes, so keep primary records only
    # (DeepVariant ignores secondary and supplementary alignments by default anyway).
    samtools view -b -F 0x900 -@ ${task.cpus} ${meta.id}.hap${hap}.lift.bam \\
    | samtools sort -n -@ ${task.cpus} -o ${meta.id}.hap${hap}.lifted.bam -
    """

    stub:
    """
    touch ${meta.id}.hap${hap}.lifted.bam
    """

}