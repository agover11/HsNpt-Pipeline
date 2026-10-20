#!/usr/bin/env nextflow

include { jmem } from '../functions.nf'

// Base quality score recalibration with mouse known sites
process BQSR {
    label 'process_high'
    conda 'envs/gatk_env.yml'
    publishDir params.outdir, mode:'copy', pattern: "*.{bam,bai}"

    input:
    tuple val(meta), path(bam), path(bai), path(fasta), path(idx), path(dict), path(known), path(known_idx)

    output:
    tuple val(meta), path("${meta.id}.recal.bam"), path("${meta.id}.recal.bam.bai"), emit: bam

    script:
    def ks = known.collect { "--known-sites ${it}" }.join(' ')
    """
    gatk --java-options "-Xmx${jmem(task)}g" BaseRecalibrator \\
        -I $bam 
        -R $fasta ${ks} 
        -O ${meta.id}.recal_data.table
    gatk --java-options "-Xmx${jmem(task)}g" ApplyBQSR \\
        -I $bam 
        -R $fasta --bqsr-recal-file ${meta.id}.recal_data.table 
        -O ${meta.id}.recal.bam
    samtools index ${meta.id}.recal.bam
    """

    stub:
    """
    touch ${meta.id}.recal.bam ${meta.id}.recal.bam.bai
    """

}