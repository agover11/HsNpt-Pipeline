#!/usr/bin/env nextflow

//Join one mouse's phased chromosomes into a single VCF
process CONCAT_VCF {
    label 'process_low'
    conda 'envs/bcftools_env.yml'
    publishDir "${params.outdir}/phased", mode:'copy'

    input:
    tuple val(meta), path(vcfs), path(tbis)

    output:
    tuple val(meta), path("${meta.id}.phased.vcf.gz"), path("${meta.id}.phased.vcf.gz.tbi"), emit: vcf

    script:
    """
    bcftools concat -Oz -o ${meta.id}.phased.vcf.gz $vcfs
    bcftools index -t ${meta.id}.phased.vcf.gz
    """

    stub:
    """
    touch ${meta.id}.phased.vcf.gz ${meta.id}.phased.vcf.gz.tbi
    """

}