#!/usr/bin/env nextflow

process CONCAT_VCF {
    label 'process_medium'
    conda 'envs/bcftools_env.yml'

    input:
    path vcfs
    path tbis

    output:
    tuple path("cohort.raw.vcf.gz"), path("cohort.raw.vcf.gz.tbi"), emit: vcf

    script:
    """
    bcftools concat -Oz -o cohort.raw.vcf.gz $vcfs
    bcftools index -t cohort.raw.vcf.gz
    """

    stub:
    """
    touch cohort.raw.vcf.gz cohort.raw.vcf.gz.tbi
    """

}