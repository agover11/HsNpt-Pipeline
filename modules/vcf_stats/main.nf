#!/usr/bin/env nextflow

process VCF_STATS {
    label 'process_single'
    conda 'envs/bcftools_env.yml'
    publishDir "${params.outdir}/vcf_stats", mode:'copy'

    input:
    tuple val(meta), path(vcf), path(tbi)

    output:
    path("${meta.id}.bcftools_stats.txt"), emit: stats
    path("${meta.id}.snp_count.txt")
    path("${meta.id}.indel_count.txt")
    path("${meta.id}.variants.bed")

    script:
    """
    bcftools stats $vcf > ${meta.id}.bcftools_stats.txt
    bcftools view -v snps $vcf | bcftools query -f '.\\n' | wc -l > ${meta.id}.snp_count.txt
    bcftools view -v indels $vcf | bcftools query -f '.\\n' | wc -l > ${meta.id}.indel_count.txt
    bcftools query -f '%CHROM\\t%POS0\\t%END\\t%ID\\n' $vcf > ${meta.id}.variants.bed
    """

    stub:
    """
    touch ${meta.id}.bcftools_stats.txt ${meta.id}.snp_count.txt ${meta.id}.indel_count.txt ${meta.id}.variants.bed
    """

}