#!/usr/bin/env nextflow

process VCF_STATS {
    label 'process_single'
    conda 'envs/bcftools_env.yml'
    publishDir params.outdir, mode:'copy'

    input:
    tuple path(vcf), path(tbi)

    output:
    path("cohort.bcftools_stats.txt"), emit: stats
    path("cohort.snp_count.txt")
    path("cohort.indel_count.txt")
    path("cohort.variants.bed")

    script:
    """
    bcftools stats $vcf > cohort.bcftools_stats.txt
    bcftools view -v snps $vcf | bcftools query -f '.\\n' | wc -l > cohort.snp_count.txt
    bcftools view -v indels $vcf | bcftools query -f '.\\n' | wc -l > cohort.indel_count.txt
    bcftools query -f '%CHROM\\t%POS0\\t%END\\t%ID\\n' $vcf > cohort.variants.bed
    """

    stub:
    """
    touch cohort.bcftools_stats.txt cohort.snp_count.txt cohort.indel_count.txt cohort.variants.bed
    """

}