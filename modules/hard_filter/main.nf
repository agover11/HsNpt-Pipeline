#!/usr/bin/env nextflow

// Hard filters instead of VQSR: VQSR needs truth/training sets that do not exist for mouse in the human GATK bundle.
// Thresholds below are GATK generic defaults, not tuned for mouse: review QD/FS/MQ distributions first.
process HARD_FILTER {
    label 'process_medium'
    conda 'envs/gatk_env.yml'
    publishDir params.outdir, mode:'copy'

    input:
    tuple path(vcf), path(tbi)
    tuple path(fasta), path(idx), path(dict)

    output:
    tuple path("cohort.filtered.vcf.gz"), path("cohort.filtered.vcf.gz.tbi"), emit: vcf

    script:
    """
    gatk SelectVariants -R $fasta -V $vcf --select-type-to-include SNP -O snps.vcf.gz
    gatk VariantFiltration -R $fasta -V snps.vcf.gz -O snps.f.vcf.gz \\
        --filter-name QD2 --filter-expression "QD < 2.0" \\
        --filter-name FS60 --filter-expression "FS > 60.0" \\
        --filter-name MQ40 --filter-expression "MQ < 40.0" \\
        --filter-name MQRS --filter-expression "MQRankSum < -12.5" \\
        --filter-name RPRS --filter-expression "ReadPosRankSum < -8.0" \\
        --filter-name SOR3 --filter-expression "SOR > 3.0"

    gatk SelectVariants -R $fasta -V $vcf --select-type-to-include INDEL --select-type-to-include MIXED -O indels.vcf.gz
    gatk VariantFiltration -R $fasta -V indels.vcf.gz -O indels.f.vcf.gz \\
        --filter-name QD2 --filter-expression "QD < 2.0" \\
        --filter-name FS200 --filter-expression "FS > 200.0" \\
        --filter-name RPRS --filter-expression "ReadPosRankSum < -20.0"

    gatk MergeVcfs -I snps.f.vcf.gz -I indels.f.vcf.gz -O cohort.filtered.vcf.gz
    """

    stub:
    """
    touch cohort.filtered.vcf.gz cohort.filtered.vcf.gz.tbi
    """

}