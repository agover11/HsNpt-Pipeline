#!/usr/bin/env nextflow

//rough genotyping for one mouse and one chromosome: bcftools mpileup + call (default settings),
//then drop records with QUAL < 20 or INFO/DP above --bcftools_max_dp (the paper used 100, per donor).
process BCFTOOLS_CALL {
    label 'process_medium'
    conda 'envs/bcftools_env.yml'

    input:
    tuple val(meta), path(bam), path(bai), val(chrom), path(fasta), path(idx)

    output:
    tuple val(meta), val(chrom), path("${meta.id}.${chrom}.vcf.gz"), path("${meta.id}.${chrom}.vcf.gz.tbi"), emit: vcf

    script:
    // Male mice have one X: call chrX haploid for them
    def ploidy = (meta.sex == 'male' && chrom in ['chrX', 'X']) ? '--ploidy 1' : ''
    def depth_expr = params.bcftools_max_dp ? " || INFO/DP>${params.bcftools_max_dp}" : ''
    """
    bcftools mpileup -Ou -f $fasta -r $chrom $bam \\
      | bcftools call -mv ${ploidy} -Ou \\
      | bcftools view -e 'QUAL<20${depth_expr}' -Oz -o ${meta.id}.${chrom}.vcf.gz
    bcftools index -t ${meta.id}.${chrom}.vcf.gz
    """

    stub:
    """
    touch ${meta.id}.${chrom}.vcf.gz ${meta.id}.${chrom}.vcf.gz.tbi
    """

}