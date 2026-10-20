#!/usr/bin/env nextflow

include { jmem } from '../functions.nf'

process HAPLOTYPECALLER {
    label 'process_high'
    conda 'envs/gatk_env.yml'

    input:
    tuple val(meta), path(bam), path(bai), val(chrom), path(fasta), path(idx), path(dict)

    output:
    tuple val(chrom), path("${meta.id}.${chrom}.g.vcf.gz"), path("${meta.id}.${chrom}.g.vcf.gz.tbi"), emit: gvcf

    script:
    """
    gatk --java-options "-Xmx${jmem(task)}g" HaplotypeCaller \\
         -R $fasta 
         -I $bam 
         -L $chrom -ERC GVCF 
         -O ${meta.id}.${chrom}.g.vcf.gz
    """

    stub:
    """
    touch ${meta.id}.${chrom}.g.vcf.gz ${meta.id}.${chrom}.g.vcf.gz.tbi
    """

}