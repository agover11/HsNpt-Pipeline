#!/usr/bin/env nextflow

include { jmem } from '../functions.nf'

process GENOTYPE_CHROM {
    label 'process_high'
    conda 'envs/gatk_env.yml'

    input:
    tuple val(chrom), path(gvcfs), path(tbis), path(fasta), path(idx), path(dict)

    output:
    tuple val(chrom), path("${chrom}.vcf.gz"), path("${chrom}.vcf.gz.tbi"), emit: vcf

    script:
    def vs = gvcfs.collect { "-V ${it}" }.join(' ')
    """
    gatk --java-options "-Xmx${jmem(task)}g" GenomicsDBImport ${vs} -L $chrom \\
         --genomicsdb-workspace-path db_${chrom} --reader-threads ${task.cpus}
    gatk --java-options "-Xmx${jmem(task)}g" GenotypeGVCFs -R $fasta -V gendb://db_${chrom} -O ${chrom}.vcf.gz
    """

    stub:
    """
    touch ${chrom}.vcf.gz ${chrom}.vcf.gz.tbi
    """

}