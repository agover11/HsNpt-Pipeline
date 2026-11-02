#!/usr/bin/env nextflow
include { jmem } from '../functions.nf'

// Phase and impute one mouse's rough genotypes on one chromosome against the founder VCF (default parameters)
process BEAGLE_PHASE {
    label 'process_high'
    conda 'envs/beagle_env.yml'

    input:
    tuple val(meta), val(chrom), path(vcf), path(tbi)
    tuple path(founder_vcf), path(founder_tbi)
    path genetic_map

    output:
    tuple val(meta), val(chrom), path("${meta.id}.${chrom}.phased.vcf.gz"), path("${meta.id}.${chrom}.phased.vcf.gz.tbi"), emit: vcf

    script:
    def map_arg = genetic_map ? "map=${genetic_map}" : ''
    """
    beagle -Xmx${jmem(task)}g gt=$vcf ref=$founder_vcf chrom=$chrom out=${meta.id}.${chrom}.phased \\
      nthreads=${task.cpus} $map_arg
    bcftools index -t ${meta.id}.${chrom}.phased.vcf.gz
    """

    stub:
    """
    touch ${meta.id}.${chrom}.phased.vcf.gz ${meta.id}.${chrom}.phased.vcf.gz.tbi
    """

}