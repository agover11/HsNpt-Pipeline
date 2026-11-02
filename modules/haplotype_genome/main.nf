#!/usr/bin/env nextflow

//One haplotype (1 or 2) of one mouse: ALT alleles from the phased VCF substituted into the reference,
//plus the chain file describing the coordinate shifts
process HAPLOTYPE_GENOME {
    label 'process_low'
    conda 'envs/bcftools_env.yml'
    publishDir "${params.outdir}/haplotypes", mode:'copy', pattern: "*.{fa,chain}"

    input:
    tuple val(meta), val(hap), path(vcf), path(tbi), path(fasta), path(idx)

    output:
    tuple val(meta), val(hap), path("${meta.id}.hap${hap}.fa"), path("${meta.id}.hap${hap}.chain"), emit: genome

    script:
    """
    bcftools consensus -H $hap -s ${meta.id} -f $fasta -c ${meta.id}.hap${hap}.chain $vcf > ${meta.id}.hap${hap}.fa
    """

    stub:
    """
    touch ${meta.id}.hap${hap}.fa ${meta.id}.hap${hap}.chain
    """

}