#!/usr/bin/env nextflow

include { jmem } from '../functions.nf'

// Functional annotation with SnpEff (tutorial Step 9) and a readable table (VariantsToTable).
// Needs a mouse SnpEff database name via --snpeff_db.
process SNPEFF {
    label 'process_high'
    conda 'envs/snpeff_env.yml'
    publishDir params.outdir, mode:'copy'

    input:
    tuple path(vcf), path(tbi)
    val db

    output:
    path("cohort.annotated.vcf.gz"), emit: vcf
    path("cohort.snpeff_stats.html"), emit: stats
    path("cohort.variants_table.tsv"), emit: table

    script:
    """
    snpEff -Xmx${jmem(task)}g ann -stats cohort.snpeff_stats.html $db $vcf > cohort.annotated.vcf
    gatk VariantsToTable -V cohort.annotated.vcf \\
        -F CHROM -F POS -F REF -F ALT -F QUAL -F ANN -O cohort.variants_table.tsv
    bgzip cohort.annotated.vcf
    """

    stub:
    """
    touch cohort.annotated.vcf.gz cohort.snpeff_stats.html cohort.variants_table.tsv
    """

}