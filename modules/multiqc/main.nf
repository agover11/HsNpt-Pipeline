#!/usr/bin/env nextflow

process MULTIQC {
    label 'process_single'
    conda 'envs/multiqc_env.yml'
    publishDir params.outdir, mode:'copy'

    input:
    path files

    output:
    path("multiqc_report.html"), emit: report

    script:
    """
    multiqc .
    """

    stub:
    """
    touch multiqc_report.html
    """

}