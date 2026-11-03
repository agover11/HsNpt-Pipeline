#!/usr/bin/env nextflow

//final variant calls from the reconciled mm10 alignments with settings from the paper
//reminder to self: DeepVariant ships as a container (no conda env here) so run with -profile docker or singularity
process DEEPVARIANT {
    label 'process_high'
    container 'docker.io/google/deepvariant:1.5.0'
    publishDir "${params.outdir}/deepvariant", mode:'copy'

    input:
    tuple val(meta), path(bam), path(bai), path(fasta), path(idx)

    output:
    tuple val(meta), path("${meta.id}.deepvariant.vcf.gz"), path("${meta.id}.deepvariant.vcf.gz.tbi"), emit: vcf

    script:
    """
    /opt/deepvariant/bin/run_deepvariant \\
      --model_type=WGS \\
      --ref=$fasta \\
      --reads=$bam \\
      --output_vcf=${meta.id}.deepvariant.vcf.gz \\
      --num_shards=${task.cpus} \\
      --make_examples_extra_args="min_mapping_quality=1,keep_legacy_allele_counter_behavior=true,normalize_reads=true"
    """

    stub:
    """
    touch ${meta.id}.deepvariant.vcf.gz ${meta.id}.deepvariant.vcf.gz.tbi
    """

}