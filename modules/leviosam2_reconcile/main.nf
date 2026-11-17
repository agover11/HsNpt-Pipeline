#!/usr/bin/env nextflow

// Keep the best lifted alignment per read (as in the paper), then mark duplicates.
process LEVIOSAM2_RECONCILE {
    label 'process_medium'
    conda 'envs/leviosam2_env.yml'
    publishDir "${params.outdir}/lifted", mode:'copy', pattern: "*.mm10.bam*"

    input:
    tuple val(meta), path(bams)

    output:
    tuple val(meta), path("${meta.id}.mm10.bam"), path("${meta.id}.mm10.bam.bai"), emit: bam

    script:
    // one -s label:file pair per haplotype BAM (label = hap1 / hap2)
    def inputs = bams.collect { b -> "-s ${(b.name =~ /\.(hap\d)\./)[0][1]}:${b}" }.join(' ')
    """
    leviosam2 reconcile ${inputs} -o ${meta.id}.reconciled.bam
    # mark duplicates on the final alignments
    samtools sort -n -@ ${task.cpus} -u ${meta.id}.reconciled.bam \\
      | samtools fixmate -m -@ ${task.cpus} -u - - \\
      | samtools sort -@ ${task.cpus} -u - \\
      | samtools markdup -@ ${task.cpus} -f ${meta.id}.mm10.markdup_stats.txt - ${meta.id}.mm10.bam
    samtools index ${meta.id}.mm10.bam
    """

    stub:
    """
    touch ${meta.id}.mm10.bam ${meta.id}.mm10.bam.bai
    """

}