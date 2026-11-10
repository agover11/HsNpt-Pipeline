#!/usr/bin/env nextflow

// Combine the per-strain founder VCFs (Mouse Genomes Project style) into one phased founder VCF for Beagle.
// Files are grouped by strain from the start of the file name (A_J.mgp.v5.snps...vcf.gz and A_J.mgp.v5.indels...vcf.gz).
// Per strain: join the SNP and indel files, keep PASS sites where the strain is homozygous (the founders are inbred,
// so heterozygous calls are errors), and drop everything except GT. MGP lists only sites that differ from the
// reference, so merge -0 treats a missing site as reference. The reference strain has no file and is added as all-reference.
process FOUNDER_MERGE {
    label 'process_medium'
    conda 'envs/bcftools_env.yml'
    publishDir "${params.outdir}/founder", mode:'copy'

    input:
    path(vcfs)   // every per-strain VCF and its .tbi

    output:
    tuple path("founders.vcf.gz"), path("founders.vcf.gz.tbi"), emit: vcf

    script:
    def add_ref = params.founder_ref_sample ? "awk -v ref=${params.founder_ref_sample} 'BEGIN{OFS=\"\\t\"} /^##/{print;next} /^#CHROM/{print \$0,ref;next} {print \$0,\"0/0\"}'" : "cat"
    def rename = params.founder_rename_chrs ? "bcftools annotate --rename-chrs ${params.founder_rename_chrs} -Ov" : "cat"
    """
    mkdir strains
    for s in \$(ls *.vcf.gz | sed 's/\\..*//' | sort -u); do
      bcftools concat -a -Ou \${s}.*.vcf.gz \\
        | bcftools view -f PASS,. -i 'GT="hom"' -Ou \\
        | bcftools annotate -x INFO,^FORMAT/GT -Oz -o strains/\${s}.vcf.gz
      bcftools index -t strains/\${s}.vcf.gz
    done
    bcftools merge -0 -Ov strains/*.vcf.gz \\
      | ${add_ref} \\
      | ${rename} \\
      | bcftools +setGT -Oz -o founders.vcf.gz -- -t a -n p
    bcftools index -t founders.vcf.gz
    """

    stub:
    """
    touch founders.vcf.gz founders.vcf.gz.tbi
    """

}