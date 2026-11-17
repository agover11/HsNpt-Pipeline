#!/usr/bin/env nextflow

// Merge per-strain founder VCFs (MGP style) into one phased founder VCF for Beagle.
// Per strain: join SNP + indel files, keep PASS homozygous sites (inbred strains), keep only GT.
// Sites that fail in any strain are dropped for all strains (merge -0 would read them as reference).
// The reference strain has no file and is added as all-reference.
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
      bcftools concat -a -Ob -o strains/\${s}.all.bcf \${s}.*.vcf.gz
      bcftools view -f PASS,. -i 'GT="hom"' -Ou strains/\${s}.all.bcf \\
        | bcftools annotate -x INFO,^FORMAT/GT -Oz -o strains/\${s}.vcf.gz
      bcftools index -t strains/\${s}.vcf.gz
      # untrusted sites: not PASS or not homozygous
      bcftools query -f '%CHROM\\t%POS\\n' -e '(FILTER="PASS" || FILTER=".") && GT="hom"' strains/\${s}.all.bcf
    done | sort -u > bad_sites.tsv
    echo "Founder sites dropped: \$(wc -l < bad_sites.tsv)"
    if [ -s bad_sites.tsv ]; then drop="bcftools view -T ^bad_sites.tsv -Ov"; else drop="cat"; fi
    bcftools merge -0 -Ov strains/*.vcf.gz \\
      | \$drop \\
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