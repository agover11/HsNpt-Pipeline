#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

include {FASTQC} from './modules/fastqc'
include {TRIM_GALORE} from './modules/trim_galore'
include {REFERENCE_INDEX} from './modules/reference_index'
include {BWA_MEM} from './modules/bwa_mem'
include {MARKDUP} from './modules/markdup'
include {SAMTOOLS_STATS} from './modules/samtools_stats'
include {SAMTOOLS_COVERAGE} from './modules/samtools_coverage'
include {BEDTOOLS_GENOMECOV} from './modules/bedtools_genomecov'
include {CONCAT_VCF} from './modules/concat_vcf'
include {BCFTOOLS_CALL} from './modules/bcftools_call'
include {VCF_STATS} from './modules/vcf_stats'
include {FOUNDER_MERGE} from './modules/founder_merge'
include {BEAGLE_PHASE} from './modules/beagle_phase'
include {HAPLOTYPE_GENOME} from './modules/haplotype_genome'
include {REALIGN} from './modules/realign'
include {LEVIOSAM2_LIFT} from './modules/leviosam2_lift'
include {LEVIOSAM2_RECONCILE} from './modules/leviosam2_reconcile'
include {DEEPVARIANT} from './modules/deepvariant'
include {MULTIQC} from './modules/multiqc'

workflow {

    // Make a channel with the paired FASTQs for each DNA sample in the sheet
    Channel.fromPath(params.samplesheet)
    | splitCsv(header: true)
    | filter { it.data_type == 'DNA' }
    | map { row ->
        def meta = [id: row.sample_id, sex: row.sex, exposure: row.exposure, flowcell: row.flowcell]
        def f1 = row.fastq_1.startsWith('/') ? row.fastq_1 : "${params.fastq_dir}/${row.fastq_1}"
        def f2 = row.fastq_2.startsWith('/') ? row.fastq_2 : "${params.fastq_dir}/${row.fastq_2}"
        tuple(meta, file(f1, checkIfExists: true), file(f2, checkIfExists: true))
    }
    | set { reads_ch }

    // Index the reference (bwa index, samtools faidx)
    REFERENCE_INDEX(file(params.ref_fasta, checkIfExists: true))
    ref = REFERENCE_INDEX.out.ref

    // QC and trimming of the raw reads
    FASTQC(reads_ch)
    TRIM_GALORE(reads_ch)

    // Align the trimmed reads to the reference
    BWA_MEM(TRIM_GALORE.out.reads.combine(ref))

    // Mark duplicates (samtools)
    MARKDUP(BWA_MEM.out.bam)

    // Alignment QC and coverage (coverage tells us high vs low depth)
    calling_bam = MARKDUP.out.bam
    SAMTOOLS_STATS(calling_bam)
    SAMTOOLS_COVERAGE(calling_bam)
    BEDTOOLS_GENOMECOV(calling_bam)

    // Rough genotyping as in the impute-first paper: bcftools mpileup + call, per mouse and chromosome
    calling_bam
    | combine(Channel.fromList(params.chroms))
    | combine(ref)
    | set { bcf_in_ch }
    BCFTOOLS_CALL(bcf_in_ch)

    // Founder panel: one ready-made VCF (--founder_vcf), or per-strain VCFs merged here, given as a glob (--founder_vcfs)
    // or as a text file listing one path or URL per line (--founder_vcf_list)
    if (params.founder_vcf_list) {
        Channel.fromPath(params.founder_vcf_list, checkIfExists: true)
        | splitText { it.trim() }
        | filter { it && !it.startsWith('#') }
        | flatMap { vcf -> [file(vcf, checkIfExists: true), file("${vcf}.tbi", checkIfExists: true)] }
        | collect
        | FOUNDER_MERGE
        founder_ch = FOUNDER_MERGE.out.vcf.first()
    } else if (params.founder_vcfs) {
        Channel.fromPath(params.founder_vcfs, checkIfExists: true)
        | flatMap { vcf -> [vcf, file("${vcf}.tbi", checkIfExists: true)] }
        | collect
        | FOUNDER_MERGE
        founder_ch = FOUNDER_MERGE.out.vcf.first()
    } else {
        founder_ch = Channel.value(tuple(file(params.founder_vcf, checkIfExists: true), file("${params.founder_vcf}.tbi", checkIfExists: true)))
    }

    // Phase and impute each mouse and chromosome against the founder VCF (Beagle)
    map_ch = params.genetic_map ? Channel.value(file(params.genetic_map, checkIfExists: true)) : Channel.value([])
    BEAGLE_PHASE(BCFTOOLS_CALL.out.vcf, founder_ch, map_ch)

    // Join each mouse's chromosomes (in params.chroms order) into one phased VCF
    BEAGLE_PHASE.out.vcf
    | map { meta, chrom, vcf, tbi -> tuple(meta.id, meta, chrom, vcf, tbi) }
    | groupTuple(by: 0, size: params.chroms.size())
    | map { id, metas, chroms, vcfs, tbis ->
        def order = (0..<chroms.size()).toList().sort(false) { params.chroms.indexOf(chroms[it]) }
        tuple(metas[0], order.collect { vcfs[it] }, order.collect { tbis[it] })
    }
    | set { per_mouse_ch }
    CONCAT_VCF(per_mouse_ch)

    // Variant counts, stats and a BED of variant positions per mouse
    VCF_STATS(CONCAT_VCF.out.vcf)

    // Build each mouse's two haplotype genomes (and chain files) from its phased VCF
    CONCAT_VCF.out.vcf
    | combine(Channel.of(1, 2))
    | combine(ref)
    | map { meta, vcf, tbi, hap, fasta, idx -> tuple(meta, hap, vcf, tbi, fasta, idx) }
    | set { hap_in_ch }
    HAPLOTYPE_GENOME(hap_in_ch)

    // Align the reads to each haplotype separately
    TRIM_GALORE.out.reads.map { [it[0].id, it[0], it[1], it[2]] }
    | combine(HAPLOTYPE_GENOME.out.genome.map { [it[0].id, it[1], it[2], it[3]] }, by: 0)
    | map { id, meta, r1, r2, hap, genome, chain -> tuple(meta, hap, r1, r2, genome, chain) }
    | set { realign_in_ch }
    REALIGN(realign_in_ch)

    // Lift each haplotype's alignments back to mm10, then keep the best alignment per read
    LEVIOSAM2_LIFT(REALIGN.out.bam.combine(ref))
    LEVIOSAM2_LIFT.out.bam
    | map { meta, hap, bam -> tuple(meta.id, meta, bam) }
    | groupTuple(by: 0, size: 2)
    | map { id, metas, bams -> tuple(metas[0], bams) }
    | set { reconcile_in_ch }
    LEVIOSAM2_RECONCILE(reconcile_in_ch)

    // Final variant calls from the reconciled alignments (DeepVariant, as in the paper)
    DEEPVARIANT(LEVIOSAM2_RECONCILE.out.bam.combine(ref))

    // Combine all QC outputs into one report
    FASTQC.out.reports
    | mix(TRIM_GALORE.out.reports, MARKDUP.out.metrics, SAMTOOLS_STATS.out.stats, SAMTOOLS_STATS.out.flagstat, SAMTOOLS_COVERAGE.out.coverage, VCF_STATS.out.stats)
    | collect
    | set { qc_ch }
    MULTIQC(qc_ch)

}