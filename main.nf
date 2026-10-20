#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

include {FASTQC} from './modules/fastqc'
include {TRIM_GALORE} from './modules/trim_galore'
include {REFERENCE_INDEX} from './modules/reference_index'
include {BWA_MEM} from './modules/bwa_mem'
include {MARKDUP} from './modules/markdup'
include {BQSR} from './modules/bqsr'
include {ALIGN_METRICS} from './modules/align_metrics'
include {SAMTOOLS_COVERAGE} from './modules/samtools_coverage'
include {BEDTOOLS_GENOMECOV} from './modules/bedtools_genomecov'
include {HAPLOTYPECALLER} from './modules/haplotypecaller'
include {GENOTYPE_CHROM} from './modules/genotype_chrom'
include {CONCAT_VCF} from './modules/concat_vcf'
include {HARD_FILTER} from './modules/hard_filter'
include {VCF_STATS} from './modules/vcf_stats'
include {SNPEFF} from './modules/snpeff'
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

    // Index the reference (bwa index, samtools faidx, sequence dictionary)
    REFERENCE_INDEX(file(params.ref_fasta, checkIfExists: true))
    ref = REFERENCE_INDEX.out.ref.first()

    // QC and trimming of the raw reads
    FASTQC(reads_ch)
    TRIM_GALORE(reads_ch)

    // Align the trimmed reads to the reference
    BWA_MEM(TRIM_GALORE.out.reads.combine(ref))

    // Mark duplicates
    MARKDUP(BWA_MEM.out.bam)

    // Base quality score recalibration with mouse known sites (skipped if none are given)
    if (params.known_sites) {
        known_list = params.known_sites.tokenize(',')
        known_vcfs = Channel.fromList(known_list).map { file(it, checkIfExists: true) }.collect()
        known_tbis = Channel.fromList(known_list).map { file("${it}.tbi", checkIfExists: true) }.collect()
        known_ch = known_vcfs.combine(known_tbis)
        BQSR(MARKDUP.out.bam.combine(ref).combine(known_ch))
        calling_bam = BQSR.out.bam
    } else {
        log.warn "No --known_sites given: skipping BQSR and calling on the MarkDuplicates BAM"
        calling_bam = MARKDUP.out.bam
    }

    // Alignment QC and coverage (coverage tells us high vs low depth)
    ALIGN_METRICS(calling_bam.combine(ref))
    SAMTOOLS_COVERAGE(calling_bam)
    BEDTOOLS_GENOMECOV(calling_bam)

    // Variant calling: one GVCF per sample and chromosome
    Channel.fromList(params.chroms) | set { chroms_ch }
    HAPLOTYPECALLER(calling_bam.combine(chroms_ch).combine(ref))

    // Joint genotyping per chromosome, using every sample's GVCF
    HAPLOTYPECALLER.out.gvcf
    | groupTuple()
    | combine(ref)
    | set { per_chrom_ch }
    GENOTYPE_CHROM(per_chrom_ch)

    // Concatenate chromosomes in the order given by params.chroms
    GENOTYPE_CHROM.out.vcf
    | toSortedList { a, b -> params.chroms.indexOf(a[0]) <=> params.chroms.indexOf(b[0]) }
    | map { lst -> [lst.collect { it[1] }, lst.collect { it[2] }] }
    | set { ordered_ch }
    CONCAT_VCF(ordered_ch.map { it[0] }, ordered_ch.map { it[1] })

    // Hard filters (VQSR needs human training sets)
    HARD_FILTER(CONCAT_VCF.out.vcf, ref)

    // Variant counts, stats and a BED of variant positions
    VCF_STATS(HARD_FILTER.out.vcf)

    // Annotate with SnpEff (skipped if --snpeff_db false)
    if (params.snpeff_db) {
        SNPEFF(HARD_FILTER.out.vcf, params.snpeff_db)
    }

    // Combine all QC outputs into one report
    FASTQC.out.reports
    | mix(TRIM_GALORE.out.reports, MARKDUP.out.metrics, ALIGN_METRICS.out.summary,
          ALIGN_METRICS.out.insert, SAMTOOLS_COVERAGE.out.coverage, VCF_STATS.out.stats)
    | collect
    | set { qc_ch }
    MULTIQC(qc_ch)

}