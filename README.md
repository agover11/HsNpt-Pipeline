# HS/Npt allele-aware WGS pipeline (notes)

## What it is
- WGS pipeline for HS/Npt outbred mice (mm10), written in Nextflow
- Each mouse is a mosaic of 8 founder strains, but mm10 is only C57BL/6J, so inherited DNA shows up as mismatches
- Fix: build each mouse's own two haplotype genomes, align to those, lift back to mm10
- Modeled on Vaddadi et al., Genome Research 2026 (human, "impute first"), adapted to mouse
- RNA-seq is not built yet (idea: reuse each mouse's haplotype genomes, align with STAR, count per allele)

## Flow
reads -> QC -> trim -> align to mm10 -> rough genotypes -> Beagle (phase + impute vs founders) -> two haplotype genomes -> align to each -> lift back to mm10 -> keep best alignment -> mark duplicates -> DeepVariant -> VCF per mouse

## Modules (what it does, tool, flags)

**1. FASTQC** (fastqc)
- checks read quality
- `-t` = threads

**2. TRIM_GALORE** (trim_galore)
- trims poor-quality ends
- `--paired` = two read files per mouse
- `--quality 20` = trim bases below Q20
- `--length 50` = drop reads under 50 bp after trimming
- `--fastqc` = run QC on trimmed reads
- `--cores` = threads (max 4), `--basename` = output name

**3. REFERENCE_INDEX** (bwa index, samtools faidx)
- builds the index files the aligner and other tools need for mm10

**4. BWA_MEM** (bwa mem, samtools sort)
- places each read on mm10
- `-M` = mark split alignments as secondary
- `-R` = read group (sample + flowcell) written into the BAM
- `-t` = threads; piped into `samtools sort`, then indexed

**5. MARKDUP** (samtools)
- sort by name, `fixmate -m` (adds mate info markdup needs), sort by position, `markdup` (flags duplicates)
- `-f` = write a stats file

**6. SAMTOOLS_STATS / SAMTOOLS_COVERAGE / BEDTOOLS_GENOMECOV**
- `stats` + `flagstat` = how many reads landed, insert sizes
- `coverage` = mean depth per chromosome
- `genomecov -ibam -bg` = depth along the genome (bedgraph)

**7. FOUNDER_MERGE** (bcftools) - only if you give per-strain founder files
- joins each strain's SNP + indel file (`concat -a`)
- `view -f PASS,. -i 'GT="hom"'` = keep PASS, homozygous sites (founders are inbred, het = error)
- sites that fail in any strain are dropped for all strains
- `merge -0` = a site a strain doesn't list counts as reference
- adds C57BL/6J as all-reference, `+setGT -t a -n p` = mark everything phased
- `--founder_rename_chrs` = rename chromosomes if names differ (1 vs chr1)

**8. BCFTOOLS_CALL** (bcftools mpileup + call, per mouse, per chromosome)
- makes a quick, rough list of where this mouse differs from mm10
- `mpileup -f ref -r chrom` = count bases at each position
- `call -mv` = `-m` multiallelic caller, `-v` variants only
- `--ploidy 1` = male chrX (one X)
- `view -e 'QUAL<20 || INFO/DP>100'` = drop low quality and very deep sites
- `--bcftools_max_dp` sets the 100 (paper value for human; set about 2-3x real mean depth)

**9. BEAGLE_PHASE** (Beagle 5.4)
- works out which founder each stretch came from, phases variants onto the two chromosome copies
- `gt=` = the mouse's rough genotypes
- `ref=` = the founder panel
- `chrom=` = one chromosome at a time, `nthreads=` = threads
- `map=` = optional genetic map (default 1 cM/Mb), `-Xmx` = memory
- only sites in the founder panel are kept, so brand-new mutations should not get written into the haplotype genomes (not tested yet)

**10. CONCAT_VCF / VCF_STATS** (bcftools)
- `concat` = join the chromosomes into one phased VCF per mouse
- `stats`, SNP and indel counts, BED of variant positions

**11. HAPLOTYPE_GENOME** (bcftools consensus)
- builds the two personal genomes
- `-H 1` / `-H 2` = haplotype 1 or 2
- `-s` = sample, `-f` = mm10 fasta
- `-c` = also writes a chain file (map from mm10 to the haplotype) used for lifting back

**12. REALIGN** (bwa mem)
- aligns all reads again, once to each haplotype genome
- same flags as BWA_MEM (`-M`, `-R`, `-t`)

**13. LEVIOSAM2_LIFT** (LevioSAM2 0.5.0)
- converts alignments from haplotype coordinates back to mm10
- `chainSwap` = the chain goes mm10 -> haplotype, LevioSAM2 needs the reverse
- `index -c chain -F fai` = builds the lift index
- `lift -C index -a bam -O bam -f ref -t threads`
- `-m` = add NM/MD tags
- **`-G 50` = allow up to 50 bp of CIGAR change per read** (`--lift_allowed_gaps`)
- default `-G 0` threw away every read crossing an indel (found by the benchmark, see below)
- then `samtools view -F 0x900` = keep primary alignments only, and sort by name

**14. LEVIOSAM2_RECONCILE** (LevioSAM2 + samtools)
- `reconcile -s hap1:file -s hap2:file` = for each read keep the better of the two lifted alignments (mapping quality, alignment score)
- then sort -> `fixmate -m` -> sort -> `markdup` (duplicates marked on the final alignments) -> index

**15. DEEPVARIANT** (container, v1.5.0)
- reads the final alignments, writes the variant list (VCF) per mouse
- `--model_type=WGS` = human WGS model (not checked on real mouse data)
- `--ref`, `--reads`, `--output_vcf`, `--num_shards` = threads
- `min_mapping_quality=1` = use reads with MAPQ 1 or more
- `keep_legacy_allele_counter_behavior=true` = older way of counting alleles
- `normalize_reads=true` = standardize how indels are written in reads
- needs `-profile docker` or `singularity`

**16. MULTIQC**
- gathers all the QC reports into one report

## What the benchmark found
- test = real chr19 reference (first 5 Mb, Ensembl GRCm38 = mm10) + real MGP founder variants + 3 simulated mice (random mosaics of the founders, simulated reads) scored against their true variants
- bug 1: LevioSAM2 `-G` default 0 -> indel recall was 21%. Fix `-G 50` -> about 98%
- bug 2: reconcile crashed ("Reads mismatch across SAM files"), the two haplotype BAMs had different numbers of secondary/supplementary records. Fix: primary alignments only (`samtools view -F 0x900`)
- changes after: drop founder sites that fail in any strain, mark duplicates on the final alignments

## Results (final run, 3 mice, region 19:1-5,000,000)
- SNP recall 0.995-0.996, precision 0.9992-1.000
- indel recall 0.980-0.991, precision 0.972-0.987
- genotype correct (0/1 vs 1/1) 0.993-1.000
- full tables: `benchmark_results.md`
- caveat: best case (same founders as the panel, no new mutations, simulated reads, about 50x)

## How to run
```
nextflow run main.nf -profile conda,docker \
  --samplesheet samples.csv --fastq_dir <fastq_dir> --ref_fasta <mm10.fa> \
  --founder_vcf <founders.vcf.gz>
```
- founder panel options: `--founder_vcf` (one phased file), `--founder_vcfs '<dir>/*.vcf.gz'` (per-strain files), or `--founder_vcf_list links.txt` (one path or URL per line, each needs a .tbi)
- sample sheet columns: data_type, sample_id, sex, exposure, flowcell, fastq_1, fastq_2 (only data_type = DNA is used)

Nextflow flags
- `-profile conda,docker` = conda for tools, docker for DeepVariant
- `-c file` = extra config (e.g. chromosomes)
- `-resume` = reuse finished steps after a stop
- `-w dir` = work folder
- `-qs 1` = run one task at a time (3 DeepVariants at once ran out of memory on a 6 GB Codespace)
- `-ansi-log false` = plain log, for background runs
- `-with-report / -with-timeline / -with-trace` = HTML report, timeline, trace with each step's time
- `-profile test -stub-run` = wiring check only (no tools run)

Other settings (`nextflow.config`)
- `--chroms` = chromosomes to process (names must match the fasta and founder VCF)
- `--bcftools_max_dp`, `--lift_allowed_gaps`, `--genetic_map`, `--founder_ref_sample`, `--founder_rename_chrs`

## Test data (optional)
- `test_data_script/make_test_data.sh benchmark_data` builds the benchmark
- `test_data_script/score_benchmark.sh truth.vcf.gz called.vcf.gz ref.fa 19:1-5000000` = recall, precision, genotype accuracy
- not needed for real data

## Before real data
- check chromosome names (`grep ">" ref.fa`), same in fasta, founder VCF, `--chroms`
- set `--bcftools_max_dp` from the real mean depth
- sample sheet filled in, `sex` included (male chrX is called haploid)
- founder files on the same build as the reference
- Docker or Singularity available, enough memory (resource labels in `nextflow.config` are estimates)

## Not verified yet
- real HS/Npt reads
- DeepVariant human WGS model on real mouse data
- male chrX
- full-genome runtime and memory (paper: about 24 h per 30x human sample)
- `-G 50` is a starting value, not tuned
- new mutations (do they survive the haplotype genomes?) - benchmark had none
- paper also does indel realignment (not included here)
- FOUNDER_MERGE inside Nextflow after the site filter (tested on toy data and through the test script only)
