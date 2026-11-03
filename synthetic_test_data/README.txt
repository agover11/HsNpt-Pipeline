Synthetic test data for the HS/Npt pipeline (not real mouse data).
- ref.fa: random 200 kb "chromosome 19"
- founders.vcf.gz(.tbi): 8 founder samples, phased
- fq/: 3 simulated mice (mouse1 male, mouse2 female, mouse3 male), each a mix of two founders
- samplesheet.csv, test.config (chroms = ['19'], small resources)

Run from the pipeline folder (use -profile conda,docker if DeepVariant's container is available):
nextflow run main.nf -profile conda -c synthetic_test_data/test.config \
  --samplesheet synthetic_test_data/samplesheet.csv \
  --fastq_dir synthetic_test_data/fq \
  --ref_fasta synthetic_test_data/ref.fa \
  --founder_vcf synthetic_test_data/founders.vcf.gz
