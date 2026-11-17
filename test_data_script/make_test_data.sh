#!/usr/bin/env bash
# Builds a small public test set for the HS/Npt pipeline: one chr19 slice, 7 MGP strains + C57BL/6J as founders,
# and 3 simulated mice. Each mouse is a recombinant mosaic of the founders (like an HS mouse), and its true variants
# are written to truth/<mouse>.truth.vcf.gz so the pipeline output can be scored with score_benchmark.sh.
# Needs bcftools (with plugins), samtools, wgsim, bgzip, tabix, curl.
# Usage: bash make_test_data.sh [output_dir]
set -euo pipefail

OUT="${1:-test_data}"
BASE="${BASE:-https://ftp.ebi.ac.uk/pub/databases/mousegenomes/REL-1505-SNPs_Indels/strain_specific_vcfs}"
REF_URL="${REF_URL:-https://ftp.ensembl.org/pub/release-102/fasta/mus_musculus/dna/Mus_musculus.GRCm38.dna.chromosome.19.fa.gz}"
CHR="${CHR:-19}"; START="${START:-1}"; END="${END:-5000000}"    # slice used for founders and reads
N_PAIRS="${N_PAIRS:-350000}"                                      # about 20x over a 5 Mb slice
N_BREAKS="${N_BREAKS:-3}"                                         # founder switches (recombinations) per haplotype
STRAINS="${STRAINS:-A_J AKR_J BALB_cJ CBA_J C3H_HeJ DBA_2J LP_J}"      # C57BL/6J is the reference: added below as 0/0

for t in bcftools samtools wgsim bgzip tabix curl; do
  command -v $t >/dev/null || { echo "Missing tool: $t"; exit 1; }
done
mkdir -p "$OUT/fq" "$OUT/strains" "$OUT/truth"
OUT="$(cd "$OUT" && pwd)"

# 1. Reference: chromosome $CHR only
if [ ! -s "$OUT/ref.fa" ]; then
  echo "Downloading reference chromosome $CHR"
  curl -fL "$REF_URL" | gunzip > "$OUT/ref.fa"
fi

if [ ! -s "$OUT/founders.vcf.gz" ]; then
# 2. Founders: per strain, join SNPs and indels for the slice (only the slice is downloaded)
for S in $STRAINS; do
  echo "Founder $S"
  # join SNPs and indels, keep PASS sites where the (inbred) strain is homozygous, keep only the genotype
  bcftools concat -a -r "$CHR:$START-$END" -Ob -o "$OUT/strains/$S.all.bcf" \
    "$BASE/$S.mgp.v5.snps.dbSNP142.vcf.gz" "$BASE/$S.mgp.v5.indels.dbSNP142.normed.vcf.gz" \
    || { echo "Could not read $S from $BASE (check the file names)"; exit 1; }
  bcftools view -f PASS,. -i 'GT="hom"' -Ou "$OUT/strains/$S.all.bcf" \
    | bcftools annotate -x INFO,^FORMAT/GT -Oz -o "$OUT/strains/$S.vcf.gz"
  bcftools index -t "$OUT/strains/$S.vcf.gz"
  # untrusted sites: not PASS or not homozygous
  bcftools query -f '%CHROM\t%POS\n' -e '(FILTER="PASS" || FILTER=".") && GT="hom"' "$OUT/strains/$S.all.bcf"
done | sort -u > "$OUT/bad_sites.tsv"
echo "Founder sites dropped: $(wc -l < "$OUT/bad_sites.tsv")"

# 3. Merge (-0: missing means reference), dropping sites that are bad in any strain
if [ -s "$OUT/bad_sites.tsv" ]; then DROP="bcftools view -T ^$OUT/bad_sites.tsv -Ov"; else DROP="cat"; fi
bcftools merge -0 -Ov "$OUT"/strains/*.vcf.gz | $DROP | bgzip > "$OUT/founders7.vcf.gz"

# 4. Add C57BL/6J (the reference) as an all-reference sample
bcftools view "$OUT/founders7.vcf.gz" \
  | awk 'BEGIN{OFS="\t"} /^##/{print;next} /^#CHROM/{print $0,"C57BL_6J";next} {print $0,"0/0"}' \
  | bgzip > "$OUT/founders8.vcf.gz"

# 5. Mark every genotype phased (inbred founders are homozygous) and index
bcftools +setGT "$OUT/founders8.vcf.gz" -Oz -o "$OUT/founders.vcf.gz" -- -t a -n p
bcftools index -t "$OUT/founders.vcf.gz"
fi

# 6. Simulate 3 mice. Each haplotype is a mosaic: it switches between randomly chosen founders at $N_BREAKS random
#    positions. The mosaic genotypes are the truth. Reads come from the mosaic's own sequence.
#    The slice must start at position 1 (START=1).
samtools faidx "$OUT/ref.fa" "$CHR:$START-$END" | sed "1s/.*/>$CHR/" > "$OUT/slice.fa"
samtools faidx "$OUT/slice.fa"
mosaic_vcf() {   # name, seed -> one-sample phased VCF with the mouse's true genotypes
  bcftools view "$OUT/founders.vcf.gz" | awk -v seed=$2 -v s=$START -v e=$END -v nb=$N_BREAKS -v name=$1 '
    BEGIN { FS = OFS = "\t"; srand(seed) }
    /^##/ { print; next }
    /^#CHROM/ {
      nf = NF - 9
      for (h = 1; h <= 2; h++) {
        for (i = 1; i <= nb; i++) { b[h, i] = s + int(rand() * (e - s)) }
        for (i = 2; i <= nb; i++) { v = b[h, i]; j = i - 1; while (j >= 1 && b[h, j] > v) { b[h, j + 1] = b[h, j]; j-- } b[h, j + 1] = v }
        for (i = 0; i <= nb; i++) { f[h, i] = 10 + int(rand() * nf) }
      }
      print $1, $2, $3, $4, $5, $6, $7, $8, $9, name; next }
    {
      for (h = 1; h <= 2; h++) {
        seg = 0; for (i = 1; i <= nb; i++) if (b[h, i] < $2) seg = i
        split($(f[h, seg]), a, /[|\/]/); al[h] = a[1]
      }
      print $1, $2, $3, $4, $5, $6, $7, ".", "GT", al[1] "|" al[2]
    }' | bgzip > "$OUT/$1.mosaic.vcf.gz"
  bcftools index -t "$OUT/$1.mosaic.vcf.gz"
  bcftools view -i 'GT="alt"' -Oz -o "$OUT/truth/$1.truth.vcf.gz" "$OUT/$1.mosaic.vcf.gz"
  bcftools index -t "$OUT/truth/$1.truth.vcf.gz"
}
sim_mouse() {   # name, seed
  local M=$1 SEED=$2
  mosaic_vcf $M $SEED
  for H in 1 2; do
    bcftools consensus -H $H -f "$OUT/slice.fa" "$OUT/$M.mosaic.vcf.gz" > "$OUT/$M.h$H.fa"
    wgsim -N $((N_PAIRS/2)) -1 150 -2 150 -r 0 -e 0.002 -S $((SEED+H)) "$OUT/$M.h$H.fa" "$OUT/$M.h$H.1.fq" "$OUT/$M.h$H.2.fq" > /dev/null
  done
  cat "$OUT/$M.h1.1.fq" "$OUT/$M.h2.1.fq" | gzip > "$OUT/fq/${M}_R1.fastq.gz"
  cat "$OUT/$M.h1.2.fq" "$OUT/$M.h2.2.fq" | gzip > "$OUT/fq/${M}_R2.fastq.gz"
  rm -f "$OUT/$M".h?.fa "$OUT/$M".h?.?.fq
}
sim_mouse mouse1 10
sim_mouse mouse2 20
sim_mouse mouse3 30

# 7. Sample sheet and a small config for the test
cat > "$OUT/samplesheet.csv" <<SHEET
sample_id,data_type,sex,exposure,flowcell,site,cancer,fastq_1,fastq_2,vcf
mouse1,DNA,male,sham,TESTFC,,,mouse1_R1.fastq.gz,mouse1_R2.fastq.gz,
mouse2,DNA,female,sham,TESTFC,,,mouse2_R1.fastq.gz,mouse2_R2.fastq.gz,
mouse3,DNA,male,gamma,TESTFC,,,mouse3_R1.fastq.gz,mouse3_R2.fastq.gz,
SHEET
cat > "$OUT/test.config" <<CONF
params.chroms = ['$CHR']
process {
    withLabel: process_single { cpus = 1; memory = '2 GB' }
    withLabel: process_low    { cpus = 2; memory = '4 GB' }
    withLabel: process_medium { cpus = 2; memory = '6 GB' }
    withLabel: process_high   { cpus = 2; memory = '6 GB' }
}
CONF

echo
echo "Done. Founders: $(bcftools query -l "$OUT/founders.vcf.gz" | tr '\n' ' ')"
echo "True variants per mouse: $OUT/truth/<mouse>.truth.vcf.gz (score with score_benchmark.sh)"
echo "Run from the pipeline folder:"
echo "nextflow run main.nf -profile conda,docker -c $OUT/test.config \\"
echo "  --samplesheet $OUT/samplesheet.csv --fastq_dir $OUT/fq --ref_fasta $OUT/ref.fa --founder_vcf $OUT/founders.vcf.gz"