#!/usr/bin/env bash
# Scores a called VCF against the truth VCF made by make_test_data.sh.
# Reports, for SNPs and indels, how many true variants were found (recall), how many calls were real (precision),
# and how often the genotype (0/1 vs 1/1) was right. Only PASS calls with a non-reference genotype are counted.
# Usage: bash score_benchmark.sh truth.vcf.gz called.vcf.gz ref.fa [chr:start-end]
# Example: bash score_benchmark.sh test_data/truth/mouse1.truth.vcf.gz results/deepvariant/mouse1.deepvariant.vcf.gz test_data/ref.fa 19:1-5000000
set -euo pipefail

TRUTH="$1"; CALLED="$2"; REF="$3"; REGION="${4:-}"
for t in bcftools awk; do command -v $t >/dev/null || { echo "Missing tool: $t"; exit 1; }; done
R=(); [ -n "$REGION" ] && R=(-r "$REGION")

# one line per variant: CHROM:POS:REF:ALT, SNP/INDEL, genotype (alleles sorted, unphased)
table() {   # vcf, extra bcftools view filter args
  local F=$1; shift
  bcftools norm -f "$REF" -m -any -c w "${R[@]}" "$F" 2>/dev/null \
    | bcftools view "$@" -i 'GT="alt"' \
    | bcftools query -f '%CHROM:%POS:%REF:%ALT\t%TYPE\t[%GT]\n' \
    | awk -F'\t' 'BEGIN{OFS="\t"} {t=($2=="SNP")?"SNP":"INDEL"; g=$3; gsub(/\|/,"/",g); split(g,a,"/"); if(a[1]>a[2]){x=a[1];a[1]=a[2];a[2]=x} print $1,t,a[1]"/"a[2]}'
}
T=$(mktemp); C=$(mktemp); trap 'rm -f "$T" "$C"' EXIT
table "$TRUTH" > "$T"
table "$CALLED" -f "${CALLED_FILTER:-PASS}" > "$C"

awk -F'\t' '
  NR==FNR { tt[$1]=$2; tg[$1]=$3; next }
  { ct[$1]=$2; cg[$1]=$3 }
  END {
    for (k in tt) { ty=tt[k]; if (k in ct) { tp[ty]++; tp["ALL"]++; if (tg[k]==cg[k]) { gc[ty]++; gc["ALL"]++ } } else { fn[ty]++; fn["ALL"]++ } }
    for (k in ct) { if (!(k in tt)) { fp[ct[k]]++; fp["ALL"]++ } }
    printf "%-6s %8s %8s %8s %8s %10s %8s %12s\n", "type", "TP", "FP", "FN", "recall", "precision", "F1", "GT_correct"
    n = split("SNP INDEL ALL", types, " ")
    for (i = 1; i <= n; i++) {
      y = types[i]; a = tp[y] + 0; b = fp[y] + 0; c = fn[y] + 0
      r = (a + c) ? a / (a + c) : 0; p = (a + b) ? a / (a + b) : 0; f = (r + p) ? 2 * r * p / (r + p) : 0; g = a ? gc[y] / a : 0
      printf "%-6s %8d %8d %8d %8.4f %10.4f %8.4f %12.4f\n", y, a, b, c, r, p, f, g
    }
  }' "$T" "$C"