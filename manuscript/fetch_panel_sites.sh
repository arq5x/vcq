#!/bin/bash
# Genotypes of the 3,202 samples at the ~24,000 sites vcq uses for ancestry
# and relatedness, genome wide, so that a one-chromosome pilot can have both.
# From the DRAGEN 4.4.7 genotype-only cohort VCFs, which are small enough to
# query site by site. Used for ancestry and relatedness only, never for an
# error estimate.
#
#   manuscript/fetch_panel_sites.sh OUT_DIR SITES_FILE SAMPLES_FILE [JOBS]
set -euo pipefail
export OUT=$1/panel_sites SAMPLES=$3; SITES=$2; JOBS=${4:-10}
export BASE=https://1000genomes-dragen-v4-4-7.s3.amazonaws.com/data/cohorts/gvcf-genotyper-dragen-4.4.7/hg38/3202-samples-cohort/biallelic-vcf
mkdir -p "$OUT/idx"
awk -F: -v d="$OUT" '{n[$1]++; print "chr"$1"\t"$2 > sprintf("%s/%s.%03d.sites", d, $1, int((n[$1]-1)/200))}' "$SITES"
piece() {
  set -euo pipefail
  local sites=$1 out chrom name; out=${sites%.sites}.bcf; chrom=$(basename "$sites" | cut -d. -f1)
  [ -s "$out.csi" ] && exit 0
  name=3202_samples_cohort_gg_chr$chrom.biallelic.vcf.gz
  [ -s "$OUT/idx/$name.tbi" ] || { curl -sSf -o "$OUT/idx/$name.tbi.$$" "$BASE/$name.tbi" && mv "$OUT/idx/$name.tbi.$$" "$OUT/idx/$name.tbi"; }
  bcftools view -R "$sites" --regions-overlap 0 -v snps -m2 -M2 -Ou "$BASE/$name##idx##$OUT/idx/$name.tbi" \
    | bcftools view -S "$SAMPLES" -Ou - | bcftools annotate -x INFO,^FORMAT/GT -Ob -o "$out.tmp" -
  mv "$out.tmp" "$out"; bcftools index -f "$out"
}
export -f piece
ls "$OUT"/*.sites | xargs -P "$JOBS" -I{} bash -c 'piece {}' 2> "$OUT/errors.log"
ls "$OUT"/*.[0-9][0-9][0-9].bcf > "$OUT/list.txt"
[ "$(wc -l < "$OUT/list.txt")" -eq "$(ls "$OUT"/*.sites | wc -l)" ]
bcftools concat -a -f "$OUT/list.txt" -Ou | bcftools sort -Ob -o "$1/panel_sites.bcf" -
bcftools index -f "$1/panel_sites.bcf"
echo "panel sites: $(bcftools index -n "$1/panel_sites.bcf")"
