#!/bin/bash
# Stream part of the NYGC 30x 1000 Genomes joint callset (3,202 samples, GATK,
# GRCh38) and keep only what vcq reads: FILTER, GT, AD, DP.
#
#   manuscript/fetch_1kgp.sh OUT_DIR REF.fa CONTIG START_MB END_MB [JOBS]
#
# Writes OUT_DIR/CONTIG.all.bcf (every variant) and OUT_DIR/CONTIG.pass.bcf.
# Finished 1 Mb pieces are kept in OUT_DIR/parts and skipped on a rerun.
set -euo pipefail
OUT=$1; export REF=$2 CONTIG=$3; START=$4; END=$5; JOBS=${6:-6}
NAME=20201028_CCDG_14151_B01_GRM_WGS_2020-08-05_$CONTIG.recalibrated_variants.vcf.gz
export URL=https://1000genomes.s3.amazonaws.com/1000G_2504_high_coverage/working/20201028_3202_raw_GT_with_annot/$NAME
export PARTS=$OUT/parts; mkdir -p "$PARTS"
[ -s "$PARTS/$NAME.tbi" ] || curl -sSf -o "$PARTS/$NAME.tbi" "$URL.tbi"
export IDX=$PARTS/$NAME.tbi

# AD is declared Number=., which stops bcftools splitting it with its allele.
# Declare it Number=R. After splitting, "*" (a deletion called elsewhere) is
# not a variant of its own, so it goes, as does an allele nobody carries.
export HDR=$PARTS/$CONTIG.header.txt
bcftools view -h "$URL##idx##$IDX" | bcftools annotate -x INFO,^FORMAT/GT,FORMAT/AD,FORMAT/DP -Ov - \
  | sed 's/^##FORMAT=<ID=AD,Number=\.,/##FORMAT=<ID=AD,Number=R,/' > "$HDR"
grep -q 'ID=AD,Number=R' "$HDR"

piece() {
  set -euo pipefail
  local mb=$1 out; out=$PARTS/$CONTIG.$(printf %03d "$mb").bcf
  [ -s "$out.csi" ] && exit 0
  bcftools view -r "$CONTIG:$((mb * 1000000 + 1))-$(((mb + 1) * 1000000))" --regions-overlap 0 -Ou "$URL##idx##$IDX" \
    | bcftools annotate -x INFO,^FORMAT/GT,FORMAT/AD,FORMAT/DP -Ob - \
    | bcftools reheader -h "$HDR" - \
    | bcftools norm -m- -f "$REF" -Ou - 2> "$out.norm.log" \
    | bcftools view -e 'ALT="*" || COUNT(GT="alt")=0' -Ob -o "$out.tmp" -
  mv "$out.tmp" "$out"; bcftools index -f "$out"; echo "$CONTIG $mb Mb done"
}
export -f piece
seq "$START" $((END - 1)) | xargs -P "$JOBS" -I{} bash -c 'piece {}'

ls "$PARTS/$CONTIG".[0-9][0-9][0-9].bcf > "$PARTS/$CONTIG.list"
[ "$(wc -l < "$PARTS/$CONTIG.list")" -ge $((END - START)) ]
bcftools concat -a -f "$PARTS/$CONTIG.list" --threads 4 -Ob -o "$OUT/$CONTIG.all.bcf"
bcftools index -f "$OUT/$CONTIG.all.bcf"
bcftools view -f PASS --threads 4 -Ob -o "$OUT/$CONTIG.pass.bcf" "$OUT/$CONTIG.all.bcf"
bcftools index -f "$OUT/$CONTIG.pass.bcf"
echo "$CONTIG complete: $(bcftools index -n "$OUT/$CONTIG.all.bcf") alleles, $(bcftools index -n "$OUT/$CONTIG.pass.bcf") PASS"
