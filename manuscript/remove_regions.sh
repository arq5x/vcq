#!/bin/bash
# Remove regions from the MIXED chr22 cohort and run vcq on each result.
#
#     bash manuscript/remove_regions.sh DATA_DIR BUNDLE
#
# Needs DATA_DIR/subsets/pass-MIXED*.bcf (one_ancestry.sh). Writes the altered
# callsets to DATA_DIR/regions/ (about 4 GB) and reports to DATA_DIR/runs/regions-*.
set -euo pipefail
D=$1; B=$2; PY=${PYTHON:-.venv/bin/python}
IN=$D/subsets/pass-MIXED.bcf; SITES=$D/subsets/pass-MIXED.sites.bcf; W=$D/regions
mkdir -p "$W"

# 0-based BED. Sizes 0.25, 0.5, 1, 1 across two windows, 2 and 5 Mb.
printf 'chr22\t%s\t%s\t%s\n' 26250000 26500000 0.25Mb 28250000 28750000 0.5Mb \
  33000000 34000000 1Mb 35500000 36500000 1Mb-straddling 38000000 40000000 2Mb \
  43000000 48000000 5Mb > "$W/regions.bed"
grep -w 1Mb "$W/regions.bed" | grep -v straddling > "$W/one.bed"
"$PY" - "$W" "$D/subsets/MIXED.txt" <<'PYTHON'
import random, sys
out, listing = sys.argv[1:]
names = sorted(open(listing).read().split())
random.Random(37).shuffle(names)          # the tenth is part of the half
for label, share in (("half", 0.5), ("tenth", 0.1)):
    open(f"{out}/{label}.txt", "w").write("\n".join(names[:round(share * len(names))]) + "\n")
PYTHON

# Set the listed people's genotypes in a BED to $4 (. missing, 0 reference).
blank() {  # name, bed, samples, new genotype
  bcftools view -T "$2" -Ob -o "$W/$1.in.bcf" "$IN"
  bcftools +setGT "$W/$1.in.bcf" -Ob -o "$W/$1.set.bcf" -- -t q -n "$4" -i "GT[@$3]!=\"mis\""
  bcftools view -T "^$2" -Ob -o "$W/$1.out.bcf" "$IN"
  bcftools index -f "$W/$1.set.bcf"; bcftools index -f "$W/$1.out.bcf"
  bcftools concat -a -Ob -o "$W/$1.bcf" "$W/$1.out.bcf" "$W/$1.set.bcf"
  bcftools index -f "$W/$1.bcf"
  rm "$W/$1".in.bcf "$W/$1".set.bcf* "$W/$1".out.bcf*
}
[ -s "$W/all.bcf.csi" ] || { bcftools view -T "^$W/regions.bed" -Ob -o "$W/all.bcf" "$IN"; bcftools index -f "$W/all.bcf"; }
# One at a time, because the pieces briefly need the space twice.
[ -s "$W/half.bcf.csi" ] || blank half "$W/regions.bed" "$W/half.txt" .
[ -s "$W/halfref.bcf.csi" ] || blank halfref "$W/regions.bed" "$W/half.txt" 0
[ -s "$W/tenth.bcf.csi" ] || blank tenth "$W/regions.bed" "$W/tenth.txt" .
[ -s "$W/tenth1.bcf.csi" ] || blank tenth1 "$W/one.bed" "$W/tenth.txt" .

pids=""
start() {  # run name, callset, further options
  local name=$1 file=$2; shift 2
  "$PY" manuscript/pilot.py "$D" "regions-$name" "$file" "$B" --threads 1 --sites "$SITES" "$@" \
    > "$W/$name.log" 2>&1 &
  pids="$pids $!"
}
start none-100kb "$IN" --window 100000
start all "$W/all.bcf"
start all-100kb "$W/all.bcf" --window 100000
start half "$W/half.bcf" --batch "$W/half.txt"
start halfref "$W/halfref.bcf" --batch "$W/half.txt"
start tenth "$W/tenth.bcf" --batch "$W/tenth.txt"
start tenth1 "$W/tenth1.bcf" --batch "$W/tenth.txt"
status=0
for p in $pids; do wait "$p" || status=1; done
exit $status
