#!/usr/bin/env bash
# Extract the fields a vcq bundle needs from gnomAD sites VCFs.
#
# For each chromosome, keeps records that someone in gnomAD carries (AC > 0),
# PASS or filtered, with only AC, AN and nhomalt in total and per ancestry
# group. Reads the public files over HTTPS by default (bcftools fetches only
# what it needs), or a local directory of downloaded files (--source).
# Each chromosome is split into chunks read in parallel, then joined in order.
# Finished chromosomes are skipped on a rerun, so an interrupted run resumes.
#
# Usage:
#   extract.sh --release genomes --out gnomad-genomes/                  # whole genome
#   extract.sh --release exomes --regions regions.bed --out gnomad-exomes/
#   extract.sh --release genomes --chroms "22" --jobs 8 --out test/
#
# Writes <out>/gnomad.<release>.v4.1.slim.chr<N>.vcf.bgz (+ .tbi) per chromosome.
# See scripts/gnomad_bundle/README.md.
set -euo pipefail

release=genomes
chroms="$(seq -s ' ' 1 22) X"
jobs=8
chunk=5000000
regions=""
out=""
version=4.1
source=""

usage() { sed -n '2,20p' "$0" | sed 's/^# \{0,1\}//'; exit "${1:-0}"; }
while [ $# -gt 0 ]; do
  case $1 in
    --release) release=$2; shift 2 ;;
    --chroms) chroms=$2; shift 2 ;;
    --jobs) jobs=$2; shift 2 ;;
    --chunk) chunk=$2; shift 2 ;;
    --regions) regions=$2; shift 2 ;;
    --out) out=$2; shift 2 ;;
    --source) source=$2; shift 2 ;;
    -h|--help) usage 0 ;;
    *) echo "extract.sh: unknown option $1" >&2; usage 1 ;;
  esac
done
[ -n "$out" ] || { echo "extract.sh: --out is required" >&2; exit 1; }
command -v bcftools >/dev/null && command -v tabix >/dev/null \
  || { echo "extract.sh: needs bcftools and tabix on PATH" >&2; exit 1; }
[ -z "$regions" ] || [ -s "$regions" ] || { echo "extract.sh: no regions file $regions" >&2; exit 1; }

# Field names: the joint release suffixes every count with _joint.
case $release in
  genomes|exomes) sfx=""; base_default=https://storage.googleapis.com/gcp-public-data--gnomad/release/$version/vcf/$release ;;
  joint) sfx="_joint"; base_default=https://storage.googleapis.com/gcp-public-data--gnomad/release/$version/vcf/joint ;;
  *) echo "extract.sh: --release must be genomes, exomes or joint" >&2; exit 1 ;;
esac
base=${source:-$base_default}
groups="afr amr asj eas fin mid nfe sas remaining"
[ "$release" = genomes ] && groups="afr ami amr asj eas fin mid nfe sas remaining"
fields="INFO/AC$sfx,INFO/AN$sfx,INFO/nhomalt$sfx"
for g in $groups; do fields="$fields,INFO/AC${sfx}_$g,INFO/AN${sfx}_$g,INFO/nhomalt${sfx}_$g"; done

# GRCh38 lengths, for chunking whole chromosomes.
length() {
  case $1 in
    1) echo 248956422 ;; 2) echo 242193529 ;; 3) echo 198295559 ;; 4) echo 190214555 ;;
    5) echo 181538259 ;; 6) echo 170805979 ;; 7) echo 159345973 ;; 8) echo 145138636 ;;
    9) echo 138394717 ;; 10) echo 133797422 ;; 11) echo 135086622 ;; 12) echo 133275309 ;;
    13) echo 114364328 ;; 14) echo 107043718 ;; 15) echo 101991189 ;; 16) echo 90338345 ;;
    17) echo 83257441 ;; 18) echo 80373285 ;; 19) echo 58617616 ;; 20) echo 64444167 ;;
    21) echo 46709983 ;; 22) echo 50818468 ;; X) echo 156040895 ;;
    *) echo "extract.sh: no GRCh38 length for chromosome $1" >&2; return 1 ;;
  esac
}

mkdir -p "$out/tmp"
out=$(cd "$out" && pwd)
[ -z "$regions" ] || regions=$(cd "$(dirname "$regions")" && pwd)/$(basename "$regions")

# One chunk: records whose POS lies in [start, end], so a record spanning a
# chunk boundary is read once. Retried, because long HTTPS reads drop.
chunk_one() {
  # xargs runs this in a fresh bash, which does not inherit pipefail: without
  # it a dropped read ends bcftools view early, annotate still exits 0, and a
  # truncated chunk is kept as finished.
  set -o pipefail
  local c=$1 start=$2 end=$3 i=$4
  local part=$out/tmp/chr$c.$i.bcf
  [ -s "$part.done" ] && return 0
  local src=$base/gnomad.$release.v$version.sites.chr$c.vcf.bgz
  local where=(-r "chr$c:$start-$end")
  if [ -n "$regions" ]; then
    awk -v c="chr$c" -v s="$start" -v e="$end" -v OFS='\t' \
      '$1 == c && $3 >= s && $2 < e {a = $2 < s - 1 ? s - 1 : $2; b = $3 > e ? e : $3; print $1, a, b}' \
      "$regions" > "$part.bed"
    [ -s "$part.bed" ] || { : > "$part"; echo empty > "$part.done"; return 0; }
    where=(-R "$part.bed")
  fi
  for try in 1 2 3 4 5; do
    # bcftools keeps each remote .tbi in the working directory.
    if (cd "$out/tmp" && bcftools view -i "INFO/AC$sfx>0" "${where[@]}" --regions-overlap pos "$src" -Ou \
          | bcftools annotate -x "^$fields" -Ob -o "$part"); then
      echo ok > "$part.done"; return 0
    fi
    echo "chr$c chunk $i: try $try failed, retrying" >&2; sleep $((try * 20))
  done
  echo "chr$c chunk $i: failed after 5 tries" >&2; return 1
}
export -f chunk_one
export out base release version sfx fields regions

for c in $chroms; do
  c=${c#chr}
  final=$out/gnomad.$release.v$version.slim.chr$c.vcf.bgz
  if [ -s "$final.tbi" ]; then echo "chr$c: done already"; continue; fi
  len=$(length "$c")
  n=$(( (len + chunk - 1) / chunk ))
  echo "chr$c: $n chunks, $(date +%T)"
  for ((i = 0; i < n; i++)); do
    echo "$c $((i * chunk + 1)) $(( (i + 1) * chunk < len ? (i + 1) * chunk : len )) $i"
  done | xargs -P "$jobs" -L 1 bash -c 'chunk_one "$@"' _
  parts=()
  for ((i = 0; i < n; i++)); do
    [ -s "$out/tmp/chr$c.$i.bcf" ] && parts+=("$out/tmp/chr$c.$i.bcf")
  done
  if [ ${#parts[@]} -eq 0 ]; then echo "chr$c: no records"; continue; fi
  bcftools concat --naive "${parts[@]}" -Ob -o "$out/tmp/chr$c.bcf"
  bcftools view "$out/tmp/chr$c.bcf" -Oz -o "$final.tmp" && mv "$final.tmp" "$final"
  tabix -f -p vcf "$final"
  rm -f "$out/tmp/chr$c".*
  echo "chr$c: $(du -h "$final" | cut -f1), $(date +%T)"
done
echo "extract.sh: finished $(date +%T)"
