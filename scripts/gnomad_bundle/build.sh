#!/usr/bin/env bash
# Build a vcq gnomAD bundle from the public gnomAD release, end to end.
#
#   1. extract.sh: slim each chromosome's sites VCF to the counts vcq reads
#      (streamed over HTTPS, chunks in parallel; resumes after interruption)
#   2. vcq bundle gnomad: build the bundle from the slim files, in parallel
#   3. print the bundle's files, sizes and checksums, ready to upload
#
# Usage:
#   build.sh --release genomes --out work/ --threads 16
#   build.sh --release exomes --targets capture.bed --padding 50 --out work/ --threads 16
#
# Options:
#   --release genomes|exomes|joint   gnomAD v4.1 release to read (default genomes)
#   --out DIR                        working folder: slim/ (the extracted VCFs) and the bundle
#   --name NAME                      bundle folder name (default gnomad.<release>.v4.1.<assay>.GRCh38)
#   --targets BED --padding N        exome bundle over these targets (padding default 50)
#   --threads N                      worker processes for the bundle build (default 8)
#   --jobs N                         parallel HTTPS reads during extraction (default 8)
#   --chroms "1 2 ... X"             chromosomes (default 1-22 and X)
#   --source DIR_OR_URL              gnomAD files from a local copy instead of Google Cloud
#   --vcq PATH                       vcq executable (default: vcq on PATH)
#   --remove-slim                    delete the slim VCFs once the bundle is built
#
# A genome build reads the whole release (about 700 million records); on a
# 16-core node with a fast link, expect a few hours for extraction and well
# under an hour for the build. See scripts/gnomad_bundle/README.md.
set -euo pipefail

here=$(cd "$(dirname "$0")" && pwd)
release=genomes
out=""
name=""
targets=""
padding=50
threads=8
jobs=8
chroms="$(seq -s ' ' 1 22) X"
source=""
vcq=vcq
remove_slim=0

usage() { sed -n '2,27p' "$0" | sed 's/^# \{0,1\}//'; exit "${1:-0}"; }
while [ $# -gt 0 ]; do
  case $1 in
    --release) release=$2; shift 2 ;;
    --out) out=$2; shift 2 ;;
    --name) name=$2; shift 2 ;;
    --targets) targets=$2; shift 2 ;;
    --padding) padding=$2; shift 2 ;;
    --threads) threads=$2; shift 2 ;;
    --jobs) jobs=$2; shift 2 ;;
    --chroms) chroms=$2; shift 2 ;;
    --source) source=$2; shift 2 ;;
    --vcq) vcq=$2; shift 2 ;;
    --remove-slim) remove_slim=1; shift ;;
    -h|--help) usage 0 ;;
    *) echo "build.sh: unknown option $1" >&2; usage 1 ;;
  esac
done
[ -n "$out" ] || { echo "build.sh: --out is required" >&2; exit 1; }
command -v "$vcq" >/dev/null || { echo "build.sh: no vcq at '$vcq' (pip install vcq, or pass --vcq)" >&2; exit 1; }
mkdir -p "$out"
out=$(cd "$out" && pwd)
assay=genome
[ -n "$targets" ] && assay=exome
[ -n "$name" ] || name=gnomad.$release.v4.1.$assay.GRCh38
log=$out/$name.build.log
echo "build.sh: $release ($assay) into $out/$name, log $log"
exec > >(tee -a "$log") 2>&1
echo "== $(date '+%F %T') vcq $("$vcq" --version 2>/dev/null || echo '?'), bcftools $(bcftools --version | head -1)"

# 1. Extract. For an exome, read the padded targets plus the 200 bp margin
# the bundle records occupancy in, plus 50 bp to spare.
extract=(--release "$release" --jobs "$jobs" --chroms "$chroms" --out "$out/slim")
[ -n "$source" ] && extract+=(--source "$source")
if [ "$assay" = exome ]; then
  regions=$out/regions.bed
  widen=$((padding + 250))
  grep -vE '^(track|browser|#)' "$targets" \
    | awk -v OFS='\t' -v w="$widen" '{c = $1 ~ /^chr/ ? $1 : "chr" $1; s = $2 - w; if (s < 0) s = 0; print c, s, $3 + w}' \
    | sort -k1,1 -k2,2n \
    | awk -v OFS='\t' '$1 == c && $2 <= e {if ($3 > e) e = $3; next}
                       {if (c != "") print c, s, e; c = $1; s = $2; e = $3}
                       END {if (c != "") print c, s, e}' > "$regions"
  extract+=(--regions "$regions")
fi
echo "== $(date +%T) extract"
"$here/extract.sh" "${extract[@]}"

# 2. Build.
sites=()
for c in $chroms; do
  f=$out/slim/gnomad.$release.v4.1.slim.chr${c#chr}.vcf.bgz
  [ -s "$f" ] && sites+=("$f")
done
[ ${#sites[@]} -gt 0 ] || { echo "build.sh: no extracted files in $out/slim" >&2; exit 1; }
build=(bundle gnomad --sites "${sites[@]}" --threads "$threads" --out "$out/$name")
[ "$assay" = exome ] && build+=(--assay exome --targets "$targets" --padding "$padding")
[ "$release" = joint ] && build+=(--field-format '{stat}_joint_{group}')
echo "== $(date +%T) build"
rm -rf "$out/$name"
"$vcq" "${build[@]}"

# 3. Report what to upload.
echo "== $(date +%T) files (bundle.json lists each with its SHA-256)"
(cd "$out" && du -ah "$name" | sort -k2)
echo "total $(du -sh "$out/$name" | cut -f1)"
[ "$remove_slim" = 1 ] && rm -rf "$out/slim"
echo "== $(date +%T) done: $out/$name"
