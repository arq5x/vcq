#!/usr/bin/env bash
# SLURM job for build.sh. Fill in the account and partition, then:
#   sbatch scripts/gnomad_bundle/slurm.sh genomes /scratch/$USER/vcq-bundles
#   sbatch scripts/gnomad_bundle/slurm.sh exomes /scratch/$USER/vcq-bundles capture.bed
#
#SBATCH --job-name=vcq-gnomad-bundle
#SBATCH --account=FILL_IN
#SBATCH --partition=FILL_IN
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=24:00:00
#SBATCH --output=vcq-gnomad-bundle.%j.log
set -euo pipefail
release=${1:?release: genomes, exomes or joint}
out=${2:?output folder}
targets=${3:-}
here=${SLURM_SUBMIT_DIR:-$(pwd)}/scripts/gnomad_bundle
args=(--release "$release" --out "$out" --threads "${SLURM_CPUS_PER_TASK:-16}" --jobs 12)
[ -n "$targets" ] && args+=(--targets "$targets")
"$here/build.sh" "${args[@]}"
