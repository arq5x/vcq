#!/bin/bash
# Experiment 2: inject batch effects into half of the MIXED chr22 cohort and run vcq.
#
#     bash manuscript/batch_effects.sh DATA_DIR BUNDLE REF.fa
#
# Needs DATA_DIR/subsets/pass-MIXED*.bcf (one_ancestry.sh). One error type at a
# time: its four callsets (about 3.5 GB) are made, run and deleted. Reports go
# to DATA_DIR/runs/batch-*; batch_flags.py reads them.
set -euo pipefail
D=$1; B=$2; REF=$3; PY=${PYTHON:-.venv/bin/python}
IN=$D/subsets/pass-MIXED.bcf; W=$D/batch
mkdir -p "$W"

run() {  # run name, callset, further options
  local name=$1 file=$2; shift 2
  "$PY" manuscript/pilot.py "$D" "batch-$name" "$file" "$B" --threads 2 --sites "$D/subsets/pass-MIXED.sites.bcf" \
    --batch "$W/altered.txt" --skip spectrum rarefaction "$@" > "$W/$name.log" 2>&1
}

for kind in ref mis bias oxidation; do
  "$PY" manuscript/inject_batch.py "$D" "$REF" --kinds $kind > "$W/inject-$kind.log" 2>&1
  pids=""
  for file in "$W/$kind"-*.bcf; do
    run "$(basename "$file" .bcf)" "$file" & pids="$pids $!"
  done
  for p in $pids; do wait "$p"; done
  rm "$W/$kind"-*.bcf "$W/$kind"-*.bcf.csi
  echo "$kind done"
done
# The control: the same split of the unaltered cohort, and 50 random ones.
run none "$IN" --splits 50
echo "control done"
