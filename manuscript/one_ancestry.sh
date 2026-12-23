#!/bin/bash
# Run vcq on each superpopulation alone, and on a mixed cohort of similar size.
#
#   manuscript/one_ancestry.sh DATA_DIR CALLSET.bcf TAG BUNDLE [NAME...]
#
# NAME is AFR, AMR, EAS, EUR, SAS or MIXED (default: all six). MIXED is whole
# families drawn at random from every superpopulation until 640 samples, the
# control for cohort size. Sites nobody in a subset carries are dropped.
# Reports go to DATA_DIR/runs/TAG-NAME/. The names run at the same time.
set -euo pipefail
DATA=$1 CALLSET=$2 TAG=$3 BUNDLE=$4; shift 4
[ $# -gt 0 ] || set -- AFR AMR EAS EUR SAS MIXED
HERE=$(cd "$(dirname "$0")" && pwd)
PY=${PYTHON:-python}
mkdir -p "$DATA/subsets"

"$PY" - "$DATA" "$CALLSET" <<'PYTHON'
import random
import sys

from vcq.scan import reader

data, callset = sys.argv[1:]
order = reader.sample_names(callset)
keep = set(order)
group = {f[1]: f[6] for f in (line.split() for line in open(f"{data}/population.txt"))}
root = {s: s for s in order}


def find(x):
    while root[x] != x:
        x = root[x]
    return x


for line in list(open(f"{data}/pedigree_info.txt"))[1:]:
    child, father, mother, _ = line.split()
    for parent in (father, mother):
        if child in keep and parent in keep:
            root[find(child)] = find(parent)
families = {}
for s in order:
    families.setdefault(find(s), []).append(s)
members = list(families.values())
random.Random(1).shuffle(members)
mixed = set()
for family in members:
    if len(mixed) < 640:
        mixed.update(family)
for name in ("AFR", "AMR", "EAS", "EUR", "SAS", "MIXED"):
    chosen = [s for s in order if (s in mixed if name == "MIXED" else group[s] == name)]
    with open(f"{data}/subsets/{name}.txt", "w") as out:
        out.write("\n".join(chosen) + "\n")
    print(name, len(chosen))
PYTHON

one() {
  local name=$1 out="$DATA/subsets/$TAG-$1"
  bcftools view -S "$DATA/subsets/$name.txt" -c 1 -Ob -o "$out.bcf" "$CALLSET"
  bcftools index -f "$out.bcf"
  bcftools view -S "$DATA/subsets/$name.txt" -Ob -o "$out.sites.bcf" "$DATA/panel_sites.bcf"
  bcftools index -f "$out.sites.bcf"
  "$PY" "$HERE/pilot.py" "$DATA" "$TAG-$name" "$out.bcf" "$BUNDLE" --threads 1 --sites "$out.sites.bcf"
}

pids=()
for name in "$@"; do one "$name" > "$DATA/subsets/$TAG-$name.log" 2>&1 & pids+=($!); done
failed=0
for pid in "${pids[@]}"; do wait "$pid" || failed=1; done
exit $failed
