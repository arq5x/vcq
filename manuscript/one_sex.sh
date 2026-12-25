#!/bin/bash
# Experiment 1: an all-male cohort against two sex-balanced ones of the same size.
#
#     bash manuscript/one_sex.sh DATA_DIR CHRX_DIR BUNDLE [TAG] [pilot.py options...]
#
# Needs DATA_DIR/chr22.pass.bcf and CHRX_DIR/chrX.pass.bcf (fetch_1kgp.sh). Two
# cohorts at a time: each callset (about 5 GB) is made, run and deleted.
# Reports go to DATA_DIR/runs/TAG-* (TAG: sex); one_sex.py compares them.
set -euo pipefail
D=$1; X=$2; B=$3; T=${4:-sex}; shift $(($# < 4 ? $# : 4)); PY=${PYTHON:-.venv/bin/python}; W=$D/sex
mkdir -p "$W"
"$PY" - "$D" "$W" <<'PYTHON'
import random, sys
data, out = sys.argv[1:]
rows = [line.split() for line in open(f"{data}/pedigree_info.txt")][1:]
sex = {r[0]: r[3] for r in rows}
group = {f[1]: f[6] for f in (line.split() for line in open(f"{data}/population.txt"))}
order = [s for s in open(f"{data}/samples.txt").read().split() if s in sex]
males = [s for s in order if sex[s] == "1"]
cohorts = {"males": set(males)}
for draw in (1, 2):
    rng, chosen = random.Random(draw), set()
    for g in sorted(set(group.values())):
        n = sum(group[s] == g for s in males)
        for code, k in (("1", n // 2), ("2", n - n // 2)):
            chosen.update(rng.sample([s for s in order if group[s] == g and sex[s] == code], k))
    cohorts[f"balanced{draw}"] = chosen
for name, chosen in cohorts.items():
    open(f"{out}/{name}.txt", "w").write("\n".join(s for s in order if s in chosen) + "\n")
    print(name, len(chosen), "males", sum(sex[s] == "1" for s in chosen))
PYTHON

one() {
  local name=$1 list=$W/$1.txt; shift
  bcftools concat -Ou "$D/chr22.pass.bcf" "$X/chrX.pass.bcf" | bcftools view -S "$list" -c 1 -Ob -o "$W/$name.bcf" -
  bcftools index -f "$W/$name.bcf"
  bcftools view -S "$list" -Ob -o "$W/$name.sites.bcf" "$D/panel_sites.bcf"
  bcftools index -f "$W/$name.sites.bcf"
  "$PY" manuscript/pilot.py "$D" "$T-$name" "$W/$name.bcf" "$B" --threads 4 --sites "$W/$name.sites.bcf" \
    --chroms chr22 chrX "$@"
  rm "$W/$name.bcf" "$W/$name.bcf.csi"
}
one males "$@" > "$W/males.log" 2>&1 & first=$!
one balanced1 "$@" > "$W/balanced1.log" 2>&1 & second=$!
wait $first; wait $second
one balanced2 "$@" > "$W/balanced2.log" 2>&1
echo done
