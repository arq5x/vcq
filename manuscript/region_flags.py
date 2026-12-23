"""Read the region-removal runs: which windows were flagged, and who lost calls.

    python manuscript/region_flags.py DATA_DIR

Reads the reports ``remove_regions.sh`` wrote and compares each with the run
on the unaltered cohort at the same window size. A window counts as hit when
any of a removed region lies in it.
"""

from __future__ import annotations

import json
import os
import sys

import numpy as np

RUNS = [("all", "v25-MIXED"), ("all-100kb", "regions-none-100kb"), ("half", "v25-MIXED"),
        ("halfref", "v25-MIXED"), ("tenth", "v25-MIXED"), ("tenth1", "v25-MIXED")]


def load(data: str, run: str) -> dict:
    return json.load(open(os.path.join(data, "runs", run, "report.json")))


def bed(path: str) -> list[tuple[int, int, str]]:
    return [(int(f[1]), int(f[2]), f[3]) for f in (line.split() for line in open(path))]


def flag(row: dict | None) -> str:
    return "not listed" if row is None else (row["flag_pass"] if "flag_pass" in row else row["flag"]) or "-"


def ratio(row: dict) -> float:
    return row["ratio_pass"] if "ratio_pass" in row else row["ratio"]


def main(data: str) -> None:
    work = os.path.join(data, "regions")
    for name, control in RUNS:
        report, before = load(data, f"regions-{name}"), load(data, control)
        regions = bed(os.path.join(work, "one.bed" if name == "tenth1" else "regions.bed"))
        rows = {(r["start"], r["end"]): r for r in report["windows"]}
        base = {(r["start"], r["end"]): r for r in before["windows"]}
        print(f"\n== {name} (control {control})")
        for lo, hi, label in regions:
            hit = [k for k in base if k[0] < hi and k[1] > lo]
            if len(hit) > 6:
                found = sum(flag(rows.get(k)) == "dropout" for k in hit)
                highest = max((ratio(rows[k]) for k in hit if k in rows), default=float("nan"))
                print(f"{label:16s} {found} of {len(hit)} windows flagged (control "
                      f"{sum(flag(base[k]) == 'dropout' for k in hit)}), highest ratio {highest:.2f}, "
                      f"not listed {sum(k not in rows for k in hit)}")
                continue
            print(f"{label:16s}", "; ".join(
                f"{k[0] / 1e6:g}-{k[1] / 1e6:g} {ratio(base[k]):.2f}->"
                f"{ratio(rows[k]) if k in rows else float('nan'):.2f} {flag(rows.get(k))}" for k in hit))
        rest = [k for k in base if not any(k[0] < hi and k[1] > lo for lo, hi, _ in regions)]
        moved = [k for k in rest if k not in rows or flag(rows[k]) != flag(base[k])]
        shift = max(abs(ratio(rows[k]) - ratio(base[k])) for k in rest if k in rows)
        print(f"other windows {len(rest)}, flag changed {len(moved)}, largest ratio change {shift:.4f}; "
              f"flagged in the control {sum(flag(base[k]) != '-' for k in rest)}")
        was = {(e["estimator"], e["quantity"]): e for e in before["estimates"]}
        for e in report["estimates"]:
            b = was.get((e["estimator"], e["quantity"]))
            if b:
                print(f"  {e['estimator']:16s}{e['quantity']:12s}{b['value']:.4g} -> {e['value']:.4g} "
                      f"({e['low']:.4g} to {e['high']:.4g})")
        listed = os.path.join(work, ("half" if name.startswith("half") else "tenth") + ".txt")
        if name.startswith("all"):
            continue
        altered = set(open(listed).read().split())
        old = {s["sample"]: s for s in before["samples"]}
        for group, keep in (("altered", True), ("untouched", False)):
            people = [s for s in report["samples"] if (s["sample"] in altered) == keep]
            change = np.array([s["nonref_per_mb"] / old[s["sample"]]["nonref_per_mb"] for s in people])
            flagged = [sum(bool(s["outlier"]) for s in rows_) for rows_ in ([old[s["sample"]] for s in people], people)]
            print(f"  {group}: {len(people)} people, calls per Mb x{np.median(change):.3f}; "
                  f"outlier flag {flagged[0]} -> {flagged[1]}")
            kinds: dict[str, int] = {}
            for s in people:
                if s["outlier"]:
                    kinds[s["outlier"]] = kinds.get(s["outlier"], 0) + 1
            print("    flags now:", kinds)
        tests = os.path.join(data, "runs", f"regions-{name}", "group_tests.tsv")
        with open(tests) as handle:
            header = handle.readline().rstrip("\n").split("\t")
            hits = [dict(zip(header, line.rstrip("\n").split("\t"))) for line in handle]
        for t in hits:
            q = t.get("q_vs_rest") or t.get("q_across_groups")
            if t["column"] == "batch" and q and float(q) < 0.05 and t["group"] != "untouched":
                print(f"    test: {t['metric']:24s}{t['group']:10s}{t['value']} against {t['rest']}, q {float(q):.2g}")


if __name__ == "__main__":
    main(sys.argv[1])
