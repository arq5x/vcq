"""Experiment 3: does each ancestry group's carrier spectrum fit its own gnomAD group?

    python manuscript/ancestry_spectrum.py DATA_DIR BUNDLE [--processes 8]

Reads chr22.pass.bcf once. The people are the full run's unrelated set
(``runs/v25-ALL``), grouped by the project's own population labels, and
difficult regions are left out, as vcq leaves them out. Every group's
spectrum is projected to the same number of people (hypergeometric, so it is
the average over all possible draws). MIXED is an equal draw from the four
groups gnomAD covers, repeated ``MIXED_DRAWS`` times.

Fit is the Kullback-Leibler divergence of the observed shape from the
expected one, in bits per site: totals do not enter, because the bundle's
total is a genome-wide density and this is one chromosome. Intervals
resample 1 Mb windows. Writes ``DATA_DIR/ancestry_spectrum.json``.
"""

from __future__ import annotations

import argparse
import gzip
import json
import multiprocessing as mp
import os
from multiprocessing.pool import ThreadPool

import numpy as np
from cyvcf2 import VCF

import vcq
from vcq.estimators.spectrum import MISS_GRID, fit
from vcq.expectations.base import load_provider
from vcq.expectations.empirical import subsample_pmf
from vcq.stats.binomial import thin
from vcq.stats.neutral import neutral_carrier_spectrum
from vcq.stats.sfs_fit import bin_spectrum, default_bins, shape_fit

PEOPLE, SMALL = 350, 100  # AMR has 350 unrelated people; the two halves of AFR are compared at 100
MIXED_DRAWS = 10
REPLICATES = 1000
OWN = {"AFR": "afr", "AFR_continental": "afr", "AFR_admixed": "afr", "EAS": "eas", "EUR": "nfe", "SAS": "sas",
       "MIXED": "mix"}
WINDOW = 1_000_000


def groups_of(data: str) -> tuple[list[str], dict[str, np.ndarray]]:
    """The unrelated samples in the callset's order, and each group's members as a bool mask."""
    report = json.load(open(os.path.join(data, "runs", "v25-ALL", "report.json")))
    pruned = {p if isinstance(p, str) else p["sample"] for p in report["spectrum"]["pruned"]}
    people = [s["sample"] for s in report["samples"] if s["founder"] and s["sample"] not in pruned]
    assert len(people) == report["meta"]["n_spectrum"], (len(people), report["meta"]["n_spectrum"])
    table = {f[1]: (f[5], f[6]) for f in (line.split() for line in open(os.path.join(data, "population.txt")))}
    pop, sup = (np.array([table[s][i] for s in people]) for i in (0, 1))
    masks = {g: sup == g for g in ("AFR", "AMR", "EAS", "EUR", "SAS")}
    masks["AFR_admixed"] = np.isin(pop, ["ACB", "ASW"])
    masks["AFR_continental"] = masks["AFR"] & ~masks["AFR_admixed"]
    rng = np.random.default_rng(3)
    for i in range(MIXED_DRAWS):
        mask = np.zeros(len(people), dtype=bool)
        for g, n in zip(("AFR", "EAS", "EUR", "SAS"), (88, 87, 88, 87)):
            mask[rng.choice(np.flatnonzero(masks[g]), n, replace=False)] = True
        masks[f"MIXED{i}"] = mask
    return people, masks


def scan(task: tuple) -> tuple[np.ndarray, np.ndarray]:
    """One window: carrier spectra ``(groups, people + 1)`` and het and hom-alt calls ``(groups, 2)``."""
    path, people, membership, start, bad = task
    vcf = VCF(path, gts012=True, samples=people)
    order = [vcf.samples.index(s) for s in people]
    n = membership.shape[1]
    hist, calls = np.zeros((n, len(people) + 1), dtype=np.int64), np.zeros((n, 2))
    rows: list[np.ndarray] = []

    def flush():
        g = np.stack(rows)[:, order]
        het, hom = (g == 1).astype(np.float32) @ membership, (g == 2).astype(np.float32) @ membership
        calls[:, 0] += het.sum(axis=0)
        calls[:, 1] += hom.sum(axis=0)
        k = (het + hom).round().astype(int)
        for j in range(n):
            hist[j] += np.bincount(k[:, j], minlength=len(people) + 1)
        rows.clear()

    for v in vcf(f"chr22:{start + 1}-{start + WINDOW}"):
        if not start < v.POS <= start + WINDOW:
            continue  # a deletion that starts in the window before
        i = np.searchsorted(bad[:, 0], v.POS, side="left") - 1  # 0-based starts below POS
        if i >= 0 and v.POS <= bad[i, 1]:
            continue
        rows.append(np.array(v.gt_types, dtype=np.uint8))
        if len(rows) == 5000:
            flush()
    if rows:
        flush()
    return hist, calls


def difficult() -> np.ndarray:
    path = os.path.join(os.path.dirname(vcq.__file__), "data", "difficult", "GRCh38.bed.gz")
    rows = sorted((int(f[1]), int(f[2])) for f in (line.split() for line in gzip.open(path, "rt"))
                  if f and f[0] in ("chr22", "22"))
    merged: list[list[int]] = []
    for lo, hi in rows:
        if merged and lo <= merged[-1][1]:
            merged[-1][1] = max(merged[-1][1], hi)
        else:
            merged.append([lo, hi])
    return np.array(merged)


def kl(observed: np.ndarray, expected: np.ndarray, first: int) -> np.ndarray:
    """Shape misfit in bits per site over bins ``first`` onward."""
    return shape_fit(observed[first:], expected[first:]).kl_bits


def main(data: str, bundle: str, processes: int) -> None:
    people, masks = groups_of(data)
    names = list(masks)
    membership = np.stack([masks[g] for g in names], axis=1).astype(np.float32)
    bad = difficult()
    tasks = [(os.path.join(data, "chr22.pass.bcf"), people, membership, s, bad)
             for s in range(10_000_000, 51_000_000, WINDOW)]
    cache = os.path.join(data, "ancestry_spectrum.npz")
    if os.path.exists(cache) and np.array_equal(np.load(cache)["membership"], membership):
        saved = np.load(cache)
        parts = list(zip(saved["hist"], saved["calls"]))
    else:
        with mp.get_context("spawn").Pool(processes) as pool:
            parts = pool.map(scan, tasks, chunksize=1)
        np.savez_compressed(cache, membership=membership, hist=np.stack([h for h, _ in parts]),
                            calls=np.stack([c for _, c in parts]))
    parts = [p for p in parts if p[0][:, 1:].sum()]
    mb = json.load(open(os.path.join(data, "runs", "v25-ALL", "report.json")))["meta"]["autosome_mb"]
    provider = load_provider(bundle)
    even = dict(zip(provider.groups, [1.0] * len(provider.groups)))
    # About 13 s each, so each is computed once; numpy frees the GIL.
    wanted = [(e, n) for n in (PEOPLE, SMALL) for e in [*provider.groups, "mix"]]
    with ThreadPool(min(processes, 5)) as threads:
        expectations = dict(zip(wanted, threads.map(
            lambda t: provider.with_weights(even if t[0] == "mix" else {t[0]: 1.0}).carrier_spectrum(t[1]), wanted)))
    rng = np.random.default_rng(0)
    draws = rng.integers(0, len(parts), (REPLICATES, len(parts)))
    full_spectra: dict[tuple[str, int], np.ndarray] = {}
    out: dict = {"windows": len(parts), "mb": mb, "sizes": {}}

    def spectra(name: str, n: int) -> np.ndarray:
        """Binned spectra per window, shape ``(windows, bins)``, projected to ``n`` people."""
        j, size = names.index(name), int(masks[name].sum())
        down = np.eye(size + 1) if size == n else subsample_pmf(size, n)
        full = down @ np.stack([h[j, : size + 1] for h, _ in parts], axis=1).astype(float)
        full_spectra[name, n] = full.sum(axis=1)
        return np.stack([bin_spectrum(x, default_bins(n)) for x in full.T])

    for n, chosen in ((PEOPLE, ["AFR", "AFR_continental", "AMR", "EAS", "EUR", "SAS", "MIXED"]),
                      (SMALL, ["AFR_continental", "AFR_admixed", "EUR"])):
        bins = default_bins(n)
        whole = {e: expectations[e, n] for e in [*provider.groups, "mix"]}
        expected = {e: bin_spectrum(x, bins) for e, x in whole.items()}
        neutral = bin_spectrum(neutral_carrier_spectrum(n), bins)
        observed, table = {}, {}
        for g in chosen:
            members = [f"MIXED{i}" for i in range(MIXED_DRAWS)] if g == "MIXED" else [g]
            w = np.mean([spectra(m, n) for m in members], axis=0)
            observed[g] = w
            total = w.sum(axis=0)
            het, hom = np.mean([sum(c[names.index(m)] for _, c in parts) / masks[m].sum() for m in members], axis=0)
            resampled = w[draws].sum(axis=1)
            share = resampled[:, 0] / resampled.sum(axis=1)
            row = {"unrelated": int(masks[members[0]].sum()), "sites_per_mb": total.sum() / mb,
                   "het_per_person_per_mb": het / mb, "homalt_per_person_per_mb": hom / mb,
                   "singleton_share": [total[0] / total.sum(), *np.quantile(share, [0.025, 0.975])],
                   "shares": (total / total.sum()).tolist(), "fit": {}, "fit_without_singletons": {},
                   "neutral_kl": kl(total, neutral, 0)}
            for key, first in (("fit", 0), ("fit_without_singletons", 1)):
                boot = {e: np.array([kl(r, x, first) for r in resampled]) for e, x in expected.items()}
                for e, x in expected.items():
                    row[key][e] = {"kl": kl(total, x, first)}
                    own = OWN.get(g)
                    if own and e != own:  # positive: worse than the group's own expectation
                        row[key][e]["worse_by"] = np.quantile(boot[e] - boot[own], [0.025, 0.975]).tolist()
            own = OWN.get(g)
            if own:
                row["own_ratio"] = shape_fit(total, expected[own]).ratio.tolist()
            if g.startswith("AFR"):
                row["ratio_to_nfe"] = shape_fit(total, expected["nfe"]).ratio.tolist()
            table[g] = row
            if g in OWN and g != "MIXED":
                # What vcq's spectrum estimator would say with the right expectation and with nfe's.
                row["estimates"] = {
                    e: dict(zip(("fp_per_mb", "miss"), fit(
                        full_spectra[g, n], np.stack([thin(whole[e], float(m)) for m in MISS_GRID]), n, mb)))
                    for e in dict.fromkeys((own, "nfe"))}
                row["scale"] = {e: float(total.sum() / mb / expected[e].sum()) for e in dict.fromkeys((own, "nfe"))}
        out["sizes"][n] = {"bins": [f"{a}" if a == b else f"{a}-{b}" for a, b in bins], "groups": table,
                           "expected_singleton_share": {e: float(x[0] / x.sum()) for e, x in expected.items()}}
        # Paired by window: a difference in singleton share, and in shape, from AFR.
        first = chosen[0]
        for g in chosen[1:]:
            a, b = observed[first][draws].sum(axis=1), observed[g][draws].sum(axis=1)
            d = b[:, 0] / b.sum(axis=1) - a[:, 0] / a.sum(axis=1)
            table[g][f"singleton_share_minus_{first}"] = np.quantile(d, [0.025, 0.975]).tolist()
            if OWN.get(g) == OWN[first]:
                x = expected[OWN[first]]
                gap = [kl(q, x, 0) - kl(r, x, 0) for q, r in zip(a, b)]
                table[g][f"own_kl_minus_{first}"] = (-np.quantile(gap, [0.975, 0.025])).tolist()
            table[g][f"kl_{first}_from_this"] = kl(observed[first].sum(axis=0), observed[g].sum(axis=0), 0)
    with open(os.path.join(data, "ancestry_spectrum.json"), "w") as handle:
        json.dump(out, handle, indent=1)
    report(out)


def report(out: dict) -> None:
    for n, part in out["sizes"].items():
        print(f"\n== {n} people; bins {part['bins']}")
        print("expected singleton share", {e: round(x, 4) for e, x in part["expected_singleton_share"].items()})
        for g, r in part["groups"].items():
            lo_hi = " to ".join(f"{x:.4f}" for x in r["singleton_share"][1:])
            print(f"\n{g} ({r['unrelated']} unrelated): {r['sites_per_mb']:.0f} sites/Mb, "
                  f"het {r['het_per_person_per_mb']:.0f} hom {r['homalt_per_person_per_mb']:.0f} per person per Mb, "
                  f"singleton share {r['singleton_share'][0]:.4f} ({lo_hi}), neutral KL {r['neutral_kl']:.4f}")
            print("  shares", " ".join(f"{x:.4f}" for x in r["shares"]))
            for key in ("fit", "fit_without_singletons"):
                print(f"  {key:23s}", "; ".join(
                    f"{e} {x['kl']:.5f}" + (" ({:+.5f} to {:+.5f})".format(*x["worse_by"]) if "worse_by" in x else "")
                    for e, x in r[key].items()))
            for key in ("own_ratio", "ratio_to_nfe"):
                if key in r:
                    print(f"  {key:23s}", " ".join(f"{x:.3f}" for x in r[key]))
            for key in r:
                if key.startswith(("singleton_share_minus", "kl_", "own_kl", "estimates", "scale")):
                    print(f"  {key}", r[key])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("data")
    parser.add_argument("bundle")
    parser.add_argument("--processes", type=int, default=8)
    a = parser.parse_args()
    main(a.data, a.bundle, a.processes)
