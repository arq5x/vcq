"""Coalescent simulation of a gnomAD-like panel and an independent cohort.

Used by the validation benchmark and the slow tests. Requires msprime.
"""

from __future__ import annotations

from collections.abc import Callable

import msprime
import numpy as np


def demography(two_groups: bool) -> msprime.Demography:
    """A bottleneck followed by fast growth; optionally two diverged groups."""
    d = msprime.Demography()
    d.add_population(name="A", initial_size=200_000, growth_rate=0.02)
    if two_groups:
        d.add_population(name="B", initial_size=100_000, growth_rate=0.02)
        d.add_population(name="ANC", initial_size=10_000)
        d.add_population_parameters_change(time=230, growth_rate=0, population="A")
        d.add_population_parameters_change(time=230, growth_rate=0, population="B")
        d.add_population_split(time=2_000, derived=["A", "B"], ancestral="ANC")
    else:
        d.add_population_parameters_change(time=230, growth_rate=0, population="A")
        d.add_population_parameters_change(time=2_000, initial_size=10_000, population="A")
    return d


def simulate(
    panel: dict[str, int],
    cohort: dict[str, int],
    windows: int,
    window_mb: float,
    seed: int,
    ti_fraction: Callable[[np.ndarray], np.ndarray] | None = None,
):
    """Simulate panel site counts and cohort carrier spectra.

    Parameters
    ----------
    panel, cohort
        Group name to number of diploid people.
    ti_fraction
        Optional: maps panel allele frequencies, shape ``(sites,)``, to the
        probability that each site is a transition. When given, every site is
        drawn a transition (A>G) or transversion (A>C), each panel site gets
        ``"variant": ("chr1", pos, ref, alt)``, and a sixth value is returned.

    Returns
    -------
    sites
        List of ``{group: (AC, AN, nhomalt), "total": ...}`` for the panel.
    spectra
        Cohort carrier spectra per window, shape ``(windows, n + 1)``.
    genotypes
        Mean ``(het, homalt, novel)`` genotype counts per cohort sample per
        Mb; ``novel`` counts genotypes at sites the panel does not have.
    carriers
        Per window, a boolean matrix ``(sites, cohort people)`` of carriers,
        for error injection.
    transitions
        Only with ``ti_fraction``: per window, a boolean array, one entry per
        row of that window's ``carriers``, True for a transition.
    """
    groups = sorted(panel)
    n_cohort = sum(cohort.values())
    samples = {g: panel[g] + cohort.get(g, 0) for g in groups}
    sites, spectra, carrier_sets, transitions = [], [], [], []
    rng = np.random.default_rng(seed)
    het = hom = novel = 0.0
    for w in range(windows):
        ts = msprime.sim_ancestry(
            samples,
            demography=demography(len(groups) > 1),
            sequence_length=window_mb * 1e6,
            recombination_rate=1e-8,
            random_seed=seed + w,
        )
        ts = msprime.sim_mutations(
            ts, rate=1.25e-8, random_seed=seed + w, model=msprime.BinaryMutationModel(), discrete_genome=False
        )
        dosage = ts.genotype_matrix().astype(np.int8)
        dosage = dosage[:, 0::2] + dosage[:, 1::2]  # (sites, people)
        start, panel_cols, cohort_cols = 0, {}, []
        for g in groups:
            panel_cols[g] = slice(start, start + panel[g])
            cohort_cols.extend(range(start + panel[g], start + samples[g]))
            start += samples[g]
        stats = {g: (dosage[:, c].sum(axis=1), (dosage[:, c] == 2).sum(axis=1)) for g, c in panel_cols.items()}
        total_ac = sum(s[0] for s in stats.values())
        total_hom = sum(s[1] for s in stats.values())
        total_an = 2 * sum(panel.values())
        if ti_fraction is not None:
            is_ti = rng.random(len(total_ac)) < ti_fraction(total_ac / total_an)
            # Windows laid end to end on one contig, so positions are distinct across windows.
            pos = (w * window_mb * 1e6 + ts.tables.sites.position).astype(np.int64) + 1
        for i in np.flatnonzero(total_ac > 0):
            site = {g: (int(stats[g][0][i]), 2 * panel[g], int(stats[g][1][i])) for g in groups}
            site["total"] = (int(total_ac[i]), total_an, int(total_hom[i]))
            if ti_fraction is not None:
                site["variant"] = ("chr1", int(pos[i]), "A", "G" if is_ti[i] else "C")
            sites.append(site)
        mine = dosage[:, cohort_cols]
        carriers = mine > 0
        spectra.append(np.bincount(carriers.sum(axis=1), minlength=n_cohort + 1))
        carrier_sets.append(carriers[carriers.any(axis=1)])
        if ti_fraction is not None:
            transitions.append(is_ti[carriers.any(axis=1)])
        het += (mine == 1).sum()
        hom += (mine == 2).sum()
        novel += carriers[total_ac == 0].sum()
    scale = n_cohort * windows * window_mb
    out = sites, np.array(spectra), (het / scale, hom / scale, novel / scale), carrier_sets
    return out if ti_fraction is None else (*out, transitions)


def inject_errors(carrier_sets, n: int, window_mb: float, fp_per_mb: float, miss: float, seed: int) -> np.ndarray:
    """Carrier spectra per window after dropping genotypes and adding singleton false positives."""
    rng = np.random.default_rng(seed)
    out = []
    for carriers in carrier_sets:
        kept = carriers & (rng.random(carriers.shape) >= miss)
        spectrum = np.bincount(kept.sum(axis=1), minlength=n + 1)
        spectrum[1] += rng.poisson(fp_per_mb * n * window_mb)
        out.append(spectrum)
    return np.array(out)
