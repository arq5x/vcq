"""Expectations projected from gnomAD allele and genotype counts.

gnomAD publishes, per site and per genetic-ancestry group, the allele count
(AC), the allele number (AN) and the number of homozygotes (nhomalt). From
those three numbers this module derives what an error-free cohort of ``n``
unrelated people with a given ancestry mix should look like:

* the carrier spectrum (sites per Mb with exactly ``k`` carriers),
* the discovery curve (variable sites per Mb as ``n`` grows),
* heterozygous and homozygous genotypes per sample per Mb,
* the share of a person's variants that gnomAD has never seen.

No demographic model is assumed. A new random sample of ``n`` people from a
population has the same distribution as ``n`` people subsampled from a panel
drawn from that population, so the panel's own history is the model. The
projection uses the binomial limit of that subsampling, which is accurate to
a relative error of about ``n / panel size``; ``max_n`` enforces a 2% bound.

A cohort drawn from several groups is handled per site, not per group: the
carriers among ``n_g`` people from each group are binomial with that group's
carrier frequency, and the cohort's carrier count is their sum. Sites are
therefore stored by their joint carrier frequency across groups.

:class:`GnomadProvider` implements :class:`vcq.expectations.base.ExpectationProvider`,
so every estimator that accepts a bundle (for example ``rarefaction``) works
with it unchanged. See docs/expectations/gnomad.md.
"""

from __future__ import annotations

import json
from collections.abc import Iterable, Mapping
from dataclasses import dataclass

import numpy as np
from scipy.signal import fftconvolve
from scipy.stats import binom

BUNDLE_VERSION = 1
BUNDLE_KIND = "gnomad"

#: Carrier-frequency grid: log-spaced, 30 bins per decade from 1e-7 to 1.
#: Bin -1 means "no carriers in this group".
BINS_PER_DECADE = 30
LOG10_FLOOR = -7.0
N_BINS = int(-LOG10_FLOOR * BINS_PER_DECADE) + 1

#: Cells convolved at a time in :meth:`GnomadProvider.carrier_spectrum`.
CHUNK = 2048

#: Largest cohort size as a fraction of the smallest contributing panel.
MAX_N_FRACTION = 0.02

#: Key under which a site's all-of-gnomAD counts are passed (optional).
TOTAL = "total"

#: One site: group name to ``(AC, AN, nhomalt)``.
SiteCounts = Mapping[str, tuple[int, int, int]]


def frequency_bins(q: np.ndarray) -> tuple[int, ...]:
    """Grid bin of each group's carrier frequency; -1 where it is zero."""
    with np.errstate(divide="ignore"):
        position = np.floor((np.log10(q) - LOG10_FLOOR) * BINS_PER_DECADE)
    return tuple(np.where(q > 0, np.clip(position, 0, N_BINS - 1), -1).astype(int).tolist())


def allocate(n: int, weights: np.ndarray) -> np.ndarray:
    """Split ``n`` people across groups in proportion to ``weights``.

    Uses the largest-remainder rule so the parts are integers that sum to ``n``.
    """
    exact = n * weights
    parts = np.floor(exact).astype(int)
    order = np.argsort(-(exact - parts), kind="stable")
    parts[order[: n - parts.sum()]] += 1
    return parts


@dataclass
class GnomadProvider:
    """Expectations for a cohort with a fixed ancestry mix.

    Attributes
    ----------
    cells_per_mb
        Sites per Mb in each occupied cell of the joint frequency grid,
        shape ``(cells,)``.
    q
        Mean carrier frequency of each cell's sites in each group, shape
        ``(cells, groups)``. Carrier frequency is the chance that one random
        person from the group carries the alternate allele:
        ``(AC - nhomalt) / (AN / 2)``.
    weights
        Fraction of the cohort drawn from each group, shape ``(groups,)``.
    genotypes
        Per sample per Mb: ``het`` and ``homalt`` from gnomAD genotype counts
        (a cohort of people who each belong to one group), ``het_admixed``
        and ``homalt_admixed`` under random mating at the mixed allele
        frequency (a cohort of people who each carry the mix), and
        ``wahlund``, the heterozygote deficit expected from pooling groups.
    novel_per_mb
        Expected variants per sample per Mb that are absent from gnomAD, or
        ``None`` when all-of-gnomAD counts were not supplied.
    meta
        Provenance: weights, panel sizes, callable length, bundle version.
    """

    cells_per_mb: np.ndarray
    q: np.ndarray
    weights: np.ndarray
    genotypes: dict[str, float]
    novel_per_mb: float | None
    meta: dict

    # -------------------------------------------------- ExpectationProvider
    @property
    def max_n(self) -> int:
        people = np.array([self.meta["panel_people"][g] for g in self.meta["weights"]])
        return int((MAX_N_FRACTION * people / self.weights).min())

    def carrier_spectrum(self, n: int, miss: float = 0.0) -> np.ndarray:
        """Expected sites per Mb by number of carriers among ``n`` people.

        Parameters
        ----------
        n
            Number of unrelated people, split across groups by ``weights``
            (see :func:`allocate`).
        miss
            Probability that each true non-reference genotype is missed.

        Returns
        -------
        Array of length ``n + 1``; entry ``k`` is the density of sites with
        exactly ``k`` called carriers. Entry 0 holds sites that exist in the
        panel but are invariant in the cohort.
        """
        parts = allocate(n, self.weights)
        out = np.zeros(n + 1)
        for start in range(0, len(self.cells_per_mb), CHUNK):
            rows = slice(start, start + CHUNK)
            pmf = np.ones((len(self.cells_per_mb[rows]), 1))
            for g, n_g in enumerate(parts):
                k = np.arange(n_g + 1)[None, :]
                group = binom.pmf(k, n_g, self.q[rows, g, None] * (1.0 - miss))
                pmf = group if pmf.shape[1] == 1 else fftconvolve(pmf, group, axes=1)
            out += self.cells_per_mb[rows] @ np.clip(pmf, 0.0, None)
        return out

    def sites_per_mb(self, n: np.ndarray, miss: float = 0.0) -> np.ndarray:
        log_absent = np.log1p(-np.minimum(self.q * (1.0 - miss), 1 - 1e-12))  # (cells, groups)
        return np.array(
            [
                float((self.cells_per_mb * -np.expm1(log_absent @ allocate(int(m), self.weights))).sum())
                for m in np.atleast_1d(n)
            ]
        )

    def nonref_per_mb(self) -> float:
        return float(self.cells_per_mb @ (self.q @ self.weights))

    # ----------------------------------------------------------------- files
    def save(self, path: str) -> None:
        with open(path, "w") as out:
            json.dump(
                {
                    "meta": self.meta,
                    "genotypes": self.genotypes,
                    "novel_per_mb": self.novel_per_mb,
                    "cells_per_mb": self.cells_per_mb.tolist(),
                    "q": self.q.tolist(),
                },
                out,
            )

    @classmethod
    def load(cls, path: str) -> "GnomadProvider":
        with open(path) as handle:
            data = json.load(handle)
        meta = data["meta"]
        if meta.get("bundle_kind") != BUNDLE_KIND or meta.get("bundle_version") != BUNDLE_VERSION:
            raise ValueError(f"{path}: not a gnomAD bundle of version {BUNDLE_VERSION}")
        return cls(
            np.array(data["cells_per_mb"]),
            np.array(data["q"]),
            np.array(list(meta["weights"].values())),
            data["genotypes"],
            data["novel_per_mb"],
            meta,
        )


def build_provider(
    sites: Iterable[SiteCounts],
    weights: Mapping[str, float],
    callable_mb: float,
    min_people: int = 100,
    source: str = "",
) -> GnomadProvider:
    """Accumulate gnomAD site counts into a provider for one ancestry mix.

    Parameters
    ----------
    sites
        One mapping per biallelic PASS site: group name to
        ``(AC, AN, nhomalt)``. Include the key ``"total"`` with all-of-gnomAD
        counts to enable the novelty expectation.
    weights
        Ancestry mix of the cohort: group name to fraction of samples.
        Normalized to sum to one.
    callable_mb
        Megabases over which ``sites`` were collected (the same callable
        regions the cohort VCF will be scanned on).
    min_people
        Sites where any weighted group has fewer than this many genotyped
        people are skipped and counted in ``meta["n_skipped"]``.
    source
        Free-text provenance stored in the bundle.
    """
    groups = [g for g, w in weights.items() if w > 0]
    w = np.array([weights[g] for g in groups], dtype=float)
    if not groups or not np.isfinite(w).all() or (w < 0).any():
        raise ValueError("weights must name at least one group with a positive weight")
    w = w / w.sum()

    cells: dict[tuple[int, ...], list] = {}  # bins -> [sites, summed q per group]
    sums = dict.fromkeys(("het", "homalt", "het_admixed", "homalt_admixed", "het_within"), 0.0)
    people_sum = np.zeros(len(groups))
    private = np.zeros(len(groups))
    n_used = n_skipped = 0
    saw_total = False

    for site in sites:
        counts = np.array([site[g] for g in groups], dtype=float)  # (groups, 3)
        ac, people, hom = counts[:, 0], counts[:, 1] / 2.0, counts[:, 2]
        if (people < min_people).any():
            n_skipped += 1
            continue
        n_used += 1
        people_sum += people
        carriers = ac - hom
        q = carriers / people
        if TOTAL in site:
            saw_total = True
            total_ac, _, total_hom = site[TOTAL]
            if total_ac - total_hom == 1:
                # A panel singleton is private to the one person carrying it.
                private += carriers == 1
        if not (q > 0).any():
            continue
        p = ac / (2.0 * people)
        p_mix = float(w @ p)
        cell = cells.setdefault(frequency_bins(q), [0, np.zeros(len(groups))])
        cell[0] += 1
        cell[1] += q
        sums["het"] += float(w @ ((ac - 2.0 * hom) / people))
        sums["homalt"] += float(w @ (hom / people))
        sums["het_admixed"] += 2.0 * p_mix * (1.0 - p_mix)
        sums["homalt_admixed"] += p_mix * p_mix
        sums["het_within"] += float(w @ (2.0 * p * (1.0 - p)))

    if n_used == 0:
        raise ValueError("no usable sites: check group names, AN and min_people")
    mean_people = people_sum / n_used
    genotypes = {k: v / callable_mb for k, v in sums.items() if k != "het_within"}
    genotypes["wahlund"] = (sums["het_admixed"] - sums["het_within"]) / callable_mb
    # Leave-one-out (Good-Turing): the variants a new person carries that the
    # panel lacks are as numerous as the variants private to one panel member.
    novel = float(w @ (private / mean_people)) / callable_mb if saw_total else None
    count = np.array([c[0] for c in cells.values()], dtype=float)
    q_mean = np.array([c[1] for c in cells.values()]) / count[:, None]
    meta = {
        "bundle_kind": BUNDLE_KIND,
        "bundle_version": BUNDLE_VERSION,
        "source": source,
        "weights": dict(zip(groups, w.tolist())),
        "panel_people": dict(zip(groups, mean_people.tolist())),
        "min_panel_people": float(mean_people.min()),
        "callable_mb": callable_mb,
        "n_sites": n_used,
        "n_skipped": n_skipped,
        "n_cells": len(cells),
    }
    return GnomadProvider(count / callable_mb, q_mean, w, genotypes, novel, meta)
