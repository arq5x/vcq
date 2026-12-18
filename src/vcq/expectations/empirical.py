"""Expectations from a reference panel, stored as a small JSON bundle.

The bundle holds one thing of substance: the panel's carrier histogram per
megabase (how many sites have 1, 2, 3, ... carriers among the panel's
people). Every expectation is derived from it by hypergeometric
subsampling, so no demographic model is assumed. The panel's own history is
the model.

Build a bundle with ``vcq bundle build`` or :func:`build_bundle`.
"""

from __future__ import annotations

import json
from dataclasses import dataclass, replace
from functools import lru_cache

import numpy as np
from scipy.stats import hypergeom

from vcq.config import RunConfig, core_name
from vcq.expectations.base import difficult_meta, territory_meta
from vcq.scan.reader import sample_names
from vcq.scan.sketch import Pedigree
from vcq.scan.territory import Territory
from vcq.stats.binomial import thin

BUNDLE_VERSION = 3
LOADABLE_VERSIONS = (1, 2, 3)


@lru_cache(maxsize=8)
def subsample_pmf(n_total: int, n_sub: int) -> np.ndarray:
    """Hypergeometric table for subsampling people.

    Returns ``P`` with shape ``(n_sub + 1, n_total + 1)`` where ``P[k, c]``
    is the probability that a site with ``c`` carriers among ``n_total``
    people has exactly ``k`` carriers in a random subsample of ``n_sub``.
    Cached and read-only: a run projects every stratum and bootstrap
    replicate with the same table, and for thousands of people it takes
    seconds to build.
    """
    k = np.arange(n_sub + 1)[:, None]
    c = np.arange(n_total + 1)[None, :]
    table = hypergeom.pmf(k, n_total, c, n_sub)
    table.flags.writeable = False
    return table


def observed_sites(hist: np.ndarray, n: np.ndarray) -> np.ndarray:
    """Expected number of variable sites in subsamples, from a carrier histogram.

    For a site with ``c`` carriers among ``N`` people, the chance it is
    variable among ``n`` of them is ``1 - C(N - c, n) / C(N, n)``. Summing
    over sites gives the rarefaction curve exactly, with no resampling.

    Parameters
    ----------
    hist
        Carrier histogram of length ``N + 1``.
    n
        Subsample sizes, each at most ``N``.
    """
    total = len(hist) - 1
    c = np.arange(total + 1)
    return np.array([(hist * (1 - hypergeom.pmf(0, total, c, m))).sum() for m in n])


@dataclass
class EmpiricalProvider:
    """Expectations derived from a reference panel's carrier histogram.

    Attributes
    ----------
    hist_per_mb
        Panel carrier histogram divided by the panel's autosomal length
        (with difficult regions, both over the main slice only).
    nonref
        Mean non-reference genotypes per panel sample per Mb.
    meta
        Provenance: panel size, build, source file, bundle version, and
        ``difficult`` (the regions set aside, ``None`` without any; from
        version 3).
    """

    hist_per_mb: np.ndarray
    nonref: float
    meta: dict

    @property
    def max_n(self) -> int:
        return len(self.hist_per_mb) - 1

    def _pmf(self, n: int) -> np.ndarray:
        """Cached subsampling table; the hypergeometric call is the slow part."""
        cache = self.__dict__.setdefault("_pmf_cache", {})
        if n not in cache:
            cache[n] = subsample_pmf(self.max_n, n)
        return cache[n]

    def sites_per_mb(self, n: np.ndarray, miss: float = 0.0) -> np.ndarray:
        out = []
        for m in np.atleast_1d(n):
            pmf = self._pmf(int(m))                        # (m + 1, N + 1)
            powers = float(miss) ** np.arange(int(m) + 1)  # P(all k carriers missed)
            lost = powers @ pmf                            # per carrier count c
            out.append(float((self.hist_per_mb * (1 - lost)).sum()))
        return np.array(out)

    def carrier_spectrum(self, n: int, miss: float = 0.0) -> np.ndarray:
        spectrum = self._pmf(n) @ self.hist_per_mb
        if miss <= 0:
            return spectrum
        # Missing genotypes after subsampling people equals subsampling after
        # missing them, and thinning the small (n + 1)-long spectrum is cheaper.
        return thin(spectrum, miss)

    def nonref_per_mb(self) -> float:
        return self.nonref

    # ----------------------------------------------------------------- files
    def save(self, path: str) -> None:
        with open(path, "w") as out:
            json.dump(
                {"meta": self.meta, "nonref_per_mb": self.nonref,
                 "hist_per_mb": self.hist_per_mb.tolist()},
                out,
            )

    @classmethod
    def load(cls, path: str) -> "EmpiricalProvider":
        with open(path) as handle:
            data = json.load(handle)
        if data["meta"].get("bundle_version") not in LOADABLE_VERSIONS:
            raise ValueError(f"{path}: unsupported bundle version (loadable: {LOADABLE_VERSIONS})")
        return cls(np.array(data["hist_per_mb"]), data["nonref_per_mb"], data["meta"])


def build_bundle(
    panel_vcf: str, config: RunConfig, targets: Territory | None = None, chroms: list[str] | None = None
) -> EmpiricalProvider:
    """Scan a reference panel VCF and derive an expectations bundle.

    The panel should be high-quality, unrelated, and from the same
    population as the cohorts it will be compared with.

    Parameters
    ----------
    targets
        Capture territory for an exome bundle (``Territory.from_bed``). Sites
        outside it are dropped and the rates divide by the targets on the
        contigs scanned. ``None`` builds a genome bundle over whole contigs.
    chroms
        Contigs (as the panel names them) to scan; ``None`` for all. With
        ``config.difficult``, the scan sees the regions on these contigs only
        while ``meta["difficult"]`` records the whole set's fingerprint, as a
        ``--chroms`` run does, so runs with or without ``--chroms`` accept it.

    With ``config.difficult`` (the whole-genome set, as a run builds it),
    the scan sets sites in the regions aside and the histogram and the
    non-reference rate divide by the territory less the regions;
    ``meta["difficult"]`` records them, so a run that splits differently
    refuses the bundle.
    """
    # Local import: api depends on this package's siblings.
    from vcq.api import _whole_contigs
    from vcq.scan import scan

    samples = sample_names(panel_vcf)
    difficult = config.difficult
    if difficult is not None and chroms is not None:
        difficult = difficult.restricted(difficult.union().covering(chroms))
    result = scan(panel_vcf, Pedigree.unrelated(samples), replace(config, targets=targets, difficult=difficult),
                  chroms=chroms)
    counters = result.counters
    scanned = set(counters.chrom_nonref)
    if targets is not None:
        autosome_mb = targets.covering(scanned).autosome_mb
        recorded = targets
    else:
        spans, _ = _whole_contigs(scanned, result.contigs, config.genome)
        recorded = Territory.from_regions(spans, config.genome)
        autosome_mb = recorded.autosome_mb
    if difficult is not None:
        # The scan's counters are the main slice's, so are the bases.
        scanned_territory = targets.covering(scanned) if targets is not None else recorded
        autosome_mb = scanned_territory.subtract(difficult.union()).autosome_mb
    hist = counters.total_carrier_hist().astype(float) / autosome_mb
    nonref = float((counters.het + counters.homalt).mean() / autosome_mb)
    meta = {
        "bundle_version": BUNDLE_VERSION,
        "build": config.genome.name,
        "panel": panel_vcf,
        "n_panel": len(samples),
        "autosome_mb": autosome_mb,
        **territory_meta(recorded),
        "difficult": difficult_meta(config.difficult),
        # A run on other contigs only has the pooled density to compare with.
        "contigs": sorted(core_name(c) for c in scanned),
    }
    if config.difficult is not None:
        meta["territory_autosome_mb"] = autosome_mb
    return EmpiricalProvider(hist, nonref, meta)
