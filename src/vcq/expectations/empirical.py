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
from dataclasses import dataclass

import numpy as np
from scipy.stats import binom, hypergeom

from vcq.config import RunConfig
from vcq.scan.reader import sample_names
from vcq.scan.sketch import Pedigree

BUNDLE_VERSION = 1


def subsample_pmf(n_total: int, n_sub: int) -> np.ndarray:
    """Hypergeometric table for subsampling people.

    Returns ``P`` with shape ``(n_sub + 1, n_total + 1)`` where ``P[k, c]``
    is the probability that a site with ``c`` carriers among ``n_total``
    people has exactly ``k`` carriers in a random subsample of ``n_sub``.
    """
    k = np.arange(n_sub + 1)[:, None]
    c = np.arange(n_total + 1)[None, :]
    return hypergeom.pmf(k, n_total, c, n_sub)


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
        Panel carrier histogram divided by the panel's autosomal length.
    nonref
        Mean non-reference genotypes per panel sample per Mb.
    meta
        Provenance: panel size, build, source file, bundle version.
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
        k = np.arange(n + 1)
        return binom.pmf(k[:, None], k[None, :], 1.0 - miss) @ spectrum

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
        if data["meta"].get("bundle_version") != BUNDLE_VERSION:
            raise ValueError(f"{path}: unsupported bundle version")
        return cls(np.array(data["hist_per_mb"]), data["nonref_per_mb"], data["meta"])


def build_bundle(panel_vcf: str, config: RunConfig) -> EmpiricalProvider:
    """Scan a reference panel VCF and derive an expectations bundle.

    The panel should be high-quality, unrelated, and from the same
    population as the cohorts it will be compared with.
    """
    # Local imports: api and scan depend on this package's siblings.
    from vcq.api import _whole_contigs
    from vcq.scan import scan
    from vcq.scan.territory import Territory

    samples = sample_names(panel_vcf)
    result = scan(panel_vcf, Pedigree.unrelated(samples), config)
    counters = result.counters
    spans, _ = _whole_contigs(set(counters.chrom_nonref), result.contigs, config.genome)
    autosome_mb = Territory.from_regions(spans, config.genome).autosome_mb
    hist = counters.total_carrier_hist().astype(float) / autosome_mb
    nonref = float((counters.het + counters.homalt).mean() / autosome_mb)
    meta = {
        "bundle_version": BUNDLE_VERSION,
        "build": config.genome.name,
        "panel": panel_vcf,
        "n_panel": len(samples),
        "autosome_mb": autosome_mb,
    }
    return EmpiricalProvider(hist, nonref, meta)
