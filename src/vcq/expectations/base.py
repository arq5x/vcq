"""The expectation interface.

Estimators never hard-code what a real population should look like. They
ask an :class:`ExpectationProvider`. Two providers implement it: an
empirical reference panel (:mod:`vcq.expectations.empirical`) and gnomAD
counts projected to the cohort (:mod:`vcq.expectations.gnomad`).
:func:`load_provider` opens either kind of bundle.
"""

from __future__ import annotations

import json
from typing import Protocol

import numpy as np


class ExpectationProvider(Protocol):
    """What a population of error-free genomes is expected to look like."""

    @property
    def max_n(self) -> int:
        """Largest subsample size the provider can give expectations for."""
        ...

    def sites_per_mb(self, n: np.ndarray, miss: float = 0.0) -> np.ndarray:
        """Expected variable sites per Mb among ``n`` unrelated people.

        Parameters
        ----------
        n
            Subsample sizes.
        miss
            Probability that each true non-reference genotype is missed. A
            site stays variable only if at least one carrier is still called.
        """
        ...

    def carrier_spectrum(self, n: int, miss: float = 0.0) -> np.ndarray:
        """Expected sites per Mb by number of carriers among ``n`` people.

        Entry ``c`` is the density of sites with exactly ``c`` called
        carriers when each true non-reference genotype is missed with
        probability ``miss``.
        """
        ...

    def nonref_per_mb(self) -> float:
        """Expected non-reference genotypes per sample per Mb."""
        ...


def load_provider(path: str) -> ExpectationProvider:
    """Open an expectations bundle of either kind.

    gnomAD bundles say ``"bundle_kind": "gnomad"`` in their metadata;
    anything else is read as an empirical-panel bundle.
    """
    from vcq.expectations.empirical import EmpiricalProvider
    from vcq.expectations.gnomad import BUNDLE_KIND, GnomadProvider

    with open(path) as handle:
        kind = json.load(handle).get("meta", {}).get("bundle_kind")
    return GnomadProvider.load(path) if kind == BUNDLE_KIND else EmpiricalProvider.load(path)
