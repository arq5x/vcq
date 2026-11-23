"""The expectation interface.

Estimators never hard-code what a real population should look like. They
ask an :class:`ExpectationProvider`. Version 1 ships one provider, backed by
an empirical reference panel (:mod:`vcq.expectations.empirical`). Parametric
and self-calibrated providers can implement the same protocol later without
any change to estimators.
"""

from __future__ import annotations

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

    def carrier_spectrum(self, n: int) -> np.ndarray:
        """Expected sites per Mb by number of carriers among ``n`` people.

        Entry ``c`` is the density of sites with exactly ``c`` carriers.
        """
        ...

    def nonref_per_mb(self) -> float:
        """Expected non-reference genotypes per sample per Mb."""
        ...
