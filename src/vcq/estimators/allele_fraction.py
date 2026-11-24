"""Allele-fraction mixture: are singleton hets shaped like real hets?

Real heterozygotes have allele fractions centred near one half. The same
sample's hets at common sites show what "real" looks like at its depth.
Singleton hets are modelled as a mixture of that real shape and an error
shape, and the mixing fraction is the share of singletons that are errors.
See docs/estimators/allele_fraction.md.
"""

from __future__ import annotations

import numpy as np
from scipy.stats import beta

from vcq.estimators.base import Context, Dependence, Estimate, Quantity, Skipped, register
from vcq.scan.sketch import MALE

#: Male X hets needed before the error shape is learned from them.
MIN_ERROR_HETS = 200


def default_error_shape(bins: int) -> np.ndarray:
    """Fallback error shape: allele fractions skewed low (Beta(2, 6))."""
    edges = np.linspace(0, 1, bins + 1)
    return np.diff(beta.cdf(edges, 2, 6))


def mixture_fraction(test: np.ndarray, real: np.ndarray, error: np.ndarray, iters: int = 200) -> float:
    """Fraction of ``test`` drawn from ``error`` rather than ``real``.

    A one-parameter EM on binned data. ``real`` and ``error`` are
    probability vectors over allele-fraction bins; ``test`` is a histogram.
    """
    total = test.sum()
    if total == 0:
        return float("nan")
    f = 0.1
    for _ in range(iters):
        num = f * error
        resp = num / np.maximum(num + (1 - f) * real, 1e-300)
        f = float((test * resp).sum() / total)
    return f


@register
class AlleleFractionMixture:
    name = "allele_fraction"
    demography = Dependence.NONE

    def estimate(self, ctx: Context) -> list[Estimate] | Skipped:
        c = ctx.counters
        if not c.has_ad:
            return Skipped(self.name, "the VCF has no AD field")
        founders = ctx.pedigree.founders
        test_rows = c.single_ab[founders]
        if test_rows.sum() < 100 or c.common_ab.sum() < 1000:
            return Skipped(self.name, "too few heterozygous genotypes with depth")

        bins = c.ab_bins
        smooth = 0.5  # pseudocount keeps empty bins from producing zeros
        real = c.common_ab.sum(axis=0) + smooth
        real = real / real.sum()
        male_x = c.x_ab[ctx.pedigree.sex == MALE].sum(axis=0)
        learned = male_x.sum() >= MIN_ERROR_HETS
        error = (male_x + smooth) if learned else default_error_shape(bins) + 1e-6
        error = error / error.sum()

        f = mixture_fraction(test_rows.sum(axis=0), real, error)
        if ctx.point_only:
            f_low = f_high = f
        else:
            rng = np.random.default_rng(0)
            boots = [
                mixture_fraction(test_rows[rng.integers(len(test_rows), size=len(test_rows))].sum(axis=0),
                                 real, error)
                for _ in range(200)
            ]
            f_low, f_high = np.nanpercentile(boots, [2.5, 97.5])
        het_singletons_per_mb = float(test_rows.sum(axis=1).mean() / ctx.autosome_mb)
        test = test_rows.sum(axis=0)
        return [
            Estimate(
                estimator=self.name,
                quantity=Quantity.FP_PER_MB,
                value=f * het_singletons_per_mb,
                low=float(f_low) * het_singletons_per_mb,
                high=float(f_high) * het_singletons_per_mb,
                n=int(test.sum()),
                demography=self.demography,
                note=("Error shape learned from male X hets." if learned else
                      "Error shape assumed (too few male X hets to learn it).")
                     + " Callers that filter on allele balance weaken this estimator.",
                details={
                    "error_fraction": f,
                    "real": np.round(real, 5).tolist(),
                    "error": np.round(error, 5).tolist(),
                    "test": np.round(test / test.sum(), 5).tolist(),
                    "error_shape_learned": bool(learned),
                },
            )
        ]
