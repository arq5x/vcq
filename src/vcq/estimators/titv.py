"""Ti/Tv mixture: do singletons have the transition fraction of real variants?

Random errors are transitions one time in three. Real variants are
transitions about two times in three, but rare variants less often than
common ones. If singletons have a lower transition fraction than real
singletons should, the gap measures how many singletons are errors. The
reference is gnomAD's expected transition fraction for singletons in a cohort
of this size and ancestry when the bundle has transition densities (version
9), else the cohort's own common variants. See docs/estimators/titv.md.
"""

from __future__ import annotations

import numpy as np

from vcq.estimators.base import Context, Dependence, Estimate, Quantity, Skipped, caveat_if_no_singletons, register
from vcq.scan.counters import COMMON, SINGLETON

ERROR_TI_FRACTION = 1 / 3
MIN_SNVS = 200

NOTE_GNOMAD = (
    "Compares singletons with gnomAD's expected transition fraction for singletons in a "
    "cohort of this size and ancestry; assumes errors are transitions one time in three."
)
NOTE_COMMON = (
    "Assumes real singletons share the transition fraction of common "
    "variants and that errors are transitions one time in three."
)


def error_fraction(p_singleton: float, p_reference: float) -> float:
    """Fraction of singletons that are errors, unclipped.

    Parameters
    ----------
    p_singleton
        Observed transition fraction of singleton SNVs.
    p_reference
        Transition fraction real singletons are expected to have.

    Returns
    -------
    float
        ``(p_reference - p_singleton) / (p_reference - 1/3)``: the share of
        errors, transitions one time in three, that mixes ``p_reference``
        down to ``p_singleton``. Can fall outside [0, 1] by sampling noise.
    """
    return (p_reference - p_singleton) / (p_reference - ERROR_TI_FRACTION)


def gnomad_singleton_ti_fraction(ctx: Context) -> float | None:
    """gnomAD's expected transition fraction for singletons, or None if unavailable.

    ``None`` without a bundle, with one lacking transition densities (an
    empirical bundle, or gnomAD before version 9), or with fewer than two
    people in the spectrum set.
    """
    exp = ctx.expectations
    project = getattr(exp, "singleton_ti_fraction", None)
    if project is None:
        return None
    n = min(ctx.n_spectrum, exp.max_n)
    return project(n) if n >= 2 else None


def _fraction(ti: float, n: float) -> float | None:
    return float(ti / n) if n > 0 else None


def _ratio(p: float | None) -> float | None:
    return float(p / (1 - p)) if p is not None and p < 1 else None


@register
class TiTvMixture:
    name = "titv"
    label = "Ti/Tv of singletons"
    demography = Dependence.LOW

    def estimate(self, ctx: Context) -> list[Estimate] | Skipped:
        c = ctx.counters
        n_single = c.class_ti[SINGLETON] + c.class_tv[SINGLETON]
        n_common = c.class_ti[COMMON] + c.class_tv[COMMON]
        expected = gnomad_singleton_ti_fraction(ctx)
        reference = "common" if expected is None else "gnomad"
        if n_single < MIN_SNVS or (reference == "common" and n_common < MIN_SNVS):
            return Skipped(self.name, "too few SNVs in the singleton or common class")
        p_single = c.class_ti[SINGLETON] / n_single
        p_common = _fraction(c.class_ti[COMMON], n_common)
        p_ref = p_common if expected is None else expected
        gap = p_ref - ERROR_TI_FRACTION
        if gap <= 0.05:
            what = "common variants" if reference == "common" else "gnomAD's expected singletons"
            return Skipped(self.name, f"{what} have an implausibly low transition fraction")
        f = error_fraction(p_single, p_ref)
        var = p_single * (1 - p_single) / n_single
        if reference == "common":
            # gnomAD's expectation is not sampled from the cohort, so only the
            # common-variant reference adds its own sampling variance.
            var += p_common * (1 - p_common) / n_common
        se = np.sqrt(var) / gap
        scale = ctx.singletons_per_mb
        clip = lambda x: float(min(1.0, max(0.0, x)))  # noqa: E731
        return caveat_if_no_singletons(
            ctx,
            [
                Estimate(
                    estimator=self.name,
                    quantity=Quantity.FP_PER_MB,
                    value=clip(f) * scale,
                    low=clip(f - 1.96 * se) * scale,
                    high=clip(f + 1.96 * se) * scale,
                    n=int(n_single),
                    demography=self.demography,
                    note=NOTE_GNOMAD if reference == "gnomad" else NOTE_COMMON,
                    details={
                        "error_fraction": clip(f),
                        "ti_fraction_singleton": float(p_single),
                        "ti_fraction_common": p_common,
                        "titv_singleton": float(p_single / (1 - p_single)),
                        "titv_common": _ratio(p_common),
                        "reference": reference,
                        "ti_fraction_expected": None if expected is None else float(expected),
                    },
                )
            ],
        )
