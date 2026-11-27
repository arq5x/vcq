"""Ti/Tv mixture: do singletons have the transition fraction of real variants?

Random errors are transitions one time in three. Real variants are
transitions about two times in three. If singletons have a lower transition
fraction than the cohort's own common variants, the gap measures how many
singletons are errors. See docs/estimators/titv.md.
"""

from __future__ import annotations

import numpy as np

from vcq.estimators.base import Context, Dependence, Estimate, Quantity, Skipped, register
from vcq.scan.counters import COMMON, SINGLETON
from vcq.singletons import SKIP_REASON

ERROR_TI_FRACTION = 1 / 3


@register
class TiTvMixture:
    name = "titv"
    demography = Dependence.LOW

    def estimate(self, ctx: Context) -> list[Estimate] | Skipped:
        c = ctx.counters
        if ctx.singletons.flagged:
            return Skipped(self.name, SKIP_REASON)
        n_single = c.class_ti[SINGLETON] + c.class_tv[SINGLETON]
        n_common = c.class_ti[COMMON] + c.class_tv[COMMON]
        if n_single < 200 or n_common < 200:
            return Skipped(self.name, "too few SNVs in the singleton or common class")
        p_single = c.class_ti[SINGLETON] / n_single
        p_common = c.class_ti[COMMON] / n_common
        gap = p_common - ERROR_TI_FRACTION
        if gap <= 0.05:
            return Skipped(self.name, "common variants have an implausibly low transition fraction")
        f = (p_common - p_single) / gap
        se = np.sqrt(p_single * (1 - p_single) / n_single + p_common * (1 - p_common) / n_common) / gap
        scale = ctx.singletons_per_mb
        clip = lambda x: float(min(1.0, max(0.0, x)))  # noqa: E731
        return [
            Estimate(
                estimator=self.name,
                quantity=Quantity.FP_PER_MB,
                value=clip(f) * scale,
                low=clip(f - 1.96 * se) * scale,
                high=clip(f + 1.96 * se) * scale,
                n=int(n_single),
                demography=self.demography,
                note="Assumes real singletons share the transition fraction of common "
                     "variants and that errors are transitions one time in three.",
                details={
                    "error_fraction": clip(f),
                    "ti_fraction_singleton": float(p_single),
                    "ti_fraction_common": float(p_common),
                    "titv_singleton": float(p_single / (1 - p_single)),
                    "titv_common": float(p_common / (1 - p_common)),
                },
            )
        ]
