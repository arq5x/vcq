"""Impossible heterozygotes: het calls on the male X chromosome.

Males have one X, so outside the pseudoautosomal regions a heterozygous
call cannot be real. The density of such calls is a direct, model-free
false-positive rate. See docs/estimators/hemizygous.md.
"""

from __future__ import annotations

import numpy as np

from vcq.estimators.base import (
    Context,
    Dependence,
    Estimate,
    Quantity,
    Skipped,
    mean_interval,
    register,
)


@register
class HemizygousHets:
    name = "hemizygous"
    label = "hemizygous X calls"
    demography = Dependence.NONE

    def estimate(self, ctx: Context) -> list[Estimate] | Skipped:
        males = ctx.pedigree.males
        if ctx.x_mb <= 0:
            return Skipped(self.name, "no X chromosome in this run")
        if males.sum() < 3:
            return Skipped(self.name, "fewer than 3 male samples")
        if not ctx.counters.x_het[males].any():
            # A caller that gives males one X allele, or only 0/0 and 1/1, cannot
            # show an error here; a zero would read as a perfect callset.
            return Skipped(self.name, "no male has a heterozygous X call, as when the caller allows males one X allele")
        per_male = ctx.counters.x_het[males] / ctx.x_mb
        value, low, high = mean_interval(per_male)
        return [
            Estimate(
                estimator=self.name,
                quantity=Quantity.FP_PER_MB,
                value=value,
                low=max(0.0, low),
                high=high,
                n=int(males.sum()),
                demography=self.demography,
                note="Assumes the error rate on male X matches the autosomes; "
                     "X has half the depth in males, so this can differ.",
                details={"per_male": np.round(per_male, 4).tolist()},
            )
        ]
