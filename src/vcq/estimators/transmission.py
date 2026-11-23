"""Transmission: do parental variants reach the children as often as they should?

When one parent is heterozygous and the other is homozygous reference, a
real variant is inherited half the time. Two site classes are compared:

* common sites, which are almost certainly real: their transmission rate
  ``t_common`` is ``0.5 * sensitivity``, so it measures sensitivity;
* singletons private to one parent: errors are never inherited, so
  ``t_singleton / t_common`` is the precision of singleton calls.

See docs/estimators/transmission.md.
"""

from __future__ import annotations

import numpy as np

from vcq.estimators.base import Context, Dependence, Estimate, Quantity, Skipped, register


@register
class Transmission:
    name = "transmission"
    demography = Dependence.NONE

    def estimate(self, ctx: Context) -> list[Estimate] | Skipped:
        c = ctx.counters
        if c.n_trios == 0:
            return Skipped(self.name, "no parent-child trios (supply a pedigree)")
        if c.common_inf.sum() < 200 or c.rare_inf.sum() < 50:
            return Skipped(self.name, "too few informative parental heterozygotes")

        def rates(idx: np.ndarray) -> tuple[float, float]:
            t_common = c.common_tx[idx].sum() / max(1, c.common_inf[idx].sum())
            t_rare = c.rare_tx[idx].sum() / max(1, c.rare_inf[idx].sum())
            sensitivity = min(1.0, 2 * t_common)
            error_fraction = 1 - min(1.0, t_rare / t_common) if t_common > 0 else np.nan
            return sensitivity, error_fraction

        trios = np.arange(c.n_trios)
        sens, f = rates(trios)
        rng = np.random.default_rng(0)
        boots = np.array([rates(rng.choice(trios, size=len(trios))) for _ in range(500)])
        s_low, s_high = np.nanpercentile(boots[:, 0], [2.5, 97.5])
        f_low, f_high = np.nanpercentile(boots[:, 1], [2.5, 97.5])
        scale = ctx.singletons_per_mb
        details = {
            "t_common": float(c.common_tx.sum() / c.common_inf.sum()),
            "t_singleton": float(c.rare_tx.sum() / c.rare_inf.sum()),
            "error_fraction": float(f),
            "per_trio_common": np.round(c.common_tx / np.maximum(1, c.common_inf), 4).tolist(),
            "per_trio_singleton": np.round(c.rare_tx / np.maximum(1, c.rare_inf), 4).tolist(),
            "per_trio_n_singleton": c.rare_inf.tolist(),
        }
        note = ("Model-free, but needs trios. A missed het in the 'hom-ref' parent "
                "slightly inflates the common transmission rate.")
        return [
            Estimate(self.name, Quantity.FP_PER_MB, f * scale, float(f_low) * scale,
                     float(f_high) * scale, int(c.rare_inf.sum()), self.demography, note, details),
            Estimate(self.name, Quantity.SENSITIVITY, sens, float(s_low), float(s_high),
                     int(c.common_inf.sum()), self.demography, note),
        ]
