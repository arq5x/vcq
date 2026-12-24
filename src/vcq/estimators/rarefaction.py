"""Rarefaction: does variant discovery grow the way a real population's does?

Real variants are shared, so the number of distinct sites grows sublinearly
with the number of people. Independent errors add a constant number of new
sites per person. The observed discovery curve is modelled as

    S_obs(n) = S_expected(n, miss) + e * n

where ``miss`` thins the expected curve (a site survives only if at least
one carrier is still called) and ``e`` is false-positive sites per person.
Both are fitted. See docs/estimators/rarefaction.md.
"""

from __future__ import annotations

import numpy as np
from scipy.stats import hypergeom

from vcq.estimators.base import (
    Context,
    Dependence,
    Estimate,
    Quantity,
    Skipped,
    caveat_if_no_singletons,
    partial_genome,
    partial_note,
    register,
)
from vcq.expectations.empirical import observed_sites
from vcq.stats.neutral import (
    neutral_carrier_spectrum,
    private_sites,
    scale_to_shared,
    segregating_sites,
    theta_from_shared,
)

MISS_GRID = np.linspace(0.0, 0.5, 101)
N_BLOCKS = 20


def fit_curve(n: np.ndarray, observed: np.ndarray, thinned: np.ndarray) -> tuple[float, float]:
    """Fit false positives per person and the miss rate to a discovery curve.

    Parameters
    ----------
    n
        Subsample sizes.
    observed
        Observed sites (any consistent unit) at each ``n``.
    thinned
        Expected sites, shape ``(len(MISS_GRID), len(n))``: row ``i`` is the
        expectation when each genotype is missed with probability
        ``MISS_GRID[i]``.

    Returns
    -------
    (e, miss)
        Least-squares fit on relative error. ``e`` is constrained to be
        non-negative and has a closed form for each candidate miss rate.
    """
    weight = 1.0 / np.maximum(observed, 1e-12) ** 2
    residual = observed[None, :] - thinned                       # (miss, n)
    e = np.maximum(0.0, (residual * weight * n).sum(axis=1) / (weight * n * n).sum())
    sse = ((residual - e[:, None] * n) ** 2 * weight).sum(axis=1)
    best = int(np.argmin(sse))
    return float(e[best]), float(MISS_GRID[best])


@register
class Rarefaction:
    name = "rarefaction"
    label = "gnomAD discovery curve"
    demography = Dependence.HIGH

    def estimate(self, ctx: Context) -> list[Estimate] | Skipped:
        exp = ctx.expectations
        if exp is None:
            return Skipped(self.name, "no expectations bundle was supplied")
        # The carrier histogram counts the spectrum set: founders with close
        # relatives pruned (docs/decisions/0012).
        people = ctx.n_spectrum
        n_max = min(people, exp.max_n)
        if n_max < 10:
            return Skipped(self.name, "fewer than 10 unrelated samples")
        n = np.unique(np.round(np.geomspace(1, n_max, 14)).astype(int))
        thinned = np.stack([exp.sites_per_mb(n, miss) for miss in MISS_GRID])

        # Jackknife blocks: windows grouped into at most N_BLOCKS sets.
        windows = ctx.carrier_windows()
        keys = sorted(windows)
        blocks = np.array_split(np.arange(len(keys)), min(N_BLOCKS, len(keys)))
        curves = np.stack([
            observed_sites(sum(windows[keys[i]] for i in block), n)
            for block in blocks
        ])
        total = curves.sum(axis=0)
        observed = total / ctx.autosome_mb
        e, miss = fit_curve(n, observed, thinned)

        b = len(blocks)
        if b >= 5:
            loo = [fit_curve(n, (total - curves[i]) / (ctx.autosome_mb * (b - 1) / b), thinned)
                   for i in range(b)]
            se_e, se_m = np.sqrt((b - 1) / b * ((np.array(loo) - np.mean(loo, axis=0)) ** 2).sum(axis=0))
        else:
            se_e, se_m = e, 0.1  # too few windows for a real interval: be wide
        sd = getattr(exp, "territory_scale_sd", 0.0)
        if sd > 0:
            # A partial genome's expected total is itself uncertain (decision 0040): half
            # the change from one standard error below to one above, added in quadrature.
            (e_lo, m_lo), (e_hi, m_hi) = (fit_curve(n, observed, thinned * (1 + s)) for s in (-sd, sd))
            se_e, se_m = np.hypot(se_e, (e_hi - e_lo) / 2), np.hypot(se_m, (m_hi - m_lo) / 2)

        hist = ctx.counters.total_carrier_hist(ctx.spectrum_stratum)
        c = np.arange(people + 1)
        private_obs = [
            float((hist * hypergeom.pmf(1, people, c, m)).sum() / m / ctx.autosome_mb) for m in n
        ]
        private_exp = [float(exp.carrier_spectrum(int(m))[1] / m) for m in n]
        # Neutral constant-size reference, theta from the whole set's shared
        # sites (false positives are singletons). Subsampling people from a
        # neutral sample gives a neutral sample, so one theta serves every n.
        theta = theta_from_shared(hist) / ctx.autosome_mb
        partial = partial_genome(ctx)
        details = {
            "n": n.tolist(),
            "people": people,
            "partial_genome": partial,
            "observed": np.round(observed, 3).tolist(),
            "expected": np.round(thinned[0], 3).tolist(),
            "fitted": np.round(thinned[int(np.argmin(np.abs(MISS_GRID - miss)))] + e * n, 3).tolist(),
            "private_observed": np.round(private_obs, 3).tolist(),
            "private_expected": np.round(private_exp, 3).tolist(),
            "neutral": [round(theta * segregating_sites(int(m)), 3) for m in n],
            "private_neutral": [round(theta * private_sites(int(m)) / int(m), 3) for m in n],
        }
        if people <= exp.max_n:
            spectrum = exp.carrier_spectrum(people)
            edges = [(1, 1), (2, 2), (3, 5), (6, 10), (11, people)]
            # Theta from shared sites only: false positives are singletons.
            neutral = scale_to_shared(neutral_carrier_spectrum(people), hist) / ctx.autosome_mb
            details["sfs"] = [
                {"bin": f"{a}" if a == b_ else f"{a}-{b_}",
                 "observed": float(hist[a:b_ + 1].sum() / ctx.autosome_mb),
                 "expected": float(spectrum[a:b_ + 1].sum()),
                 "neutral": float(neutral[a:b_ + 1].sum())}
                for a, b_ in edges if a <= people
            ]
        note = ("Depends on the reference panel matching this cohort's ancestry. "
                "Errors that recur at the same site across samples are not counted." + partial_note(partial))
        return caveat_if_no_singletons(ctx, [
            Estimate(self.name, Quantity.FP_PER_MB, e, max(0.0, e - 1.96 * se_e), e + 1.96 * se_e,
                     int(hist[1:].sum()), self.demography, note, details),
            Estimate(self.name, Quantity.SENSITIVITY, 1 - miss,
                     max(0.0, 1 - miss - 1.96 * se_m), min(1.0, 1 - miss + 1.96 * se_m),
                     int(hist[1:].sum()), self.demography, note),
        ])
