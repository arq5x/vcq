"""Spectrum: does the carrier spectrum have the shape and total a real population's has?

The observed carrier spectrum (sites with 1, 2, 3, ... carriers among the
spectrum set) is compared with the expectation for the same number of
people. The model is

    E_k(miss, e) = L * Phi_k(miss) + e * n * L * [k == 1]

each true genotype is missed with probability ``miss``, and each person adds
``e`` false-positive sites per Mb seen in that person alone. Both are fitted
by Poisson composite likelihood (:func:`vcq.stats.sfs_fit.fit_errors`); the
interval is a block bootstrap over genomic windows. Shape (Kullback-Leibler
divergence) and scale (observed over expected sites) are reported as
diagnostics, for all labels together and per ancestry label. See docs/estimators/spectrum.md.
"""

from __future__ import annotations

import numpy as np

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
from vcq.expectations.empirical import subsample_pmf
from vcq.scan.counters import ALL, COVERED
from vcq.stats.binomial import thin
from vcq.stats.neutral import neutral_carrier_spectrum, scale_to_shared
from vcq.stats.sfs_fit import bin_spectrum, default_bins, fit_errors, log_bins, per_carrier, scale_fit, shape_fit

MISS_GRID = np.linspace(0.0, 0.5, 101)
#: Fewest people in the spectrum for a fit.
MIN_PEOPLE = 10
#: Bootstrap: windows are grouped into at most this many blocks.
N_BLOCKS = 50
REPLICATES = 200


def project(hist: np.ndarray, m: int) -> np.ndarray:
    """A carrier histogram over ``N`` people projected to a random ``m`` of them (hypergeometric)."""
    n = len(hist) - 1
    return hist if m == n else subsample_pmf(n, m) @ hist


def expected_grid(exp, n: int) -> np.ndarray:
    """Expected spectra per Mb on :data:`MISS_GRID`, shape ``(len(MISS_GRID), n + 1)``.

    The provider's spectrum is computed once, with no missed genotypes, and
    thinned for each miss rate (:func:`vcq.stats.binomial.thin`): exact,
    because ``miss`` removes each carrier independently, and about a hundred
    times cheaper than one provider call per miss rate.
    """
    spectrum = exp.carrier_spectrum(n)
    return np.stack([thin(spectrum, float(m)) for m in MISS_GRID])


def fit(observed: np.ndarray, grid: np.ndarray, n: int, mb: float) -> tuple[float, float]:
    """``(e, miss)`` from an observed spectrum, with the expectation precomputed on :data:`MISS_GRID`.

    Parameters
    ----------
    observed
        Carrier spectrum (site counts), length ``n + 1``.
    grid
        Expected spectra per Mb, shape ``(len(MISS_GRID), n + 1)``.
    """
    lookup = {float(m): row for m, row in zip(MISS_GRID, grid)}
    return fit_errors(observed, lambda m: lookup[m], n, mb, miss_grid=MISS_GRID)


def diagnostics(observed: np.ndarray, expected_per_mb: np.ndarray, n: int, mb: float) -> dict:
    """Binned observed and expected sites per Mb, shape KL and scale ratio.

    Also the neutral constant-size spectrum (:mod:`vcq.stats.neutral`), with
    theta from the observed sites with two or more carriers:
    ``neutral_per_mb``, and its share over the expected share
    (``neutral_ratio``, on the same axis as ``ratio``).
    """
    bins = default_bins(n)
    obs = bin_spectrum(observed, bins)
    exp = bin_spectrum(expected_per_mb, bins)
    shape, scale = shape_fit(obs, exp), scale_fit(obs, exp, mb)
    neutral = bin_spectrum(scale_to_shared(neutral_carrier_spectrum(n), observed), bins) / mb
    return {
        "bins": [f"{a}" if a == b else f"{a}-{b}" for a, b in bins],
        "observed_per_mb": np.round(obs / mb, 3).tolist(),
        "expected_per_mb": np.round(exp, 3).tolist(),
        "ratio": [_finite(r) for r in np.round(shape.ratio, 4)],
        "neutral_per_mb": np.round(neutral, 3).tolist(),
        "neutral_ratio": [_finite(r) for r in np.round(shape_fit(neutral, exp).ratio, 4)],
        "shape_kl_bits": _finite(shape.kl_bits),
        "scale_ratio": _finite(scale.ratio),
    }


def curve(observed: np.ndarray, expected: np.ndarray, fitted: np.ndarray, neutral: np.ndarray, mb: float) -> dict:
    """The spectrum for plotting: sites per Mb per carrier count in log-spaced bins.

    Parameters
    ----------
    observed
        Observed carrier spectrum (site counts), length ``n + 1``.
    expected, fitted, neutral
        Spectra per Mb, length ``n + 1``: the expectation, the fit (misses
        and false singletons) and the neutral constant-size spectrum.
    mb
        Territory in Mb, to put ``observed`` per Mb.

    Returns
    -------
    dict
        ``carriers`` (each bin's geometric centre), ``first`` and ``last``
        (the bin's carrier counts), and ``observed``, ``expected``,
        ``fitted`` and ``neutral`` as sites per Mb per carrier count (four
        significant digits). An empty observed bin is ``None``, since the
        plot's y axis is logarithmic. ``sites`` is each bin's observed site
        count and ``total_sites`` their sum (rounded to whole sites: a
        projected spectrum has fractional counts), for the plot of each
        bin's share of all sites.
    """
    bins = log_bins(len(observed) - 1)
    centre, obs = per_carrier(observed / mb, bins)
    sites = [int(round(x)) for x in bin_spectrum(observed, bins)]

    def sig(values: np.ndarray, drop_zero: bool = False) -> list:
        return [None if (drop_zero and v <= 0) or not np.isfinite(v) else float(f"{v:.4g}") for v in values]

    return {
        "carriers": sig(centre),
        "first": [a for a, _ in bins],
        "last": [b for _, b in bins],
        "observed": sig(obs, drop_zero=True),
        "expected": sig(per_carrier(expected, bins)[1]),
        "fitted": sig(per_carrier(fitted, bins)[1]),
        "neutral": sig(per_carrier(neutral, bins)[1]),
        "sites": sites,
        "total_sites": sum(sites),
    }


def _finite(x: float) -> float | None:
    """``None`` (JSON null) where a ratio is undefined: observed sites in a bin the expectation calls empty."""
    return float(x) if np.isfinite(x) else None


@register
class SpectrumFit:
    name = "spectrum"
    label = "gnomAD frequency-spectrum fit"
    demography = Dependence.HIGH

    def estimate(self, ctx: Context) -> list[Estimate] | Skipped:
        exp = ctx.expectations
        if exp is None:
            return Skipped(self.name, "no expectations bundle was supplied")
        if ctx.autosome_mb <= 0:
            return Skipped(self.name, "no autosomal length to scale the spectrum")
        people = ctx.n_spectrum
        n = min(people, exp.max_n)
        if n < MIN_PEOPLE:
            return Skipped(self.name, f"fewer than {MIN_PEOPLE} unrelated samples the expectation covers")
        mb = ctx.autosome_mb
        windows = ctx.carrier_windows()
        keys = sorted(windows)
        if not keys:
            return Skipped(self.name, "no autosomal sites")
        # Larger cohorts are projected down to what the bundle supports; a
        # singleton false positive survives a draw of n with chance n / people,
        # so e keeps its meaning.
        blocks = np.array_split(np.arange(len(keys)), min(N_BLOCKS, len(keys)))
        parts = np.stack([project(sum(windows[keys[i]] for i in b), n) for b in blocks])
        observed = parts.sum(axis=0)
        grid = expected_grid(exp, n)
        e, miss = fit(observed, grid, n, mb)

        if len(blocks) < 5:  # too few windows for an interval: be wide
            e_low, e_high, m_low, m_high = 0.0, 2 * e + 1.0, max(0.0, miss - 0.1), min(0.5, miss + 0.1)
        else:
            rng = np.random.default_rng(0)
            # A partial genome's expected total is itself uncertain (decision 0040), so each
            # replicate draws its error too: a factor on Mb scales the expectation, and e with it.
            sd = getattr(exp, "territory_scale_sd", 0.0)
            factors = np.exp(sd * np.random.default_rng(1).standard_normal(REPLICATES))
            draws = np.array(
                [
                    fit(parts[rng.integers(0, len(parts), len(parts))].sum(axis=0), grid, n, mb * f)
                    for f in factors
                ]
            )
            draws[:, 0] *= factors
            (e_low, m_low), (e_high, m_high) = np.quantile(draws, [0.025, 0.975], axis=0)

        fitted_full = grid[int(np.argmin(np.abs(MISS_GRID - miss)))].copy()
        fitted_full[1] += e * n  # the singletons carry the false positives
        fitted = bin_spectrum(fitted_full, default_bins(n))
        neutral = scale_to_shared(neutral_carrier_spectrum(n), observed) / mb
        partial = partial_genome(ctx)
        details = {
            "n": n,
            "people": people,
            "stratum": ctx.spectrum_stratum,
            "partial_genome": partial,
            **diagnostics(observed, grid[0], n, mb),
            "fitted_per_mb": np.round(fitted, 3).tolist(),
            "curve": curve(observed, grid[0], fitted_full, neutral, mb),
            "by_label": self._by_label(ctx, mb),
        }
        note = (
            "Depends on the expectation matching the cohort's ancestry and demography; "
            "errors that recur at a site across samples are not counted. "
            "Fitted miss rates below about 2% are indistinguishable from zero. "
            "One uniform miss rate reads concentrated dropout as a small one." + partial_note(partial)
        )
        sites = int(observed[1:].sum())
        return caveat_if_no_singletons(ctx, [
            Estimate(
                self.name,
                Quantity.FP_PER_MB,
                e,
                float(e_low),
                float(e_high),
                sites,
                self.demography,
                note,
                details,
            ),
            Estimate(
                self.name,
                Quantity.SENSITIVITY,
                1 - miss,
                float(1 - m_high),
                float(1 - m_low),
                sites,
                self.demography,
                note,
            ),
        ])

    def _by_label(self, ctx: Context, mb: float) -> list[dict]:
        """Shape, scale and error fit per ancestry label, against that label's gnomAD group alone.

        A misfit confined to one label points to a panel mismatch; a misfit in
        every label points to the call set. Needs a gnomAD bundle (one group
        per label); an empirical panel has no groups.
        """
        from vcq.expectations.gnomad import LABEL_TO_GROUP, GnomadProvider

        exp = ctx.expectations
        if not isinstance(exp, GnomadProvider):
            return []
        rows = []
        for label, size in sorted(ctx.counters.strata.items()):
            if label in (ALL, COVERED):
                continue
            group = LABEL_TO_GROUP.get(label)
            if group not in exp.groups:
                rows.append({"label": label, "people": size, "status": "not covered"})
                continue
            one = exp.with_weights({group: 1.0})
            n = min(size, one.max_n)
            if n < MIN_PEOPLE:
                rows.append({"label": label, "people": size, "status": f"fewer than {MIN_PEOPLE} people"})
                continue
            observed = project(ctx.counters.total_carrier_hist(label), n)
            grid = expected_grid(one, n)
            e, miss = fit(observed, grid, n, mb)
            rows.append(
                {
                    "label": label,
                    "group": group,
                    "people": size,
                    "n": n,
                    "status": "ok",
                    "fp_per_mb": float(e),
                    "sensitivity": float(1 - miss),
                    **diagnostics(observed, grid[0], n, mb),
                }
            )
        return rows
