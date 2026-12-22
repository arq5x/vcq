"""Tests of differences between groups of samples (docs/groups.md, decision 0035).

Two kinds of quantity are compared:

- per-sample values (a metric, or a sample's share of one spectrum class):
  Kruskal-Wallis across groups, and each group against the rest of the
  grouping with a two-sided Mann-Whitney U test;
- estimates whose sampling distribution comes from a bootstrap (an error
  fraction): a Wald test across groups, and each group against the rest
  as a z test on the difference, both from the bootstrap variances.

p-values are adjusted with Benjamini-Hochberg (:func:`bh`) by the caller.
"""

from __future__ import annotations

import numpy as np
from scipy import stats

#: Groups with fewer per-sample values are left out of a per-sample test.
MIN_PER_GROUP = 3

#: Floor on a bootstrap variance, so an estimate pinned at a bound (allele
#: balance at 0) does not make a z statistic infinite.
VAR_FLOOR = 1e-10


def bh(p: list[float | None]) -> list[float | None]:
    """Benjamini-Hochberg q-values; ``None`` entries stay ``None``.

    Parameters
    ----------
    p
        p-values, any order.

    Returns
    -------
    list
        q-values in the same order, each the smallest false discovery rate
        at which its test is called significant.
    """
    idx = [i for i, x in enumerate(p) if x is not None and np.isfinite(x)]
    out: list[float | None] = [None] * len(p)
    if not idx:
        return out
    values = np.array([p[i] for i in idx], dtype=float)
    order = np.argsort(values)
    ranked = values[order] * len(values) / np.arange(1, len(values) + 1)
    q = np.minimum.accumulate(ranked[::-1])[::-1]
    for rank, k in enumerate(order):
        out[idx[k]] = float(min(1.0, q[rank]))
    return out


def per_sample(values: np.ndarray, labels: np.ndarray, groups: list[str]) -> dict | None:
    """Compare a per-sample value between groups.

    Parameters
    ----------
    values
        One value per sample, ``nan`` where the sample has none, shape
        ``(samples,)``.
    labels
        Each sample's group (``""`` for none), shape ``(samples,)``.
    groups
        The groups to compare, in report order.

    Returns
    -------
    dict or None
        ``test``, ``statistic``, ``df``, ``p`` (Kruskal-Wallis over groups
        with at least :data:`MIN_PER_GROUP` values) and ``groups``: per group
        ``group``, ``n``, ``value`` (median), ``rest`` (median of the other
        groups' samples), ``difference`` and ``p`` (Mann-Whitney U against
        the rest). ``None`` when fewer than two groups have enough values.
    """
    finite = np.isfinite(values)
    samples = {g: values[(labels == g) & finite] for g in groups}
    usable = [g for g in groups if len(samples[g]) >= MIN_PER_GROUP]
    if len(usable) < 2:
        return None
    pooled = np.concatenate([samples[g] for g in usable])
    if np.ptp(pooled) == 0:
        h, p = 0.0, 1.0
    else:
        h, p = stats.kruskal(*(samples[g] for g in usable))
    rows = []
    for g in usable:
        rest = np.concatenate([samples[o] for o in usable if o != g])
        mine = samples[g]
        same = np.ptp(np.concatenate([mine, rest])) == 0
        p_g = 1.0 if same else float(stats.mannwhitneyu(mine, rest, alternative="two-sided").pvalue)
        rows.append(
            {
                "group": g,
                "n": int(len(mine)),
                "value": float(np.median(mine)),
                "rest": float(np.median(rest)),
                "difference": float(np.median(mine) - np.median(rest)),
                "p": p_g,
            }
        )
    return {"test": "Kruskal-Wallis", "statistic": float(h), "df": len(usable) - 1, "p": float(p), "groups": rows}


Fit = tuple[float, np.ndarray, int]


def bootstrap(fits: dict[str, Fit], rests: dict[str, Fit]) -> dict | None:
    """Compare bootstrap-estimated quantities between groups.

    Parameters
    ----------
    fits
        Group to ``(estimate, bootstrap draws, n)`` for each group with an
        estimate.
    rests
        Group to the same for the rest of the grouping (every other group's
        samples together).

    Returns
    -------
    dict or None
        ``test`` ("Wald (bootstrap)"), ``statistic`` (sum over groups of
        the squared distance from the inverse-variance mean, in standard
        errors), ``df``, ``p``, and ``groups``: per group ``group``, ``n``,
        ``value``, ``rest``, ``difference`` and ``p`` (two-sided z test of
        the difference, standard error from both bootstraps). ``None``
        with fewer than two groups.
    """
    if len(fits) < 2:
        return None
    var = {g: max(float(np.nanvar(d)), VAR_FLOOR) for g, (_, d, _) in fits.items()}
    w = {g: 1 / v for g, v in var.items()}
    mean = sum(w[g] * fits[g][0] for g in fits) / sum(w.values())
    chi = float(sum((fits[g][0] - mean) ** 2 / var[g] for g in fits))
    rows = []
    for g, (value, _, n) in fits.items():
        if g not in rests:
            continue
        rest, draws, _ = rests[g]
        se = np.sqrt(var[g] + max(float(np.nanvar(draws)), VAR_FLOOR))
        z = (value - rest) / se
        rows.append(
            {
                "group": g,
                "n": int(n),
                "value": float(value),
                "rest": float(rest),
                "difference": float(value - rest),
                "p": float(2 * stats.norm.sf(abs(z))),
            }
        )
    return {
        "test": "Wald (bootstrap)",
        "statistic": chi,
        "df": len(fits) - 1,
        "p": float(stats.chi2.sf(chi, len(fits) - 1)),
        "groups": rows,
    }
