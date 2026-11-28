"""How well the estimators of one quantity agree.

vcq reports every estimator's own estimate and does not combine them into a
score (docs/decisions/0021-no-summary-score.md). This module says whether
the estimators of a quantity agree beyond their own intervals, and which one
disagrees, using the standard random-effects meta-analysis diagnostics:

* Cochran's ``Q`` and its chi-square p-value: is there more spread than the
  estimators' own intervals allow?
* ``I^2`` (Higgins and Thompson): the fraction of the spread that is
  between-estimator disagreement rather than sampling noise.
* ``tau^2`` (DerSimonian-Laird): the between-estimator variance, in the
  quantity's own units squared.
* Per estimator: its share of the random-effects weight, its standardized
  residual from the random-effects mean, and leave-one-out influence (that
  mean, ``I^2``, and an externally standardized residual with the estimator
  removed). The mean is only the reference the residuals are measured from;
  it is not reported as an estimate.

The agreement index summarizes both quantities in one number from 0 to 100.
It is not the population fit index of the design document, which needs
reference callsets that do not exist yet (see
docs/decisions/0008-estimator-agreement.md).

Everything here is a pure function of values and standard errors, so the
numbers can be checked by hand.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass

import numpy as np
from scipy import stats

from vcq.estimators.base import Estimate, Quantity

# A quantity is flagged when its Q test rejects at this level and I^2 says
# most of the spread is disagreement. Requiring both keeps a large but
# trivial Q (tight intervals, tiny differences) from raising a flag.
ALPHA = 0.05
I2_FLAG = 0.5


def standard_errors(estimates: list[Estimate]) -> np.ndarray:
    """Standard errors from each estimate's 95% interval.

    Floored at 2% of the value so one over-confident estimator cannot take
    all the weight, and at 1e-9 so an exact zero interval stays finite.

    Returns
    -------
    numpy.ndarray, shape (k,)
        In the estimates' own units.
    """
    return np.array([max((e.high - e.low) / 3.92, 0.02 * abs(e.value), 1e-9) for e in estimates], dtype=float)


def dersimonian_laird(values: np.ndarray, se: np.ndarray) -> tuple[float, float, float, float]:
    """The DerSimonian-Laird random-effects fit.

    Parameters
    ----------
    values, se
        Shape (k,), k >= 1. Estimates and their standard errors.

    Returns
    -------
    (q, tau2, mean, var)
        Cochran's Q about the fixed-effect mean, the between-estimator
        variance, the random-effects mean, and that mean's variance.
    """
    w = 1 / se**2
    fixed = (w * values).sum() / w.sum()
    q = float((w * (values - fixed) ** 2).sum())
    c = w.sum() - (w**2).sum() / w.sum()
    tau2 = max(0.0, (q - (len(values) - 1)) / c) if c > 0 else 0.0
    w_star = 1 / (se**2 + tau2)
    return q, float(tau2), float((w_star * values).sum() / w_star.sum()), float(1 / w_star.sum())


def _i2(q: float, df: int) -> float:
    # With one estimate Q is zero up to rounding, and I^2 is undefined: call it 0.
    return max(0.0, (q - df) / q) if q > 0 and df > 0 else 0.0


@dataclass(frozen=True)
class Influence:
    """One estimator's place among the estimators of its quantity.

    Attributes
    ----------
    estimator
        Estimator name.
    value
        Its estimate, in the quantity's units.
    weight
        Its share of the random-effects weight; shares sum to 1.
    residual
        ``(value - mean) / sqrt(se^2 + tau^2)``: distance from the
        random-effects mean in standard deviations of a random-effects draw.
    loo_value
        Random-effects mean with this estimator left out.
    loo_i2
        ``I^2`` with this estimator left out. A large drop from the full
        ``I^2`` means this estimator carries the disagreement.
    loo_residual
        ``(value - loo_value) / sqrt(se^2 + loo_tau^2 + var(loo_value))``:
        distance from what the other estimators predict (externally
        standardized, so an outlier cannot hide by pulling the mean).
    outlier
        Whether ``|loo_residual|`` exceeds the Bonferroni-corrected
        two-sided normal threshold for k estimators at level 0.05.
    """

    estimator: str
    value: float
    weight: float
    residual: float
    loo_value: float | None
    loo_i2: float | None
    loo_residual: float | None
    outlier: bool

    def to_dict(self) -> dict:
        return asdict(self)


@dataclass(frozen=True)
class Heterogeneity:
    """Agreement among the estimators of one quantity.

    Attributes
    ----------
    quantity
        ``fp_per_mb`` or ``sensitivity``.
    k
        Number of estimators.
    q, df, p
        Cochran's Q, its degrees of freedom (k - 1), and the chi-square
        upper-tail p-value. ``p`` is ``None`` when k < 2.
    i2
        Fraction of the spread that is between-estimator disagreement, in
        [0, 1).
    tau2, tau
        Between-estimator variance and standard deviation, in the quantity's
        units (squared for ``tau2``). ``tau`` equals ``Pooled.tau``.
    flagged
        ``p < ALPHA`` and ``i2 >= I2_FLAG``: the estimators disagree.
    influence
        One :class:`Influence` per estimator, in input order.
    """

    quantity: str
    k: int
    q: float
    df: int
    p: float | None
    i2: float
    tau2: float
    tau: float
    flagged: bool
    influence: tuple[Influence, ...]

    def to_dict(self) -> dict:
        d = asdict(self)
        d["influence"] = [i.to_dict() for i in self.influence]
        return d


def heterogeneity(quantity: str, names: list[str], values: np.ndarray, se: np.ndarray) -> Heterogeneity:
    """Heterogeneity statistics and leave-one-out influence for one quantity.

    Parameters
    ----------
    quantity
        Name recorded in the result.
    names
        Estimator names, length k >= 1.
    values, se
        Shape (k,). Estimates and standard errors (see :func:`standard_errors`).
    """
    values, se = np.asarray(values, dtype=float), np.asarray(se, dtype=float)
    k = len(values)
    q, tau2, mean, _ = dersimonian_laird(values, se)
    df = k - 1
    w_star = 1 / (se**2 + tau2)
    weight = w_star / w_star.sum()
    residual = (values - mean) / np.sqrt(se**2 + tau2)
    threshold = float(stats.norm.ppf(1 - ALPHA / (2 * k)))
    influence = []
    for i in range(k):
        loo_value = loo_i2 = loo_residual = None
        if k >= 2:
            keep = np.arange(k) != i
            q_i, tau2_i, mean_i, var_i = dersimonian_laird(values[keep], se[keep])
            loo_value, loo_i2 = mean_i, _i2(q_i, k - 2)
            loo_residual = float((values[i] - mean_i) / np.sqrt(se[i] ** 2 + tau2_i + var_i))
        influence.append(
            Influence(
                estimator=names[i],
                value=float(values[i]),
                weight=float(weight[i]),
                residual=float(residual[i]),
                loo_value=loo_value,
                loo_i2=loo_i2,
                loo_residual=loo_residual,
                outlier=loo_residual is not None and abs(loo_residual) > threshold,
            )
        )
    p = float(stats.chi2.sf(q, df)) if df > 0 else None
    i2 = _i2(q, df)
    return Heterogeneity(
        quantity=quantity,
        k=k,
        q=q,
        df=df,
        p=p,
        i2=i2,
        tau2=tau2,
        tau=float(np.sqrt(tau2)),
        flagged=p is not None and p < ALPHA and i2 >= I2_FLAG,
        influence=tuple(influence),
    )


def of_estimates(quantity: Quantity, estimates: list[Estimate]) -> Heterogeneity | None:
    """:func:`heterogeneity` for the estimates of one quantity, or ``None`` if there are none."""
    chosen = [e for e in estimates if e.quantity is quantity]
    if not chosen:
        return None
    values = np.array([e.value for e in chosen], dtype=float)
    return heterogeneity(quantity.value, [e.estimator for e in chosen], values, standard_errors(chosen))


@dataclass(frozen=True)
class Agreement:
    """One number for how well all the estimators agree.

    Q and its degrees of freedom are summed over quantities, and the index
    is ``100 * (1 - I^2)`` of the sum: 100 when the spread is no more than
    the intervals predict, falling toward 0 as disagreement dominates.

    Attributes
    ----------
    index
        0 to 100, or ``None`` when no quantity has two or more estimators.
    q, df, p
        Summed Q, summed degrees of freedom, and the chi-square p-value.
    flagged
        Quantities whose :attr:`Heterogeneity.flagged` is set.
    """

    index: float | None
    q: float
    df: int
    p: float | None
    flagged: tuple[str, ...]

    def to_dict(self) -> dict:
        d = asdict(self)
        d["flagged"] = list(self.flagged)
        return d


def agreement(parts: list[Heterogeneity]) -> Agreement:
    """Combine per-quantity heterogeneity into an :class:`Agreement`.

    Summing Q treats the quantities as independent. They are not quite (one
    estimator can report both), so read ``p`` as approximate.
    """
    q = float(sum(h.q for h in parts))
    df = int(sum(h.df for h in parts))
    flagged = tuple(h.quantity for h in parts if h.flagged)
    if df == 0:
        return Agreement(None, q, 0, None, flagged)
    return Agreement(100 * (1 - _i2(q, df)), q, df, float(stats.chi2.sf(q, df)), flagged)


def assess(estimates: list[Estimate]) -> dict:
    """Heterogeneity per quantity and the agreement index, as JSON-ready data.

    Returns
    -------
    dict
        ``{"heterogeneity": {quantity: Heterogeneity dict or None},
        "agreement": Agreement dict}``.
    """
    parts = {q.value: of_estimates(q, estimates) for q in Quantity}
    return {
        "heterogeneity": {name: h.to_dict() if h else None for name, h in parts.items()},
        "agreement": agreement([h for h in parts.values() if h]).to_dict(),
    }
