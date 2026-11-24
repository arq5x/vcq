"""Pooling estimators into an overall score.

The score is an estimated F-score on a 0 to 100 scale: the harmonic mean of
pooled estimated precision and pooled estimated sensitivity. It is always
reported with its components, an interval, and an evidence grade.

``SCORE_VERSION`` must be bumped whenever pooling, weights, or grade rules
change, because scores are only comparable within one version
(see docs/score.md).
"""

from __future__ import annotations

from dataclasses import asdict, dataclass

import numpy as np

from vcq.estimators.base import Dependence, Estimate, Quantity

SCORE_VERSION = "0.2"


@dataclass(frozen=True)
class Pooled:
    """Several estimates of one quantity combined.

    ``tau`` is the between-estimator standard deviation: how much the
    estimators disagree beyond their own intervals.
    """

    value: float
    low: float
    high: float
    k: int
    tau: float

    def to_dict(self) -> dict:
        return asdict(self)


def pool(estimates: list[Estimate]) -> Pooled | None:
    """Random-effects pooling (DerSimonian-Laird) of same-quantity estimates.

    Each estimate is weighted by the inverse of its variance plus a shared
    between-estimator variance. When estimators disagree, that shared term
    grows, the weights even out, and the pooled interval widens. Disagreement
    is therefore reported as uncertainty, not averaged away.
    """
    if not estimates:
        return None
    v = np.array([e.value for e in estimates], dtype=float)
    # Floor each standard error at 2% of the value so one over-confident
    # estimator cannot take all the weight.
    se = np.array([max((e.high - e.low) / 3.92, 0.02 * abs(e.value), 1e-9) for e in estimates])
    if len(v) == 1:
        return Pooled(float(v[0]), float(estimates[0].low), float(estimates[0].high), 1, 0.0)
    w = 1 / se**2
    fixed = (w * v).sum() / w.sum()
    q = (w * (v - fixed) ** 2).sum()
    c = w.sum() - (w**2).sum() / w.sum()
    tau2 = max(0.0, (q - (len(v) - 1)) / c)
    w_star = 1 / (se**2 + tau2)
    value = float((w_star * v).sum() / w_star.sum())
    half = 1.96 * float(np.sqrt(1 / w_star.sum()))
    return Pooled(value, value - half, value + half, len(v), float(np.sqrt(tau2)))


@dataclass(frozen=True)
class Score:
    """The overall score with its components.

    Attributes
    ----------
    value, low, high
        Estimated F-score times 100, with an interval.
    precision, sensitivity
        Pooled components as ``(value, low, high)``.
    grade
        Evidence grade ``A``, ``B``, or ``C`` (see :func:`grade`).
    """

    value: float
    low: float
    high: float
    precision: tuple[float, float, float]
    sensitivity: tuple[float, float, float]
    grade: str
    grade_reason: str
    sampled: bool = False
    version: str = SCORE_VERSION

    def to_dict(self) -> dict:
        return asdict(self)


def _f(p: float, s: float) -> float:
    return 0.0 if p + s == 0 else 200 * p * s / (p + s)


def grade(fp: list[Estimate], sens: list[Estimate]) -> tuple[str, str]:
    """Evidence grade: how much independent evidence stands behind the score.

    * ``A``: at least three false-positive estimators and two sensitivity
      estimators, with a model-free estimator on each side.
    * ``B``: at least two false-positive estimators and one sensitivity
      estimator.
    * ``C``: anything less.
    """
    free = lambda es: any(e.demography is Dependence.NONE for e in es)  # noqa: E731
    if len(fp) >= 3 and len(sens) >= 2 and free(fp) and free(sens):
        return "A", "three or more precision and two or more sensitivity estimators, model-free on both sides"
    if len(fp) >= 2 and len(sens) >= 1:
        return "B", "at least two precision estimators and one sensitivity estimator"
    return "C", "too few independent estimators; add a pedigree, controls, or a bundle"


_LOWER = {"A": "B", "B": "C", "C": "C"}


def _demote(letter: str) -> str:
    """One grade lower; sampled runs never earn the top grade."""
    return _LOWER[letter]


def score(estimates: list[Estimate], calls_per_mb: float, sampled: bool = False) -> tuple[Score | None, dict]:
    """Combine estimates into a :class:`Score`.

    Parameters
    ----------
    estimates
        All estimates from a run.
    calls_per_mb
        Mean non-reference genotype calls per sample per Mb, used to turn
        false positives per Mb into precision.
    sampled
        Whether this run scanned a subsample of records rather than all of
        them. Sampled runs are graded one letter lower, since the evidence
        behind the estimate is thinner.

    Returns
    -------
    (score, pooled)
        ``score`` is ``None`` when either component has no estimator.
        ``pooled`` maps quantity name to its :class:`Pooled` dict.
    """
    fp = [e for e in estimates if e.quantity is Quantity.FP_PER_MB]
    sens = [e for e in estimates if e.quantity is Quantity.SENSITIVITY]
    pooled_fp, pooled_s = pool(fp), pool(sens)
    pooled = {
        Quantity.FP_PER_MB.value: pooled_fp.to_dict() if pooled_fp else None,
        Quantity.SENSITIVITY.value: pooled_s.to_dict() if pooled_s else None,
    }
    if pooled_fp is None or pooled_s is None or calls_per_mb <= 0:
        return None, pooled
    clip = lambda x: float(min(1.0, max(0.0, x)))  # noqa: E731
    precision = tuple(clip(1 - x / calls_per_mb) for x in (pooled_fp.value, pooled_fp.high, pooled_fp.low))
    sensitivity = tuple(clip(x) for x in (pooled_s.value, pooled_s.low, pooled_s.high))
    letter, reason = grade(fp, sens)
    if sampled:
        reason = f"{reason}; sampled run, grade lowered"
        letter = _demote(letter)
    return (
        Score(
            value=_f(precision[0], sensitivity[0]),
            low=_f(precision[1], sensitivity[1]),
            high=_f(precision[2], sensitivity[2]),
            precision=precision, sensitivity=sensitivity,
            grade=letter, grade_reason=reason, sampled=sampled,
        ),
        pooled,
    )
