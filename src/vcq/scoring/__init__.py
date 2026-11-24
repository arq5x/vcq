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

from vcq.estimators.base import MISSING_AS_REF, MISSING_AS_UNKNOWN, Dependence, Estimate, Quantity
from vcq.scoring.fit import dersimonian_laird, standard_errors

SCORE_VERSION = "0.4"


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
    is therefore reported as uncertainty, not averaged away;
    :mod:`vcq.scoring.fit` measures how much there was.
    """
    if not estimates:
        return None
    v = np.array([e.value for e in estimates], dtype=float)
    if len(v) == 1:
        return Pooled(float(v[0]), float(estimates[0].low), float(estimates[0].high), 1, 0.0)
    _, tau2, value, var = dersimonian_laird(v, standard_errors(estimates))
    half = 1.96 * float(np.sqrt(var))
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
    sampled
        Whether the run scanned a sample of windows (grade lowered).
    input_type
        ``"joint"`` or ``"merged"``.
    views
        For merged input with bounded estimators: the score under each
        reading of unknown genotypes (``"ref"``, ``"unknown"``), each with
        ``value``, ``low``, ``high``, ``precision``, ``sensitivity``, and
        ``k``. ``value`` and the components above are the ``"ref"`` reading;
        ``low`` and ``high`` span both. ``None`` otherwise.
    """

    value: float
    low: float
    high: float
    precision: tuple[float, float, float]
    sensitivity: tuple[float, float, float]
    grade: str
    grade_reason: str
    sampled: bool = False
    input_type: str = "joint"
    views: dict | None = None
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


def _components(
    estimates: list[Estimate], calls_per_mb: float
) -> tuple[tuple | None, tuple | None, Pooled | None, Pooled | None]:
    """Pooled precision and sensitivity ``(value, low, high)`` for one set of estimates."""
    fp = [e for e in estimates if e.quantity is Quantity.FP_PER_MB]
    sens = [e for e in estimates if e.quantity is Quantity.SENSITIVITY]
    pooled_fp, pooled_s = pool(fp), pool(sens)
    clip = lambda x: float(min(1.0, max(0.0, x)))  # noqa: E731
    precision = sensitivity = None
    if pooled_fp is not None and calls_per_mb > 0:
        precision = tuple(clip(1 - x / calls_per_mb) for x in (pooled_fp.value, pooled_fp.high, pooled_fp.low))
    if pooled_s is not None:
        sensitivity = tuple(clip(x) for x in (pooled_s.value, pooled_s.low, pooled_s.high))
    return precision, sensitivity, pooled_fp, pooled_s


def _pooled_dict(pooled_fp: Pooled | None, pooled_s: Pooled | None) -> dict:
    return {
        Quantity.FP_PER_MB.value: pooled_fp.to_dict() if pooled_fp else None,
        Quantity.SENSITIVITY.value: pooled_s.to_dict() if pooled_s else None,
    }


def score(
    estimates: list[Estimate], calls_per_mb: float, sampled: bool = False, input_type: str = "joint"
) -> tuple[Score | None, dict]:
    """Combine estimates into a :class:`Score`.

    Parameters
    ----------
    estimates
        All estimates from a run. Those with ``pooled`` false are ignored.
    calls_per_mb
        Mean non-reference genotype calls per sample per Mb, used to turn
        false positives per Mb into precision.
    sampled
        Whether this run scanned a subsample of records rather than all of
        them. Sampled runs are graded one letter lower, since the evidence
        behind the estimate is thinner.
    input_type
        ``"merged"`` when the input was merged from single-sample calls. If
        any estimate is bounded (``missing_as`` set), the estimates are
        pooled once per reading of unknown genotypes, the score interval
        spans both, and the grade is lowered one letter.

    Returns
    -------
    (score, pooled)
        ``score`` is ``None`` when either component has no estimator.
        ``pooled`` maps quantity name to its :class:`Pooled` dict; for
        bounded merged input this is the ``"ref"`` reading.
    """
    estimates = [e for e in estimates if e.pooled]
    bounded = input_type == "merged" and any(e.missing_as for e in estimates)
    if bounded:
        as_ref = [e for e in estimates if e.missing_as in (None, MISSING_AS_REF)]
        as_unknown = [e for e in estimates if e.missing_as in (None, MISSING_AS_UNKNOWN)]
    else:
        as_ref = as_unknown = estimates
    precision, sensitivity, pooled_fp, pooled_s = _components(as_ref, calls_per_mb)
    pooled = _pooled_dict(pooled_fp, pooled_s)
    if precision is None or sensitivity is None:
        return None, pooled

    fp = [e for e in as_ref if e.quantity is Quantity.FP_PER_MB]
    sens = [e for e in as_ref if e.quantity is Quantity.SENSITIVITY]
    letter, reason = grade(fp, sens)
    if sampled:
        reason = f"{reason}; sampled run, grade lowered"
        letter = _demote(letter)
    value = _f(precision[0], sensitivity[0])
    low, high = _f(precision[1], sensitivity[1]), _f(precision[2], sensitivity[2])
    views = None
    if bounded:
        u_precision, u_sensitivity, _, _ = _components(as_unknown, calls_per_mb)
        # With unknown genotypes kept unknown, an estimator that needed them
        # (transmission without hom-ref parents) says nothing; that side of
        # the range is then open, so it takes the no-information limit.
        u_precision = u_precision or (1.0, 1.0, 1.0)
        u_sensitivity = u_sensitivity or (1.0, 1.0, 1.0)
        views = {
            MISSING_AS_REF: {"value": value, "low": low, "high": high, "precision": precision,
                             "sensitivity": sensitivity, "k": len(as_ref)},
            MISSING_AS_UNKNOWN: {
                "value": _f(u_precision[0], u_sensitivity[0]),
                "low": _f(u_precision[1], u_sensitivity[1]),
                "high": _f(u_precision[2], u_sensitivity[2]),
                "precision": u_precision, "sensitivity": u_sensitivity, "k": len(as_unknown),
            },
        }
        span = lambda a, b: (a[0], min(a[1], b[1]), max(a[2], b[2]))  # noqa: E731
        precision, sensitivity = span(precision, u_precision), span(sensitivity, u_sensitivity)
        low = min(low, views[MISSING_AS_UNKNOWN]["low"])
        high = max(high, views[MISSING_AS_UNKNOWN]["high"])
        reason = f"{reason}; merged input, bounded estimators reported as a range, grade lowered"
        letter = _demote(letter)
    return (
        Score(
            value=value, low=low, high=high,
            precision=precision, sensitivity=sensitivity,
            grade=letter, grade_reason=reason, sampled=sampled,
            input_type=input_type, views=views,
        ),
        pooled,
    )
