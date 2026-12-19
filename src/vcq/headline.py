"""The run's answer in plain words: the headline the summary and report lead with.

Pure functions over the JSON-ready pieces of a run (estimate dicts from
:meth:`vcq.estimators.base.Estimate.to_dict`, the run's ``meta`` and the
``fit`` from :func:`vcq.agreement.assess`). Nothing here reads a VCF or
counters, and no number is formed from several estimators
(docs/decisions/0021-no-summary-score.md): the range below is the spread of
the estimates, not a pooled value.
"""

from __future__ import annotations

from vcq.agreement import I2_FLAG
from vcq.estimators.base import Quantity, labels

#: Status tags, in the order they are listed when several apply.
UNINFORMATIVE = "uninformative"
LOWER_BOUND_ONLY = "lower bound only"
OUTLIER = "outlier"
BIASED_ON_EXOMES = "biased high on exomes"
PANEL_DEPENDENT = "panel-dependent"
NO_SINGLETONS = "unreliable: no singletons"

#: Estimators whose answer leans on the gnomAD panel matching the cohort.
_PANEL = ("spectrum", "rarefaction")
#: Measures recurrent errors per Mb of X in males: a different quantity,
#: kept out of the precision rows and the range here, and out of the
#: agreement arithmetic through ``fit["autosomal"]`` (see :func:`_autosomal`).
_HEMIZYGOUS = "hemizygous"
_FP, _SENS = Quantity.FP_PER_MB.value, Quantity.SENSITIVITY.value
_DISAGREE = "The estimates disagree by more than their intervals allow"


def _autosomal(fit: dict) -> dict:
    """The fit without hemizygous: ``fit["autosomal"]``, else the whole fit (older JSON)."""
    return fit.get("autosomal") or fit


def _influence(e: dict, fit: dict) -> dict | None:
    """This estimate's leave-one-out row in ``fit``, or ``None``.

    Merged input can hold two readings of one estimator; their values tell
    them apart.
    """
    het = (_autosomal(fit).get("heterogeneity") or {}).get(e["quantity"])
    if not het:
        return None
    rows = [i for i in het["influence"] if i["estimator"] == e["estimator"]]
    if len(rows) > 1:
        rows = [i for i in rows if i["value"] == e["value"]]
    return rows[0] if rows else None


def tags(e: dict, meta: dict, fit: dict) -> list[str]:
    """Status tags of one estimate, in the fixed order.

    Parameters
    ----------
    e
        An :meth:`~vcq.estimators.base.Estimate.to_dict`.
    meta
        The run's ``meta`` (reads ``assay``).
    fit
        The run's ``fit`` (:func:`vcq.agreement.assess` output, with its
        ``autosomal`` part), or ``{}``.

    Returns
    -------
    list of str
        ``uninformative`` (FP interval reaches 0, where the estimators clip),
        ``lower bound only`` (sensitivity interval reaches 0.999 from below
        0.9), ``outlier`` (the leave-one-out flag), ``biased high on exomes``
        (titv against common variants on an exome), ``panel-dependent``,
        ``unreliable: no singletons``, and ``unknown as <reading>`` for a
        merged-input reading.
    """
    out = []
    if e["quantity"] == _FP and e["low"] == 0:
        out.append(UNINFORMATIVE)
    if e["quantity"] == _SENS and e["high"] >= 0.999 and e["low"] < 0.9:
        out.append(LOWER_BOUND_ONLY)
    row = _influence(e, fit)
    if row is not None and row["outlier"]:
        out.append(OUTLIER)
    details = e.get("details") or {}
    if e["estimator"] == "titv" and details.get("reference") == "common" and meta.get("assay") == "exome":
        out.append(BIASED_ON_EXOMES)
    if e["estimator"] in _PANEL:
        out.append(PANEL_DEPENDENT)
    if details.get("singletons_flagged"):
        out.append(NO_SINGLETONS)
    if e.get("missing_as"):
        out.append(f"unknown as {e['missing_as']}")
    return out


def _per(value: float, denominator: float | None) -> float | None:
    return value / denominator if denominator else None


def _row(e: dict, meta: dict, fit: dict, label: str) -> dict:
    mb = meta["autosome_mb"]
    per_1000 = _per(e["value"], meta.get("calls_per_mb"))
    return {
        "estimator": e["estimator"],
        "label": label,
        "value": e["value"],
        "low": e["low"],
        "high": e["high"],
        "per_sample": e["value"] * mb,
        "per_sample_low": e["low"] * mb,
        "per_sample_high": e["high"] * mb,
        "per_1000_calls": None if per_1000 is None else 1000 * per_1000,
        "private_share": _per(e["value"], meta.get("singletons_per_mb")),
        "tags": tags(e, meta, fit),
    }


def _range(rows: list[dict]) -> list[float] | float | dict | None:
    """Spread of false calls per sample over the informative rows.

    ``[min, max]``; one informative row gives its value; none gives an
    upper bound, the smallest upper end, so a clean callset reads as near
    error-free rather than unmeasured.
    """
    if not rows:
        return None
    informative = [r["per_sample"] for r in rows if UNINFORMATIVE not in r["tags"]]
    if len(informative) == 1:
        return informative[0]
    if informative:
        return [min(informative), max(informative)]
    return {"at_most": min(r["per_sample_high"] for r in rows)}


def _join(words: list[str]) -> str:
    return words[0] if len(words) == 1 else ", ".join(words[:-1]) + " and " + words[-1]


def agreement_sentence(fit: dict, meta: dict, names: dict[str, str]) -> str | None:
    """One sentence on whether the FP estimates agree, or ``None`` for fewer than two.

    Parameters
    ----------
    fit
        The run's ``fit`` (:func:`vcq.agreement.assess` output, with its
        ``autosomal`` part), or ``{}``.
    meta
        The run's ``meta`` (reads ``autosome_mb``).
    names
        Estimator name to plain label.
    """
    het = (_autosomal(fit).get("heterogeneity") or {}).get(_FP)
    if not het or het["k"] < 2:
        return None
    k = het["k"]
    if not het["flagged"]:
        return f"The {k} estimates agree within their intervals."
    outliers = [i for i in het["influence"] if i["outlier"]]
    if len(outliers) == 1 and outliers[0]["loo_i2"] is not None and outliers[0]["loo_i2"] < I2_FLAG:
        o = outliers[0]
        per_sample = o["loo_value"] * meta["autosome_mb"]
        return (
            f"{_DISAGREE}. Without {names.get(o['estimator'], o['estimator'])} the other {k - 1} agree at "
            f"{o['loo_value']:.2f} per Mb, about {per_sample:.0f} false calls per sample."
        )
    if outliers:
        # Two readings of one merged-input estimator share a label; name it once.
        apart = list(dict.fromkeys(names.get(i["estimator"], i["estimator"]) for i in outliers))
        return f"{_DISAGREE}; {_join(apart)} stand apart."
    return f"{_DISAGREE}; no single estimate accounts for it."


def precision(estimates: list[dict], meta: dict, fit: dict) -> dict:
    """The precision part of the headline.

    Parameters
    ----------
    estimates
        :meth:`~vcq.estimators.base.Estimate.to_dict` of every estimate.
    meta
        The run's ``meta``: ``autosome_mb`` (Mb), ``calls_per_mb`` and
        ``singletons_per_mb`` (per sample per Mb), ``assay``.
    fit
        The run's ``fit`` (:func:`vcq.agreement.assess` output, with its
        ``autosomal`` part), or ``{}``.

    Returns
    -------
    dict
        ``rows``: one per FP estimate except hemizygous, with false calls per
        sample (``per_sample`` and its interval), per 1,000 calls, the share
        of private calls that are false (``private_share``, ``None`` without
        singletons) and ``tags``. ``range``: see :func:`_range`.
        ``hemizygous``: its value, interval and line, or ``None``.
        ``agreement``: ``{"text": str | None}``.
    """
    names = labels()
    fps = [e for e in estimates if e["quantity"] == _FP]
    rows = [
        _row(e, meta, fit, e.get("label") or names.get(e["estimator"], e["estimator"]))
        for e in fps
        if e["estimator"] != _HEMIZYGOUS
    ]
    hemi = next((e for e in fps if e["estimator"] == _HEMIZYGOUS), None)
    return {
        "rows": rows,
        "range": _range(rows),
        "hemizygous": None
        if hemi is None
        else {
            "value": hemi["value"],
            "low": hemi["low"],
            "high": hemi["high"],
            "text": f"recurrent errors, from X in males: {hemi['value']:.2f} false calls per male per Mb of X",
        },
        "agreement": {"text": agreement_sentence(fit, meta, names)},
    }
