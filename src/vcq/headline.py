"""The run's answer in plain words: the headline the summary and report lead with.

Pure functions over the JSON-ready pieces of a run (estimate dicts from
:meth:`vcq.estimators.base.Estimate.to_dict`, the run's ``meta`` and the
``fit`` from :func:`vcq.agreement.assess`). Nothing here reads a VCF or
counters, and no number is formed from several estimators
(docs/decisions/0021-no-summary-score.md): the range below is the spread of
the estimates, not a pooled value.
"""

from __future__ import annotations

import math

from vcq.agreement import I2_FLAG
from vcq.estimators.base import Quantity, labels
from vcq.results import relatedness_counts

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


# ------------------------------------------------------------------ recall

NO_RECALL = (
    "Recall not measurable for this cohort: add positive controls (--controls), "
    "a pedigree with trios (--ped), or a gnomAD bundle (--bundle)."
)
#: Recall estimators in order of preference: the most direct measure first.
_RECALL_ORDER = ("controls", "transmission", "sharing", "spectrum")
#: Every sensitivity reading, in the order one is picked when none is informative.
_LAST_RESORT_ORDER = (*_RECALL_ORDER, "rarefaction")
#: Fewest scored controls for controls to lead the recall line.
MIN_CONTROLS = 10


def _recall_row(e: dict, meta: dict, fit: dict) -> dict:
    row = {
        "estimator": e["estimator"],
        "label": e.get("label") or labels().get(e["estimator"], e["estimator"]),
        "value": e["value"],
        "low": e["low"],
        "high": e["high"],
        "tags": tags(e, meta, fit),
    }
    if e["estimator"] == "controls":
        details = e.get("details") or {}
        row["n_missed_nearby"] = details.get("n_missed_nearby", 0)
        row["recall_setting_aside_nearby"] = details.get("recall_setting_aside_nearby")
        # The value is the detected share of the scored controls (Wilson's point estimate).
        row["n_scored"] = e["n"]
        row["n_found"] = round(e["value"] * e["n"])
    return row


def _recall_text(row: dict) -> str:
    if row["estimator"] == "controls" and row["n_scored"] < MIN_CONTROLS:
        n = row["n_scored"]
        return (
            f"{row['n_found']} of {n} positive controls found ({row['value']:.0%}): "
            f"only {n} could be scored, too few to measure recall."
        )
    if LOWER_BOUND_ONLY in row["tags"]:
        return f"Recall at least {row['low']:.1%}, from {row['label']} (lower bound only)."
    return f"Recall {row['value']:.1%} ({row['low']:.1%} to {row['high']:.1%}), from {row['label']}."


def recall(estimates: list[dict], meta: dict | None = None, fit: dict | None = None) -> dict:
    """The recall part of the headline: one estimate leads, the rest follow.

    Parameters
    ----------
    estimates
        :meth:`~vcq.estimators.base.Estimate.to_dict` of every estimate.
    meta, fit
        The run's ``meta`` and ``fit``, for the tags; ``{}`` when absent.

    Returns
    -------
    dict
        ``chosen``: the first informative (ran, not ``lower bound only``)
        estimate in the order controls (with at least :data:`MIN_CONTROLS`
        scored), transmission, sharing, spectrum; failing that, as a last
        resort, the first sensitivity reading that ran in the order
        controls (however few scored), transmission, sharing, spectrum,
        rarefaction; ``None`` only when no sensitivity estimate ran.
        ``others``: every other sensitivity estimate. On merged input the
        lower of an estimator's two readings stands for it. Rows hold
        ``estimator, label, value, low, high, tags``, and for controls
        ``n_missed_nearby``, ``recall_setting_aside_nearby``, ``n_scored``
        and ``n_found``. ``text``: one sentence (saying how few controls
        were scored when that is all there is), or :data:`NO_RECALL`.
    """
    meta, fit = meta or {}, fit or {}
    lowest: dict[str, dict] = {}
    for e in estimates:
        if e["quantity"] == _SENS and (e["estimator"] not in lowest or e["value"] < lowest[e["estimator"]]["value"]):
            lowest[e["estimator"]] = e
    rows = {name: _recall_row(e, meta, fit) for name, e in lowest.items()}
    eligible = [
        rows[name]
        for name in _RECALL_ORDER
        if name in rows and (name != "controls" or lowest[name]["n"] >= MIN_CONTROLS)
    ]
    informative = [r for r in eligible if LOWER_BOUND_ONLY not in r["tags"]]
    order = {name: i for i, name in enumerate(_LAST_RESORT_ORDER)}
    ran = sorted(rows.values(), key=lambda r: order.get(r["estimator"], len(order)))
    chosen = (informative or ran or [None])[0]
    others = [r for r in ran if r is not chosen]
    return {"chosen": chosen, "others": others, "text": NO_RECALL if chosen is None else _recall_text(chosen)}


# ---------------------------------------------------------------- spectrum


def spectrum(estimates: list[dict], skipped: list[dict] = ()) -> dict:
    """How the cohort's frequency spectrum compares with gnomAD's.

    Parameters
    ----------
    estimates
        :meth:`~vcq.estimators.base.Estimate.to_dict` of every estimate;
        the spectrum estimate's ``details`` are read.
    skipped
        The run's ``skipped``, for the reason spectrum did not run.

    Returns
    -------
    dict
        ``scale_ratio`` (observed over expected sites), ``bin_ratio_range``
        (``[min, max]`` of the finite per-bin ratios, ``None`` without any),
        ``not_covered`` (ancestry labels gnomAD does not cover) and
        ``text``; or ``{"status": "not run", "reason": ...}``.
    """
    # The fit's details sit on the FP reading; the sensitivity reading may not carry them.
    mine = [e for e in estimates if e["estimator"] == "spectrum"]
    e = next((e for e in mine if e["quantity"] == _FP), None) or next((e for e in mine if e.get("details")), None)
    if e is None:
        reason = next((s["reason"] for s in skipped if s["estimator"] == "spectrum"), "not run")
        return {"status": "not run", "reason": reason}
    details = e.get("details") or {}
    scale = details.get("scale_ratio")
    ratios = [r for r in details.get("ratio") or [] if r is not None and math.isfinite(r)]
    if scale is None and not ratios:
        return {"status": "not run", "reason": "no spectrum fit to report"}
    parts = []
    if scale is not None:
        parts.append(f"{abs(scale - 1):.0%} {'more' if scale >= 1 else 'fewer'} sites than expected")
    if ratios:
        parts.append(f"each frequency bin within {max(abs(r - 1) for r in ratios):.0%} of expected")
    return {
        "scale_ratio": scale,
        "bin_ratio_range": [min(ratios), max(ratios)] if ratios else None,
        "not_covered": [r["label"] for r in details.get("by_label") or [] if r.get("status") == "not covered"],
        "text": "; ".join(parts),
    }


# ------------------------------------------------------------------ cohort

_SEXES = ("female", "male", "unknown")


def _fractions(counts: dict[str, int]) -> dict[str, float]:
    total = sum(counts.values())
    return {k: (v / total if total else 0.0) for k, v in counts.items()}


def cohort(result: dict) -> dict:
    """Who is in the cohort: samples, sexes and predicted ancestry.

    Parameters
    ----------
    result
        :meth:`vcq.results.RunResult.to_dict` (reads ``samples`` and ``ancestry``).

    Returns
    -------
    dict
        ``n_samples``; ``sex`` and ``sex_fraction`` over female, male and
        unknown; ``ancestry`` and ``ancestry_fraction`` per predicted
        label (empty when ancestry was not inferred).
    """
    samples = result.get("samples") or []
    sex = {s: 0 for s in _SEXES}
    for row in samples:
        key = row.get("sex") if row.get("sex") in sex else "unknown"
        sex[key] += 1
    anc = result.get("ancestry") or {}
    ancestry = dict(anc.get("counts") or {}) if anc.get("status") == "ok" else {}
    return {
        "n_samples": len(samples),
        "sex": sex,
        "sex_fraction": _fractions(sex),
        "ancestry": ancestry,
        "ancestry_fraction": _fractions(ancestry),
    }


# ------------------------------------------------------------- not measured

#: Novel classes counted as possible recurrent errors, and the one that is not comparable.
_SUSPECT = ("unexplained", "artifact-shaped")
_BLIND = "gnomAD blind spot"


def not_measured(result: dict) -> list[dict]:
    """What the estimates leave out, each as ``{"key", "text"}``.

    ``recurrent_errors`` when the hemizygous check was skipped;
    ``recurrent_absent`` from ``novel["recurrent"]``: calls per sample at
    gnomAD-absent sites in at least ``recurrent_min_carriers`` samples,
    which no rare-variant estimator counts.
    """
    out = []
    hemi = next((s for s in result.get("skipped") or [] if s["estimator"] == _HEMIZYGOUS), None)
    if hemi is not None:
        out.append(
            {
                "key": "recurrent_errors",
                "text": f"recurrent errors: the X-based check did not run ({hemi['reason']})",
            }
        )
    novel = result.get("novel") or {}
    if novel.get("status") == "on":
        rec = novel["recurrent"]
        suspect = sum(rec[c]["calls_per_sample"] for c in _SUSPECT)
        blind = rec[_BLIND]["calls_per_sample"]
        out.append(
            {
                "key": "recurrent_absent",
                "text": f"~{suspect:.0f} gnomAD-absent calls per sample at sites in at least "
                f"{novel['recurrent_min_carriers']} samples are unexplained or artifact-shaped; "
                f"~{blind:.0f} more lie where gnomAD has no data (not comparable)",
            }
        )
    return out


# ---------------------------------------------------------------- red flags


def _plural(n: int, one: str) -> str:
    return f"{n} {one}{'' if n == 1 else 's'}"


_NO_SINGLETONS_TEXT = "Too few singletons: rare variants may have been filtered out of this callset."
#: Outlier samples named in a red flag before the rest are counted.
_NAMED = 5


def red_flags(result: dict) -> list[str]:
    """Things to look at before trusting the estimates, one sentence each.

    Duplicate and unexpected related pairs (``pedigree_check``), samples
    not judged for relatedness because of excess heterozygosity, outlier
    samples, missing singletons (``meta.singletons``), and control misses
    with a call nearby. A cohort of one sex is not a flag.
    """
    flags = []
    check = result.get("pedigree_check") or {}
    if check.get("status") == "ok":
        kin, dups = relatedness_counts(check)
        if dups:
            flags.append(_plural(dups, "duplicate sample pair"))
        if kin and (result.get("meta") or {}).get("pedigree"):
            flags.append(f"{_plural(kin, 'related pair')} contradict{'s' if kin == 1 else ''} the pedigree")
        elif kin:
            flags.append(_plural(kin, "unexpected related pair"))
    if check.get("excess_het"):
        k = len(check["excess_het"])
        flags.append(f"{_plural(k, 'sample')} with excess heterozygosity (possible contamination)")
    outliers = [s["sample"] for s in result.get("samples") or [] if s.get("outlier")]
    if outliers:
        names = ", ".join(outliers[:_NAMED]) + (f" and {len(outliers) - _NAMED} more" if len(outliers) > _NAMED else "")
        verb = "is an outlier" if len(outliers) == 1 else "are outliers"
        flags.append(f"{_plural(len(outliers), 'sample')} {verb} for their group: {names}")
    singletons = (result.get("meta") or {}).get("singletons") or {}
    if singletons.get("flagged"):
        flags.append(singletons.get("reason") or _NO_SINGLETONS_TEXT)
    ctrl = next((e for e in result.get("estimates") or [] if e["estimator"] == "controls"), None)
    missed = ((ctrl or {}).get("details") or {}).get("n_missed_nearby", 0)
    if missed:
        flags.append(f"{missed} control misses have a call nearby: check the controls file or pass --reference")
    return flags


# -------------------------------------------------------------------- build


def build(result: dict) -> dict:
    """The whole headline from a run's JSON (:meth:`vcq.results.RunResult.to_dict`).

    Returns
    -------
    dict
        ``precision``, ``recall``, ``spectrum``, ``not_measured``,
        ``cohort`` and ``red_flags``.
    """
    estimates, meta, fit = result.get("estimates") or [], result.get("meta") or {}, result.get("fit") or {}
    return {
        "precision": precision(estimates, meta, fit),
        "recall": recall(estimates, meta, fit),
        "spectrum": spectrum(estimates, result.get("skipped") or []),
        "not_measured": not_measured(result),
        "cohort": cohort(result),
        "red_flags": red_flags(result),
    }
