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
from vcq.estimators.base import MISSING_AS_UNKNOWN, Quantity, labels
from vcq.results import fmt_count, relatedness_counts, small

#: Status tags, in the order they are listed when several apply.
UNINFORMATIVE = "uninformative"
LOWER_BOUND_ONLY = "lower bound only"
OUTLIER = "outlier"
BIASED_ON_EXOMES = "biased high on exomes"
PANEL_DEPENDENT = "panel-dependent"
NO_SINGLETONS = "unreliable: no singletons"
PARTIAL_GENOME = "not used: part of the genome"

#: A sensitivity interval is ``lower bound only`` when it reaches
#: :data:`LOWER_BOUND_HIGH` from below :data:`LOWER_BOUND_LOW`: too wide to
#: say more than its lower end (decision 0029).
LOWER_BOUND_HIGH = 0.999
LOWER_BOUND_LOW = 0.9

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

    The fit leaves out a merged-input estimate's ``unknown`` reading
    (``api._fit``), so that reading has no row: ``None``, rather than the
    ``ref`` reading's. Two rows of one estimator (a fit that kept both
    readings) are told apart by their values.
    """
    if e.get("missing_as") == MISSING_AS_UNKNOWN:
        return None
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
        ``lower bound only`` (sensitivity interval reaches
        :data:`LOWER_BOUND_HIGH` from below :data:`LOWER_BOUND_LOW`),
        ``outlier`` (the leave-one-out flag; never on a merged-input
        ``unknown`` reading, which the fit leaves out), ``biased high on exomes``
        (titv against common variants on an exome), ``panel-dependent``,
        ``unreliable: no singletons``, ``not used: part of the genome``
        (rarefaction's false calls when only some chromosomes were scanned;
        decision 0040), and ``unknown as <reading>`` for a
        merged-input reading.
    """
    out = []
    if e["quantity"] == _FP and e["low"] == 0:
        out.append(UNINFORMATIVE)
    if e["quantity"] == _SENS and e["high"] >= LOWER_BOUND_HIGH and e["low"] < LOWER_BOUND_LOW:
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
    if e["estimator"] == "rarefaction" and e["quantity"] == _FP and details.get("partial_genome"):
        out.append(PARTIAL_GENOME)
    if e.get("missing_as"):
        out.append(f"unknown as {e['missing_as']}")
    return out


def _per(value: float, denominator: float | None) -> float | None:
    return value / denominator if denominator else None


def _row(e: dict, meta: dict, fit: dict, label: str) -> dict:
    mb = meta["autosome_mb"]
    per_1000 = _per(e["value"], meta.get("calls_per_mb"))
    private = _per(e["value"], meta.get("singletons_per_mb"))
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
        # An estimate above the singleton rate would put more than all of them false.
        "private_share": None if private is None else min(max(private, 0.0), 1.0),
        "tags": tags(e, meta, fit),
    }


def _range(rows: list[dict]) -> list[float] | float | dict | None:
    """Spread of false calls per sample over the informative rows.

    ``[min, max]``; one informative row gives its value; none gives an
    upper bound, the smallest upper end, so a clean callset reads as near
    error-free rather than unmeasured. Rows tagged :data:`PARTIAL_GENOME`
    are left out.
    """
    rows = [r for r in rows if PARTIAL_GENOME not in r["tags"]]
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


def agreement_sentence(
    fit: dict, meta: dict, names: dict[str, str], uninformative: frozenset[str] = frozenset()
) -> str | None:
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
    uninformative
        Estimators tagged ``uninformative`` (interval reaching zero). Agreement
        that rests on them says little, so the sentence says how many there are.
    """
    het = (_autosomal(fit).get("heterogeneity") or {}).get(_FP)
    if not het or het["k"] < 2:
        return None
    k = het["k"]
    if not het["flagged"]:
        weak = sum(i["estimator"] in uninformative for i in het["influence"])
        return f"The {k} estimates agree within their intervals{_weak(weak, k, ', but ')}."
    outliers = [i for i in het["influence"] if i["outlier"]]
    if len(outliers) == 1 and outliers[0]["loo_i2"] is not None and outliers[0]["loo_i2"] < I2_FLAG:
        o = outliers[0]
        per_sample = o["loo_value"] * meta["autosome_mb"]
        weak = sum(i["estimator"] in uninformative for i in het["influence"] if i is not o)
        return (
            f"{_DISAGREE}. Without {names.get(o['estimator'], o['estimator'])} the other {k - 1} agree at "
            f"{_per_mb(o['loo_value'])} per Mb, about {fmt_count(per_sample)} false calls per sample"
            f"{_weak(weak, k - 1, ', but ')}."
        )
    if outliers:
        # Two readings of one merged-input estimator share a label; name it once.
        apart = list(dict.fromkeys(names.get(i["estimator"], i["estimator"]) for i in outliers))
        return f"{_DISAGREE}; {_join(apart)} stand apart."
    return f"{_DISAGREE}; no single estimate accounts for it."


def _per_mb(x: float) -> str:
    """A rate per Mb: two decimals, or two significant digits below 0.1 (one chromosome of an exome)."""
    return f"{x:.2f}" if x >= 0.1 else small(x)


def _weak(weak: int, of: int, lead: str) -> str:
    """The clause saying how many of ``of`` agreeing readings are uninformative, or ``""``."""
    if not weak:
        return ""
    many = f"all {of}" if weak == of else f"{weak} of them"
    verb = "is" if weak == 1 and weak != of else "are"
    why = "its interval reaches zero" if weak == 1 else "their intervals reach zero"
    return f"{lead}{many} {verb} uninformative ({why})"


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
        of private calls that are false (``private_share``, clamped to
        [0, 1], ``None`` without singletons) and ``tags``. ``range``: see :func:`_range`.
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
        "agreement": {
            "text": agreement_sentence(
                fit, meta, names, frozenset(r["estimator"] for r in rows if "uninformative" in r["tags"])
            )
        },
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
        # The value is the detected share of the scored controls (the raw proportion).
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
        ``min_controls``: :data:`MIN_CONTROLS`, for renderers.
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
    return {
        "chosen": chosen,
        "others": others,
        "text": NO_RECALL if chosen is None else _recall_text(chosen),
        "min_controls": MIN_CONTROLS,
    }


# ---------------------------------------------------------------- spectrum


#: Fewest observed sites in a frequency bin for its ratio to count in the
#: headline; an empty bin would otherwise read as "within 100%".
MIN_BIN_SITES = 30


def spectrum(estimates: list[dict], skipped: list[dict] = (), meta: dict | None = None) -> dict:
    """How the cohort's frequency spectrum compares with gnomAD's.

    The per-bin ratios are shares at equal totals (each bin's share of the
    observed sites over its share of the expected ones), so excess
    singletons, where false calls collect, push every other bin below 1.
    The singleton bin is therefore reported on its own and the range covers
    bins of two or more carriers.

    Parameters
    ----------
    estimates
        :meth:`~vcq.estimators.base.Estimate.to_dict` of every estimate;
        the spectrum estimate's ``details`` are read.
    skipped
        The run's ``skipped``, for the reason spectrum did not run.
    meta
        The run's ``meta``; its ``autosome_mb`` turns each bin's observed
        sites per Mb into sites. Without it no bin is left out for having
        few sites.

    Returns
    -------
    dict
        ``scale_ratio`` (observed over expected sites); ``singleton_ratio``
        (the singleton bin's share ratio) and ``bin_ratio_range`` (``[min,
        max]`` share ratio over bins of two or more carriers), each over
        finite ratios of bins with at least :data:`MIN_BIN_SITES` observed
        sites and ``None`` without one; ``not_covered`` (ancestry labels
        gnomAD does not cover) and ``text``; or ``{"status": "not run",
        "reason": ...}``.
    """
    # The fit's details sit on the FP reading; the sensitivity reading may not carry them.
    mine = [e for e in estimates if e["estimator"] == "spectrum"]
    e = next((e for e in mine if e["quantity"] == _FP), None) or next((e for e in mine if e.get("details")), None)
    if e is None:
        reason = next((s["reason"] for s in skipped if s["estimator"] == "spectrum"), "not run")
        return {"status": "not run", "reason": reason}
    details = e.get("details") or {}
    scale = details.get("scale_ratio")
    ratios = details.get("ratio") or []
    bins = details.get("bins") or [None] * len(ratios)
    observed = details.get("observed_per_mb") or [None] * len(ratios)
    mb = (meta or {}).get("autosome_mb")

    def usable(i: int) -> bool:
        r = ratios[i]
        if r is None or not math.isfinite(r):
            return False
        return mb is None or observed[i] is None or observed[i] * mb >= MIN_BIN_SITES

    # Bins from details.bins ("1", "2", "3-5", ...); without them the first is taken as singletons.
    single = [i for i in range(len(ratios)) if (bins[i] == "1" if bins[i] is not None else i == 0)]
    singleton = ratios[single[0]] if single and usable(single[0]) else None
    rest = [ratios[i] for i in range(len(ratios)) if i not in single and usable(i)]
    if scale is None and singleton is None and not rest:
        return {"status": "not run", "reason": "no spectrum fit to report"}
    parts = []
    if scale is not None:
        parts.append(f"{abs(scale - 1):.0%} {'more' if scale >= 1 else 'fewer'} sites than expected")
    if singleton is not None:
        parts.append(f"singletons {singleton:.2f}x their expected share (where false calls collect)")
    if rest:
        parts.append(f"bins of two or more carriers within {max(abs(r - 1) for r in rest):.0%} of their expected share")
    return {
        "scale_ratio": scale,
        "singleton_ratio": singleton,
        "bin_ratio_range": [min(rest), max(rest)] if rest else None,
        "not_covered": [r["label"] for r in details.get("by_label") or [] if r.get("status") == "not covered"],
        "text": "; ".join(parts),
    }


# ------------------------------------------------------------------ cohort

_SEXES = ("female", "male", "unknown")
#: Fewest samples of one sex, with none of the other, for a note. Twenty
#: people drawn at random are all of one sex about twice in a million times.
MIN_ONE_SEX = 20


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
        unknown; ``sex_note``, shown in place of the counts when no sample's
        sex was inferred or at least :data:`MIN_ONE_SEX` samples are all of
        one sex (else ``None``); ``ancestry`` and ``ancestry_fraction`` per predicted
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
        "sex_note": _sex_note(sex, result.get("meta") or {}),
        "ancestry": ancestry,
        "ancestry_fraction": _fractions(ancestry),
    }


def _sex_note(sex: dict[str, int], meta: dict) -> str | None:
    """Why no sample has a sex, or that all have the same one; ``None`` otherwise."""
    for one, other in (("male", "female"), ("female", "male")):
        if sex[one] >= MIN_ONE_SEX and not sex[other]:
            who = f"{sex[one]:,} are {one}"
            who = f"{who}, {sex['unknown']:,} unknown" if sex["unknown"] else f"all {who}"
            return f"{who} and none {other}; if you expected both, check how the samples were chosen"
    if not sum(sex.values()) or sex["unknown"] < sum(sex.values()):
        return None
    if not meta.get("x_mb"):
        return "not inferred: no X chromosome in this run"
    return "not inferred for any sample"


# ------------------------------------------------------------- not measured

#: Novel classes counted as possible recurrent errors, and the one that is not comparable.
_SUSPECT = ("unexplained", "artifact-shaped")
_BLIND = "gnomAD blind spot"


def not_measured(result: dict) -> list[dict]:
    """What the estimates leave out, each as ``{"key", "text"}``.

    ``recurrent_errors`` when the hemizygous check was skipped;
    ``recurrent_absent`` from ``novel["recurrent"]``: calls per sample at
    gnomAD-absent sites in at least ``recurrent_min_carriers`` samples,
    which no rare-variant estimator counts. Where gnomAD's neighbourhood
    was not checked (``novel["neighbourhood_checked"]`` false: a bundle
    without occupancy; or ``novel["unchecked"]``: contigs the bundle did
    not read), blind spots fall into ``unexplained``, and the text says so
    rather than count them.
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
        unchecked = ((novel.get("unchecked") or {}).get("recurrent") or {}).get("calls_per_sample", 0.0)
        text = (
            f"~{fmt_count(suspect)} gnomAD-absent calls per sample at sites in at least "
            f"{novel['recurrent_min_carriers']} samples are unexplained or artifact-shaped"
        )
        if not novel.get("neighbourhood_checked", True):
            text += "; gnomAD's neighbourhood not checked (bundle before version 9: rebuild)"
        else:
            if unchecked > 0:
                text += (
                    f" (gnomAD's neighbourhood not checked for ~{fmt_count(unchecked)} of them: "
                    "contigs the bundle did not read)"
                )
            text += f"; ~{fmt_count(blind)} more lie where gnomAD has no data (not comparable)"
        out.append({"key": "recurrent_absent", "text": text})
    return out


# ---------------------------------------------------------------- red flags


def _plural(n: int, one: str) -> str:
    return f"{n} {one}{'' if n == 1 else 's'}"


_NO_SINGLETONS_TEXT = "Too few singletons: rare variants may have been filtered out of this callset."
#: Outlier samples named in a red flag before the rest are counted.
_NAMED = 5
#: The red flag that missing singletons raise; renderers that show it
#: elsewhere leave out the flag with this key.
NO_SINGLETONS_FLAG = "no_singletons"


def red_flags(result: dict) -> list[dict]:
    """Things to look at before trusting the estimates, each as ``{"key", "text"}``.

    Keys, in order: ``duplicates`` and ``related`` (pairs from
    ``pedigree_check``), ``ped_<key>`` for each PED file issue
    (``pedigree_check.ped_issues``, :func:`vcq.scan.pedfile.ped_issues`),
    ``excess_het`` (samples not judged for relatedness
    because of excess heterozygosity), ``outliers`` (outlier samples),
    :data:`NO_SINGLETONS_FLAG` (``meta.singletons``) and
    ``controls_nearby`` (control misses with a call nearby). A cohort of
    one sex is not a flag.
    """
    flags = []

    def flag(key: str, text: str) -> None:
        flags.append({"key": key, "text": text})

    check = result.get("pedigree_check") or {}
    if check.get("status") == "ok":
        kin, dups = relatedness_counts(check)
        if dups:
            flag("duplicates", _plural(dups, "duplicate sample pair"))
        if kin and (result.get("meta") or {}).get("pedigree"):
            flag("related", f"{_plural(kin, 'related pair')} contradict{'s' if kin == 1 else ''} the pedigree")
        elif kin:
            flag("related", _plural(kin, "unexpected related pair"))
    for issue in check.get("ped_issues") or []:
        flag(f"ped_{issue['key']}", issue["text"])
    if check.get("excess_het"):
        k = len(check["excess_het"])
        flag("excess_het", f"{_plural(k, 'sample')} with excess heterozygosity (possible contamination)")
    outliers = [s["sample"] for s in result.get("samples") or [] if s.get("outlier")]
    if outliers:
        names = ", ".join(outliers[:_NAMED]) + (f" and {len(outliers) - _NAMED} more" if len(outliers) > _NAMED else "")
        verb = "is an outlier" if len(outliers) == 1 else "are outliers"
        flag("outliers", f"{_plural(len(outliers), 'sample')} {verb} for their group: {names}")
    singletons = (result.get("meta") or {}).get("singletons") or {}
    if singletons.get("flagged"):
        flag(NO_SINGLETONS_FLAG, singletons.get("reason") or _NO_SINGLETONS_TEXT)
    ctrl = next((e for e in result.get("estimates") or [] if e["estimator"] == "controls"), None)
    details = (ctrl or {}).get("details") or {}
    missed = details.get("n_missed_nearby", 0)
    if missed:
        verb = "miss has" if missed == 1 else "misses have"
        # With haplotype matching on, --reference was already given.
        hint = "" if details.get("haplotype_matching") else " or pass --reference"
        flag("controls_nearby", f"{missed} control {verb} a call nearby: check the controls file{hint}")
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
        "spectrum": spectrum(estimates, result.get("skipped") or [], meta),
        "not_measured": not_measured(result),
        "cohort": cohort(result),
        "red_flags": red_flags(result),
    }
