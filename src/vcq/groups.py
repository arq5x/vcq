"""Sample groups: results for the whole cohort and for groups of samples.

A groups file is a TSV with a ``sample`` column and any number of other
columns. Each other column is one way of grouping the samples (sequencing
centre, generation, sex, kindred, ...) and each value in it names a group.
An empty value, ``NA``, ``N/A`` or ``.`` leaves the sample out of that
column's groups. See docs/groups.md.

For every group the run reports the per-sample metrics (medians), the
estimators that count each sample's own calls (allele balance and Ti/Tv
over the group's members of the unrelated set, transmission over the
trios whose het parent is in the group), and the variant spectrum of all
calls and of singletons, and tests whether groups differ (decision 0035).
The cohort row is the run's own estimates, so the groups can be read
against it. Estimators built on the whole cohort's
frequency spectrum (spectrum, rarefaction, sharing) are not split.
"""

from __future__ import annotations

import csv
from dataclasses import dataclass

import numpy as np

from vcq.estimators.allele_fraction import mixture_fraction, shapes
from vcq.estimators.titv import ERROR_TI_FRACTION, MIN_SNVS, error_fraction
from vcq.estimators.transmission import MIN_TYPE_BASELINE, error_share
from vcq.scan.counters import SPECTRUM_CLASSES, SUBSTITUTIONS, Counters
from vcq.stats.group_tests import bh, bootstrap, per_sample

#: Values that leave a sample out of a column's groups.
UNASSIGNED = {"", "na", "n/a", ".", "none", "null"}

#: Per-sample metrics summarised (median) for each group.
METRICS = ("nonref_per_mb", "het_hom_ratio", "titv", "missing", "mean_het_allele_fraction", "novel_per_mb")

METRIC_LABELS = {
    "nonref_per_mb": "non-reference calls per Mb",
    "het_hom_ratio": "het/hom ratio",
    "titv": "Ti/Tv (all calls)",
    "missing": "missing genotypes",
    "mean_het_allele_fraction": "mean het allele fraction",
    "novel_per_mb": "gnomAD-absent calls per Mb",
}

#: Minimum singleton events for a group's transmission estimate, minimum
#: singleton hets for its allele-balance estimate, and minimum informative
#: singletons for a class's transmission error.
MIN_TRANSMISSION, MIN_HETS, MIN_CLASS = 200, 100, 50

#: False discovery rate at which a test is called significant.
ALPHA = 0.05

#: Bootstrap draws for group intervals.
BOOTS = 200


@dataclass(frozen=True)
class Groups:
    """Group labels for the VCF's samples.

    Attributes
    ----------
    path
        The groups file.
    columns
        Grouping column names, in file order.
    labels
        Column name to the label of each VCF sample (``""`` when the sample
        is in no group of that column), in VCF order, shape ``(n_samples,)``.
    n_listed
        Rows in the file.
    not_in_vcf
        Samples the file lists that the VCF does not hold.
    """

    path: str
    columns: tuple[str, ...]
    labels: dict[str, np.ndarray]
    n_listed: int
    not_in_vcf: tuple[str, ...]


def read_groups(path: str, samples: list[str] | tuple[str, ...]) -> Groups:
    """Read a groups TSV for the VCF's ``samples``.

    The header must have a ``sample`` column (any case); every other
    column with at least one assigned value becomes a grouping. Lines
    starting with ``##`` are comments.

    Raises
    ------
    ValueError
        No ``sample`` column, no other column, or a sample listed twice.
    """
    with open(path, newline="") as handle:
        lines = [line for line in handle if not line.startswith("##") and line.strip()]
    reader = csv.reader(lines, delimiter="\t")
    try:
        header = [h.strip().lstrip("#") for h in next(reader)]
    except StopIteration:
        raise ValueError(f"{path}: the groups file is empty") from None
    lower = [h.lower() for h in header]
    if "sample" not in lower:
        raise ValueError(f"{path}: the groups file needs a 'sample' column (found: {', '.join(header)})")
    key = lower.index("sample")
    names = [h for i, h in enumerate(header) if i != key]
    if not names:
        raise ValueError(f"{path}: the groups file has no grouping column besides 'sample'")
    index = {s: i for i, s in enumerate(samples)}
    labels = {name: np.full(len(samples), "", dtype=object) for name in names}
    seen: set[str] = set()
    not_in_vcf = []
    n = 0
    for row in reader:
        if not row:
            continue
        n += 1
        sample = row[key].strip()
        if sample in seen:
            raise ValueError(f"{path}: sample {sample} is listed twice")
        seen.add(sample)
        if sample not in index:
            not_in_vcf.append(sample)
            continue
        values = [v.strip() for i, v in enumerate(row) if i != key]
        for name, value in zip(names, values):
            if value.lower() not in UNASSIGNED:
                labels[name][index[sample]] = value
    used = tuple(name for name in names if (labels[name] != "").any())
    return Groups(path, used, {k: labels[k].astype(str) for k in used}, n, tuple(not_in_vcf))


def _interval(value: float, low: float, high: float, n: int, **extra) -> dict:
    return {"value": float(value), "low": float(low), "high": float(high), "n": int(n), **extra}


def _median(rows: list[dict], key: str) -> float | None:
    values = [r[key] for r in rows if isinstance(r.get(key), (int, float)) and not isinstance(r.get(key), bool)]
    return round(float(np.median(values)), 4) if values else None


def _draws(n: int) -> np.ndarray:
    """Bootstrap indices, shape ``(BOOTS, n)``, the same for every call (seed 0)."""
    return np.random.default_rng(0).integers(n, size=(BOOTS, n))


def _shares(rows: np.ndarray) -> tuple[list[float], list[float], list[float]] | None:
    """Class shares of summed ``rows`` (samples x classes) and their bootstrap 95% interval over samples."""
    total = rows.sum()
    if total == 0:
        return None
    share = rows.sum(axis=0) / total
    boot = rows[_draws(len(rows))].sum(axis=1)
    boot = boot / np.maximum(boot.sum(axis=1, keepdims=True), 1)
    low, high = np.percentile(boot, [2.5, 97.5], axis=0)
    r = lambda x: [round(float(v), 5) for v in x]  # noqa: E731
    return r(share), r(low), r(high)


@dataclass(frozen=True)
class _Fit:
    """One group's error fractions with bootstrap draws, for intervals and tests."""

    value: float
    draws: np.ndarray
    n: int


def _allele_balance(c: Counters, members: np.ndarray, real, error) -> _Fit | None:
    rows = c.single_ab[members]
    if len(rows) == 0 or rows.sum() < MIN_HETS:
        return None
    boot = rows[_draws(len(rows))].sum(axis=1)
    draws = np.array([mixture_fraction(b, real, error) for b in boot])
    return _Fit(mixture_fraction(rows.sum(axis=0), real, error), draws, int(rows.sum()))


def _titv(c: Counters, members: np.ndarray, p_ref: float | None) -> _Fit | None:
    if p_ref is None or p_ref - ERROR_TI_FRACTION <= 0.05:
        return None
    ti, tv = c.single_ti[members], c.single_tv[members]
    n = int(ti.sum() + tv.sum())
    if n < MIN_SNVS:
        return None
    idx = _draws(len(ti))
    bt, bv = ti[idx].sum(axis=1), tv[idx].sum(axis=1)
    clip = lambda f: np.clip(f, 0.0, 1.0)  # noqa: E731
    draws = clip(error_fraction(bt / np.maximum(bt + bv, 1), p_ref))
    return _Fit(float(clip(error_fraction(ti.sum() / n, p_ref))), draws, n)


def _per_parent(c: Counters, trios: np.ndarray) -> np.ndarray:
    """Transmission counts summed per het parent: bootstrap units are parents.

    Shape ``(samples, 9 + 3, 4)``: ``tx_parent`` by spectrum class, then
    ``tx_parent_type`` by type of variant, which the overall error is
    matched on (docs/decisions/0039).
    """
    counts = np.concatenate([c.tx_parent, c.tx_parent_type], axis=2)
    out = np.zeros((c.n_samples, counts.shape[2], 4), dtype=np.int64)
    if len(trios):
        np.add.at(out, trios[:, 1], counts[:, 0])
        np.add.at(out, trios[:, 2], counts[:, 1])
    return out


def _error(totals: np.ndarray) -> np.ndarray:
    """1 - t_singleton / t_common from ``(..., 4)`` counts; ``nan`` where undefined."""
    with np.errstate(divide="ignore", invalid="ignore"):
        t_single = totals[..., 1] / totals[..., 0]
        t_common = totals[..., 3] / totals[..., 2]
        return 1 - np.minimum(1.0, t_single / t_common)


def _transmission(units: np.ndarray) -> tuple[_Fit | None, list[dict], list[_Fit | None]]:
    """Overall and per-class transmission error from parent units (:func:`_per_parent`)."""
    if len(units) == 0:
        return None, [], []
    boot = units[_draws(len(units))].sum(axis=1)  # (BOOTS, 9 + 3, 4)
    n = len(SPECTRUM_CLASSES)
    boot, boot_types = boot[:, :n], boot[:, n:]
    by_class, by_type = units[:, :n].sum(axis=0), units[:, n:].sum(axis=0)
    overall = None
    total = by_class.sum(axis=0)
    if total[0] >= MIN_TRANSMISSION and total[2] >= MIN_TRANSMISSION:
        overall = _Fit(
            max(0.0, float(error_share(by_type))),
            np.maximum(0.0, error_share(boot_types, by_type[:, 2] >= MIN_TYPE_BASELINE)),
            int(total[0]),
        )
    rows, fits = [], []
    class_draws = _error(boot)
    for k, name in enumerate(SPECTRUM_CLASSES):
        rare_inf, rare_tx, common_inf, common_tx = (int(x) for x in by_class[k])
        f = float(_error(by_class[k])) if rare_inf and common_inf else None
        enough = f is not None and rare_inf >= MIN_CLASS
        low, high = np.nanpercentile(class_draws[:, k], [2.5, 97.5]) if enough else (None, None)
        rows.append(
            {
                "class": name,
                "singleton_informative": rare_inf,
                "t_singleton": rare_tx / rare_inf if rare_inf else None,
                "t_common": common_tx / common_inf if common_inf else None,
                "error_fraction": f,
                "low": None if low is None else float(low),
                "high": None if high is None else float(high),
            }
        )
        fits.append(_Fit(f, class_draws[:, k], rare_inf) if enough else None)
    return overall, rows, fits


def _per_mb(fit: _Fit | None, scale: float | None, **extra) -> dict | None:
    if fit is None or scale is None:
        return None
    low, high = np.nanpercentile(fit.draws, [2.5, 97.5])
    return _interval(fit.value * scale, low * scale, high * scale, fit.n, error_fraction=float(fit.value), **extra)


@dataclass(frozen=True)
class _Data:
    """What every group's summary reads, computed once."""

    c: Counters
    unrelated: np.ndarray
    parents: np.ndarray
    sample_rows: list[dict]
    autosome_mb: float
    real: np.ndarray
    error: np.ndarray
    p_ref: float | None


def _fits(d: _Data, member: np.ndarray) -> dict:
    members_u = member & d.unrelated
    tx, tx_rows, tx_class = _transmission(d.parents[member & (d.parents.sum(axis=(1, 2)) > 0)])
    return {
        "allele_fraction": _allele_balance(d.c, members_u, d.real, d.error),
        "titv": _titv(d.c, members_u, d.p_ref),
        "transmission": tx,
        "transmission_rows": tx_rows,
        "transmission_class": tx_class,
    }


def _summary(d: _Data, name: str, member: np.ndarray, fits: dict) -> dict:
    c = d.c
    members_u = member & d.unrelated
    scale = float(c.single[members_u].mean() / d.autosome_mb) if members_u.any() else None
    rows = [r for r, m in zip(d.sample_rows, member) if m]
    out = {
        "group": name,
        "n_samples": int(member.sum()),
        "n_unrelated": int(members_u.sum()),
        "metrics": {key: _median(rows, key) for key in METRICS},
        "singletons_per_mb": scale,
        "allele_fraction": _per_mb(fits["allele_fraction"], scale),
        "titv": _per_mb(fits["titv"], scale),
        "transmission": _per_mb(fits["transmission"], scale),
        "transmission_by_class": fits["transmission_rows"],
        "n_calls": int(c.spectrum_calls[member].sum()),
        "n_singletons": int(c.spectrum_single[members_u].sum()),
    }
    for kind, counts in (("calls", c.spectrum_calls[member]), ("singletons", c.spectrum_single[members_u])):
        shares = _shares(counts) if len(counts) else None
        out[f"spectrum_{kind}"], out[f"spectrum_{kind}_low"], out[f"spectrum_{kind}_high"] = shares or (None,) * 3
    return out


def _sample_values(d: _Data) -> list[tuple[str, str, str, np.ndarray]]:
    """Per-sample quantities to test: ``(key, label, over, values)``, ``nan`` where a sample has none."""
    out = []
    for key in METRICS:
        v = np.array(
            [r.get(key) if isinstance(r.get(key), (int, float)) else np.nan for r in d.sample_rows], dtype=float
        )
        if np.isfinite(v).any():
            out.append((key, METRIC_LABELS[key], "all members", v))
    single = np.where(d.unrelated, d.c.single / d.autosome_mb, np.nan)
    out.append(("singletons_per_mb", "singletons per Mb", "unrelated members", single))
    for kind, counts, mask, over in (
        ("calls", d.c.spectrum_calls, np.ones(d.c.n_samples, bool), "all members"),
        ("singletons", d.c.spectrum_single, d.unrelated, "unrelated members"),
    ):
        total = counts.sum(axis=1)
        with np.errstate(divide="ignore", invalid="ignore"):
            share = counts / total[:, None]
        share[~mask | (total == 0)] = np.nan
        for k, name in enumerate(SPECTRUM_CLASSES):
            if counts[mask, k].sum():
                out.append((f"{kind}:{name}", f"share of {name} among {kind}", over, share[:, k]))
    return out


def _compare(fits: dict[str, _Fit | None], rests: dict[str, _Fit | None]) -> dict | None:
    """:func:`vcq.stats.group_tests.bootstrap` over the groups (and rests) that have an estimate."""
    as_tuples = lambda m: {g: (f.value, f.draws, f.n) for g, f in m.items() if f is not None}  # noqa: E731
    return bootstrap(as_tuples(fits), as_tuples(rests))


def _tests(d: _Data, labels: np.ndarray, names: list[str], fits: dict, rests: dict) -> list[dict]:
    """Every test of one grouping, with q-values over the grouping (two families: across groups, group vs rest)."""
    tests = []
    for key, label, over, values in _sample_values(d):
        t = per_sample(values, labels, names)
        if t is not None:
            tests.append({"metric": key, "label": label, "over": over, **t})
    estimates = (
        ("allele_fraction", "allele balance error fraction", "unrelated members"),
        ("titv", "Ti/Tv error fraction", "unrelated members"),
        ("transmission", "transmission error fraction", "het parents"),
    )
    for key, label, over in estimates:
        t = _compare({g: fits[g][key] for g in names}, {g: rests[g][key] for g in rests})
        if t is not None:
            tests.append({"metric": key, "label": label, "over": over, **t})
    for k, name in enumerate(SPECTRUM_CLASSES):
        at = lambda fs: {g: f["transmission_class"][k] for g, f in fs.items() if f["transmission_class"]}  # noqa: E731
        t = _compare(at({g: fits[g] for g in names}), at(rests))
        if t is not None:
            label = f"transmission error, {name}"
            tests.append({"metric": f"transmission:{name}", "label": label, "over": "het parents", **t})
    for t, q in zip(tests, bh([t["p"] for t in tests])):
        t["q"] = q
        t["significant"] = q is not None and q < ALPHA
    pairs = [g for t in tests for g in t["groups"]]
    for g, q in zip(pairs, bh([g["p"] for g in pairs])):
        g["q"] = q
        g["significant"] = q is not None and q < ALPHA
    return sorted(tests, key=lambda t: t["p"])


def _cohort_estimates(estimates: list) -> dict:
    out = {}
    for e in estimates:
        if e.quantity.value != "fp_per_mb" or e.estimator not in ("allele_fraction", "titv", "transmission"):
            continue
        if e.missing_as not in (None, "ref"):
            continue
        out[e.estimator] = _interval(e.value, e.low, e.high, e.n, error_fraction=e.details.get("error_fraction"))
    return out


def _titv_reference(estimates: list) -> float | None:
    for e in estimates:
        if e.estimator == "titv" and e.quantity.value == "fp_per_mb":
            d = e.details
            return d.get("ti_fraction_expected") if d.get("reference") == "gnomad" else d.get("ti_fraction_common")
    return None


def group_table(
    groups: Groups | None,
    counters: Counters,
    pedigree,
    sample_rows: list[dict],
    estimates: list,
    autosome_mb: float,
) -> dict:
    """The ``groups`` section of a run: the cohort and every group of every column.

    Parameters
    ----------
    groups
        From :func:`read_groups`, or ``None`` (the cohort row only).
    counters
        The run's main-slice counters.
    pedigree
        The cleaned pedigree (``spectrum_mask`` is the unrelated set;
        ``trios`` the trios the estimators used).
    sample_rows
        The run's per-sample table, in VCF order.
    estimates
        The run's estimates; the cohort row repeats allele balance, Ti/Tv
        and transmission from them, and Ti/Tv's reference fraction is
        reused for the groups.
    autosome_mb
        Analysed autosomal Mb.

    Returns
    -------
    dict
        ``status``, ``classes`` (spectrum class names), ``metric_labels``,
        ``cohort`` (one summary), and with a groups file ``source``,
        ``n_listed``, ``not_in_vcf`` (count and the first 20) and
        ``columns``: per column its ``name``, ``n_unassigned``, ``labels``
        (each sample's group, ``""`` for none, in VCF order), ``groups``
        (one summary each, largest first) and ``tests`` (see
        docs/groups.md). A summary has ``group``, ``n_samples``,
        ``n_unrelated``, ``metrics`` (medians of :data:`METRICS`),
        ``singletons_per_mb``; ``allele_fraction``, ``titv`` and
        ``transmission`` (``value``, ``low``, ``high`` in false calls per
        sample per Mb, ``n``, ``error_fraction``; ``None`` when too few
        events); ``transmission_by_class`` (per spectrum class, with a 95%
        interval on the error fraction); ``n_calls``, ``n_singletons``;
        and ``spectrum_calls``, ``spectrum_singletons`` (shares of
        :data:`SPECTRUM_CLASSES`) each with ``_low`` and ``_high``
        (bootstrap over samples).
    """
    n = counters.n_samples
    real, error, _ = shapes(counters, pedigree.males)
    d = _Data(
        c=counters,
        unrelated=np.asarray(pedigree.spectrum_mask, dtype=bool),
        parents=_per_parent(counters, np.asarray(pedigree.trios, dtype=np.int64).reshape(-1, 3)),
        sample_rows=sample_rows,
        autosome_mb=autosome_mb,
        real=real,
        error=error,
        p_ref=_titv_reference(estimates),
    )
    everyone = np.ones(n, dtype=bool)
    cohort = _summary(d, "cohort", everyone, _fits(d, everyone))
    for key, official in _cohort_estimates(estimates).items():
        cohort[key] = {**(cohort[key] or {}), **official}
    out = {
        "status": "on" if groups is not None else "off",
        "classes": list(SPECTRUM_CLASSES),
        "substitutions": list(SUBSTITUTIONS),
        "metric_labels": dict(METRIC_LABELS),
        "alpha": ALPHA,
        "cohort": cohort,
    }
    if groups is None:
        out["reason"] = "no groups file (--groups)"
        return out
    columns = []
    for name in groups.columns:
        labels = groups.labels[name]
        values, sizes = np.unique(labels[labels != ""], return_counts=True)
        names = [str(v) for v, _ in sorted(zip(values, sizes), key=lambda x: (-x[1], x[0]))]
        assigned = labels != ""
        fits = {g: _fits(d, labels == g) for g in names}
        rests = {g: _fits(d, assigned & (labels != g)) for g in names} if len(names) > 1 else {}
        columns.append(
            {
                "name": name,
                "n_unassigned": int((~assigned).sum()),
                "labels": labels.tolist(),
                "groups": [_summary(d, g, labels == g, fits[g]) for g in names],
                "tests": _tests(d, labels, names, fits, rests) if len(names) > 1 else [],
            }
        )
    out.update(
        source=groups.path,
        n_listed=groups.n_listed,
        not_in_vcf={"count": len(groups.not_in_vcf), "examples": list(groups.not_in_vcf[:20])},
        columns=columns,
    )
    return out


def flat_rows(section: dict) -> list[dict]:
    """One row per group (cohort first) for ``groups.tsv``."""
    classes = section["classes"]

    def row(column: str, s: dict) -> dict:
        r = {"column": column, "group": s["group"], "n_samples": s["n_samples"], "n_unrelated": s["n_unrelated"]}
        r.update({f"median_{k}": v for k, v in s["metrics"].items()})
        r["singletons_per_mb"] = s["singletons_per_mb"]
        for key in ("allele_fraction", "titv", "transmission"):
            e = s[key] or {}
            r[f"{key}_fp_per_mb"], r[f"{key}_low"], r[f"{key}_high"] = e.get("value"), e.get("low"), e.get("high")
        for kind in ("calls", "singletons"):
            fractions = s[f"spectrum_{kind}"] or [None] * len(classes)
            r.update({f"{kind}_{c}": f for c, f in zip(classes, fractions)})
        return r

    rows = [row("cohort", section["cohort"])]
    for column in section.get("columns", []):
        rows += [row(column["name"], s) for s in column["groups"]]
    return rows


def test_rows(section: dict) -> list[dict]:
    """One row per test and group for ``group_tests.tsv``."""
    rows = []
    for column in section.get("columns", []):
        for t in column["tests"]:
            for g in t["groups"]:
                rows.append(
                    {
                        "column": column["name"],
                        "metric": t["metric"],
                        "over": t["over"],
                        "test": t["test"],
                        "p_across_groups": t["p"],
                        "q_across_groups": t["q"],
                        "group": g["group"],
                        "n": g["n"],
                        "value": g["value"],
                        "rest": g["rest"],
                        "difference": g["difference"],
                        "p_vs_rest": g["p"],
                        "q_vs_rest": g["q"],
                    }
                )
    return rows
