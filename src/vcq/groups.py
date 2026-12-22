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
calls and of singletons. The cohort row is the run's own estimates, so the
groups can be read against it. Estimators built on the whole cohort's
frequency spectrum (spectrum, rarefaction, sharing) are not split.
"""

from __future__ import annotations

import csv
from dataclasses import dataclass

import numpy as np

from vcq.estimators.allele_fraction import fit, shapes
from vcq.estimators.titv import ERROR_TI_FRACTION, MIN_SNVS, error_fraction
from vcq.scan.counters import SPECTRUM_CLASSES, SUBSTITUTIONS, Counters

#: Values that leave a sample out of a column's groups.
UNASSIGNED = {"", "na", "n/a", ".", "none", "null"}

#: Per-sample metrics summarised (median) for each group.
METRICS = ("nonref_per_mb", "het_hom_ratio", "titv", "missing", "mean_het_allele_fraction", "novel_per_mb")

#: Minimum singleton events for a group's transmission estimate, and
#: minimum singleton hets for its allele-balance estimate.
MIN_TRANSMISSION, MIN_HETS = 200, 100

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


def _fractions(counts: np.ndarray) -> list[float] | None:
    total = counts.sum()
    return None if total == 0 else [round(float(x / total), 5) for x in counts]


def _median(rows: list[dict], key: str) -> float | None:
    values = [r[key] for r in rows if isinstance(r.get(key), (int, float)) and not isinstance(r.get(key), bool)]
    return round(float(np.median(values)), 4) if values else None


def _interval(value: float, low: float, high: float, n: int, **extra) -> dict:
    return {"value": float(value), "low": float(low), "high": float(high), "n": int(n), **extra}


def _allele_balance(c: Counters, members: np.ndarray, real, error, autosome_mb: float) -> dict | None:
    rows = c.single_ab[members]
    if len(rows) == 0 or rows.sum() < MIN_HETS:
        return None
    f, low, high = fit(rows, real, error, BOOTS)
    scale = float(rows.sum(axis=1).mean() / autosome_mb)
    return _interval(f * scale, low * scale, high * scale, rows.sum(), error_fraction=float(f))


def _titv(c: Counters, members: np.ndarray, p_ref: float | None, scale: float) -> dict | None:
    if p_ref is None or p_ref - ERROR_TI_FRACTION <= 0.05:
        return None
    ti, tv = int(c.single_ti[members].sum()), int(c.single_tv[members].sum())
    n = ti + tv
    if n < MIN_SNVS:
        return None
    p = ti / n
    f = error_fraction(p, p_ref)
    se = np.sqrt(p * (1 - p) / n) / (p_ref - ERROR_TI_FRACTION)
    clip = lambda x: float(min(1.0, max(0.0, x)))  # noqa: E731
    return _interval(
        clip(f) * scale,
        clip(f - 1.96 * se) * scale,
        clip(f + 1.96 * se) * scale,
        n,
        error_fraction=clip(f),
        ti_fraction_singleton=float(p),
    )


def _transmission_units(c: Counters, trios: np.ndarray, member: np.ndarray) -> np.ndarray:
    """``tx_parent`` rows whose het parent is a member: shape ``(units, 9, 4)``."""
    if c.n_trios == 0:
        return np.zeros((0, len(SPECTRUM_CLASSES), 4), dtype=np.int64)
    father, mother = trios[:, 1], trios[:, 2]
    parts = [c.tx_parent[member[father], 0], c.tx_parent[member[mother], 1]]
    return np.concatenate(parts)


def _rates(units: np.ndarray) -> tuple[float, float, float]:
    total = units.sum(axis=(0, 1)) if units.ndim == 3 else units.sum(axis=0)
    t_single = total[1] / total[0] if total[0] else np.nan
    t_common = total[3] / total[2] if total[2] else np.nan
    f = 1 - min(1.0, t_single / t_common) if t_common and not np.isnan(t_single) else np.nan
    return float(f), float(t_single), float(t_common)


def _transmission(units: np.ndarray, scale: float) -> dict | None:
    if len(units) == 0 or units[..., 0].sum() < MIN_TRANSMISSION or units[..., 2].sum() < MIN_TRANSMISSION:
        return None
    f, t_single, t_common = _rates(units)
    rng = np.random.default_rng(0)
    draws = [_rates(units[rng.integers(len(units), size=len(units))])[0] for _ in range(BOOTS)]
    low, high = np.nanpercentile(draws, [2.5, 97.5])
    return _interval(
        f * scale,
        low * scale,
        high * scale,
        units[..., 0].sum(),
        error_fraction=f,
        t_singleton=t_single,
        t_common=t_common,
    )


def _by_class(units: np.ndarray) -> list[dict]:
    rows = []
    for k, name in enumerate(SPECTRUM_CLASSES):
        rare_inf, rare_tx, common_inf, common_tx = (int(x) for x in units[:, k].sum(axis=0)) if len(units) else (0,) * 4
        t_single = rare_tx / rare_inf if rare_inf else None
        t_common = common_tx / common_inf if common_inf else None
        error = 1 - min(1.0, t_single / t_common) if t_single is not None and t_common else None
        rows.append(
            {
                "class": name,
                "singleton_informative": rare_inf,
                "t_singleton": t_single,
                "t_common": t_common,
                "error_fraction": error,
            }
        )
    return rows


def _summary(
    name: str,
    member: np.ndarray,
    c: Counters,
    unrelated: np.ndarray,
    trios: np.ndarray,
    sample_rows: list[dict],
    autosome_mb: float,
    shape,
    p_ref: float | None,
) -> dict:
    members_u = member & unrelated
    real, error, _ = shape
    scale = float(c.single[members_u].mean() / autosome_mb) if members_u.any() and autosome_mb > 0 else None
    units = _transmission_units(c, trios, member)
    rows = [r for r, m in zip(sample_rows, member) if m]
    return {
        "group": name,
        "n_samples": int(member.sum()),
        "n_unrelated": int(members_u.sum()),
        "metrics": {key: _median(rows, key) for key in METRICS},
        "singletons_per_mb": scale,
        "allele_fraction": _allele_balance(c, members_u, real, error, autosome_mb) if autosome_mb > 0 else None,
        "titv": _titv(c, members_u, p_ref, scale) if scale is not None else None,
        "transmission": _transmission(units, scale) if scale is not None else None,
        "transmission_by_class": _by_class(units) if len(units) else [],
        "n_calls": int(c.spectrum_calls[member].sum()),
        "spectrum_calls": _fractions(c.spectrum_calls[member].sum(axis=0)),
        "n_singletons": int(c.spectrum_single[members_u].sum()),
        "spectrum_singletons": _fractions(c.spectrum_single[members_u].sum(axis=0)),
    }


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
        ``status``, ``classes`` (spectrum class names), ``cohort`` (one
        summary), and with a groups file ``source``, ``n_listed``,
        ``not_in_vcf`` (count and the first 20) and ``columns``: per column
        its ``name``, ``n_unassigned`` and ``groups`` (one summary each,
        largest first). A summary has ``group``, ``n_samples``,
        ``n_unrelated``, ``metrics`` (medians of :data:`METRICS`),
        ``singletons_per_mb``, ``allele_fraction``, ``titv`` and
        ``transmission`` (``value``, ``low``, ``high`` in false calls per
        sample per Mb, ``n``, ``error_fraction``; ``None`` when too few
        events), ``transmission_by_class`` (per spectrum class),
        ``n_calls``, ``spectrum_calls``, ``n_singletons`` and
        ``spectrum_singletons`` (fractions over :data:`SPECTRUM_CLASSES`).
    """
    n = counters.n_samples
    unrelated = np.asarray(pedigree.spectrum_mask, dtype=bool)
    trios = np.asarray(pedigree.trios, dtype=np.int64).reshape(-1, 3)
    shape = shapes(counters, pedigree.sex)
    p_ref = _titv_reference(estimates)
    everyone = np.ones(n, dtype=bool)
    cohort = _summary("cohort", everyone, counters, unrelated, trios, sample_rows, autosome_mb, shape, p_ref)
    official = _cohort_estimates(estimates)
    for key in ("allele_fraction", "titv", "transmission"):
        if key in official:
            cohort[key] = {**(cohort[key] or {}), **official[key]}
    out = {
        "status": "on" if groups is not None else "off",
        "classes": list(SPECTRUM_CLASSES),
        "substitutions": list(SUBSTITUTIONS),
        "cohort": cohort,
    }
    if groups is None:
        out["reason"] = "no groups file (--groups)"
        return out
    columns = []
    for name in groups.columns:
        labels = groups.labels[name]
        values, sizes = np.unique(labels[labels != ""], return_counts=True)
        order = sorted(zip(values, sizes), key=lambda x: (-x[1], x[0]))
        columns.append(
            {
                "name": name,
                "n_unassigned": int((labels == "").sum()),
                "groups": [
                    _summary(str(v), labels == v, counters, unrelated, trios, sample_rows, autosome_mb, shape, p_ref)
                    for v, _ in order
                ],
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
