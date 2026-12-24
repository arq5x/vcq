"""The estimator interface: the main extension point of vcq.

An estimator turns counters into an :class:`Estimate` of one of two
quantities, in shared units so that different estimators can be compared:

* ``FP_PER_MB``: false-positive non-reference genotype calls per sample per
  megabase of autosome.
* ``SENSITIVITY``: the fraction of true non-reference genotypes detected.

To add an estimator, write one class in its own file, decorate it with
:func:`register`, add tests, and add a docs page. Nothing else changes.
See docs/how-to-add-an-estimator.md.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass, field, replace
from enum import Enum
from functools import cached_property
from typing import Protocol

import numpy as np

from vcq.config import RunConfig, core_name
from vcq.expectations.base import ExpectationProvider
from vcq.scan.counters import ALL, ControlSet, Counters
from vcq.scan.difficult import DifficultRegions
from vcq.scan.sketch import Pedigree
from vcq.scan.territory import Territory
from vcq.singletons import CAVEAT, SingletonCheck, check_singletons

#: Readings of an unknown genotype in merged input (``Estimate.missing_as``).
MISSING_AS_REF, MISSING_AS_UNKNOWN = "ref", "unknown"


class Quantity(str, Enum):
    """What an estimate measures."""

    FP_PER_MB = "fp_per_mb"
    SENSITIVITY = "sensitivity"


class Dependence(str, Enum):
    """How much an estimator relies on a demographic expectation."""

    NONE = "none"
    LOW = "low"
    HIGH = "high"


@dataclass(frozen=True)
class Estimate:
    """One estimator's answer.

    Attributes
    ----------
    estimator
        Stable identifier, used in outputs and docs.
    quantity
        Which quantity ``value`` measures.
    value, low, high
        Point estimate and an approximate 95% interval.
    n
        Number of informative observations behind the estimate.
    demography
        Dependence on demographic expectations.
    note
        One sentence on the main assumption, shown in the report.
    details
        JSON-serializable extras for plots (curves, histograms, tables).
    missing_as
        ``None`` for an estimate that does not depend on how unknown
        genotypes are read. For merged input, a bounded estimator returns one
        estimate per reading: ``"ref"`` (unknown read as hom-ref) and
        ``"unknown"`` (kept unknown); the two bound the true value
        (docs/decisions/0009-merged-input-bounds.md).
    """

    estimator: str
    quantity: Quantity
    value: float
    low: float
    high: float
    n: int
    demography: Dependence
    note: str
    details: dict = field(default_factory=dict)
    missing_as: str | None = None

    def to_dict(self) -> dict:
        d = asdict(self)
        d["quantity"] = self.quantity.value
        d["demography"] = self.demography.value
        d["label"] = getattr(_REGISTRY.get(self.estimator), "label", None) or self.estimator
        return d


@dataclass(frozen=True)
class Skipped:
    """An estimator that could not run, and why. Shown in the report."""

    estimator: str
    reason: str

    def to_dict(self) -> dict:
        return asdict(self)


@dataclass(frozen=True)
class Context:
    """Everything an estimator may read. Estimators never see the VCF.

    Attributes
    ----------
    counters
        Merged scan counters.
    pedigree
        Cohort structure, with sex filled in where it could be inferred.
    autosome_mb, x_mb
        Scanned autosomal and non-PAR X lengths in megabases.
    expectations
        The expectation provider, or ``None`` when no bundle was given.
    controls
        Positive controls, or ``None``.
    input_type
        ``"joint"`` or ``"merged"``. Estimators whose answer depends on
        other samples being confidently reference return bounds for merged
        input (see :class:`Estimate.missing_as`).
    spectrum_stratum
        The ``carrier_hist`` stratum that ``expectations`` describes:
        ``"all"`` (the spectrum set), or ``"covered"`` when a gnomAD bundle
        was weighted by the cohort's ancestry labels, which leaves out AMR
        and UNKNOWN samples. Read it through :meth:`carrier_windows`.
    ancestry
        Ancestry label per sample (VCF order), or ``None`` when ancestry
        was not inferred.
    pairs
        Judged relative pairs from the relatedness check (rows of
        :func:`vcq.scan.sketch.judge_pairs`), including the pairs pruned
        from the spectrum set.
    n_pruned
        Founders pruned from the spectrum set as close relatives.
    relatives
        The pairs whose rare-variant sharing the counters hold, in the order
        of ``Counters.private_inf`` (rows of
        :func:`vcq.scan.sketch.relative_pairs` plus ``background``
        and ``n_background``).
    territory
        The run's :class:`~vcq.scan.territory.Territory`, or ``None`` when
        the caller did not supply one (treated as the whole genome). With
        difficult regions set aside, the main slice's territory.
    difficult
        The difficult regions set aside from :attr:`counters`, or ``None``
        when the split is off.
    chroms
        The contigs a ``--chroms`` run scanned, as the VCF names them, or
        ``None`` when every analysed contig was scanned.
    """

    counters: Counters
    pedigree: Pedigree
    config: RunConfig
    autosome_mb: float
    x_mb: float
    expectations: ExpectationProvider | None = None
    controls: ControlSet | None = None
    input_type: str = "joint"
    spectrum_stratum: str = ALL
    ancestry: tuple[str, ...] | None = None
    pairs: tuple[dict, ...] = ()
    n_pruned: int = 0
    relatives: tuple[dict, ...] = ()
    territory: Territory | None = None
    difficult: DifficultRegions | None = None
    chroms: tuple[str, ...] | None = None

    def scanned(self, contig: str) -> bool:
        """True if the scan read ``contig`` (analysed, and in ``--chroms`` if given)."""
        if not self.config.genome.analyzed(contig):
            return False
        return self.chroms is None or core_name(contig) in {core_name(c) for c in self.chroms}

    @property
    def n_spectrum(self) -> int:
        """People counted in :attr:`spectrum_stratum` of the carrier spectrum."""
        return int(self.counters.strata.get(self.spectrum_stratum, 0))

    def carrier_windows(self, stratum: str | None = None) -> dict[tuple[str, int], np.ndarray]:
        """Per-window carrier histograms of a stratum (default :attr:`spectrum_stratum`)."""
        return self.counters.carrier_windows(self.spectrum_stratum if stratum is None else stratum)

    @cached_property
    def singletons(self) -> SingletonCheck:
        """Whether the spectrum set keeps its singleton class (docs/decisions/0018).

        Estimators built on singletons still run when ``singletons.flagged``, but
        pass their estimates through :func:`caveat_if_no_singletons`.
        """
        hist = self.counters.total_carrier_hist(self.spectrum_stratum)
        n = len(hist) - 1
        exp = self.expectations
        expected = float(exp.carrier_spectrum(n)[1]) if exp is not None and 1 <= n <= exp.max_n else None
        return check_singletons(hist, self.autosome_mb, expected)

    @property
    def singletons_per_mb(self) -> float:
        """Mean singleton sites of the unrelated set per member per Mb.

        Several estimators measure the error fraction among singletons; this
        converts that fraction into false positives per sample per Mb. The
        unrelated set is the spectrum set (decision 0033).
        """
        members = self.pedigree.spectrum_mask
        return float(self.counters.single[members].mean() / self.autosome_mb)


class Estimator(Protocol):
    """Implement this to add an estimator."""

    name: str
    label: str
    demography: Dependence

    def estimate(self, ctx: Context) -> list[Estimate] | Skipped:
        """Return one or more estimates, or a :class:`Skipped` with a reason."""
        ...


_REGISTRY: dict[str, type] = {}


def register(cls: type) -> type:
    """Class decorator that adds an estimator to the registry."""
    _REGISTRY[cls.name] = cls
    return cls


def all_estimators() -> list[Estimator]:
    """Instantiate every registered estimator, built-in and third-party.

    Built-ins register on import. Third-party estimators are discovered
    through the ``vcq.estimators`` entry-point group.
    """
    from importlib.metadata import entry_points

    import vcq.estimators  # noqa: F401  (imports the built-in modules)

    for point in entry_points(group="vcq.estimators"):
        if point.name not in _REGISTRY:
            try:
                register(point.load())
            except Exception:  # a broken plugin must not break the run
                continue
    return [cls() for cls in _REGISTRY.values()]


def labels() -> dict[str, str]:
    """Plain-language label of every registered estimator, by name.

    An estimator without a ``label`` attribute (a third-party plugin written
    before labels existed) is labelled by its name. Plugins appear once
    :func:`all_estimators` has loaded them, as every run does; this function
    does not scan entry points itself.
    """
    import vcq.estimators  # noqa: F401  (registers the built-ins)

    return {name: getattr(cls, "label", name) or name for name, cls in _REGISTRY.items()}


def caveat_if_no_singletons(ctx: Context, estimates: list[Estimate]) -> list[Estimate]:
    """Mark estimates fitted to a callset that lacks singletons.

    An estimator built on the singleton class still runs on a flagged callset
    (docs/decisions/0019): its fit is reported with :data:`CAVEAT` in front of
    its note and ``details["singletons_flagged"]`` set.
    """
    if not ctx.singletons.flagged:
        return estimates
    return [
        replace(e, note=CAVEAT + e.note, details={**e.details, "singletons_flagged": True})
        for e in estimates
    ]


def partial_genome(ctx: Context) -> dict | None:
    """How the expectation was scaled to the chromosomes scanned, or ``None`` for a whole genome.

    ``scale`` multiplies the genome-wide expected number of sites and ``sd``
    is its relative standard error (docs/decisions/0040).
    """
    exp = ctx.expectations
    if not getattr(exp, "partial_genome", False):
        return None
    return {"scale": round(exp.territory_scale, 4), "sd": round(exp.territory_scale_sd, 4)}


def partial_note(partial: dict | None) -> str:
    """The sentence a scaled expectation adds to an estimate's note, or ``""``."""
    if partial is None:
        return ""
    return (
        f" Only part of the genome was scanned: gnomAD's genome-wide number of sites is multiplied by "
        f"{partial['scale']:.2f} to match these chromosomes, and the interval includes the "
        f"{partial['sd']:.0%} standard error of that factor."
    )


def mean_interval(values: np.ndarray) -> tuple[float, float, float]:
    """Mean of per-sample values with a normal 95% interval on the mean."""
    values = np.asarray(values, dtype=float)
    mean = float(values.mean())
    if len(values) < 2:
        return mean, mean, mean
    half = 1.96 * float(values.std(ddof=1) / np.sqrt(len(values)))
    return mean, mean - half, mean + half


def wilson(successes: int, total: int) -> tuple[float, float, float]:
    """Proportion with a Wilson 95% interval."""
    if total == 0:
        return float("nan"), 0.0, 1.0
    z = 1.96
    p = successes / total
    denom = 1 + z**2 / total
    centre = (p + z**2 / (2 * total)) / denom
    half = z * np.sqrt(p * (1 - p) / total + z**2 / (4 * total**2)) / denom
    return p, max(0.0, centre - half), min(1.0, centre + half)
