"""The expectation interface.

Estimators never hard-code what a real population should look like. They
ask an :class:`ExpectationProvider`. Two providers implement it: an
empirical reference panel (:mod:`vcq.expectations.empirical`) and gnomAD
counts projected to the cohort (:mod:`vcq.expectations.gnomad`).
:func:`load_provider` opens either kind of bundle.
"""

from __future__ import annotations

import json
import os
from typing import TYPE_CHECKING, Protocol

import numpy as np

from vcq.config import UsageError
from vcq.scan.territory import Territory

if TYPE_CHECKING:
    from vcq.scan.difficult import DifficultRegions


class ExpectationProvider(Protocol):
    """What a population of error-free genomes is expected to look like."""

    @property
    def max_n(self) -> int:
        """Largest subsample size the provider can give expectations for."""
        ...

    def sites_per_mb(self, n: np.ndarray, miss: float = 0.0) -> np.ndarray:
        """Expected variable sites per Mb among ``n`` unrelated people.

        Parameters
        ----------
        n
            Subsample sizes.
        miss
            Probability that each true non-reference genotype is missed. A
            site stays variable only if at least one carrier is still called.
        """
        ...

    def carrier_spectrum(self, n: int, miss: float = 0.0) -> np.ndarray:
        """Expected sites per Mb by number of carriers among ``n`` people.

        Entry ``c`` is the density of sites with exactly ``c`` called
        carriers when each true non-reference genotype is missed with
        probability ``miss``.
        """
        ...

    def nonref_per_mb(self) -> float:
        """Expected non-reference genotypes per sample per Mb."""
        ...


def load_provider(path: str) -> ExpectationProvider:
    """Open an expectations bundle of either kind.

    gnomAD bundles say ``"bundle_kind": "gnomad"`` in their metadata;
    anything else is read as an empirical-panel bundle.
    """
    from vcq.expectations.empirical import EmpiricalProvider
    from vcq.expectations.gnomad import BUNDLE_KIND, GnomadProvider

    if os.path.isdir(path):  # a version 10 gnomAD bundle is a folder
        path = os.path.join(path, "bundle.json")
    with open(path) as handle:
        kind = json.load(handle).get("meta", {}).get("bundle_kind")
    return GnomadProvider.load(path) if kind == BUNDLE_KIND else EmpiricalProvider.load(path)


def territory_meta(territory: Territory) -> dict:
    """The part of a bundle's metadata that says which territory it describes.

    ``territory_fingerprint`` is the full target set's, so a bundle matches a
    run restricted to some contigs.
    """
    source = territory.source
    return {
        "assay": territory.assay,
        "territory_fingerprint": territory.full_fingerprint or territory.fingerprint(),
        "territory_autosome_mb": territory.autosome_mb,
        "padding": source.get("padding"),
        "targets": source.get("targets"),
    }


def difficult_meta(difficult: DifficultRegions | None) -> dict | None:
    """A bundle's record of the difficult regions it set aside; ``None`` without any.

    ``fingerprint`` is the whole set's (:meth:`DifficultRegions.bundle_fingerprint`),
    which :func:`check_difficult` compares with a run's.
    """
    if difficult is None:
        return None
    return {**difficult.to_meta(), "fingerprint": difficult.bundle_fingerprint()}


def _describe(assay: str, targets: str | None, padding: int | None) -> str:
    if assay != "exome":
        return "genome"
    return f"exome (targets {targets or '?'}, padding {padding if padding is not None else '?'})"


def check_bundle(meta: dict, territory: Territory) -> None:
    """Refuse an expectations bundle built over a different territory than the run's.

    A bundle without ``assay`` predates exomes and is a genome bundle. Genome
    bundles are accepted on genome runs without comparing fingerprints.

    Raises
    ------
    UsageError
        If the assays differ, or both are exomes with different targets.
    """
    bundle_assay = meta.get("assay", "genome")
    run_assay = territory.assay
    if bundle_assay == "genome" and run_assay == "genome":
        return
    if bundle_assay == "exome" and run_assay == "exome":
        if meta.get("territory_fingerprint") == (territory.full_fingerprint or territory.fingerprint()):
            return
    run = _describe(run_assay, territory.source.get("targets"), territory.source.get("padding"))
    bundle = _describe(bundle_assay, meta.get("targets"), meta.get("padding"))
    from vcq.expectations.gnomad import BUNDLE_KIND

    if bundle_assay == "exome" and run_assay == "exome" and not meta.get("territory_fingerprint"):
        advice = "it records no target fingerprint, so it cannot be checked against this run; rebuild it"
        what = "an exome bundle without a target fingerprint"
    elif bundle_assay == "exome" and run_assay == "genome":
        advice = (f"run with --assay exome --targets {meta.get('targets') or 'BED'} "
                  f"--padding {meta.get('padding') if meta.get('padding') is not None else 'N'} "
                  "(the bundle's capture kit), or use a genome bundle")
        what = f"the expectations bundle was built for {bundle}"
    else:
        advice = None
        what = f"the expectations bundle was built for {bundle}"
    if advice is None:
        if meta.get("bundle_kind") == BUNDLE_KIND:
            advice = ("rebuild the gnomAD bundle over the same territory as the run "
                      "(see docs/expectations/gnomad.md)")
        elif run_assay == "exome":
            advice = ("rebuild it with: vcq bundle build --panel PANEL --assay exome "
                      "--targets BED --padding N, using this run's targets")
        else:
            advice = "rebuild it with: vcq bundle build --panel PANEL"
    raise UsageError(f"{what} but this run is {run}; {advice}" if "built for" in what
                     else f"{what}; {advice}")


#: First bundle version of each kind that carries the difficult-region split.
SPLIT_VERSIONS = {"gnomad": 8, "empirical": 3}


def _sources(sources) -> str:
    return ", ".join(sources) if sources else "?"


def check_difficult(meta: dict, regions: DifficultRegions | None) -> str:
    """Whether a bundle split its territory as the run does.

    A bundle stores its main slice's sums when built with difficult regions
    (gnomAD version 8, empirical version 3), so observed and expected are
    over the same bases only when both sides set the same regions aside.

    Parameters
    ----------
    meta
        The bundle's metadata.
    regions
        The run's regions, possibly restricted to its contigs (compared by
        :meth:`~vcq.scan.difficult.DifficultRegions.bundle_fingerprint`), or
        ``None`` when the run's split is off.

    Returns
    -------
    str
        ``"on"`` when the bundle agrees with the run (the same regions, or
        neither sets any aside); ``"off"`` when the bundle predates the
        split, so the caller turns the run's split off and says so.

    Raises
    ------
    UsageError
        When the bundle and the run set different regions aside, or only one
        of them sets any aside.
    """
    kind = "gnomad" if meta.get("bundle_kind") == "gnomad" else "empirical"
    if int(meta.get("bundle_version") or 0) < SPLIT_VERSIONS[kind]:
        return "off"
    bundle = meta.get("difficult")
    if bundle is None and regions is None:
        return "on"
    if bundle is not None and regions is not None and bundle.get("fingerprint") == regions.bundle_fingerprint():
        return "on"
    advice = (
        "rebuild the bundle with the run's difficult regions, or run with the --difficult "
        "options the bundle was built with"
    )
    if regions is None:
        raise UsageError(
            f"the expectations bundle sets difficult regions aside ({_sources(bundle.get('sources'))}) "
            f"but this run sets no difficult regions aside (--no-difficult, or none for this build); {advice}"
        )
    if bundle is None:
        raise UsageError(
            "the expectations bundle sets no difficult regions aside but this run does "
            f"({_sources(regions.sources)}); {advice}"
        )
    raise UsageError(
        f"the expectations bundle set difficult regions aside from {_sources(bundle.get('sources'))} "
        f"but this run sets them aside from {_sources(regions.sources)}, and they differ; {advice}"
    )
