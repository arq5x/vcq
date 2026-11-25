"""The expectation interface.

Estimators never hard-code what a real population should look like. They
ask an :class:`ExpectationProvider`. Two providers implement it: an
empirical reference panel (:mod:`vcq.expectations.empirical`) and gnomAD
counts projected to the cohort (:mod:`vcq.expectations.gnomad`).
:func:`load_provider` opens either kind of bundle.
"""

from __future__ import annotations

import json
from typing import Protocol

import numpy as np

from vcq.config import UsageError
from vcq.scan.territory import Territory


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
