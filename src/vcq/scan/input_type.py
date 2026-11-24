"""Joint-genotyped or merged from single-sample calls?

In a joint-genotyped VCF every sample is genotyped at every site, so a
sample without the variant is written ``0/0`` with read depth. In a VCF
merged from single-sample calls (``bcftools merge``), a sample that did not
call the site is ``./.``, or ``0/0`` with no depth when merged with
``--missing-to-ref``. Either way, that genotype may be homozygous reference
or a variant the sample's caller missed, and nothing in the file says which.

Detection reads that directly: among non-variant autosomal genotypes, the
fraction with no evidence of being reference. Header lines are a second,
weaker clue. See docs/decisions/0009-merged-input-bounds.md.

This module is pure: it sees :class:`~vcq.scan.counters.Counters` and
header text, never the VCF.
"""

from __future__ import annotations

import re
from dataclasses import asdict, dataclass, field

from vcq.scan.counters import Counters

JOINT, MERGED, AUTO = "joint", "merged", "auto"
INPUT_TYPES = (AUTO, JOINT, MERGED)

#: Unknown fraction at or above which input is called merged. Joint callsets
#: sit near zero (no-calls are a few percent at most); merged callsets sit
#: near one, because almost every non-carrier is ``./.``.
MERGED_FRACTION = 0.5

#: Lower threshold used when the header says ``bcftools merge`` wrote the
#: file: merging a few joint-called batches leaves a minority of genotypes
#: unknown, and those are just as ambiguous.
MERGED_FRACTION_WITH_HEADER = 0.1

#: Header patterns and what they suggest. Recorded as evidence; only
#: ``bcftools merge`` changes the call (see :func:`detect`).
_HINTS = (
    ("bcftools merge", re.compile(r"^##bcftools_mergeCommand=")),
    ("bcftools merge --missing-to-ref", re.compile(r"^##bcftools_mergeCommand=.*(\s-0(\s|$)|--missing-to-ref)")),
    ("GATK GenotypeGVCFs", re.compile(r"^##GATKCommandLine.*GenotypeGVCFs")),
    ("GLnexus", re.compile(r"^##(GLnexus|source=GLnexus)")),
)


@dataclass(frozen=True)
class Evidence:
    """Autosomal genotype counts that separate joint from merged input.

    Attributes
    ----------
    homref
        ``0/0`` genotypes.
    homref_nodepth
        ``0/0`` genotypes with no read depth (AD missing or zero). Only
        counted when the file has AD.
    missing
        ``./.`` genotypes.
    nonref
        Heterozygous and hom-alt genotypes.
    has_ad
        Whether the file carries AD at all.
    """

    homref: int
    homref_nodepth: int
    missing: int
    nonref: int
    has_ad: bool

    @property
    def unknown_fraction(self) -> float | None:
        """Share of non-variant genotypes with no evidence of being reference.

        ``None`` when there are no non-variant genotypes to judge (a file in
        which every sample carries every site).
        """
        total = self.homref + self.missing
        if total == 0:
            return None
        return (self.missing + self.homref_nodepth) / total

    def to_dict(self) -> dict:
        d = asdict(self)
        d["unknown_fraction"] = self.unknown_fraction
        return d


def evidence(c: Counters) -> Evidence:
    """Summarize counters into :class:`Evidence`."""
    return Evidence(
        homref=int(c.homref.sum()),
        homref_nodepth=int(c.homref_nodepth.sum()),
        missing=int(c.missing.sum()),
        nonref=int((c.het + c.homalt).sum()),
        has_ad=bool(c.has_ad),
    )


def header_hints(lines: list[str]) -> list[str]:
    """Names of the tools the header says wrote or merged the file."""
    return [name for name, pattern in _HINTS if any(pattern.search(line) for line in lines)]


def detect(ev: Evidence, hints: list[str]) -> tuple[str, str]:
    """Call the input joint or merged.

    Rules, in order:

    1. A ``bcftools merge --missing-to-ref`` header means merged: the
       ambiguous genotypes were rewritten as ``0/0`` and may carry no AD to
       betray them.
    2. An unknown fraction of at least :data:`MERGED_FRACTION` means merged.
    3. With a ``bcftools merge`` header, an unknown fraction of at least
       :data:`MERGED_FRACTION_WITH_HEADER` means merged.
    4. Otherwise joint.

    Returns
    -------
    (input_type, reason)
    """
    frac = ev.unknown_fraction
    shown = "n/a" if frac is None else f"{frac:.2f}"
    if "bcftools merge --missing-to-ref" in hints:
        return MERGED, "header shows bcftools merge --missing-to-ref (missing genotypes rewritten as 0/0)"
    if frac is not None and frac >= MERGED_FRACTION:
        return MERGED, (f"{shown} of non-variant genotypes are ./. or 0/0 without depth (threshold {MERGED_FRACTION})")
    if "bcftools merge" in hints and frac is not None and frac >= MERGED_FRACTION_WITH_HEADER:
        return MERGED, (
            f"header shows bcftools merge and {shown} of non-variant genotypes are "
            f"unknown (threshold {MERGED_FRACTION_WITH_HEADER})"
        )
    return JOINT, f"{shown} of non-variant genotypes are ./. or 0/0 without depth"


@dataclass(frozen=True)
class InputDetection:
    """How the input type was decided, recorded in ``RunResult.input``.

    Attributes
    ----------
    input_type
        The type the run used: ``"joint"`` or ``"merged"``.
    source
        ``"auto"`` when detected, ``"override"`` when set by the user.
    detected
        What detection said, even when overridden.
    reason
        One sentence behind ``detected``.
    evidence
        :class:`Evidence` from the pre-scan, as a dict.
    hints
        Header hints (see :func:`header_hints`).
    full_scan
        Evidence from the whole scan, filled in after it, so a pre-scan that
        saw an unrepresentative start of the file can be spotted.
    """

    input_type: str
    source: str
    detected: str
    reason: str
    evidence: dict
    hints: list[str]
    full_scan: dict = field(default_factory=dict)

    def to_dict(self) -> dict:
        return asdict(self)


def resolve(requested: str, ev: Evidence, hints: list[str]) -> InputDetection:
    """Apply the user's choice (``auto``, ``joint``, ``merged``) to detection.

    Raises
    ------
    ValueError
        For an unknown ``requested`` value (a usage error, not missing input).
    """
    if requested not in INPUT_TYPES:
        raise ValueError(f"input_type must be one of {INPUT_TYPES}, not {requested!r}")
    detected, reason = detect(ev, hints)
    chosen = detected if requested == AUTO else requested
    return InputDetection(
        input_type=chosen,
        source="auto" if requested == AUTO else "override",
        detected=detected,
        reason=reason,
        evidence=ev.to_dict(),
        hints=hints,
    )
