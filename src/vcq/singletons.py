"""Does the callset keep its singletons? (docs/decisions/0018)

In unrelated people the sites carried by one person are the largest carrier
class: about twice the two-carrier sites under a constant population size,
more under growth. A callset that has lost them (a GLnexus ``min_AQ1``
above the cohort's allele qualities, a minor-allele-count filter) cannot
support any estimate built on the singleton class, and the user must know
before reading one. The check reads the carrier spectrum of the spectrum
set only, so it costs nothing beyond the scan.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass

import numpy as np

#: The ratio test needs this many people in the spectrum set: below it the
#: two-carrier class is too small a share of the spectrum to compare with.
MIN_PEOPLE = 50
#: Flag when singleton sites are fewer than this many times the two-carrier
#: sites. Neutral expectation is 2; 0.15 was seen with GLnexus ``min_AQ1``.
MIN_RATIO = 1.0
#: With a bundle, flag when observed singletons per Mb are below this
#: fraction of the expected (0.016 was seen in that cohort). Both thresholds
#: are guesses from one cohort; see the decision record.
MIN_OBSERVED_OVER_EXPECTED = 0.25
#: The bundle comparison needs this many people (as ``rarefaction`` does).
MIN_PEOPLE_EXPECTED = 10

#: Prefix of the note on an estimate fitted to a flagged callset. Such an
#: estimate is reported but not pooled (docs/decisions/0019).
CAVEAT = (
    "Not pooled: the callset has almost no singletons (meta.singletons), so this fit "
    "describes a spectrum whose first class was removed upstream. "
)


@dataclass(frozen=True)
class SingletonCheck:
    """The singleton counts of the spectrum set and the verdict.

    Attributes
    ----------
    s1, s2
        Sites with exactly one and exactly two carriers in the spectrum set.
    ratio
        ``s1 / s2``; ``None`` when ``s2`` is zero.
    n_people
        People in the spectrum set (the carrier histogram's length minus one).
    s1_per_mb
        ``s1`` per Mb of autosomal territory.
    expected_s1_per_mb, observed_over_expected
        The bundle's expected singleton sites per Mb at ``n_people`` and the
        observed fraction of it; ``None`` without a comparable bundle.
    flagged
        Whether the callset lacks singletons.
    reason
        One sentence for the terminal and the report; empty when not flagged.
    """

    s1: int
    s2: int
    ratio: float | None
    n_people: int
    s1_per_mb: float
    expected_s1_per_mb: float | None
    observed_over_expected: float | None
    flagged: bool
    reason: str

    def to_dict(self) -> dict:
        return asdict(self)


def check_singletons(hist: np.ndarray, autosome_mb: float, expected_s1_per_mb: float | None = None) -> SingletonCheck:
    """Judge whether a carrier spectrum has lost its singleton class.

    Parameters
    ----------
    hist
        Carrier histogram of the spectrum set, shape ``(people + 1,)``:
        entry ``c`` counts sites with ``c`` carriers.
    autosome_mb
        Autosomal territory in Mb.
    expected_s1_per_mb
        Expected singleton sites per Mb for ``people`` people, from a bundle,
        or ``None``.

    Returns
    -------
    SingletonCheck
    """
    hist = np.asarray(hist)
    people = len(hist) - 1
    s1 = int(hist[1]) if people >= 1 else 0
    s2 = int(hist[2]) if people >= 2 else 0
    ratio = s1 / s2 if s2 > 0 else None
    per_mb = s1 / autosome_mb if autosome_mb > 0 else 0.0
    ooe = per_mb / expected_s1_per_mb if expected_s1_per_mb else None

    reasons = []
    if people >= MIN_PEOPLE and ratio is not None and ratio < MIN_RATIO:
        reasons.append(
            f"{s1:,} sites with one carrier against {s2:,} with two (ratio {ratio:.2f}; "
            "an unfiltered cohort has about 2 or more)"
        )
    if people >= MIN_PEOPLE_EXPECTED and ooe is not None and ooe < MIN_OBSERVED_OVER_EXPECTED:
        reasons.append(
            f"{per_mb:.1f} singleton sites per Mb against {expected_s1_per_mb:.1f} expected ({100 * ooe:.0f}%)"
        )
    reason = ""
    if reasons:
        reason = (
            "Too few singletons: " + "; ".join(reasons) + ". Singletons were probably removed "
            "upstream: check the GLnexus min_AQ1 against the cohort's AQ, or a minor-allele-count "
            "filter."
        )
    return SingletonCheck(s1, s2, ratio, people, per_mb, expected_s1_per_mb, ooe, bool(reasons), reason)
