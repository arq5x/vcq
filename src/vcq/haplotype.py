"""Compare variants as haplotypes on the reference, not as REF/ALT strings.

One variant can be written many ways: left- or right-aligned in a repeat,
as one complex allele or split into several records. Two descriptions are
the same variant when applying each to the reference gives the same
sequence. Used to match positive controls (docs/decisions/0024).
"""

from __future__ import annotations

from collections.abc import Sequence
from itertools import combinations

#: An edit: 1-based position, reference allele, alternate allele.
Edit = tuple[int, str, str]

#: Calls considered per control, nearest first. Subsets of up to this many
#: are tried (at most 2**MAX_CALLS - 1), which is cheap at this size.
MAX_CALLS = 10


def apply_edits(seq: str, start: int, edits: Sequence[Edit]) -> str | None:
    """Apply edits to a stretch of reference sequence.

    Parameters
    ----------
    seq
        Reference sequence, uppercase.
    start
        1-based position of ``seq[0]``.
    edits
        ``(pos, ref, alt)`` triples, in any order.

    Returns
    -------
    str or None
        The edited sequence, or ``None`` when an edit's REF disagrees with
        ``seq``, two edits overlap, or an edit runs past either end.
    """
    out: list[str] = []
    done = 0  # offset in seq up to which output has been written
    for pos, ref, alt in sorted(edits):
        k = pos - start
        ref = ref.upper()
        if k < done or k + len(ref) > len(seq) or seq[k:k + len(ref)] != ref:
            return None
        out.append(seq[done:k])
        out.append(alt.upper())
        done = k + len(ref)
    out.append(seq[done:])
    return "".join(out)


def matching_calls(seq: str, start: int, control: Edit, calls: Sequence[Edit]) -> tuple[Edit, ...] | None:
    """The smallest set of calls that gives the control's haplotype.

    Genotypes are unphased, so any subset of a sample's nearby calls could
    lie on the control's haplotype; subsets are tried smallest first, over
    the :data:`MAX_CALLS` calls nearest the control.

    Parameters
    ----------
    seq, start
        Reference window (uppercase) and the 1-based position of its first
        base. It must hold the control and the calls with some flank, so an
        indel shifted within a repeat still lands inside.
    control
        ``(pos, ref, alt)`` of the control.
    calls
        ``(pos, ref, alt)`` of the sample's non-reference calls in the window.

    Returns
    -------
    tuple of Edit or None
        The matching calls in position order, or ``None`` when no subset
        matches (or the control's REF disagrees with the reference).
    """
    target = apply_edits(seq, start, [control])
    if target is None:
        return None
    nearest = sorted(set(calls), key=lambda c: (abs(c[0] - control[0]), c))[:MAX_CALLS]
    for size in range(1, len(nearest) + 1):
        for subset in combinations(sorted(nearest), size):
            if apply_edits(seq, start, subset) == target:
                return subset
    return None
