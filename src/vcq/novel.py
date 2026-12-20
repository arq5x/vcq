"""Why a variant is absent from gnomAD: one likely cause per absent site.

Each site absent from the gnomAD bundle gets exactly one class, the first
that matches:

1. ``artifact-shaped``: its genotypes do not look like a real variant's.
   The pooled allele balance of its het calls lies outside
   [:data:`AB_LOW`, :data:`AB_HIGH`], or its inbreeding coefficient
   (Hardy-Weinberg, from the called genotypes) lies beyond
   +/- :data:`F_LIMIT`. Only judged at sites with :data:`MIN_CARRIERS_SHAPE`
   carriers or more.
2. ``other representation``: gnomAD has a record within :data:`NEAR_BP`,
   or another absent site on the same contig within :data:`NEAR_BP` has the
   same carrier count (a complex variant split differently). The second
   test needs :data:`MIN_CARRIERS_SHAPE` carriers, because counters hold
   counts, not carrier identities, and two singletons would match by chance.
3. ``gnomAD blind spot``: gnomAD has no record within :data:`BLIND_BP`.
4. ``unexplained``: none of the above.

The thresholds are provisional: they were set from one real exome callset
and have not been tested beyond it. The gnomAD tests need a bundle with
occupancy bins (version 9); without one, rules 2 (its gnomAD half) and 3
never fire.
"""

from __future__ import annotations

import math
from collections.abc import Callable

import numpy as np

from vcq.config import core_name
from vcq.scan.counters import NovelSite
from vcq.scan.territory import Territory

#: A site is recurrent when carried by at least this fraction of the samples...
RECURRENT_FRACTION = 0.01
#: ...and by at least this many.
RECURRENT_MIN = 5
#: Pooled het allele balance outside [AB_LOW, AB_HIGH] is artifact-shaped.
AB_LOW = 0.35
AB_HIGH = 0.65
#: Het reads (summed over het carriers) needed to judge allele balance.
AB_MIN_READS = 20
#: |F| beyond this is artifact-shaped.
F_LIMIT = 0.3
#: Expected hom-alt genotypes needed to judge F.
F_MIN_EXPECTED_HOMALT = 5
#: Carriers needed to judge a site's shape or match it with a neighbour.
MIN_CARRIERS_SHAPE = 10
#: bp within which a gnomAD record or a matching absent site means another representation.
NEAR_BP = 10
#: bp within which gnomAD has no record at a blind spot.
BLIND_BP = 200

#: Classes, in the order the rules try them.
CLASSES = ("artifact-shaped", "other representation", "gnomAD blind spot", "unexplained")

#: Columns of a classified row, in ``novel_sites.tsv`` order.
COLUMNS = (
    "chrom",
    "pos",
    "ref",
    "alt",
    "carriers",
    "slice",
    "het",
    "hom_alt",
    "hom_ref",
    "het_ab",
    "inbreeding_f",
    "gnomad_within_10bp",
    "gnomad_within_200bp",
    "target_edge_distance",
    "class",
)

GnomadWithin = Callable[[str, np.ndarray, int], "np.ndarray | None"]


def inbreeding_f(hom_ref: int, het: int, hom_alt: int) -> tuple[float | None, float]:
    """Genotype inbreeding coefficient and the hom-alt count Hardy-Weinberg expects.

    Parameters
    ----------
    hom_ref, het, hom_alt
        Called genotype counts at one site.

    Returns
    -------
    tuple
        ``(F, expected_hom_alt)``: ``F = 1 - het / expected_het`` with
        ``expected_het = 2 n p (1 - p)``, ``None`` when that is 0 (no
        genotypes, or a monomorphic site); ``expected_hom_alt = n p^2``
        with ``p`` the alternate allele frequency of the called genotypes.
    """
    n = hom_ref + het + hom_alt
    if n == 0:
        return None, 0.0
    p = (het + 2 * hom_alt) / (2 * n)
    expected_het = 2 * n * p * (1 - p)
    expected_hom_alt = n * p * p
    if expected_het == 0:
        return None, expected_hom_alt
    return 1 - het / expected_het, expected_hom_alt


def target_edge_distance(chrom: str, pos: int, targets: Territory) -> int | None:
    """Distance in bp from a 1-based position to the nearest edge of an (unpadded) target.

    Parameters
    ----------
    chrom
        Contig, with or without ``chr``.
    pos
        1-based position.
    targets
        Capture targets without padding.

    Returns
    -------
    int or None
        Inside a target, the bp to its nearer end (0 on the first or last
        base); outside, minus the bp to the nearest target base, so a site in
        the padding is negative. ``None`` when the contig has no target.
    """
    iv = targets.intervals.get(core_name(chrom))
    if iv is None or len(iv) == 0:
        return None
    i = int(np.searchsorted(iv[:, 0], pos, side="right")) - 1
    if i >= 0 and pos <= iv[i, 1]:
        return int(min(pos - iv[i, 0], iv[i, 1] - pos))
    gaps = []
    if i >= 0:
        gaps.append(pos - int(iv[i, 1]))
    if i + 1 < len(iv):
        gaps.append(int(iv[i + 1, 0]) - pos)
    return -min(gaps)


def _matched_neighbours(sites: list[NovelSite]) -> np.ndarray:
    """True for each site with another site on its contig within NEAR_BP and the same carriers.

    Both sites need :data:`MIN_CARRIERS_SHAPE` carriers.
    """
    matched = np.zeros(len(sites), dtype=bool)
    by_contig: dict[str, list[int]] = {}
    for i, s in enumerate(sites):
        if s[4] >= MIN_CARRIERS_SHAPE:
            by_contig.setdefault(s[0], []).append(i)
    for idx in by_contig.values():
        idx.sort(key=lambda i: sites[i][1])
        for a, i in enumerate(idx):
            for j in idx[a + 1 :]:
                if sites[j][1] - sites[i][1] > NEAR_BP:
                    break
                if sites[j][4] == sites[i][4]:
                    matched[i] = matched[j] = True
    return matched


def _gnomad_near(sites: list[NovelSite], gnomad_within: GnomadWithin | None, d: int) -> list[bool | None]:
    """``gnomad_within`` for every site at distance ``d``, queried once per contig."""
    out: list[bool | None] = [None] * len(sites)
    if gnomad_within is None:
        return out
    by_contig: dict[str, list[int]] = {}
    for i, s in enumerate(sites):
        by_contig.setdefault(s[0], []).append(i)
    for chrom, idx in by_contig.items():
        near = gnomad_within(chrom, np.array([sites[i][1] for i in idx], dtype=np.int64), d)
        if near is None:
            continue
        for i, v in zip(idx, near.tolist()):
            out[i] = bool(v)
    return out


def classify(
    sites: list[tuple[NovelSite, str]],
    gnomad_within: GnomadWithin | None,
    targets: Territory | None,
) -> list[dict]:
    """One row of evidence and a class for each gnomAD-absent site.

    Parameters
    ----------
    sites
        ``(NovelSite, slice)`` pairs, slice ``"main"`` or ``"difficult"``.
        Neighbours are matched across all of them, whatever their slice.
    gnomad_within
        ``(chrom, pos, d) -> bool array or None``: whether gnomAD has a
        record within ``d`` bp of each position
        (:meth:`GnomadProvider.gnomad_within`); ``None``, or a callable
        returning ``None``, when the bundle has no occupancy.
    targets
        Unpadded capture targets on exomes, for ``target_edge_distance``;
        ``None`` on genomes.

    Returns
    -------
    list of dict
        In input order, keys :data:`COLUMNS`. ``het_ab`` (pooled het allele
        balance) and ``inbreeding_f`` are rounded to 4 places and ``None``
        when undefined; the gnomAD columns are ``None`` without occupancy.
    """
    plain = [s for s, _ in sites]
    matched = _matched_neighbours(plain)
    near = _gnomad_near(plain, gnomad_within, NEAR_BP)
    blind = _gnomad_near(plain, gnomad_within, BLIND_BP)
    rows = []
    for i, (site, part) in enumerate(sites):
        chrom, pos, ref, alt, carriers, hom_ref, het, hom_alt, alt_reads, total_reads = site
        het_ab = alt_reads / total_reads if total_reads > 0 else None
        f, expected_hom_alt = inbreeding_f(hom_ref, het, hom_alt)
        shaped = carriers >= MIN_CARRIERS_SHAPE and (
            (total_reads >= AB_MIN_READS and not AB_LOW <= het_ab <= AB_HIGH)
            or (f is not None and expected_hom_alt >= F_MIN_EXPECTED_HOMALT and abs(f) > F_LIMIT)
        )
        if shaped:
            cls = "artifact-shaped"
        elif near[i] is True or matched[i]:
            cls = "other representation"
        elif blind[i] is False:
            cls = "gnomAD blind spot"
        else:
            cls = "unexplained"
        rows.append(
            {
                "chrom": chrom,
                "pos": pos,
                "ref": ref,
                "alt": alt,
                "carriers": carriers,
                "slice": part,
                "het": het,
                "hom_alt": hom_alt,
                "hom_ref": hom_ref,
                "het_ab": round(het_ab, 4) if het_ab is not None else None,
                "inbreeding_f": round(f, 4) if f is not None else None,
                "gnomad_within_10bp": near[i],
                "gnomad_within_200bp": blind[i],
                "target_edge_distance": target_edge_distance(chrom, pos, targets) if targets is not None else None,
                "class": cls,
            }
        )
    return rows


def summarize(rows: list[dict], n_samples: int, *, neighbourhood_checked: bool) -> dict:
    """Sites and calls per sample by class, over the main slice.

    Parameters
    ----------
    rows
        :func:`classify` output; rows of the difficult slice are left out.
    n_samples
        Analysed samples.
    neighbourhood_checked
        Whether the bundle has occupancy, so gnomAD's neighbourhood could be
        checked at all (bundle version 9). Without it no site can be a
        blind spot, and blind spots fall into ``unexplained``.

    Returns
    -------
    dict
        ``status`` ``"on"``; ``recurrent_min_carriers``, the carriers a
        recurrent site needs (:data:`RECURRENT_FRACTION` of the samples, at
        least :data:`RECURRENT_MIN`); ``all`` and ``recurrent``, each mapping
        every class to ``sites`` and ``calls_per_sample`` (non-reference
        genotypes at those sites divided by ``n_samples``);
        ``neighbourhood_checked`` as given; ``unchecked``, with ``all`` and
        ``recurrent`` each the ``sites`` and ``calls_per_sample`` of the
        ``unexplained`` sites whose neighbourhood was not checked (every one
        without occupancy; else those on contigs the bundle did not read).
    """
    threshold = max(RECURRENT_MIN, math.ceil(RECURRENT_FRACTION * n_samples))

    def count(mine: list[dict]) -> dict:
        calls = sum(r["carriers"] for r in mine)
        return {"sites": len(mine), "calls_per_sample": round(calls / n_samples, 4) if n_samples > 0 else 0.0}

    def tally(keep: list[dict]) -> dict:
        return {cls: count([r for r in keep if r["class"] == cls]) for cls in CLASSES}

    def unchecked(keep: list[dict]) -> dict:
        return count([r for r in keep if r["class"] == "unexplained" and r["gnomad_within_200bp"] is None])

    main = [r for r in rows if r["slice"] == "main"]
    recurrent = [r for r in main if r["carriers"] >= threshold]
    return {
        "status": "on",
        "recurrent_min_carriers": threshold,
        "all": tally(main),
        "recurrent": tally(recurrent),
        "neighbourhood_checked": neighbourhood_checked,
        "unchecked": {"all": unchecked(main), "recurrent": unchecked(recurrent)},
    }
