"""Sharing: do relatives share rare variants as often as their relationship says?

A rare allele carried by person ``i`` is carried by a relative ``j`` with
probability ``r``, the coefficient of relationship: 1 for duplicates, 0.5
for parent-child and siblings, 0.25 for second-degree pairs. The nominal
``r`` of the named relationship is used, because relatedness measured at
the ~24,000 reference sites is too noisy. A false positive in ``i`` is never
shared, and a missed genotype in ``j`` hides a shared one.

One sharing rate has both effects in it, so two site classes are compared,
as ``transmission`` does with trios:

* sites where ``i`` is heterozygous and 5 to 20% of the people outside the
  pair's family also carry the allele are almost surely real, so sharing
  there is ``r * (1 - miss)`` plus a background (the allele reaching ``j``
  on a chromosome not shared by descent), which is subtracted using the
  allele counts of ``j``'s own ancestry group (decision 0038);
* sites private to the pair's family hold every singleton false positive
  of ``i``; sharing there is ``r * (1 - miss) * (1 - phi)``, where ``phi`` is
  the false share of those calls.

It generalizes trio transmission to any related pair, needs no reference
panel, and uses the pairs pruned from the spectrum. See
docs/estimators/sharing.md.
"""

from __future__ import annotations

import numpy as np

from vcq.estimators.base import (
    MISSING_AS_REF,
    Context,
    Dependence,
    Estimate,
    Quantity,
    Skipped,
    register,
)

MIN_PRIVATE, MIN_RARE = 50, 200
REPLICATES = 500


def rates(private_inf, private_shared, rare_inf, rare_shared, rare_alt, rare_alt_sq, r, k0, k1, outside):
    """Sensitivity and the false share of family-private calls, summed over pair directions.

    For ``i`` heterozygous at a rare site, a relative ``j`` carries the allele
    by descent with probability ``r``, and otherwise through a chromosome not
    shared by descent: ``k0 (2p - p^2) + (k1 / 2) p`` for allele frequency
    ``p``, estimated from the ``a`` alternate alleles among the ``N``
    samples of ``j``'s ancestry group outside the family (or of everyone
    outside it) as ``a / 2N``. Outside alleles are thinned by
    missed calls as ``j``'s are, so the background is subtracted as observed.

    Parameters
    ----------
    private_inf, private_shared, rare_inf, rare_shared, rare_alt, rare_alt_sq
        Per pair and direction counts, shape ``(pairs, 2)``
        (``Counters.private_inf`` and so on).
    r, k0, k1
        Per pair: nominal relationship and IBD probabilities
        (:data:`vcq.scan.sketch.IBD`); shape ``(pairs,)``.
    outside
        ``N`` per pair and direction, shape ``(pairs, 2)``
        (:func:`vcq.scan.sketch.sharing_background`).

    Returns
    -------
    (sensitivity, phi)
        ``1 - miss`` and the fraction of family-private calls that are false.
        ``nan`` where a denominator is zero.
    """
    n = np.maximum(outside, 1).astype(float)
    real = float((r[:, None] * rare_inf).sum())
    if real <= 0:
        return np.nan, np.nan
    background = k0[:, None] * (rare_alt / n - rare_alt_sq / (4 * n * n)) + k1[:, None] * rare_alt / (4 * n)
    sensitivity = (float(rare_shared.sum()) - float(background.sum())) / real
    expected = sensitivity * float((r[:, None] * private_inf).sum())
    phi = 1.0 - float(private_shared.sum()) / expected if expected > 0 else np.nan
    return sensitivity, phi


def clusters(pairs) -> list[np.ndarray]:
    """Pair indexes grouped by family: connected components of the relative graph."""
    parent: dict[int, int] = {}

    def root(x: int) -> int:
        while parent.setdefault(x, x) != x:
            x = parent[x]
        return x

    for p in pairs:
        parent[root(p["a"])] = root(p["b"])
    groups: dict[int, list[int]] = {}
    for i, p in enumerate(pairs):
        groups.setdefault(root(p["a"]), []).append(i)
    return [np.array(g) for g in groups.values()]


@register
class RareSharing:
    name = "sharing"
    label = "concordance in duplicates and relatives"
    demography = Dependence.NONE

    def estimate(self, ctx: Context) -> list[Estimate] | Skipped:
        c = ctx.counters
        pairs = ctx.relatives
        if not pairs or c.n_pairs != len(pairs):
            return Skipped(self.name, "no close relatives (relatedness found none, and no pedigree trios)")
        if c.private_inf.sum() < MIN_PRIVATE or c.rare_shared_inf.sum() < MIN_RARE:
            return Skipped(self.name, "too few rare variants carried by relatives")
        if ctx.autosome_mb <= 0:
            return Skipped(self.name, "no autosomal length to scale false positives")
        r = np.array([p["r"] for p in pairs])
        k0 = np.array([p["k0"] for p in pairs])
        k1 = np.array([p["k1"] for p in pairs])
        outside = np.array([p["n_background"] for p in pairs])
        counts = (c.private_inf, c.private_shared, c.rare_shared_inf, c.rare_shared, c.rare_alt, c.rare_alt_sq)

        def at(idx: np.ndarray) -> tuple[float, float, float]:
            sens, phi = rates(*(x[idx] for x in counts), r[idx], k0[idx], k1[idx], outside[idx])
            # Every singleton false positive of a carrier is family-private.
            fp = phi * float(c.private_inf[idx].sum()) / (2 * len(idx) * ctx.autosome_mb)
            return min(1.0, sens), phi, fp

        every = np.arange(len(pairs))
        sens, phi, fp = at(every)
        if not np.isfinite(sens) or not np.isfinite(phi):
            return Skipped(self.name, "too few informative rare variants among relatives")
        rng = np.random.default_rng(0)
        # Pairs in one family share calls (both children of one parent see
        # the parent's errors), so whole families are resampled.
        groups = clusters(pairs)
        draws = np.array(
            [
                at(np.concatenate([groups[k] for k in rng.integers(0, len(groups), len(groups))]))
                for _ in range(REPLICATES)
            ]
        )
        s_low, s_high = np.nanpercentile(draws[:, 0], [2.5, 97.5])
        f_low, f_high = np.nanpercentile(draws[:, 2], [2.5, 97.5])

        by_relationship = []
        for kind in sorted({p["relationship"] for p in pairs}):
            idx = np.array([i for i, p in enumerate(pairs) if p["relationship"] == kind])
            s_k, phi_k, fp_k = at(idx)
            by_relationship.append(
                {
                    "relationship": kind,
                    "r": float(r[idx[0]]),
                    "pairs": len(idx),
                    "private_sharing": _ratio(c.private_shared[idx].sum(), c.private_inf[idx].sum()),
                    "rare_sharing": _ratio(c.rare_shared[idx].sum(), c.rare_shared_inf[idx].sum()),
                    "sensitivity": _finite(s_k),
                    "fp_per_mb": _finite(fp_k),
                    "private_calls": int(c.private_inf[idx].sum()),
                    "rare_calls": int(c.rare_shared_inf[idx].sum()),
                }
            )
        used = [label for p in pairs for label in p["background"]]
        own = sum(label is not None for label in used)
        details = {
            "false_fraction_private": float(phi),
            "background": {"own_group": own, "whole_cohort": len(used) - own},
            "by_relationship": by_relationship,
            "pairs": [
                {
                    "sample_a": p["sample_a"],
                    "sample_b": p["sample_b"],
                    "relationship": p["relationship"],
                    "source": p["source"],
                    "private_sharing": _ratio(c.private_shared[i].sum(), c.private_inf[i].sum()),
                    "rare_sharing": _ratio(c.rare_shared[i].sum(), c.rare_shared_inf[i].sum()),
                    "private_calls": int(c.private_inf[i].sum()),
                }
                for i, p in enumerate(pairs)
            ],
        }
        note = (
            "Model-free, but needs relatives; uses the nominal relatedness of the named relationship. "
            "Errors shared by both relatives (a common artifact, a sample duplicated in the lab) are not seen."
        )
        if own < len(used):
            note += (
                f" Chance sharing uses the whole cohort's allele frequencies for {len(used) - own:,} of "
                f"{len(used):,} comparisons (no ancestry label, or a small group); in a mixed cohort that "
                "overstates recall."
            )
        missing_as = None
        if ctx.input_type == "merged":
            missing_as = MISSING_AS_REF
            note += " Merged input: unknown genotypes read as hom-ref (one end of a range)."
        n_private, n_rare = int(c.private_inf.sum()), int(c.rare_shared_inf.sum())
        return [
            Estimate(
                self.name,
                Quantity.FP_PER_MB,
                max(0.0, fp),
                max(0.0, float(f_low)),
                max(0.0, float(f_high)),
                n_private,
                self.demography,
                note,
                details,
                missing_as=missing_as,
            ),
            Estimate(
                self.name,
                Quantity.SENSITIVITY,
                sens,
                float(s_low),
                min(1.0, float(s_high)),
                n_rare,
                self.demography,
                note,
                missing_as=missing_as,
            ),
        ]


def _ratio(num, den) -> float | None:
    return round(float(num) / float(den), 4) if den else None


def _finite(x: float) -> float | None:
    return float(x) if np.isfinite(x) else None
