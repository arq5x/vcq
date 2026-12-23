"""Transmission: do parental variants reach the children as often as they should?

When one parent is heterozygous and the other is homozygous reference, a
real variant is inherited half the time. Two site classes are compared:

* common sites, which are almost certainly real: their transmission rate
  ``t_common`` is ``0.5 * sensitivity``, so it measures sensitivity;
* singletons private to one parent: errors are never inherited, so
  ``t_singleton / t_common`` is the precision of singleton calls. Each type
  of variant is compared with common variants of its own type (decision
  0039), because recall differs by type and singletons are mostly SNVs. A
  singleton is one of the unrelated set, counted only when the het parent
  is its carrier (decision 0033), so the fraction describes the same
  singletons ``singletons_per_mb`` counts. Singletons in a parent who
  inherited them are reported apart (``t_inherited``): already
  transmitted once, they should transmit like real variants.

For merged input (single-sample calls merged), a non-carrier is ``./.``
and may be a missed call. The estimate is then made twice: reading unknown
genotypes as hom-ref, and keeping them unknown (which needs a confidently
hom-ref parent and a called child). The two bound the answer. See
docs/estimators/transmission.md and docs/decisions/0009-merged-input-bounds.md.

The details also give both rates for three classes of site
(``by_class``): biallelic SNVs, biallelic indels, and alleles that share
their position with another record (split multi-allelic records). In the
last class a parent and child often carry the same repeat called at
different lengths; each such pair counts as an untransmitted singleton, so
that class can raise the estimate on its own.
"""

from __future__ import annotations

import numpy as np
from scipy.special import gammaln

from vcq.estimators.base import (
    MISSING_AS_REF,
    MISSING_AS_UNKNOWN,
    Context,
    Dependence,
    Estimate,
    Quantity,
    Skipped,
    register,
)
from vcq.scan.counters import FIXED_SIZE, FRACTION_EDGES, TX_CLASSES

MIN_COMMON, MIN_RARE = 200, 50
#: A type of variant with fewer baseline observations is compared with every
#: type pooled: its own rate would be noise (docs/decisions/0039).
MIN_TYPE_BASELINE = 500


def error_share(totals: np.ndarray, own: np.ndarray | None = None) -> np.ndarray:
    """False share of singletons, each compared with common variants of its own type.

    ``1 - transmitted / expected``, where ``expected`` sums, over types, the
    informative singletons times the type's common transmission rate. The
    share is not clipped.

    Parameters
    ----------
    totals
        Shape ``(..., types, 4)``: informative and transmitted singletons,
        then informative and transmitted common variants.
    own
        Bool per type: use its own baseline. Default: where it has at least
        :data:`MIN_TYPE_BASELINE` common observations. A bootstrap passes
        the choice made on the full data.

    Returns
    -------
    numpy.ndarray
        Shape ``totals.shape[:-2]``; ``nan`` without a baseline.
    """
    totals = np.asarray(totals, dtype=float)
    rare_inf, rare_tx, common_inf, common_tx = np.moveaxis(totals, -1, 0)
    if own is None:
        own = common_inf >= MIN_TYPE_BASELINE
    with np.errstate(divide="ignore", invalid="ignore"):
        pooled = (common_tx.sum(axis=-1) / common_inf.sum(axis=-1))[..., None]
        rate = np.where(own & (common_inf > 0), common_tx / common_inf, pooled)
        return 1 - rare_tx.sum(axis=-1) / (rare_inf * rate).sum(axis=-1)


def singleton_weights(total: int, size: int, bins: int) -> np.ndarray:
    """Chance that a carrier's allele is a singleton in a random subset holding them.

    For ``k = 1 .. bins`` carriers among ``total`` people, the probability
    that none of the ``size - 1`` others drawn carries it:
    ``C(total - k, size - 1) / C(total - 1, size - 1)``.
    """
    k = np.arange(1, bins + 1)

    def log_choose(a):
        out = np.full(np.shape(a), -np.inf)
        ok = a >= size - 1
        out[ok] = gammaln(a[ok] + 1) - gammaln(size) - gammaln(a[ok] - size + 2)
        return out

    return np.exp(log_choose(total - k) - log_choose(np.array([total - 1])))


def at_fixed_size(tx: np.ndarray, common: np.ndarray, hist: np.ndarray, mb: float, size: int) -> dict:
    """The singleton error rate the cohort would show with ``size`` unrelated people.

    The rate counts errors among singletons, and a smaller cohort has more
    singletons, so rates of cohorts of different sizes are only comparable
    at one size (docs/decisions/0038). Every allele is weighted by its
    chance of being a singleton in a random subset
    (:func:`singleton_weights`), which keeps every trio.

    Parameters
    ----------
    tx
        ``Counters.tx_carriers``, shape ``(n_trios, bins, types, 2)``.
    common
        Informative and transmitted common variants, ``(n_trios, types, 2)``.
    hist
        Autosomal sites by carriers in the unrelated set, from 0.
    mb
        Autosomal length in Mb.
    size
        Unrelated people in the subset.

    Returns
    -------
    dict
        ``unrelated`` (the subset's size), ``singletons_per_mb``,
        ``error_fraction``, ``fp_per_mb`` and its bootstrap interval over
        trios, ``low`` and ``high``.
    """
    bins = tx.shape[1]
    total = len(hist) - 1
    weight = singleton_weights(total, size, bins)
    singletons = float((hist[1 : bins + 1] * np.arange(1, bins + 1) * weight).sum() / total / mb)
    counts = np.concatenate([np.einsum("tkcx,k->tcx", tx, weight), common], axis=2)
    own = common[:, :, 0].sum(axis=0) >= MIN_TYPE_BASELINE
    n = len(counts)
    draws = np.random.default_rng(0).multinomial(n, np.full(n, 1 / n), size=500)
    boot = np.maximum(0.0, error_share(np.einsum("bt,tcx->bcx", draws, counts), own))
    low, high = np.nanpercentile(boot, [2.5, 97.5])
    f = max(0.0, float(error_share(counts.sum(axis=0), own)))
    return {
        "unrelated": size,
        "singletons_per_mb": singletons,
        "error_fraction": f,
        "fp_per_mb": f * singletons,
        "low": float(low) * singletons,
        "high": float(high) * singletons,
    }


def by_fraction(counts: np.ndarray) -> list[dict]:
    """Pooled transmission by the het parent's share of reads with the allele.

    ``counts`` is ``Counters.tx_fraction``. A shortfall of singletons at low
    fractions means false calls (or mutations in part of the sample's cells);
    one at every fraction means genotypes missed in the children.
    """
    rows = []
    for (low, high), (rare_inf, rare_tx, common_inf, common_tx) in zip(
        zip(FRACTION_EDGES, FRACTION_EDGES[1:]), counts.sum(axis=0).tolist()
    ):
        rows.append({
            "low": low,
            "high": high,
            "singleton_informative": rare_inf,
            "t_singleton": rare_tx / rare_inf if rare_inf else None,
            "common_informative": common_inf,
            "t_common": common_tx / common_inf if common_inf else None,
        })
    return rows


@register
class Transmission:
    name = "transmission"
    label = "transmission in trios"
    demography = Dependence.NONE

    def estimate(self, ctx: Context) -> list[Estimate] | Skipped:
        c = ctx.counters
        if c.n_trios == 0:
            return Skipped(self.name, "no parent-child trios (supply a pedigree)")
        main = (c.common_inf, c.common_tx, c.rare_inf, c.rare_tx)
        if ctx.input_type != "merged":
            out = self._from(ctx, *main, missing_as=None, by_type=c.tx_by_class)
            return out if out is not None else Skipped(self.name, "too few informative parental heterozygotes")
        as_ref = self._from(ctx, *main, missing_as=MISSING_AS_REF, by_type=c.tx_by_class)
        if as_ref is None:
            return Skipped(self.name, "too few informative parental heterozygotes")
        as_unknown = self._from(ctx, c.common_inf_u, c.common_tx_u, c.rare_inf_u, c.rare_tx_u,
                                missing_as=MISSING_AS_UNKNOWN)
        if as_unknown is None:
            # Without confidently hom-ref parents nothing is informative when
            # unknown stays unknown, so this side of the bound is open; the
            # other estimators carry it (see docs/decisions/0009).
            as_ref[0].details["unknown_view"] = "too few informative trios with unknown genotypes kept unknown"
            return as_ref
        return as_ref + as_unknown

    def _from(self, ctx: Context, common_inf, common_tx, rare_inf, rare_tx,
              missing_as: str | None, by_type: np.ndarray | None = None) -> list[Estimate] | None:
        """Both estimates from one set of per-trio counts, or ``None`` if too few.

        ``by_type`` is the same counts by type (``Counters.tx_by_class``);
        without it every singleton is compared with all common variants.
        """
        if common_inf.sum() < MIN_COMMON or rare_inf.sum() < MIN_RARE:
            return None

        main = np.stack([rare_inf, rare_tx, common_inf, common_tx], axis=1)
        if by_type is None or not np.array_equal(by_type.sum(axis=1), main):
            by_type = main[:, None]
        own = by_type[:, :, 2].sum(axis=0) >= MIN_TYPE_BASELINE

        def rates(idx: np.ndarray) -> tuple[float, float]:
            t_common = common_tx[idx].sum() / max(1, common_inf[idx].sum())
            sensitivity = min(1.0, 2 * t_common)
            error_fraction = max(0.0, float(error_share(by_type[idx].sum(axis=0), own))) if t_common > 0 else np.nan
            return sensitivity, error_fraction

        trios = np.arange(len(common_inf))
        sens, f = rates(trios)
        rng = np.random.default_rng(0)
        boots = np.array([rates(rng.choice(trios, size=len(trios))) for _ in range(500)])
        s_low, s_high = np.nanpercentile(boots[:, 0], [2.5, 97.5])
        f_low, f_high = np.nanpercentile(boots[:, 1], [2.5, 97.5])
        scale = ctx.singletons_per_mb
        details = {
            "t_common": float(common_tx.sum() / common_inf.sum()),
            "t_singleton": float(rare_tx.sum() / rare_inf.sum()),
            "error_fraction": float(f),
            "per_trio_common": np.round(common_tx / np.maximum(1, common_inf), 4).tolist(),
            "per_trio_singleton": np.round(rare_tx / np.maximum(1, rare_inf), 4).tolist(),
            "per_trio_n_singleton": rare_inf.tolist(),
        }
        if missing_as != MISSING_AS_UNKNOWN:
            c = ctx.counters
            details["by_class"] = by_class(c.tx_by_class)
            details["by_fraction"] = by_fraction(c.tx_fraction) if c.tx_fraction.any() else []
            details["fixed_size"] = None
            if c.tx_carriers.any() and ctx.autosome_mb > 0:
                details["fixed_size"] = at_fixed_size(
                    c.tx_carriers, c.tx_by_class[:, :, 2:], c.total_carrier_hist(), ctx.autosome_mb, FIXED_SIZE
                )
            details.update(inherited(ctx.counters, common_tx.sum() / max(1, common_inf.sum()),
                                      rare_tx.sum() / max(1, rare_inf.sum())))
        note = ("Model-free, but needs trios. A missed het in the 'hom-ref' parent "
                "slightly inflates the common transmission rate.")
        if missing_as == MISSING_AS_REF:
            note += " Merged input: unknown genotypes read as hom-ref (one end of a range)."
        elif missing_as == MISSING_AS_UNKNOWN:
            note += " Merged input: unknown genotypes kept unknown (one end of a range)."
        return [
            Estimate(self.name, Quantity.FP_PER_MB, f * scale, float(f_low) * scale,
                     float(f_high) * scale, int(rare_inf.sum()), self.demography, note, details,
                     missing_as=missing_as),
            Estimate(self.name, Quantity.SENSITIVITY, sens, float(s_low), float(s_high),
                     int(common_inf.sum()), self.demography, note, missing_as=missing_as),
        ]


def by_class(counts: np.ndarray) -> list[dict]:
    """Pooled transmission rates per class of site.

    Parameters
    ----------
    counts
        ``Counters.tx_by_class``, shape ``(n_trios, 3, 4)``: per trio and
        class, informative and transmitted singletons, then informative and
        transmitted common variants.

    Returns
    -------
    list of dict
        One row per class in :data:`~vcq.scan.counters.TX_CLASSES`:
        ``class``, ``singleton_informative``, ``t_singleton``,
        ``common_informative``, ``t_common`` and ``error_fraction``
        (``1 - t_singleton / t_common``, at least 0; ``None`` where a rate
        has no informative sites).
    """
    rows = []
    for k, name in enumerate(TX_CLASSES):
        rare_inf, rare_tx, common_inf, common_tx = (int(x) for x in counts[:, k].sum(axis=0))
        t_single = rare_tx / rare_inf if rare_inf else None
        t_common = common_tx / common_inf if common_inf else None
        error = None
        if t_single is not None and t_common:
            error = 1 - min(1.0, t_single / t_common)
        rows.append({
            "class": name,
            "singleton_informative": rare_inf,
            "t_singleton": t_single,
            "common_informative": common_inf,
            "t_common": t_common,
            "error_fraction": error,
        })
    return rows


def inherited(c, t_common: float, t_singleton: float) -> dict:
    """Transmission of singletons a parent inherited, and the error fraction against it.

    Parameters
    ----------
    c
        Counters with ``inherited_inf`` and ``inherited_tx`` (per trio).
    t_common, t_singleton
        Pooled transmission rates of common variants and of carriers' own
        singletons.

    Returns
    -------
    dict
        ``n_inherited`` (informative inherited singletons), ``t_inherited``
        (``None`` without any) and ``error_fraction_vs_inherited``
        (``1 - t_singleton / t_inherited``, at least 0; ``None`` without
        any). Comparing with variants of the same frequency cancels any
        difference in how well children's rare and common variants are
        called; it needs trios whose parent is not a founder.
    """
    n = int(c.inherited_inf.sum())
    if n == 0:
        return {"n_inherited": 0, "t_inherited": None, "error_fraction_vs_inherited": None}
    t = float(c.inherited_tx.sum() / n)
    return {
        "n_inherited": n,
        "t_inherited": t,
        "error_fraction_vs_inherited": float(1 - min(1.0, t_singleton / t)) if t > 0 else None,
    }
