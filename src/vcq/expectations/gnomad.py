"""Expectations projected from gnomAD allele and genotype counts.

gnomAD publishes, per site and per genetic-ancestry group, the allele count
(AC), the allele number (AN) and the number of homozygotes (nhomalt). From
those three numbers this module derives what an error-free cohort of ``n``
unrelated people with a given ancestry mix should look like:

* the carrier spectrum (sites per Mb with exactly ``k`` carriers),
* the discovery curve (variable sites per Mb as ``n`` grows),
* heterozygous and homozygous genotypes per sample per Mb,
* the share of a person's variants that gnomAD has never seen.

No demographic model is assumed. A new random sample of ``n`` people from a
population has the same distribution as ``n`` people subsampled from a panel
drawn from that population, so the panel's own history is the model. The
projection uses the binomial limit of that subsampling, which is accurate to
a relative error of about ``n / panel size``; ``max_n`` enforces a 2% bound.

A cohort drawn from several groups is handled per site, not per group: the
carriers among ``n_g`` people from each group are binomial with that group's
carrier frequency, and the cohort's carrier count is their sum. Sites are
therefore stored by their joint carrier frequency across groups.

A bundle keeps per-group sums, not a weighted total, so the ancestry mix can
be set after it is built: :meth:`GnomadProvider.with_weights` re-weights it,
and :func:`ancestry_mix` turns vcq's ancestry labels into those weights.

:class:`GnomadProvider` implements :class:`vcq.expectations.base.ExpectationProvider`,
so every estimator that accepts a bundle (for example ``rarefaction``) works
with it unchanged. See docs/expectations/gnomad.md.
"""

from __future__ import annotations

import hashlib
import json
import os
from collections.abc import Iterable, Mapping
from dataclasses import dataclass, replace
from functools import cached_property

import numpy as np
from scipy.signal import fftconvolve

from vcq.config import core_name
from vcq.expectations.base import difficult_meta, territory_meta
from vcq.expectations.known import KeyLookup, KnownVariants, VariantLookup
from vcq.expectations.variant_index import FILTERED as FILTERED_STATUS
from vcq.expectations.variant_index import MARGIN, PASS, IndexBuilder, VariantIndex
from vcq.scan.difficult import DifficultRegions
from vcq.scan.tallies import bin_width, flat_index, lookup
from vcq.scan.territory import Territory
from vcq.stats.binomial import binom_pmf

BUNDLE_VERSION = 10
LOADABLE_VERSIONS = (2, 3, 4, 5, 6, 7, 8, 9, 10)
BUNDLE_KIND = "gnomad"

#: Carrier-frequency grid: log-spaced, 30 bins per decade from 1e-7 to 1.
#: Bin -1 means "no carriers in this group".
BINS_PER_DECADE = 30
LOG10_FLOOR = -7.0
N_BINS = int(-LOG10_FLOOR * BINS_PER_DECADE) + 1

#: Cells convolved at a time in :meth:`GnomadProvider.carrier_spectrum`.
CHUNK = 2048

#: Each group's carrier count is computed up to mean + TAIL_SD standard
#: deviations + TAIL_SD (at most n). The mass dropped is far below double
#: precision, and rare cells, most of an exome bundle, need a few terms
#: instead of n + 1.
TAIL_SD = 12.0

#: Largest cohort size as a fraction of the smallest contributing panel.
MAX_N_FRACTION = 0.02

#: Standard deviation, over the 22 autosomes, of the log ratio between a
#: chromosome's relative density of all PASS sites (mostly rare) and of
#: non-reference calls (mostly common), gnomAD v4.1 genomes outside difficult
#: regions: 0.044 (afr) to 0.048 (nfe). It is the error of scaling a rare-variant
#: total by the density of calls (docs/decisions/0040).
CONTIG_SD = 0.048

#: Key under which a site's all-of-gnomAD counts are passed (optional).
TOTAL = "total"

#: Key under which a site's ``(chrom, pos, ref, alt)`` is passed (optional).
VARIANT = "variant"

#: Key marking a variant that failed gnomAD's filters: known, but not in the spectrum.
FILTERED = "filtered"

#: Files of a version 10 bundle, inside its folder (docs/decisions/0031).
BUNDLE_JSON = "bundle.json"
CORE_FILE = "core.npz"
SITES_DIR = "sites"

#: Suffix of the file, next to a version 4-9 bundle's JSON, that holds its variant keys.
VARIANTS_SUFFIX = ".variants.npy"

#: Suffix of the file that holds the keys of variants that failed gnomAD's filters.
FILTERED_SUFFIX = ".filtered.npy"

#: Suffix of the file that holds the bundle's occupied 10 bp bins.
OCCUPANCY_SUFFIX = ".occupancy.npz"

#: Width in bp of the bins that record where gnomAD has any record (version 9).
OCCUPANCY_BIN = 10

#: How far past the territory, in bp, a bundle build reads sites for
#: occupancy only, so a site near a target's edge can still be compared
#: with gnomAD's neighbourhood.
OCCUPANCY_MARGIN = 200

#: Unordered ``{ref, alt}`` pairs of transition SNVs.
TRANSITIONS = (frozenset("AG"), frozenset("CT"))

#: Width of the bins in which a bundle keeps expected genotypes per position
#: (``sums["by_window"]``); a run's window must be a multiple of it.
WINDOW_BIN = 100_000

#: One site: group name to ``(AC, AN, nhomalt)``.
SiteCounts = Mapping[str, tuple[int, int, int]]

#: vcq ancestry label to gnomAD group (docs/design/popgen-expectations.md).
#: The EUR label includes Finnish samples, which gnomAD keeps apart (fin).
LABEL_TO_GROUP = {"AFR": "afr", "EAS": "eas", "SAS": "sas", "EUR": "nfe"}

#: Labels no single gnomAD group describes: AMR is admixed, UNKNOWN is a
#: low-confidence call. Their samples are left out of the fit and counted.
NOT_COVERED = ("AMR", "UNKNOWN")


def frequency_bins(q: np.ndarray) -> tuple[int, ...]:
    """Grid bin of each group's carrier frequency; -1 where it is zero."""
    with np.errstate(divide="ignore"):
        position = np.floor((np.log10(q) - LOG10_FLOOR) * BINS_PER_DECADE)
    return tuple(np.where(q > 0, np.clip(position, 0, N_BINS - 1), -1).astype(int).tolist())


def allocate(n: int, weights: np.ndarray) -> np.ndarray:
    """Split ``n`` people across groups in proportion to ``weights``.

    Uses the largest-remainder rule so the parts are integers that sum to ``n``.
    """
    exact = n * weights
    parts = np.floor(exact).astype(int)
    order = np.argsort(-(exact - parts), kind="stable")
    parts[order[: n - parts.sum()]] += 1
    return parts


@dataclass
class GnomadProvider:
    """Expectations for a cohort drawn from gnomAD groups in a given mix.

    Attributes
    ----------
    groups
        gnomAD group names, shape ``(groups,)``.
    cells_per_mb
        Sites per Mb in each occupied cell of the joint frequency grid,
        shape ``(cells,)``.
    q
        Mean carrier frequency of each cell's sites in each group, shape
        ``(cells, groups)``. Carrier frequency is the chance that one random
        person from the group carries the alternate allele:
        ``(AC - nhomalt) / (AN / 2)``.
    weights
        Fraction of the cohort drawn from each group, shape ``(groups,)``;
        a group may have weight zero.
    sums
        Per-group sums over sites, divided by the callable length, from
        which every genotype expectation is derived for any weights (with
        difficult regions, over the main slice: sites and bases outside
        them):
        ``het``, ``homalt``, ``p`` (allele frequency), shape ``(groups,)``;
        ``pp`` (products of allele frequencies), shape ``(groups, groups)``;
        ``private`` (panel singletons carried in each group, not per Mb) and
        ``people`` (mean genotyped people), shape ``(groups,)``. With
        difficult regions (version 8), ``by_region`` (summed carrier
        frequencies per region, shape ``(regions, groups)``),
        ``by_region_interval`` and ``by_region_bin`` (the same per interval
        and per bin, keyed by ``meta``); see :meth:`nonref_by_region`.
    meta
        Provenance: weights, panel sizes, callable length, bundle version.
        ``has_total`` says whether all-of-gnomAD counts were supplied;
        ``n_variants`` and ``variants_file`` describe ``known``.
    known
        Every variant the panel holds in the territory, PASS or filtered
        (:class:`vcq.expectations.known.KnownVariants`), so a run can mark its
        own variants as in gnomAD or novel. ``None`` for bundles built without
        variant positions (versions 2 and 3).
    filtered
        The subset of ``known`` that failed gnomAD's filters, so a run can
        split its calls into gnomAD PASS, gnomAD-filtered and absent sites
        per chromosome. ``None`` for bundles built before version 6.
    occupancy
        Core contig name (``"1"``, ``"X"``) to the sorted, unique ``uint32``
        indexes of the :data:`OCCUPANCY_BIN` bp bins holding at least one
        gnomAD record (PASS or filtered), bin ``(pos - 1) // OCCUPANCY_BIN``,
        over the territory widened by ``meta["occupancy_margin"]`` bp. See
        :meth:`gnomad_within`. Version 9 only: earlier bundles have none,
        and version 10 reads occupancy from ``index``.
    cells_ti_per_mb, cells_tv_per_mb
        Transition and transversion SNV sites per Mb in each cell, aligned
        with ``cells_per_mb`` (the same main-slice sites as the spectrum;
        indels are in neither), shape ``(cells,)``. See
        :meth:`singleton_ti_fraction`. ``None`` before version 9.
    index
        Version 10: every variant the panel holds by position, with its
        status (PASS, filtered, or read in the margin for occupancy only),
        in place of ``known``, ``filtered`` and ``occupancy``
        (:class:`vcq.expectations.variant_index.VariantIndex`).
    scanned_mb
        Autosomal Mb a run scanned per core contig name, when that is only
        part of the bundle's genome (:meth:`with_scanned`); ``None`` for all
        of it. Never saved.
    """

    groups: tuple[str, ...]
    cells_per_mb: np.ndarray
    q: np.ndarray
    weights: np.ndarray
    sums: dict[str, np.ndarray]
    meta: dict
    known: KnownVariants | None = None
    filtered: KnownVariants | None = None
    occupancy: dict[str, np.ndarray] | None = None
    cells_ti_per_mb: np.ndarray | None = None
    cells_tv_per_mb: np.ndarray | None = None
    index: VariantIndex | None = None
    scanned_mb: dict[str, float] | None = None

    # -------------------------------------------------- ExpectationProvider
    @property
    def max_n(self) -> int:
        used = self.weights > 0
        return int((MAX_N_FRACTION * self.sums["people"][used] / self.weights[used]).min())

    def carrier_spectrum(self, n: int, miss: float = 0.0, density: np.ndarray | None = None) -> np.ndarray:
        """Expected sites per Mb by number of carriers among ``n`` people.

        Parameters
        ----------
        n
            Number of unrelated people, split across groups by ``weights``
            (see :func:`allocate`).
        miss
            Probability that each true non-reference genotype is missed.
        density
            Sites per Mb in each cell, shape ``(cells,)``, in place of
            ``cells_per_mb`` (for example ``cells_ti_per_mb``, to project
            transitions only).

        Returns
        -------
        Array of length ``n + 1``; entry ``k`` is the density of sites with
        exactly ``k`` called carriers. Entry 0 holds sites that exist in the
        panel but are invariant in the cohort.
        """
        density = self.cells_per_mb if density is None else density
        parts = allocate(n, self.weights)
        out = np.zeros(n + 1)
        # Cells sorted by their largest carrier frequency, so each chunk's
        # carrier counts can be cut off at a similar, mostly small, width.
        order = np.argsort(self.q.max(axis=1), kind="stable")
        for start in range(0, len(order), CHUNK):
            rows = order[start : start + CHUNK]
            pmf = np.ones((len(rows), 1))
            for g, n_g in enumerate(parts):
                if n_g == 0:
                    continue
                p = self.q[rows, g] * (1.0 - miss)
                mean = n_g * p
                top = float((mean + TAIL_SD * np.sqrt(mean * (1.0 - p)) + TAIL_SD).max())
                k = np.arange(min(n_g, int(np.ceil(top))) + 1)[None, :]
                group = binom_pmf(k, n_g, p[:, None])
                pmf = group if pmf.shape[1] == 1 else fftconvolve(pmf, group, axes=1)
            out[: pmf.shape[1]] += density[rows] @ np.clip(pmf, 0.0, None)
        return out * self.territory_scale

    def singleton_ti_fraction(self, n: int) -> float | None:
        """Expected transition fraction of SNVs seen as singletons among ``n`` people.

        Each cell's transitions and transversions are weighted by its chance
        of exactly one carrier, the projection :meth:`carrier_spectrum` makes.

        Returns
        -------
        float or None
            Transitions over transitions plus transversions among expected
            singleton SNVs. ``None`` for bundles without transition
            densities (before version 9), or with no expected singleton SNV.
        """
        if self.cells_ti_per_mb is None or self.cells_tv_per_mb is None:
            return None
        ti = float(self.carrier_spectrum(n, density=self.cells_ti_per_mb)[1])
        tv = float(self.carrier_spectrum(n, density=self.cells_tv_per_mb)[1])
        return ti / (ti + tv) if ti + tv > 0 else None

    def gnomad_within(self, chrom: str, pos: np.ndarray, d: int) -> np.ndarray | None:
        """Whether gnomAD has a record within ``d`` bp of each position.

        Parameters
        ----------
        chrom
            Contig name, with or without ``chr``.
        pos
            1-based positions, shape ``(n,)``.
        d
            Distance in bp.

        Returns
        -------
        ndarray of bool or None
            Shape ``(n,)``; True where an occupied :data:`OCCUPANCY_BIN` bp
            bin overlaps ``[pos - d, pos + d]``, so a record up to
            ``OCCUPANCY_BIN - 1`` bp further away can count. ``None`` for
            bundles without occupancy (before version 9) and for a contig the
            bundle did not read (``meta["occupancy_contigs"]``, else
            ``meta["contigs"]``), so gnomAD having nothing there is never
            mistaken for gnomAD seeing nothing. All False on a contig it read
            that holds no record.
        """
        if not self.has_occupancy:
            return None
        core = core_name(chrom)
        covered = self.meta.get("occupancy_contigs", self.meta.get("contigs"))
        if covered is not None and core not in {core_name(c) for c in covered}:
            return None
        pos = np.asarray(pos, dtype=np.int64)
        if self.index is not None:
            return self.index.within(core, pos, d)
        bins = self.occupancy.get(core)
        if bins is None or len(bins) == 0:
            return np.zeros(pos.shape, dtype=bool)
        lo = (np.maximum(pos - d, 1) - 1) // OCCUPANCY_BIN
        hi = (pos + d - 1) // OCCUPANCY_BIN
        return np.searchsorted(bins, lo, side="left") < np.searchsorted(bins, hi, side="right")

    @property
    def has_occupancy(self) -> bool:
        """Whether :meth:`gnomad_within` can answer (version 9 bins or a version 10 index)."""
        return self.occupancy is not None or self.index is not None

    def variant_lookup(self) -> VariantLookup | None:
        """What a scan asks of the panel's variants; ``None`` for bundles without positions."""
        if self.index is not None:
            return self.index
        if self.known is not None:
            return KeyLookup(self.known, self.filtered)
        return None

    def n_known(self) -> int:
        """Number of variants recorded as known (PASS or filtered); 0 without positions."""
        if self.index is not None:
            return len(self.index)
        return len(self.known) if self.known is not None else 0

    def sites_per_mb(self, n: np.ndarray, miss: float = 0.0) -> np.ndarray:
        log_absent = np.log1p(-np.minimum(self.q * (1.0 - miss), 1 - 1e-12))  # (cells, groups)
        return self.territory_scale * np.array(
            [
                float((self.cells_per_mb * -np.expm1(log_absent @ allocate(int(m), self.weights))).sum())
                for m in np.atleast_1d(n)
            ]
        )

    def nonref_per_mb(self) -> float:
        return self._pooled_nonref_per_mb * self.territory_scale

    @cached_property
    def _pooled_nonref_per_mb(self) -> float:
        """Non-reference genotypes per person per Mb over the bundle's whole genome."""
        return float(self.cells_per_mb @ (self.q @ self.weights))

    # ------------------------------------------------------ part of a genome
    def with_scanned(self, contig_mb: Mapping[str, float]) -> "GnomadProvider":
        """The same bundle for a run that scanned only some of its autosomes.

        The frequency grid is pooled over the genome, and chromosomes differ
        in density (gnomAD's chr22 holds 0.80 to 0.83 of the genome's calls
        per person per Mb), so every expected total is multiplied by
        :attr:`territory_scale` (docs/decisions/0040). The shape is not
        changed: the bundle has no grid per chromosome.

        Parameters
        ----------
        contig_mb
            Core contig name (``"22"``) to the Mb scanned. Contigs without
            sums in the bundle are ignored.

        Returns
        -------
        GnomadProvider
            Unscaled when every contig of the bundle was scanned, none was,
            or the bundle has no per-contig sums (before version 5).
        """
        # X has sums only for its pseudoautosomal sites, and is no part of the autosomal total.
        names = [c for c in self.meta.get("by_contig_names", []) if c != "X"] if "by_contig" in self.sums else []
        scanned = {c: float(contig_mb[c]) for c in names if contig_mb.get(c, 0.0) > 0}
        return replace(self, scanned_mb=scanned if 0 < len(scanned) < len(names) else None)

    @property
    def partial_genome(self) -> bool:
        """Whether the expectation is scaled to some of the bundle's contigs."""
        return self.scanned_mb is not None

    @cached_property
    def territory_scale(self) -> float:
        """Calls per person per Mb on the scanned contigs over the whole genome's, for these weights."""
        if self.scanned_mb is None:
            return 1.0
        by_contig = self.nonref_per_mb_by_contig()
        total = sum(self.scanned_mb.values())
        return sum(mb * by_contig[c] for c, mb in self.scanned_mb.items()) / total / self._pooled_nonref_per_mb

    @property
    def territory_scale_sd(self) -> float:
        """Relative standard error of :attr:`territory_scale`; 0 for a whole genome.

        :data:`CONTIG_SD` averaged over the scanned contigs by length, less
        the share of the genome they are: scanning all of it leaves no error.
        """
        if self.scanned_mb is None:
            return 0.0
        mb = np.array(list(self.scanned_mb.values()))
        unseen = max(0.0, 1.0 - mb.sum() / float(self.meta["callable_mb"]))
        return float(CONTIG_SD * np.sqrt(((mb / mb.sum()) ** 2).sum() * unseen))

    def nonref_per_mb_by_contig(self, group: str | None = None) -> dict[str, float] | None:
        """Expected non-reference genotypes per sample per Mb on each contig.

        Parameters
        ----------
        group
            A gnomAD group the bundle holds; ``None`` uses the bundle's
            weights (the run's ancestry mix).

        Returns
        -------
        dict or None
            Core contig name (``"1"``, ``"X"``) to density over the bundle's
            territory on that contig. ``None`` for bundles built before
            version 5, which keep no per-contig sums (docs/decisions/0022).
        """
        if "by_contig" not in self.sums:
            return None
        w = self._group_weights(group)
        by_contig = self.sums["by_contig"].reshape(-1, len(self.groups)) @ w
        return dict(zip(self.meta["by_contig_names"], by_contig.tolist()))

    def _group_weights(self, group: str | None) -> np.ndarray:
        """The bundle's weights, or one-hot on ``group``; shape ``(groups,)``."""
        if group is None:
            return self.weights
        w = (np.array(self.groups) == group).astype(float)
        if not w.any():
            raise ValueError(f"the bundle has no group {group!r}; it has {list(self.groups)}")
        return w

    def nonref_by_region(self, group: str | None = None) -> dict | None:
        """Expected non-reference genotypes per person in each difficult region.

        Parameters
        ----------
        group
            A gnomAD group the bundle holds; ``None`` uses the bundle's weights.

        Returns
        -------
        dict or None
            ``regions``: region key to the expected number of non-reference
            genotypes one person carries at the bundle's PASS sites in it;
            ``intervals``: ``(region key, flat interval index)`` to the same
            (:func:`vcq.scan.tallies.interval_spans` order); ``bins``:
            ``(region key, core contig name, bin)`` to the same, with bin
            ``(pos - 1) // bin_width(region)``. Bin contigs carry no ``chr``,
            so a run maps its scan bin keys through
            :func:`vcq.scan.tallies.bundle_bin_key`. Not per Mb. ``None`` for a bundle
            built without difficult regions.
        """
        if self.meta.get("difficult") is None or "by_region" not in self.sums:
            return None
        w = self._group_weights(group)
        k = len(self.groups)
        keys = [r["key"] for r in self.meta["difficult"]["regions"]]

        def per_key(name: str) -> list[float]:
            return (self.sums[name].reshape(-1, k) @ w).tolist() if name in self.sums else []

        return {
            "regions": dict(zip(keys, per_key("by_region"))),
            "intervals": {
                (key, int(i)): v
                for (key, i), v in zip(self.meta.get("by_region_interval_keys", []), per_key("by_region_interval"))
            },
            "bins": {
                (key, contig, int(b)): v
                for (key, contig, b), v in zip(self.meta.get("by_region_bin_keys", []), per_key("by_region_bin"))
            },
        }

    def nonref_by_window(self, window: int) -> dict[tuple[str, int], float] | None:
        """Expected non-reference genotypes per person in each window, for the bundle's weights.

        Parameters
        ----------
        window
            The run's window size in bp; a multiple of :data:`WINDOW_BIN`.

        Returns
        -------
        dict or None
            ``(core contig name, window index)`` to the expected number of
            non-reference genotypes one person carries at the bundle's PASS
            sites in that window (over the bundle's territory, so an exome
            window counts its targets only; with difficult regions, its
            main bases only). ``None`` for bundles built
            before version 7, or when ``window`` is not a multiple of the
            bundle's bin (docs/decisions/0023).
        """
        if "by_window" not in self.sums or window % self.meta["window_bin"]:
            return None
        per_bin = self.sums["by_window"].reshape(-1, len(self.groups)) @ self.weights
        step = window // self.meta["window_bin"]
        out: dict[tuple[str, int], float] = {}
        for (core, b), value in zip(self.meta["by_window_keys"], per_bin.tolist()):
            key = (core, int(b) // step)
            out[key] = out.get(key, 0.0) + value
        return out

    # ------------------------------------------------------------- genotypes
    @property
    def genotypes(self) -> dict[str, float]:
        """Per sample per Mb under the current weights.

        ``het`` and ``homalt`` from gnomAD genotype counts (a cohort of
        people who each belong to one group), ``het_admixed`` and
        ``homalt_admixed`` under random mating at the mixed allele frequency
        (a cohort of people who each carry the mix), and ``wahlund``, the
        heterozygote deficit expected from pooling groups.
        """
        w, s = self.weights, self.sums
        het_admixed = 2.0 * float(w @ s["p"]) - 2.0 * float(w @ s["pp"] @ w)
        het_within = 2.0 * float(w @ (s["p"] - np.diag(s["pp"])))
        return {
            "het": float(w @ s["het"]),
            "homalt": float(w @ s["homalt"]),
            "het_admixed": het_admixed,
            "homalt_admixed": float(w @ s["pp"] @ w),
            "wahlund": het_admixed - het_within,
        }

    def genotypes_by_group(self) -> dict[str, dict[str, float]]:
        """Expected ``het`` and ``homalt`` per sample per Mb for one person of each group."""
        return {
            g: {"het": float(self.sums["het"][i]), "homalt": float(self.sums["homalt"][i])}
            for i, g in enumerate(self.groups)
        }

    @property
    def novel_per_mb(self) -> float | None:
        """Expected variants per sample per Mb absent from gnomAD, or ``None`` without totals.

        Leave-one-out (Good-Turing): the variants a new person carries that
        the panel lacks are as numerous as the variants private to one panel
        member of the same group.
        """
        if not self.meta.get("has_total"):
            return None
        s = self.sums
        return float(self.weights @ (s["private"] / s["people"])) / self.meta["callable_mb"]

    # --------------------------------------------------------------- weights
    def with_weights(self, weights: Mapping[str, float]) -> "GnomadProvider":
        """The same bundle for another ancestry mix.

        Parameters
        ----------
        weights
            Group name to fraction of the cohort; normalized to sum to one.
            Groups left out get weight zero.

        Raises
        ------
        ValueError
            If a weight names a group the bundle lacks, or none is positive.
        """
        unknown = sorted(set(weights) - set(self.groups))
        if unknown:
            raise ValueError(f"the bundle has no group {unknown}; it has {list(self.groups)}")
        w = np.array([float(weights.get(g, 0.0)) for g in self.groups])
        if not np.isfinite(w).all() or (w < 0).any() or w.sum() <= 0:
            raise ValueError("weights must name at least one group with a positive weight")
        w = w / w.sum()
        meta = {**self.meta, "weights": dict(zip(self.groups, w.tolist()))}
        return replace(self, weights=w, meta=meta)

    # ----------------------------------------------------------------- files
    def save(self, path: str) -> None:
        """Write the bundle as a version 10 folder (docs/decisions/0031).

        ``path`` is the folder, created if needed::

            bundle.json      metadata, groups, the small sums, and a list of
                             every other file with its size and SHA-256
            core.npz         the frequency grid (cell site counts and mean
                             carrier frequencies) and the large sums
            sites/<c>.sites  every variant on contig <c>, by position
                             (:class:`vcq.expectations.variant_index.VariantIndex`)

        The grid is stored as integer site counts per cell (with
        ``callable_mb``) and ``float32`` mean carrier frequencies; the
        expected spectrum moves by about 1e-8 against ``float64``.

        Raises
        ------
        ValueError
            If ``path`` ends in ``.json`` (version 10 bundles are folders) or
            names an existing file, or the bundle holds version 4-9 key files
            (``known``) that cannot be rewritten by position.
        """
        if path.endswith(".json") or os.path.isfile(path):
            raise ValueError(f"{path}: a gnomAD bundle is now a folder; give a folder name, "
                             "for example gnomad.genomes.GRCh38.bundle/")
        if self.known is not None and self.index is None:
            raise ValueError("this bundle holds hashed variant keys (version 4-9); rebuild it "
                             "from gnomAD with 'vcq bundle gnomad' to save it as version 10")
        os.makedirs(path, exist_ok=True)
        mb = float(self.meta["callable_mb"])
        meta = {k: v for k, v in self.meta.items()
                if k not in ("variants_file", "filtered_file", "occupancy_file", "n_occupied_bins")}
        meta["bundle_version"] = BUNDLE_VERSION
        arrays = {
            "cell_sites": np.rint(self.cells_per_mb * mb).astype(np.uint32),
            "q": self.q.astype(np.float32),
        }
        if self.cells_ti_per_mb is not None and self.cells_tv_per_mb is not None:
            arrays["cell_ti"] = np.rint(self.cells_ti_per_mb * mb).astype(np.uint32)
            arrays["cell_tv"] = np.rint(self.cells_tv_per_mb * mb).astype(np.uint32)
        small = {}
        for key, value in self.sums.items():
            if key in _LARGE_SUMS:
                arrays[f"sums.{key}"] = np.asarray(value, dtype=float)
            else:
                small[key] = np.asarray(value).tolist()
        # np.savez appends .npz to a path without it; a handle keeps the name exact.
        with open(os.path.join(path, CORE_FILE), "wb") as handle:
            np.savez_compressed(handle, **arrays)
        files = [CORE_FILE]
        if self.index is not None:
            written = self.index.save(os.path.join(path, SITES_DIR))
            files += [f"{SITES_DIR}/{core}.sites" for core in written]
            counts = self.index.counts()
            meta.update(n_variants=counts["pass"] + counts["filtered"], n_filtered_variants=counts["filtered"],
                        n_margin_variants=counts["margin"], sites_dir=SITES_DIR)
        meta["files"] = {name: _file_record(os.path.join(path, name)) for name in files}
        data = {"meta": meta, "groups": list(self.groups), "sums": small}
        with open(os.path.join(path, BUNDLE_JSON), "w") as out:
            json.dump(data, out, indent=1)

    @classmethod
    def load(cls, path: str) -> "GnomadProvider":
        """Open a bundle: a version 10 folder (or its ``bundle.json``), or a version 2-9 JSON file."""
        if os.path.isdir(path):
            path = os.path.join(path, BUNDLE_JSON)
        with open(path) as handle:
            data = json.load(handle)
        meta = data["meta"]
        if meta.get("bundle_kind") != BUNDLE_KIND or meta.get("bundle_version") not in LOADABLE_VERSIONS:
            raise ValueError(f"{path}: not a gnomAD bundle of a loadable version {LOADABLE_VERSIONS}")
        groups = tuple(data["groups"])
        if meta["bundle_version"] >= 10:
            return cls._load_folder(os.path.dirname(os.path.abspath(path)), data, groups)
        known = _load_keys(path, meta, "variants_file", "n_variants")
        filtered = _load_keys(path, meta, "filtered_file", "n_filtered_variants")
        ti, tv = data.get("cells_ti_per_mb"), data.get("cells_tv_per_mb")
        return cls(
            groups,
            np.array(data["cells_per_mb"]),
            np.array(data["q"]).reshape(-1, len(groups)),
            np.array([meta["weights"][g] for g in groups]),
            {k: np.array(v) for k, v in data["sums"].items()},
            meta,
            known,
            filtered,
            _load_occupancy(path, meta),
            np.array(ti, dtype=float) if ti is not None else None,
            np.array(tv, dtype=float) if tv is not None else None,
        )

    @classmethod
    def _load_folder(cls, folder: str, data: dict, groups: tuple[str, ...]) -> "GnomadProvider":
        meta = data["meta"]
        for name, record in meta.get("files", {}).items():
            full = os.path.join(folder, name)
            if not os.path.exists(full):
                raise ValueError(f"{folder}: the bundle's file {name} is missing; keep the bundle's files together")
            if os.path.getsize(full) != record["bytes"]:
                raise ValueError(f"{full}: holds {os.path.getsize(full)} bytes, the bundle expects "
                                 f"{record['bytes']}; download it again")
        mb = float(meta["callable_mb"])
        with np.load(os.path.join(folder, CORE_FILE)) as core:
            arrays = {k: core[k] for k in core.files}
        sums = {k: np.array(v) for k, v in data["sums"].items()}
        sums.update({k[len("sums."):]: v for k, v in arrays.items() if k.startswith("sums.")})
        index = None
        if meta.get("sites_dir"):
            index = VariantIndex.load(os.path.join(folder, meta["sites_dir"]))
        per_mb = lambda key: arrays[key].astype(float) / mb if key in arrays else None  # noqa: E731
        return cls(
            groups,
            per_mb("cell_sites"),
            arrays["q"].astype(float).reshape(-1, len(groups)),
            np.array([meta["weights"][g] for g in groups]),
            sums,
            meta,
            cells_ti_per_mb=per_mb("cell_ti"),
            cells_tv_per_mb=per_mb("cell_tv"),
            index=index,
        )


#: Sums stored in ``core.npz`` rather than ``bundle.json``: one row per window, interval or bin.
_LARGE_SUMS = ("by_window", "by_region_interval", "by_region_bin")


def _file_record(path: str) -> dict:
    """Size and SHA-256 of a bundle file, so a download can be checked."""
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return {"bytes": os.path.getsize(path), "sha256": digest.hexdigest()}


def _load_occupancy(path: str, meta: dict) -> dict[str, np.ndarray] | None:
    """The occupied bins a bundle's metadata names under ``occupancy_file``."""
    if not meta.get("occupancy_file"):
        return None
    occupancy_path = os.path.join(os.path.dirname(os.path.abspath(path)), meta["occupancy_file"])
    if not os.path.exists(occupancy_path):
        raise ValueError(
            f"{path}: its occupancy bins {meta['occupancy_file']} are missing; "
            "keep the bundle's .npy and .npz files next to it"
        )
    with np.load(occupancy_path) as data:
        occupancy = {core: data[core].astype(np.uint32) for core in data.files}
    n = sum(len(b) for b in occupancy.values())
    if n != meta.get("n_occupied_bins"):
        raise ValueError(f"{occupancy_path}: holds {n} bins, the bundle expects {meta.get('n_occupied_bins')}")
    return occupancy


def _load_keys(path: str, meta: dict, file_key: str, count_key: str) -> KnownVariants | None:
    """The key file a bundle's metadata names under ``file_key``, checked against ``count_key``."""
    if not meta.get(file_key):
        return None
    keys_path = os.path.join(os.path.dirname(os.path.abspath(path)), meta[file_key])
    if not os.path.exists(keys_path):
        raise ValueError(f"{path}: its variant keys {meta[file_key]} are missing; "
                         "keep the bundle's .npy files next to it")
    keys = KnownVariants.load(keys_path)
    if len(keys) != meta.get(count_key):
        raise ValueError(f"{keys_path}: holds {len(keys)} variants, the bundle expects {meta.get(count_key)}")
    return keys


def ancestry_mix(labels: Iterable[str], groups: Iterable[str] | None = None) -> dict:
    """Cohort weights from ancestry labels, through :data:`LABEL_TO_GROUP`.

    Each covered label is one stratum, weighted by its share of the samples
    that are covered: ``w_g = n_g / n``. Labels in :data:`NOT_COVERED`, and
    labels whose group the bundle lacks, are left out and counted.

    Parameters
    ----------
    labels
        One ancestry label per sample that enters the spectrum.
    groups
        Groups the bundle holds; ``None`` accepts every mapped group.

    Returns
    -------
    dict
        ``weights`` (group to fraction, empty when nothing is covered),
        ``covered`` and ``not_covered`` (label to sample count), and
        ``label_to_group`` for the covered labels.
    """
    have = set(LABEL_TO_GROUP.values()) if groups is None else set(groups)
    covered: dict[str, int] = {}
    not_covered: dict[str, int] = {}
    for label in labels:
        group = LABEL_TO_GROUP.get(label)
        target = covered if group is not None and group in have else not_covered
        target[label] = target.get(label, 0) + 1
    n = sum(covered.values())
    return {
        "weights": {LABEL_TO_GROUP[k]: v / n for k, v in sorted(covered.items())} if n else {},
        "covered": dict(sorted(covered.items())),
        "not_covered": dict(sorted(not_covered.items())),
        "label_to_group": {k: LABEL_TO_GROUP[k] for k in sorted(covered)},
    }


def build_provider(
    sites: Iterable[SiteCounts],
    weights: Mapping[str, float],
    territory: Territory,
    min_people: int = 100,
    source: str = "",
    difficult: DifficultRegions | None = None,
    margin: int = 0,
) -> GnomadProvider:
    """Accumulate gnomAD site counts into a provider.

    Parameters
    ----------
    sites
        One mapping per biallelic PASS site: group name to
        ``(AC, AN, nhomalt)``. Include the key ``"total"`` with all-of-gnomAD
        counts to enable the novelty expectation, and ``"variant"`` with
        ``(chrom, pos, ref, alt)`` to record the site in ``known`` (every
        site is recorded, including those skipped for ``min_people``), as
        :func:`vcq.scan.reader.gnomad_sites` yields them. A site marked
        ``"filtered": True`` (a non-PASS variant) is only recorded in
        ``known`` and counted in ``meta["n_filtered"]``. So is a site on X
        outside the PAR (``meta["n_hemizygous_x"]``): the scan keeps those
        out of the carrier spectrum, and gnomAD's ``AN`` counts an XY person
        once there, so ``AN / 2`` is not the number of people.
    weights
        Group name to fraction of samples; normalized to sum to one. Every
        group named is kept in the bundle, including those with weight zero,
        so that :meth:`GnomadProvider.with_weights` can use them later. A
        bundle meant for ancestry-derived weights names all four of
        ``afr``, ``eas``, ``nfe`` and ``sas``.
    territory
        The regions ``sites`` were collected over, which the cohort VCF is
        scanned over too. Its autosomal Mb is the denominator; its assay and
        fingerprint are recorded so ``run`` can refuse a mismatched bundle.
    min_people
        Sites where any named group has fewer than this many genotyped
        people are skipped and counted in ``meta["n_skipped"]``.
    source
        Free-text provenance stored in the bundle.
    difficult
        Difficult regions to set aside, as a run does (the whole-genome set,
        not one restricted to some contigs). A site in them (by its
        ``"variant"``) is still recorded in ``known`` (and ``filtered``) but
        leaves every main sum: the spectrum, genotype and novelty sums,
        ``by_contig`` and ``by_window``, which divide by the territory less
        the regions. Its carrier frequencies go to ``by_region``,
        ``by_region_interval`` and ``by_region_bin`` instead
        (:meth:`GnomadProvider.nonref_by_region`). ``meta["difficult"]``
        records the regions (``None`` without them) so ``run`` can refuse a
        bundle that split differently.
    margin
        How far past ``territory``, in bp, ``sites`` were read (the build
        reads :data:`OCCUPANCY_MARGIN`). With ``margin > 0``, a site whose
        position lies outside ``territory`` only records occupancy: it
        enters no sum, spectrum cell, ``known`` or ``filtered`` set, and no
        count but ``meta["n_margin_sites"]``.

    Notes
    -----
    Every site read with a ``"variant"``, PASS or filtered, inside the
    territory or in the margin, goes into ``index`` with its status, which
    is also where :meth:`GnomadProvider.gnomad_within` looks. Each spectrum
    cell also counts its transition and transversion SNVs
    (``cells_ti_per_mb``, ``cells_tv_per_mb``). To build from parts in
    parallel, feed each part to a :class:`BundleAccumulator`, merge them in
    genomic order and call :meth:`BundleAccumulator.finish`; the result is
    the same as one pass.
    """
    acc = BundleAccumulator(list(weights), territory, min_people, difficult, margin)
    for site in sites:
        acc.add(site)
    return acc.finish(weights, source)


class BundleAccumulator:
    """The running sums of :func:`build_provider`, which add across parts of a panel.

    Every field is a sum over sites (or a list of variants), so
    accumulators filled from disjoint parts of the panel merge into the one
    a single pass would give (:meth:`merge`). They pickle, so parts can be
    filled in worker processes.

    Parameters
    ----------
    groups, territory, min_people, difficult, margin
        As for :func:`build_provider`; every part must use the same.
    """

    def __init__(self, groups: list[str], territory: Territory, min_people: int = 100,
                 difficult: DifficultRegions | None = None, margin: int = 0):
        self.groups = list(groups)
        self.territory = territory
        self.min_people = min_people
        self.difficult = difficult
        self.margin = margin
        k = len(self.groups)
        self.cells: dict[tuple[int, ...], list] = {}  # bins -> [sites, summed q per group, transitions, transversions]
        self.het, self.homalt, self.p_sum = np.zeros(k), np.zeros(k), np.zeros(k)
        self.pp = np.zeros((k, k))
        self.people_sum = np.zeros(k)
        self.private = np.zeros(k)
        self.n_used = self.n_skipped = self.n_filtered = self.n_hemizygous_x = 0
        self.n_difficult = self.n_margin = 0
        self.saw_total = False
        # Summed carrier frequency per contig and group: expected non-reference
        # genotypes per person on that contig (docs/decisions/0022).
        self.by_contig: dict[str, np.ndarray] = {}
        # The same per 100-kb bin, so a run can compare each window with gnomAD
        # (docs/decisions/0023).
        self.by_window: dict[tuple[str, int], np.ndarray] = {}
        # Per difficult region: summed carrier frequency, and the same per interval and bin.
        n_regions = len(difficult.regions) if difficult is not None else 0
        self.by_region = np.zeros((n_regions, k))
        self.by_interval: dict[tuple[int, int], np.ndarray] = {}
        self.by_bin: dict[tuple[int, str, int], np.ndarray] = {}
        self.index = IndexBuilder()
        self._setup()

    def _setup(self) -> None:
        """Lookups derived from the regions, rebuilt rather than pickled."""
        d = self.difficult
        self._union = d.union() if d is not None else None
        self._indexes = [flat_index(r) for r in d.regions] if d is not None else []
        self._widths = [bin_width(r) for r in d.regions] if d is not None else []

    def __getstate__(self) -> dict:
        return {k: v for k, v in self.__dict__.items() if k not in ("_union", "_indexes", "_widths")}

    def __setstate__(self, state: dict) -> None:
        self.__dict__.update(state)
        self._setup()

    def add(self, site: SiteCounts) -> None:
        """Count one site, as :func:`build_provider` documents."""
        territory, union, difficult = self.territory, self._union, self.difficult
        if VARIANT in site:
            chrom, pos = site[VARIANT][0], int(site[VARIANT][1])
            if self.margin > 0 and not territory.contains(chrom, pos):
                self.n_margin += 1
                self.index.add(*site[VARIANT], MARGIN)
                return
            self.index.add(*site[VARIANT], FILTERED_STATUS if site.get(FILTERED) else PASS)
        if site.get(FILTERED):
            self.n_filtered += 1
            return
        if VARIANT in site and territory.genome.is_hemizygous_x(*site[VARIANT][:2]):
            self.n_hemizygous_x += 1
            return
        counts = np.array([site[g] for g in self.groups], dtype=float)  # (groups, 3)
        ac, people, hom = counts[:, 0], counts[:, 1] / 2.0, counts[:, 2]
        if (people < self.min_people).any():
            self.n_skipped += 1
            return
        carriers = ac - hom
        q = carriers / people
        if union is not None and VARIANT in site and union.contains(*site[VARIANT][:2]):
            self.n_difficult += 1
            chrom, pos = site[VARIANT][0], int(site[VARIANT][1])
            for i in difficult.classify(chrom, pos):
                self.by_region[i] += q
                key = (i, lookup(self._indexes[i], chrom, pos))
                self.by_interval[key] = self.by_interval.get(key, 0.0) + q
                bin_key = (i, core_name(chrom), (pos - 1) // self._widths[i])
                self.by_bin[bin_key] = self.by_bin.get(bin_key, 0.0) + q
            return
        self.n_used += 1
        self.people_sum += people
        if TOTAL in site:
            self.saw_total = True
            total_ac, _, total_hom = site[TOTAL]
            if total_ac - total_hom == 1:
                # A panel singleton is private to the one person carrying it.
                self.private += carriers == 1
        if not (q > 0).any():
            return
        k = len(self.groups)
        if VARIANT in site:
            core = core_name(site[VARIANT][0])
            self.by_contig[core] = self.by_contig.get(core, np.zeros(k)) + q
            bin_key = (core, (int(site[VARIANT][1]) - 1) // WINDOW_BIN)
            self.by_window[bin_key] = self.by_window.get(bin_key, np.zeros(k)) + q
        p = ac / (2.0 * people)
        cell = self.cells.setdefault(frequency_bins(q), [0, np.zeros(k), 0, 0])
        cell[0] += 1
        cell[1] += q
        if VARIANT in site:
            ref, alt = str(site[VARIANT][2]).upper(), str(site[VARIANT][3]).upper()
            if len(ref) == 1 and len(alt) == 1 and ref in "ACGT" and alt in "ACGT":
                cell[2 if frozenset((ref, alt)) in TRANSITIONS else 3] += 1
        self.het += (ac - 2.0 * hom) / people
        self.homalt += hom / people
        self.p_sum += p
        self.pp += np.outer(p, p)

    def merge(self, other: "BundleAccumulator") -> None:
        """Add another part's sums. Merge parts in genomic order, so contig order is kept."""
        if other.groups != self.groups:
            raise ValueError("cannot merge bundle parts built for different groups")
        for key, (n, q, ti, tv) in other.cells.items():
            cell = self.cells.setdefault(key, [0, np.zeros(len(self.groups)), 0, 0])
            cell[0] += n
            cell[1] = cell[1] + q
            cell[2] += ti
            cell[3] += tv
        for name in ("het", "homalt", "p_sum", "pp", "people_sum", "private", "by_region"):
            setattr(self, name, getattr(self, name) + getattr(other, name))
        for name in ("n_used", "n_skipped", "n_filtered", "n_hemizygous_x", "n_difficult", "n_margin"):
            setattr(self, name, getattr(self, name) + getattr(other, name))
        self.saw_total = self.saw_total or other.saw_total
        for name in ("by_contig", "by_window", "by_interval", "by_bin"):
            mine = getattr(self, name)
            for key, value in getattr(other, name).items():
                mine[key] = mine[key] + value if key in mine else value
        self.index.merge(other.index)

    def finish(self, weights: Mapping[str, float], source: str = "") -> GnomadProvider:
        """The bundle: normalized sums, the grid, and the variant index."""
        territory, difficult = self.territory, self.difficult
        union = self._union
        main = territory.subtract(union) if union is not None else territory
        callable_mb = main.autosome_mb
        groups = self.groups
        w = np.array([weights[g] for g in groups], dtype=float)
        if not groups or not np.isfinite(w).all() or (w < 0).any() or w.sum() <= 0:
            raise ValueError("weights must name at least one group with a positive weight")
        w = w / w.sum()
        k = len(groups)
        if self.n_used == 0:
            raise ValueError("no usable sites: check group names, AN and min_people")
        mean_people = self.people_sum / self.n_used
        sums = {
            "het": self.het / callable_mb,
            "homalt": self.homalt / callable_mb,
            "p": self.p_sum / callable_mb,
            "pp": self.pp / callable_mb,
            "private": self.private,
            "people": mean_people,
        }
        cells = self.cells
        count = np.array([c[0] for c in cells.values()], dtype=float)
        q_mean = np.array([c[1] for c in cells.values()]).reshape(-1, k) / count[:, None]
        contig_mb = {core: float((iv[:, 1] - iv[:, 0] + 1).sum()) / 1e6 for core, iv in main.intervals.items()}
        contig_names = [c for c in self.by_contig if contig_mb.get(c, 0.0) > 0]
        if contig_names:
            sums["by_contig"] = np.array([self.by_contig[c] / contig_mb[c] for c in contig_names])
        window_keys = sorted(self.by_window, key=lambda kb: (kb[0], kb[1]))
        if window_keys:
            sums["by_window"] = np.array([self.by_window[kb] for kb in window_keys])
        region_keys = [r.key for r in difficult.regions] if difficult is not None else []
        interval_keys = sorted(self.by_interval)
        bin_keys = sorted(self.by_bin)
        if difficult is not None:
            sums["by_region"] = self.by_region
            if interval_keys:
                sums["by_region_interval"] = np.array([self.by_interval[x] for x in interval_keys])
            if bin_keys:
                sums["by_region_bin"] = np.array([self.by_bin[x] for x in bin_keys])
        meta = {
            "bundle_kind": BUNDLE_KIND,
            "bundle_version": BUNDLE_VERSION,
            "source": source,
            "weights": dict(zip(groups, w.tolist())),
            "panel_people": dict(zip(groups, mean_people.tolist())),
            "min_panel_people": float(mean_people.min()),
            "callable_mb": callable_mb,
            **territory_meta(territory),
            # Main bases: the denominator of every per-Mb sum.
            "territory_autosome_mb": callable_mb,
            "has_total": self.saw_total,
            "n_sites": self.n_used,
            "n_skipped": self.n_skipped,
            "n_filtered": self.n_filtered,
            "n_hemizygous_x": self.n_hemizygous_x,
            "n_cells": len(cells),
            "by_contig_names": contig_names,
            "window_bin": WINDOW_BIN,
            "by_window_keys": [[c, b] for c, b in window_keys],
            "difficult": difficult_meta(difficult),
            "n_difficult_sites": self.n_difficult,
            "by_region_interval_keys": [[region_keys[i], j] for i, j in interval_keys],
            "by_region_bin_keys": [[region_keys[i], c, b] for i, c, b in bin_keys],
            "occupancy_bin": OCCUPANCY_BIN,
            "occupancy_margin": self.margin,
            # The contigs occupancy was read on, so a contig outside them is unknown, not empty.
            "occupancy_contigs": sorted(territory.intervals),
            "n_margin_sites": self.n_margin,
        }
        index = self.index.finish()
        counts = index.counts()
        if counts["pass"] + counts["filtered"] + counts["margin"] == 0:
            index = None
        else:
            meta["n_variants"] = counts["pass"] + counts["filtered"]
            # Recorded even when zero, so a run knows the split is available.
            meta["n_filtered_variants"] = counts["filtered"]
        ti = np.array([c[2] for c in cells.values()], dtype=float) / callable_mb
        tv = np.array([c[3] for c in cells.values()], dtype=float) / callable_mb
        return GnomadProvider(tuple(groups), count / callable_mb, q_mean, w, sums, meta,
                              cells_ti_per_mb=ti, cells_tv_per_mb=tv, index=index)
