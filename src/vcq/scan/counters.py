"""Additive summary counters collected in one pass over a VCF.

Design rule: every field is a sum. Two ``Counters`` built from disjoint
parts of a VCF can be merged by addition, in any order, to give exactly the
counters of the whole file. That is what makes the scan parallel and keeps
memory independent of the number of sites
(see docs/decisions/0002-additive-counters.md).

Estimators read these counters and never see the VCF.
"""

from __future__ import annotations

from bisect import bisect_left, bisect_right
from dataclasses import dataclass, field

import numpy as np

from vcq.config import RunConfig
from vcq.scan.reader import HET, HOM_ALT, HOM_REF, MISSING, Site
from vcq.scan.sketch import Pedigree, families, sharing_background
from vcq.scan.tallies import RegionTallies, bin_width, flat_index, lookup

#: Frequency classes, defined over the unrelated set (founders without close relatives; decision 0033).
SINGLETON, RARE, COMMON = "singleton", "rare", "common"
CLASSES = (SINGLETON, RARE, COMMON)

#: Carrier-spectrum strata (``carrier_hist`` keys): every sample in the
#: spectrum set, and the subset whose ancestry a gnomAD bundle covers. The
#: other strata are ancestry labels (``"AFR"``, ...), from ``Pedigree.strata``.
ALL, COVERED = "all", "covered"

#: Rare-variant sharing: a site measures recall for a relative pair when at
#: least the first and at most the second fraction of the samples outside the
#: pair's family carry it. Rarer sites hold more missed and false genotypes,
#: so they read low and hide false calls (docs/decisions/0038).
SHARING_RARE_FLOOR, SHARING_RARE_FRACTION = 0.05, 0.20

#: Variant classes: the first member of the per-stratum axis (roadmap item 3).
SNV, INS, DEL, MNV = "snv", "ins", "del", "mnv"
VARIANT_CLASSES = (SNV, INS, DEL, MNV)

#: Transmission classes: biallelic SNVs, biallelic other variants, and
#: alleles that share their position with another record (a split
#: multi-allelic record, often lengths of one repeat).
TX_SNV, TX_INDEL, TX_SHARED = "snv", "indel", "shared_position"
TX_CLASSES = (TX_SNV, TX_INDEL, TX_SHARED)

#: Variant spectrum classes: the six pyrimidine-centred substitutions (a
#: G>T call is counted as C>A, its reverse complement), insertions,
#: deletions, and everything else (MNVs, symbolic or non-ACGT alleles).
SUBSTITUTIONS = ("C>A", "C>G", "C>T", "T>A", "T>C", "T>G")
SPECTRUM_CLASSES = (*SUBSTITUTIONS, "ins", "del", "other")
_COMPLEMENT = {"A": "T", "C": "G", "G": "C", "T": "A"}
_SPECTRUM_INDEX: dict[tuple[str, str], int] = {}
for _i, _name in enumerate(SUBSTITUTIONS):
    _r, _a = _name.split(">")
    _SPECTRUM_INDEX[(_r, _a)] = _SPECTRUM_INDEX[(_COMPLEMENT[_r], _COMPLEMENT[_a])] = _i


def spectrum_class(ref: str, alt: str) -> int:
    """Index of a biallelic variant in :data:`SPECTRUM_CLASSES`.

    Alleles are compared as written (upper-cased), as :func:`variant_class`
    does: an insertion has the longer ALT, a deletion the longer REF.
    """
    if len(ref) == 1 and len(alt) == 1:
        return _SPECTRUM_INDEX.get((ref.upper(), alt.upper()), 8)
    if len(ref) == len(alt) or alt.startswith("<") or alt == "*":
        return 8
    return 6 if len(alt) > len(ref) else 7


def variant_class(ref: str, alt: str) -> str:
    """Classify one biallelic site from its allele lengths.

    Alleles are compared as written, with no left-alignment or trimming.
    Equal-length alleles longer than one base are multi-nucleotide variants
    (``MNV``), not yet split into their constituent substitutions.

    Parameters
    ----------
    ref, alt
        Reference and single alternate allele.

    Returns
    -------
    str
        One of :data:`SNV`, :data:`INS`, :data:`DEL`, or :data:`MNV`.
    """
    if len(ref) == 1 and len(alt) == 1:
        return SNV
    if len(alt) > len(ref):
        return INS
    if len(alt) < len(ref):
        return DEL
    return MNV


#: Bases either side of a control within which its sample's calls are kept,
#: so a variant written another way (shifted in a repeat, split or merged)
#: can still be matched to it (docs/decisions/0024).
CONTROL_FLANK = 100

#: ``(chrom, pos, ref, alt, carriers, hom_ref, het, hom_alt, het_alt_reads,
#: het_total_reads)`` for one gnomAD-absent site (see ``Counters.novel_sites``).
NovelSite = tuple[str, int, str, str, int, int, int, int, int, int]


#: Unrelated samples that ``transmission``'s size-independent rate describes
#: (docs/decisions/0038): cohorts of different sizes are compared at this one.
FIXED_SIZE = 500

#: Bins of the het parent's share of reads with the allele, and the fewest
#: reads the parent needs to be binned.
FRACTION_EDGES, MIN_FRACTION_DEPTH = (0.0, 0.2, 0.3, 0.4, 0.5, 0.6, 1.0), 15


def carrier_bins(n_unrelated: int) -> int:
    """Carrier counts ``tx_carriers`` keeps, from 1; 0 for a cohort under :data:`FIXED_SIZE`.

    An allele ``k`` of ``N`` people carry is a singleton among
    :data:`FIXED_SIZE` of them with probability about ``exp(-k FIXED_SIZE /
    N)``, below 1e-5 past the last count kept.
    """
    if n_unrelated < FIXED_SIZE:
        return 0
    return min(n_unrelated, int(np.ceil(12 * n_unrelated / FIXED_SIZE)))


def _site_type(site: Site) -> int:
    """Index of a site's type in :data:`TX_CLASSES`."""
    return TX_CLASSES.index(TX_SHARED if site.shares_position else (TX_SNV if site.is_snv else TX_INDEL))


@dataclass
class ControlSet:
    """Positive-control variants: known to be present in specific samples.

    Attributes
    ----------
    rows
        One dict per control with keys ``sample``, ``chrom``, ``pos``,
        ``ref``, ``alt``, and optional ``source``.
    index
        Site key ``(chrom, pos, ref, alt)`` to a list of
        ``(control_number, sample_index)``.
    sequence
        Control number to ``(start, bases)``: the reference around it
        (:func:`window`), read from ``--reference`` after the scan. Empty
        without a reference; then controls match by exact alleles only.
    """

    rows: list[dict]
    index: dict[tuple, list[tuple[int, int]]]
    sequence: dict[int, tuple[int, str]] = field(default_factory=dict)

    def __post_init__(self) -> None:
        # Per contig, each control's window sorted by start, for nearby().
        spans: dict[str, list[tuple[int, int, int, int]]] = {}
        for hits in self.index.values():
            for number, s in hits:
                row = self.rows[number]
                lo, hi = window(row)
                spans.setdefault(row["chrom"], []).append((lo, hi, number, s))
        self._near = {chrom: sorted(v) for chrom, v in spans.items()}
        self._starts = {chrom: [w[0] for w in v] for chrom, v in self._near.items()}
        self._widest = max((hi - lo for v in self._near.values() for lo, hi, _, _ in v), default=0)

    @classmethod
    def from_rows(cls, rows: list[dict], samples: list[str]) -> "ControlSet":
        """Index control rows (``pos`` already an int) against VCF sample order.

        Controls naming a sample that is not in the VCF are kept and later
        reported as ``sample absent``.
        """
        where = {s: i for i, s in enumerate(samples)}
        index: dict[tuple, list[tuple[int, int]]] = {}
        for number, row in enumerate(rows):
            if row["sample"] in where:
                key = (row["chrom"], row["pos"], row["ref"], row["alt"])
                index.setdefault(key, []).append((number, where[row["sample"]]))
        return cls(rows=rows, index=index)

    @classmethod
    def from_tsv(cls, path: str, samples: list[str]) -> "ControlSet":
        """Read a tab-separated file with a header row.

        Required columns: ``sample``, ``chrom``, ``pos``, ``ref``, ``alt``.
        """
        rows: list[dict] = []
        with open(path) as handle:
            header = handle.readline().rstrip("\n").split("\t")
            for line in handle:
                if not line.strip():
                    continue
                row = dict(zip(header, line.rstrip("\n").split("\t")))
                row["pos"] = int(row["pos"])
                rows.append(row)
        return cls.from_rows(rows, samples)

    def nearby(self, chrom: str, pos: int, ref_len: int) -> list[tuple[int, int]]:
        """``(control_number, sample_index)`` of controls whose window holds a record.

        A record counts when its whole REF span lies inside the window.
        """
        starts = self._starts.get(chrom)
        if not starts:
            return []
        end = pos + ref_len - 1
        first = bisect_left(starts, pos - self._widest)
        last = bisect_right(starts, pos)
        return [(number, s) for lo, hi, number, s in self._near[chrom][first:last] if lo <= pos and end <= hi]


def window(row: dict) -> tuple[int, int]:
    """1-based inclusive span of reference kept around a control."""
    return row["pos"] - CONTROL_FLANK, row["pos"] + len(row["ref"]) - 1 + CONTROL_FLANK


@dataclass
class Counters:
    """Everything the estimators need, as mergeable sums.

    Per-sample arrays have one entry per sample in VCF order. "Autosomal"
    here means every contig that is not the non-PAR X chromosome.

    Attributes
    ----------
    het, homalt, missing
        Autosomal genotype counts per sample, as written in the file
        (``missing`` counts ``./.`` even in merged input).
    homref, homref_nodepth
        Autosomal ``0/0`` genotypes per sample, and those among them with no
        read depth (AD missing or zero; counted only when the file has AD).
        With ``missing`` they tell joint from merged input
        (:mod:`vcq.scan.input_type`).
    ti, tv
        Transition and transversion counts among each sample's non-reference
        SNV genotypes.
    single, single_ti, single_tv
        Per sample: singleton sites of the unrelated set it carries, and their
        Ti and Tv (zero outside the set; decision 0033).
    x_het, x_homalt
        Genotype counts on the non-PAR X (hets are impossible in males).
    novel
        Per sample: autosomal non-reference genotypes at variants absent
        from ``RunConfig.known`` (zero without it).
    common_ab, single_ab, x_ab
        Allele-fraction histograms per sample, shape ``(samples, ab_bins)``,
        for hets at common sites, at singletons of the unrelated set (in the
        carrier), and on non-PAR X.
    chrom_nonref
        Contig to per-sample non-reference genotype counts.
    chrom_novel, chrom_gnomad_filtered
        Contig to per-sample non-reference genotype counts at variants
        absent from ``RunConfig.known``, and at variants it says gnomAD
        filtered (``has_filtered``). Empty without those sets
        (docs/decisions/0022).
    chrom_het, chrom_homalt
        Contig to per-sample het and hom-alt counts on the autosomes (for a
        delete-one-contig jackknife of each sample's heterozygosity).
    carrier_hist
        ``(contig, window, stratum)`` to a histogram over the number of
        carriers in that stratum of the spectrum set (founders with close
        relatives pruned, docs/decisions/0012): entry ``c`` counts sites
        with ``c`` carriers, length ``strata[stratum] + 1``. Stratum
        :data:`ALL` is the whole spectrum set; the others are ancestry
        labels and :data:`COVERED` (``Pedigree.strata``).
    strata
        Stratum name to its number of samples; always holds :data:`ALL`.
    window_counts
        ``(contig, window)`` to ``[sites, non-reference genotypes, those at
        variants gnomAD filtered, those at variants gnomAD lacks]`` summed
        over all samples; the genotype count is what exposes dropout. The
        last two stay zero without ``RunConfig.known.has_filtered`` and
        ``RunConfig.known`` (docs/decisions/0023).
    kb_sites
        ``(contig, Mb)`` (``pos // 1_000_000``) to an int64 array of 1,000 site
        counts, one per 1-kb bin of that Mb. Counts every kept site; the
        number of non-empty bins is the 1-kb occupancy (:meth:`occupied_kb`).
    n_off_target
        Sites on analysed contigs dropped for lying outside
        ``config.targets``.
    class_ti, class_tv
        Site-level Ti and Tv counts per frequency class.
    class_sites
        Site counts per variant class (SNV, insertion, deletion, MNV), over
        the same non-excluded sites as ``n_sites``.
    rare_inf, rare_tx, common_inf, common_tx
        Per trio: informative parental hets (one parent het, the other
        hom-ref) and how many the child inherited, for singleton and common
        sites. A singleton counts only when the het parent is its carrier in
        the unrelated set (decision 0033).
    inherited_inf, inherited_tx
        The same for singletons whose het parent is not the carrier: a
        parent outside the unrelated set who inherited the variant from
        (or shares it with) the carrier. Already transmitted once, they
        are almost always real.
    rare_inf_u, rare_tx_u, common_inf_u, common_tx_u
        The same four transmission counts with unknown genotypes kept
        unknown: filled only for merged input, where the main four read
        unknown genotypes as hom-ref. The two sets bound the transmission
        estimator (docs/decisions/0009-merged-input-bounds.md).
    spectrum_calls, spectrum_single
        Per sample and :data:`SPECTRUM_CLASSES`, shape ``(samples, 9)``:
        autosomal non-reference genotypes, and singletons of the unrelated
        set in their carrier (as ``single``).
    tx_parent
        Transmission by the het parent and spectrum class, shape
        ``(n_trios, 2, 9, 4)``: axis 1 is the father (0) or the mother (1),
        the het parent; the last axis is ``rare_inf, rare_tx, common_inf,
        common_tx`` as in the main four. Summed over axes 1 and 2 it equals
        them, so a group of parents (for example a sequencing batch) can
        be read on its own.
    tx_parent_type
        As ``tx_parent``, by :data:`TX_CLASSES`: shape ``(n_trios, 2, 3, 4)``.
    tx_carriers
        Informative and transmitted alleles of a het parent in the unrelated
        set, by how many of that set carry the allele (from 1) and
        :data:`TX_CLASSES`: shape ``(n_trios, carrier_bins, 3, 2)``
        (:func:`carrier_bins`). One carrier is the singletons.
    tx_fraction
        The main four transmission counts by the share of the het parent's
        reads with the allele (:data:`FRACTION_EDGES`; parents under
        :data:`MIN_FRACTION_DEPTH` reads left out): shape ``(n_trios, 6, 4)``.
    tx_by_class
        The main four transmission counts split by :data:`TX_CLASSES`, shape
        ``(n_trios, 3, 4)``: the last axis is ``rare_inf, rare_tx,
        common_inf, common_tx``. Summed over the class axis it equals them.
    control_obs
        Control number to ``(genotype, ad_ref, ad_alt)`` at its site.
    control_nearby
        Control number to its sample's non-reference calls within
        :data:`CONTROL_FLANK` bases, as ``(pos, ref, alt, genotype, ad_ref,
        ad_alt)`` (AD ``-1`` without AD). Lists from disjoint parts of the
        file concatenate; the order of calls carries no meaning.
    novel_sites
        :data:`NovelSite` for every analysed site absent from
        ``RunConfig.known`` with at least one non-reference genotype, on the
        autosomes and X: ``(chrom, pos, ref, alt, carriers, hom_ref, het,
        hom_alt, het_alt_reads, het_total_reads)``. The three genotype
        counts are over the counted genotypes (merged input reads unknowns
        as hom-ref); the read sums are over het carriers (missing AD counts
        as 0, and both are 0 without AD). A list, not a count: merging
        concatenates.
    private_inf, private_shared, rare_shared_inf, rare_shared, rare_alt, rare_alt_sq
        Rare-variant sharing per relative pair (``Pedigree.relatives``) and
        direction and :data:`TX_CLASSES`, shape ``(n_pairs, 2, 3)``;
        direction 0 reads the pair as ``(a, b)``, direction 1 as ``(b, a)``. For the first member ``i``
        carrying an autosomal variant with the second ``j`` called:
        ``private_inf`` counts sites no one outside the pair's family
        carries and ``private_shared`` those of them ``j`` carries. For
        ``i`` heterozygous at a site carried by :data:`SHARING_RARE_FLOOR` to
        :data:`SHARING_RARE_FRACTION` of the samples outside the family,
        ``rare_shared_inf`` counts the sites, ``rare_shared`` those ``j``
        carries, and ``rare_alt`` and ``rare_alt_sq`` sum the alternate
        allele count and its square in the outside samples of ``j``'s
        ancestry group, or in all of them
        (:func:`vcq.scan.sketch.sharing_background`), for the background of
        sharing not by descent.
    """

    n_samples: int
    n_founders: int
    n_trios: int
    ab_bins: int
    n_spectrum: int | None = None
    strata: dict[str, int] | None = None
    n_pairs: int = 0
    het: np.ndarray = field(init=False)
    homalt: np.ndarray = field(init=False)
    missing: np.ndarray = field(init=False)
    homref: np.ndarray = field(init=False)
    homref_nodepth: np.ndarray = field(init=False)
    ti: np.ndarray = field(init=False)
    tv: np.ndarray = field(init=False)
    single: np.ndarray = field(init=False)
    single_ti: np.ndarray = field(init=False)
    single_tv: np.ndarray = field(init=False)
    x_het: np.ndarray = field(init=False)
    x_homalt: np.ndarray = field(init=False)
    common_ab: np.ndarray = field(init=False)
    single_ab: np.ndarray = field(init=False)
    x_ab: np.ndarray = field(init=False)
    rare_inf: np.ndarray = field(init=False)
    rare_tx: np.ndarray = field(init=False)
    common_inf: np.ndarray = field(init=False)
    common_tx: np.ndarray = field(init=False)
    rare_inf_u: np.ndarray = field(init=False)
    rare_tx_u: np.ndarray = field(init=False)
    common_inf_u: np.ndarray = field(init=False)
    common_tx_u: np.ndarray = field(init=False)
    inherited_inf: np.ndarray = field(init=False)
    inherited_tx: np.ndarray = field(init=False)
    tx_by_class: np.ndarray = field(init=False)
    tx_parent: np.ndarray = field(init=False)
    tx_parent_type: np.ndarray = field(init=False)
    tx_carriers: np.ndarray = field(init=False)
    tx_fraction: np.ndarray = field(init=False)
    spectrum_calls: np.ndarray = field(init=False)
    spectrum_single: np.ndarray = field(init=False)
    private_inf: np.ndarray = field(init=False)
    private_shared: np.ndarray = field(init=False)
    rare_shared_inf: np.ndarray = field(init=False)
    rare_shared: np.ndarray = field(init=False)
    rare_alt: np.ndarray = field(init=False)
    rare_alt_sq: np.ndarray = field(init=False)
    chrom_nonref: dict[str, np.ndarray] = field(default_factory=dict)
    chrom_novel: dict[str, np.ndarray] = field(default_factory=dict)
    chrom_gnomad_filtered: dict[str, np.ndarray] = field(default_factory=dict)
    chrom_het: dict[str, np.ndarray] = field(default_factory=dict)
    chrom_homalt: dict[str, np.ndarray] = field(default_factory=dict)
    carrier_hist: dict[tuple[str, int], np.ndarray] = field(default_factory=dict)
    window_counts: dict[tuple[str, int], np.ndarray] = field(default_factory=dict)
    kb_sites: dict[tuple[str, int], np.ndarray] = field(default_factory=dict)
    class_ti: dict[str, int] = field(default_factory=lambda: dict.fromkeys(CLASSES, 0))
    class_tv: dict[str, int] = field(default_factory=lambda: dict.fromkeys(CLASSES, 0))
    class_sites: dict[str, int] = field(default_factory=lambda: dict.fromkeys(VARIANT_CLASSES, 0))
    control_obs: dict[int, tuple[int, int, int]] = field(default_factory=dict)
    control_nearby: dict[int, list[tuple[int, str, str, int, int, int]]] = field(default_factory=dict)
    novel_sites: list[NovelSite] = field(default_factory=list)
    n_sites: int = 0
    n_skipped: int = 0
    n_off_target: int = 0
    has_ad: bool = False

    _PER_SAMPLE = (
        "het", "homalt", "missing", "homref", "homref_nodepth", "ti", "tv",
        "single", "single_ti", "single_tv", "x_het", "x_homalt", "novel",
    )
    _PER_SAMPLE_AB = ("common_ab", "single_ab", "x_ab")
    _PER_TRIO = (
        "rare_inf", "rare_tx", "common_inf", "common_tx",
        "rare_inf_u", "rare_tx_u", "common_inf_u", "common_tx_u",
        "inherited_inf", "inherited_tx",
    )
    _PER_TRIO_CLASS = ("tx_by_class", "tx_parent", "tx_parent_type", "tx_carriers", "tx_fraction")
    _PER_SAMPLE_SPECTRUM = ("spectrum_calls", "spectrum_single")
    _PER_PAIR = ("private_inf", "private_shared", "rare_shared_inf", "rare_shared", "rare_alt", "rare_alt_sq")

    def __post_init__(self) -> None:
        if self.n_spectrum is None:
            self.n_spectrum = self.n_founders
        self.strata = {ALL: self.n_spectrum, **(self.strata or {})}
        for name in self._PER_SAMPLE:
            setattr(self, name, np.zeros(self.n_samples, dtype=np.int64))
        for name in self._PER_SAMPLE_AB:
            setattr(self, name, np.zeros((self.n_samples, self.ab_bins), dtype=np.int64))
        for name in self._PER_TRIO:
            setattr(self, name, np.zeros(self.n_trios, dtype=np.int64))
        self.tx_by_class = np.zeros((self.n_trios, len(TX_CLASSES), 4), dtype=np.int64)
        self.tx_parent = np.zeros((self.n_trios, 2, len(SPECTRUM_CLASSES), 4), dtype=np.int64)
        self.tx_parent_type = np.zeros((self.n_trios, 2, len(TX_CLASSES), 4), dtype=np.int64)
        bins = carrier_bins(self.n_spectrum) if self.n_trios else 0
        self.tx_carriers = np.zeros((self.n_trios, bins, len(TX_CLASSES), 2), dtype=np.int64)
        self.tx_fraction = np.zeros((self.n_trios, len(FRACTION_EDGES) - 1, 4), dtype=np.int64)
        for name in self._PER_SAMPLE_SPECTRUM:
            setattr(self, name, np.zeros((self.n_samples, len(SPECTRUM_CLASSES)), dtype=np.int64))
        for name in self._PER_PAIR:
            setattr(self, name, np.zeros((self.n_pairs, 2, len(TX_CLASSES)), dtype=np.int64))

    # ------------------------------------------------------------------ merge
    def merge(self, other: "Counters") -> "Counters":
        """Add ``other`` into this object and return it."""
        for name in (self._PER_SAMPLE + self._PER_SAMPLE_AB + self._PER_TRIO + self._PER_TRIO_CLASS
                     + self._PER_SAMPLE_SPECTRUM + self._PER_PAIR):
            getattr(self, name).__iadd__(getattr(other, name))
        for store, theirs in (
            (self.chrom_nonref, other.chrom_nonref),
            (self.chrom_novel, other.chrom_novel),
            (self.chrom_gnomad_filtered, other.chrom_gnomad_filtered),
            (self.chrom_het, other.chrom_het),
            (self.chrom_homalt, other.chrom_homalt),
            (self.carrier_hist, other.carrier_hist),
            (self.window_counts, other.window_counts),
            (self.kb_sites, other.kb_sites),
        ):
            for key, value in theirs.items():
                if key in store:
                    store[key] = store[key] + value
                else:
                    store[key] = value.copy()
        for cls in CLASSES:
            self.class_ti[cls] += other.class_ti[cls]
            self.class_tv[cls] += other.class_tv[cls]
        for vc in VARIANT_CLASSES:
            self.class_sites[vc] += other.class_sites[vc]
        self.control_obs.update(other.control_obs)
        for number, calls in other.control_nearby.items():
            self.control_nearby[number] = self.control_nearby.get(number, []) + calls
        self.novel_sites.extend(other.novel_sites)
        self.n_sites += other.n_sites
        self.n_skipped += other.n_skipped
        self.n_off_target += other.n_off_target
        self.has_ad = self.has_ad or other.has_ad
        return self

    # ----------------------------------------------------------- convenience
    def occupied_kb(self) -> int:
        """Number of 1-kb bins holding at least one site."""
        return int(sum((a > 0).sum() for a in self.kb_sites.values()))

    def carrier_windows(self, stratum: str = ALL) -> dict[tuple[str, int], np.ndarray]:
        """One stratum's carrier histograms, keyed by ``(contig, window)``."""
        return {(chrom, w): h for (chrom, w, s), h in self.carrier_hist.items() if s == stratum}

    def total_carrier_hist(self, stratum: str = ALL) -> np.ndarray:
        """One stratum's carrier histogram summed over windows, length ``strata[stratum] + 1``."""
        total = np.zeros(self.strata.get(stratum, 0) + 1, dtype=np.int64)
        for hist in self.carrier_windows(stratum).values():
            total += hist
        return total


class Accumulator:
    """Feeds :class:`Site` records into a :class:`Counters`.

    Kept separate from ``Counters`` so the data (what is stored) and the
    logic (how a site updates it) can each be read on their own.

    With ``config.difficult`` set, sites inside any difficult region go to
    ``difficult`` (a second ``Counters``, counted the same way) and to
    ``tallies`` (:class:`~vcq.scan.tallies.RegionTallies`); ``counters`` then
    holds the main slice. Skipped and off-target records, and positive
    controls, are counted in ``counters`` whatever the region. Without
    ``config.difficult``, ``difficult`` and ``tallies`` are ``None``.
    """

    def __init__(self, pedigree: Pedigree, config: RunConfig, controls: ControlSet | None = None):
        self.config = config
        self.controls = controls
        # The unrelated set U (decision 0033): frequency classes and singleton
        # carriers are defined over it, as the carrier spectrum is.
        self.unrelated_idx = np.flatnonzero(pedigree.spectrum_mask)
        spectrum = pedigree.spectrum_mask
        self.strata = [(ALL, np.flatnonzero(spectrum))] + [
            (name, np.flatnonzero(mask & spectrum)) for name, mask in (pedigree.strata or {}).items()
        ]
        self.child = pedigree.trios[:, 0]
        self.father = pedigree.trios[:, 1]
        self.mother = pedigree.trios[:, 2]
        self._father_unrelated, self._mother_unrelated = spectrum[self.father], spectrum[self.mother]
        self.merged = config.input_type == "merged"

        def counters() -> Counters:
            return Counters(
                n_samples=len(pedigree.samples),
                n_founders=pedigree.n_founders,
                n_trios=len(pedigree.trios),
                ab_bins=config.ab_bins,
                n_spectrum=pedigree.n_spectrum,
                strata={name: len(idx) for name, idx in self.strata},
                n_pairs=len(pedigree.relatives),
            )

        self.counters = counters()
        # The difficult slice's full Counters is kept for per-stratum estimates
        # to come (docs/decisions/0026); no estimator reads it today.
        self.difficult: Counters | None = None
        self.tallies: RegionTallies | None = None
        if config.difficult is not None:
            regions = config.difficult.regions
            self.difficult = counters()
            self.tallies = RegionTallies(len(regions), len(pedigree.samples), config.ab_bins)
            # Most sites are in the main slice: one lookup in the union settles
            # them before the per-region lookups.
            self._union = config.difficult.union()
            self._flat = [flat_index(r) for r in regions]
            self._bin_width = [bin_width(r) for r in regions]
        # Rare-variant sharing: for each sample, the (pair, direction) entries
        # in which it is the carrier, and each pair's family and rare cap.
        self.family = families(len(pedigree.samples), pedigree.relatives)
        outside = len(pedigree.samples) - self.family.sum(axis=1)
        self.rare_cap = np.maximum(1, np.floor(SHARING_RARE_FRACTION * outside)).astype(np.int64)
        floor = np.maximum(1, np.ceil(SHARING_RARE_FLOOR * outside)).astype(np.int64)
        self.rare_floor = np.minimum(floor, self.rare_cap)
        reference, self.background_n = sharing_background(self.family, pedigree.relatives, pedigree.labels)
        # Integer codes: a sample's label, and each (pair, direction)'s
        # reference label, -1 for everyone outside the family.
        code = {lab: i for i, lab in enumerate(sorted({x for x in reference.ravel() if x is not None}))}
        labels = [None] * len(pedigree.samples) if pedigree.labels is None else pedigree.labels
        self._label = np.array([code.get(x, -2) for x in labels], dtype=np.int64)
        self._reference = np.array([code.get(x, -1) for x in reference.ravel()], dtype=np.int64).reshape(-1, 2)
        # One entry per (pair, direction), grouped by carrier: entry k reads
        # pair _e_pair[k] in direction _e_dir[k] with carrier _e_carrier[k]
        # and partner _e_partner[k]. Entries for sample s are
        # _e_start[s] : _e_start[s] + _e_count[s].
        n = len(pedigree.samples)
        rows = sorted(
            [(a, p, 0, b) for p, (a, b, _) in enumerate(pedigree.relatives)]
            + [(b, p, 1, a) for p, (a, b, _) in enumerate(pedigree.relatives)]
        )
        entries = np.array(rows, dtype=np.int64).reshape(-1, 4)
        self._e_carrier, self._e_pair, self._e_dir, self._e_partner = entries.T.copy()
        self._e_count = np.bincount(self._e_carrier, minlength=n).astype(np.int64)
        self._e_start = np.concatenate(([0], np.cumsum(self._e_count)[:-1])).astype(np.int64)
        self.max_carriers = int((self.rare_cap + self.family.sum(axis=1)).max()) if len(self.family) else 0

    def _ab_bins(self, site: Site, idx: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """Allele-fraction bin for each sample in ``idx`` that has depth."""
        ref = site.ad_ref[idx].astype(np.float64)
        alt = site.ad_alt[idx].astype(np.float64)
        depth = ref + alt
        ok = (depth > 0) & (ref >= 0) & (alt >= 0)
        frac = alt[ok] / depth[ok]
        bins = np.minimum((frac * self.config.ab_bins).astype(np.int64), self.config.ab_bins - 1)
        return idx[ok], bins

    def _controls(self, site: Site) -> None:
        """Record the genotype at each control's own site and its sample's nearby calls."""
        c, raw = self.counters, site.gt
        has_ad = site.ad_ref is not None

        def ad(s: int) -> tuple[int, int]:
            return (int(site.ad_ref[s]), int(site.ad_alt[s])) if has_ad else (-1, -1)

        for number, s in self.controls.index.get((site.chrom, site.pos, site.ref, site.alt), ()):
            c.control_obs[number] = (int(raw[s]), *ad(s))
        for number, s in self.controls.nearby(site.chrom, site.pos, len(site.ref)):
            if raw[s] == HET or raw[s] == HOM_ALT:
                c.control_nearby.setdefault(number, []).append(
                    (site.pos, site.ref, site.alt, int(raw[s]), *ad(s)))

    def add(self, site: Site | None) -> None:
        """Update the counters with one site (``None`` marks a skipped record)."""
        c = self.counters
        if site is None:
            c.n_skipped += 1
            return
        if not self.config.genome.analyzed(site.chrom):
            return
        if self.controls is not None:
            # Before the targets filter: a control's call may be written just
            # outside the targets (left-aligned) though the control is inside.
            self._controls(site)
        targets = self.config.targets
        if targets is not None and not targets.contains(site.chrom, site.pos):
            c.n_off_target += 1
            return
        if self.difficult is not None and self._union.contains(site.chrom, site.pos):
            counted = self._count(self.difficult, site)
            # The tallies cover autosomes and the PAR, as the bundle's region
            # sums do: gnomAD's AN on hemizygous X does not count people.
            if not self.config.genome.is_hemizygous_x(site.chrom, site.pos):
                self._tally(self.config.difficult.classify(site.chrom, site.pos), site, *counted)
            return
        het, nonref, *_ = self._count(c, site)
        if self.tallies is not None and not self.config.genome.is_hemizygous_x(site.chrom, site.pos):
            # The main row of the difficult table reads Ti/Tv and allele
            # fractions by the regions' rules, so it is comparable with them.
            t = self.tallies
            if site.is_snv:
                t.main_ti_tv[0 if site.is_transition else 1] += int(nonref.sum())
            if site.ad_ref is not None and het.any():
                _, bins = self._ab_bins(site, np.flatnonzero(het))
                t.main_het_ab += np.bincount(bins, minlength=self.config.ab_bins)

    def _tally(
        self,
        hits: tuple[int, ...],
        site: Site,
        het: np.ndarray,
        nonref: np.ndarray,
        g: np.ndarray,
        novel: bool,
        gnomad_filtered: bool,
    ) -> None:
        """Add one difficult site to the tallies of each region in ``hits``."""
        t = self.tallies
        # Most sites are in one region; an int index adds in place on a view,
        # cheaper than fancy indexing with a list.
        rows = hits[0] if len(hits) == 1 else list(hits)
        t.nonref[rows] += nonref
        t.het[rows] += het
        t.homalt[rows] += g == HOM_ALT
        if gnomad_filtered:
            t.filtered[rows] += nonref
        elif novel:
            t.absent[rows] += nonref
        calls = int(nonref.sum())
        if site.is_snv:
            t.ti_tv[rows, 0 if site.is_transition else 1] += calls
        if site.ad_ref is not None:
            _, bins = self._ab_bins(site, np.flatnonzero(het))
            t.het_ab[rows] += np.bincount(bins, minlength=self.config.ab_bins)
        counts = np.array((1, calls, calls if gnomad_filtered else 0, calls if novel else 0), dtype=np.int64)
        for r in hits:
            for store, key in (
                (t.intervals, (r, lookup(self._flat[r], site.chrom, site.pos))),
                (t.bins, (r, site.chrom, (site.pos - 1) // self._bin_width[r])),
            ):
                if key in store:
                    store[key] += counts
                else:
                    store[key] = counts.copy()

    def _count(self, c: Counters, site: Site) -> tuple[np.ndarray, np.ndarray, np.ndarray, bool, bool]:
        """Count one kept site into ``c`` (the main or the difficult slice).

        Returns
        -------
        tuple
            ``(het, nonref, g, novel, gnomad_filtered)`` for the tallies: het
            and non-reference masks and the genotypes as read for frequency
            classes, each shape ``(n_samples,)``, and whether gnomAD lacks or
            filtered the variant.
        """
        c.n_sites += 1
        kb = c.kb_sites.get((site.chrom, site.pos // 1_000_000))
        if kb is None:
            kb = c.kb_sites[(site.chrom, site.pos // 1_000_000)] = np.zeros(1000, dtype=np.int64)
        kb[(site.pos % 1_000_000) // 1000] += 1
        c.class_sites[variant_class(site.ref, site.alt)] += 1
        raw = site.gt
        het = raw == HET
        nonref = het | (raw == HOM_ALT)
        has_ad = site.ad_ref is not None
        c.has_ad = c.has_ad or has_ad
        # A 0/0 with no reads is not evidence of reference: bcftools merge
        # --missing-to-ref writes ./. as 0/0 with AD missing (read as -1).
        if has_ad:
            nodepth = (raw == HOM_REF) & (site.ad_ref + site.ad_alt <= 0)
        else:
            nodepth = np.zeros(len(raw), dtype=bool)
        if self.merged:
            # Merged input: an unknown genotype is hom-ref or a missed call.
            # The main counters read it as hom-ref (``g``); the bounded
            # transmission counters keep it unknown (``g_unknown``).
            unknown = (raw == MISSING) | nodepth
            g = np.where(unknown, HOM_REF, raw).astype(np.int8)
            g_unknown = np.where(unknown, MISSING, raw).astype(np.int8)
        else:
            g = g_unknown = raw

        if site.chrom not in c.chrom_nonref:
            c.chrom_nonref[site.chrom] = np.zeros(c.n_samples, dtype=np.int64)
        c.chrom_nonref[site.chrom] += nonref

        known = self.config.known
        novel = gnomad_filtered = False
        if known is not None:
            in_panel = known.status(site.chrom, site.pos, site.ref, site.alt)
            novel = in_panel == 0
            gnomad_filtered = in_panel == 2
            status = c.chrom_novel if novel else (c.chrom_gnomad_filtered if gnomad_filtered else None)
            if status is not None:
                if site.chrom not in status:
                    status[site.chrom] = np.zeros(c.n_samples, dtype=np.int64)
                status[site.chrom] += nonref
        if novel:
            n_carriers = int(nonref.sum())
            if n_carriers:
                is_het = g == HET
                alt_reads = total_reads = 0
                if has_ad:
                    ad_ref = np.maximum(site.ad_ref[is_het], 0)
                    ad_alt = np.maximum(site.ad_alt[is_het], 0)
                    alt_reads, total_reads = int(ad_alt.sum()), int(ad_ref.sum() + ad_alt.sum())
                c.novel_sites.append((
                    site.chrom, site.pos, site.ref, site.alt, n_carriers,
                    int((g == HOM_REF).sum()), int(is_het.sum()), int((g == HOM_ALT).sum()),
                    alt_reads, total_reads,
                ))
        found = het, nonref, g, novel, gnomad_filtered

        # Non-PAR X is kept apart: its hets feed the hemizygous estimator and
        # its frequencies are not comparable with the autosomes.
        if self.config.genome.is_hemizygous_x(site.chrom, site.pos):
            c.x_het += het
            c.x_homalt += g == HOM_ALT
            if has_ad:
                idx, bins = self._ab_bins(site, np.flatnonzero(het))
                np.add.at(c.x_ab, (idx, bins), 1)
            return found

        c.het += het
        c.homalt += g == HOM_ALT
        sc = spectrum_class(site.ref, site.alt)
        c.spectrum_calls[:, sc] += nonref
        if novel:
            # Autosomal only, as the bundle's expected novel_per_mb is.
            c.novel += nonref
        if site.chrom not in c.chrom_het:
            c.chrom_het[site.chrom] = np.zeros(c.n_samples, dtype=np.int64)
            c.chrom_homalt[site.chrom] = np.zeros(c.n_samples, dtype=np.int64)
        c.chrom_het[site.chrom] += het
        c.chrom_homalt[site.chrom] += g == HOM_ALT
        c.missing += raw == MISSING
        c.homref += raw == HOM_REF
        c.homref_nodepth += nodepth

        # Frequency class and carrier spectrum over the unrelated set U:
        # founders without close relatives (decisions 0012, 0033).
        fg = g[self.unrelated_idx]
        carriers = int((fg > 0).sum())
        called = int((fg >= 0).sum())
        key = (site.chrom, (site.pos - 1) // self.config.window)
        for name, idx in self.strata:
            hist = c.carrier_hist.get((*key, name))
            if hist is None:
                hist = c.carrier_hist[(*key, name)] = np.zeros(len(idx) + 1, dtype=np.int64)
            hist[int((g[idx] > 0).sum())] += 1
        window = c.window_counts.get(key)
        if window is None:
            window = c.window_counts[key] = np.zeros(4, dtype=np.int64)
        calls = int(nonref.sum())
        window += (1, calls, calls if gnomad_filtered else 0, calls if novel else 0)
        if len(self._e_carrier):
            self._sharing(c, g, _site_type(site))
        if carriers == 0:
            return found  # seen only outside U; nothing more to count
        af = fg[fg > 0].sum() / (2 * called) if called else 0.0
        cls = SINGLETON if carriers == 1 else (COMMON if af >= self.config.common_af else RARE)

        if site.is_snv:
            if site.is_transition:
                c.class_ti[cls] += 1
                c.ti += nonref
            else:
                c.class_tv[cls] += 1
                c.tv += nonref

        s = -1
        if cls == SINGLETON:
            s = int(self.unrelated_idx[np.argmax(fg > 0)])
            c.single[s] += 1
            c.spectrum_single[s, sc] += 1
            if site.is_snv:
                if site.is_transition:
                    c.single_ti[s] += 1
                else:
                    c.single_tv[s] += 1
            if has_ad and g[s] == HET:
                idx, bins = self._ab_bins(site, np.array([s]))
                np.add.at(c.single_ab, (idx, bins), 1)
        elif cls == COMMON and has_ad:
            idx, bins = self._ab_bins(site, np.flatnonzero(het))
            np.add.at(c.common_ab, (idx, bins), 1)

        if 0 < carriers <= c.tx_carriers.shape[1]:
            self._by_carriers(g, c.tx_carriers[:, carriers - 1, _site_type(site)])
        if c.n_trios and cls != RARE:
            k = _site_type(site)
            by_class = c.tx_by_class[:, k]
            if cls == SINGLETON:
                # Only the carrier's own singleton tests its call; a het in any
                # other parent was inherited from it (or a relative), so it is
                # counted apart (decision 0033).
                carrier = (self.father == s) | (self.mother == s)
                self._transmission(g, c.rare_inf, c.rare_tx, by_class[:, 0], by_class[:, 1], where=carrier)
                self._by_parent(g, c.tx_parent[:, :, sc], 0, carrier)
                self._by_parent(g, c.tx_parent_type[:, :, k], 0, carrier)
                self._by_fraction(site, g, c.tx_fraction, 0, carrier)
                self._transmission(g, c.inherited_inf, c.inherited_tx, where=~carrier)
                if self.merged:
                    self._transmission(g_unknown, c.rare_inf_u, c.rare_tx_u, where=carrier)
            else:
                self._by_fraction(site, g, c.tx_fraction, 2, None)
                self._transmission(g, c.common_inf, c.common_tx, by_class[:, 2], by_class[:, 3])
                self._by_parent(g, c.tx_parent[:, :, sc], 2, None)
                self._by_parent(g, c.tx_parent_type[:, :, k], 2, None)
                if self.merged:
                    self._transmission(g_unknown, c.common_inf_u, c.common_tx_u)
        return found

    def _sharing(self, c: Counters, g: np.ndarray, kind: int) -> None:
        """Count rare-variant sharing into ``c`` for every relative pair with a carrier at this site.

        ``kind`` is the site's index in :data:`TX_CLASSES`.

        Vectorized over the (pair, direction) entries of this site's carriers:
        in large pedigrees each sample has dozens of relatives, and a loop per
        entry made this the slowest part of the scan.
        """
        carriers = np.flatnonzero(g > 0)
        if len(carriers) == 0 or len(carriers) > self.max_carriers:
            return  # too common for any pair's rare class
        lens = self._e_count[carriers]
        total = int(lens.sum())
        if total == 0:
            return
        # Indices of every entry whose carrier carries here, carrier by carrier.
        offsets = np.cumsum(lens) - lens
        k = np.arange(total) + np.repeat(self._e_start[carriers] - offsets, lens)
        partner = self._e_partner[k]
        g_partner = g[partner]
        called = g_partner >= 0
        k, g_partner = k[called], g_partner[called]
        if len(k) == 0:
            return
        pair, direction, carrier = self._e_pair[k], self._e_dir[k], self._e_carrier[k]
        shared = (g_partner > 0).astype(np.int64)
        inside = self.family[np.ix_(pair, carriers)]  # (entries, carriers)
        others = len(carriers) - inside.sum(axis=1)
        dose = g[carriers].astype(np.int64)  # 1 or 2 alternate alleles per carrier
        # Each (pair, direction) occurs at most once per site, so plain fancy
        # indexing adds without collisions.
        private = others == 0
        p, d = pair[private], direction[private]
        c.private_inf[p, d, kind] += 1
        c.private_shared[p, d, kind] += shared[private]
        rare = (others >= self.rare_floor[pair]) & (others <= self.rare_cap[pair]) & (g[carrier] == HET)
        if rare.any():
            p, d = pair[rare], direction[rare]
            reference = self._reference[p, d][:, None]
            alt = (~inside[rare] & ((reference == -1) | (reference == self._label[carriers]))) @ dose
            c.rare_shared_inf[p, d, kind] += 1
            c.rare_shared[p, d, kind] += shared[rare]
            c.rare_alt[p, d, kind] += alt
            c.rare_alt_sq[p, d, kind] += alt * alt

    def _by_parent(self, g: np.ndarray, out: np.ndarray, first: int, where: np.ndarray | None) -> None:
        """Add informative hets and transmissions to ``out`` (shape ``(n_trios, 2, 4)``) by het parent.

        ``first`` is 0 for singletons (columns 0, 1) or 2 for common
        variants (columns 2, 3). A trio has at most one informative side.
        """
        gf, gm, gc = g[self.father], g[self.mother], g[self.child]
        called = gc >= 0
        for side, (het_parent, other) in enumerate(((gf, gm), (gm, gf))):
            informative = (het_parent == HET) & (other == HOM_REF) & called
            if where is not None:
                informative &= where
            out[:, side, first] += informative
            out[:, side, first + 1] += informative & (gc > 0)

    def _by_carriers(self, g: np.ndarray, out: np.ndarray) -> None:
        """Add informative hets of unrelated-set parents, and those sent, to ``out`` (``(n_trios, 2)``)."""
        gf, gm, gc = g[self.father], g[self.mother], g[self.child]
        informative = (gc >= 0) & (
            ((gf == HET) & (gm == HOM_REF) & self._father_unrelated)
            | ((gm == HET) & (gf == HOM_REF) & self._mother_unrelated)
        )
        out[:, 0] += informative
        out[:, 1] += informative & (gc > 0)

    def _by_fraction(self, site: Site, g: np.ndarray, out: np.ndarray, first: int, where: np.ndarray | None) -> None:
        """Add transmission to ``out`` (``tx_fraction``) by the het parent's allele fraction.

        ``first`` is 0 for singletons or 2 for common variants.
        """
        if site.ad_ref is None:
            return
        gf, gm, gc = g[self.father], g[self.mother], g[self.child]
        by_father = (gf == HET) & (gm == HOM_REF)
        informative = (by_father | ((gm == HET) & (gf == HOM_REF))) & (gc >= 0)
        if where is not None:
            informative &= where
        trio = np.flatnonzero(informative)
        parent = np.where(by_father[trio], self.father[trio], self.mother[trio])
        ref, alt = site.ad_ref[parent].astype(np.int64), site.ad_alt[parent].astype(np.int64)
        ok = (ref >= 0) & (alt >= 0) & (ref + alt >= MIN_FRACTION_DEPTH)
        trio, fraction = trio[ok], alt[ok] / (ref[ok] + alt[ok])
        b = np.minimum(np.searchsorted(FRACTION_EDGES, fraction, side="right") - 1, len(FRACTION_EDGES) - 2)
        # Each trio is informative at most once per site: no collisions.
        out[trio, b, first] += 1
        out[trio, b, first + 1] += gc[trio] > 0

    def _transmission(self, g: np.ndarray, *outs: np.ndarray, where: np.ndarray | None = None) -> None:
        """Add informative parental hets (one parent het, the other hom-ref,
        child called) and how many the child inherited, per trio.

        ``outs`` are pairs of per-trio arrays (informative, transmitted),
        each pair added to; views into ``tx_by_class`` work. ``where``, a
        per-trio bool mask, limits the count to those trios.
        """
        gf, gm, gc = g[self.father], g[self.mother], g[self.child]
        informative = (((gf == HET) & (gm == HOM_REF)) | ((gm == HET) & (gf == HOM_REF))) & (gc >= 0)
        if where is not None:
            informative &= where
        transmitted = informative & (gc > 0)
        for informative_out, transmitted_out in zip(outs[::2], outs[1::2]):
            informative_out += informative
            transmitted_out += transmitted
