"""Additive summary counters collected in one pass over a VCF.

Design rule: every field is a sum. Two ``Counters`` built from disjoint
parts of a VCF can be merged by addition, in any order, to give exactly the
counters of the whole file. That is what makes the scan parallel and keeps
memory independent of the number of sites
(see docs/decisions/0002-additive-counters.md).

Estimators read these counters and never see the VCF.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from vcq.config import RunConfig
from vcq.scan.reader import HET, HOM_ALT, HOM_REF, MISSING, Site
from vcq.scan.sketch import Pedigree, families

#: Frequency classes, defined on founders only.
SINGLETON, RARE, COMMON = "singleton", "rare", "common"
CLASSES = (SINGLETON, RARE, COMMON)

#: Carrier-spectrum strata (``carrier_hist`` keys): every sample in the
#: spectrum set, and the subset whose ancestry a gnomAD bundle covers. The
#: other strata are ancestry labels (``"AFR"``, ...), from ``Pedigree.strata``.
ALL, COVERED = "all", "covered"

#: Rare-variant sharing: a site is "rare" for a relative pair when at most
#: this fraction of the samples outside the pair's family carry it.
SHARING_RARE_FRACTION = 0.20

#: Variant classes: the first member of the per-stratum axis (roadmap item 3).
SNV, INS, DEL, MNV = "snv", "ins", "del", "mnv"
VARIANT_CLASSES = (SNV, INS, DEL, MNV)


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
    """

    rows: list[dict]
    index: dict[tuple, list[tuple[int, int]]]

    @classmethod
    def from_tsv(cls, path: str, samples: list[str]) -> "ControlSet":
        """Read a tab-separated file with a header row.

        Required columns: ``sample``, ``chrom``, ``pos``, ``ref``, ``alt``.
        Controls naming a sample that is not in the VCF are kept and later
        reported as ``sample absent``.
        """
        where = {s: i for i, s in enumerate(samples)}
        rows: list[dict] = []
        index: dict[tuple, list[tuple[int, int]]] = {}
        with open(path) as handle:
            header = handle.readline().rstrip("\n").split("\t")
            for line in handle:
                if not line.strip():
                    continue
                row = dict(zip(header, line.rstrip("\n").split("\t")))
                row["pos"] = int(row["pos"])
                number = len(rows)
                rows.append(row)
                if row["sample"] in where:
                    key = (row["chrom"], row["pos"], row["ref"], row["alt"])
                    index.setdefault(key, []).append((number, where[row["sample"]]))
        return cls(rows=rows, index=index)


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
        Per founder: founder-singleton sites carried, and their Ti and Tv.
    x_het, x_homalt
        Genotype counts on the non-PAR X (hets are impossible in males).
    novel
        Per sample: autosomal non-reference genotypes at variants absent
        from ``RunConfig.known`` (zero without it).
    common_ab, single_ab, x_ab
        Allele-fraction histograms per sample, shape ``(samples, ab_bins)``,
        for hets at common sites, at founder singletons, and on non-PAR X.
    chrom_nonref
        Contig to per-sample non-reference genotype counts.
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
        ``(contig, window)`` to ``[sites, non-reference genotypes]`` summed
        over all samples; the genotype count is what exposes dropout.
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
        sites.
    rare_inf_u, rare_tx_u, common_inf_u, common_tx_u
        The same four transmission counts with unknown genotypes kept
        unknown: filled only for merged input, where the main four read
        unknown genotypes as hom-ref. The two sets bound the transmission
        estimator (docs/decisions/0009-merged-input-bounds.md).
    control_obs
        Control number to ``(genotype, ad_ref, ad_alt)`` at its site.
    novel_sites
        ``(chrom, pos, ref, alt, carriers)`` for every analysed site absent
        from ``RunConfig.known`` with at least one non-reference genotype,
        on the autosomes and X. A list, not a count: merging concatenates.
    private_inf, private_shared, rare_shared_inf, rare_shared, rare_alt, rare_alt_sq
        Rare-variant sharing per relative pair (``Pedigree.relatives``) and
        direction, shape ``(n_pairs, 2)``; direction 0 reads the pair as
        ``(a, b)``, direction 1 as ``(b, a)``. For the first member ``i``
        carrying an autosomal variant with the second ``j`` called:
        ``private_inf`` counts sites no one outside the pair's family
        carries and ``private_shared`` those of them ``j`` carries. For
        ``i`` heterozygous at a site carried by 1 to
        :data:`SHARING_RARE_FRACTION` of the samples outside the family,
        ``rare_shared_inf`` counts the sites, ``rare_shared`` those ``j``
        carries, and ``rare_alt`` and ``rare_alt_sq`` sum the outside
        samples' alternate allele count and its square (for the background
        of sharing not by descent).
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
    private_inf: np.ndarray = field(init=False)
    private_shared: np.ndarray = field(init=False)
    rare_shared_inf: np.ndarray = field(init=False)
    rare_shared: np.ndarray = field(init=False)
    rare_alt: np.ndarray = field(init=False)
    rare_alt_sq: np.ndarray = field(init=False)
    chrom_nonref: dict[str, np.ndarray] = field(default_factory=dict)
    chrom_het: dict[str, np.ndarray] = field(default_factory=dict)
    chrom_homalt: dict[str, np.ndarray] = field(default_factory=dict)
    carrier_hist: dict[tuple[str, int], np.ndarray] = field(default_factory=dict)
    window_counts: dict[tuple[str, int], np.ndarray] = field(default_factory=dict)
    kb_sites: dict[tuple[str, int], np.ndarray] = field(default_factory=dict)
    class_ti: dict[str, int] = field(default_factory=lambda: dict.fromkeys(CLASSES, 0))
    class_tv: dict[str, int] = field(default_factory=lambda: dict.fromkeys(CLASSES, 0))
    class_sites: dict[str, int] = field(default_factory=lambda: dict.fromkeys(VARIANT_CLASSES, 0))
    control_obs: dict[int, tuple[int, int, int]] = field(default_factory=dict)
    novel_sites: list[tuple[str, int, str, str, int]] = field(default_factory=list)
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
    )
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
        for name in self._PER_PAIR:
            setattr(self, name, np.zeros((self.n_pairs, 2), dtype=np.int64))

    # ------------------------------------------------------------------ merge
    def merge(self, other: "Counters") -> "Counters":
        """Add ``other`` into this object and return it."""
        for name in self._PER_SAMPLE + self._PER_SAMPLE_AB + self._PER_TRIO + self._PER_PAIR:
            getattr(self, name).__iadd__(getattr(other, name))
        for store, theirs in (
            (self.chrom_nonref, other.chrom_nonref),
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
        self.novel_sites.extend(other.novel_sites)
        self.n_sites += other.n_sites
        self.n_skipped += other.n_skipped
        self.n_off_target += other.n_off_target
        self.has_ad = self.has_ad or other.has_ad
        return self

    # ------------------------------------------------------------ resampling
    @classmethod
    def weighted_sum(cls, parts: list["Counters"], weights: list[int] | np.ndarray) -> "Counters":
        """A new ``Counters`` equal to ``sum(w * part)``.

        With all weights 1 this is the merge of ``parts``; a weight of ``k``
        adds a part ``k`` times. Because every field is a sum, this is the
        exact counters of a genome in which each block appears ``w`` times,
        which is what the block bootstrap needs.

        Parameters
        ----------
        parts
            Counters for disjoint blocks, all with the same sample layout.
        weights
            Non-negative integer multiplicity per part, shape ``(len(parts),)``.

        Notes
        -----
        ``control_obs`` maps control numbers to observations and is not a
        count; it is the union over parts with a positive weight.
        ``novel_sites`` is likewise each such part's list once, not ``k`` times.
        """
        if not parts:
            raise ValueError("weighted_sum needs at least one part")
        first = parts[0]
        out = cls(first.n_samples, first.n_founders, first.n_trios, first.ab_bins, first.n_spectrum, first.strata,
                  first.n_pairs)
        w = np.asarray(weights, dtype=np.int64)
        used = [(int(k), p) for k, p in zip(w, parts) if k > 0]
        for name in cls._PER_SAMPLE + cls._PER_SAMPLE_AB + cls._PER_TRIO + cls._PER_PAIR:
            total = getattr(out, name)
            for k, p in used:
                total += k * getattr(p, name)
        for name in ("chrom_nonref", "chrom_het", "chrom_homalt", "carrier_hist", "window_counts", "kb_sites"):
            store = getattr(out, name)
            for k, p in used:
                for key, value in getattr(p, name).items():
                    store[key] = store[key] + k * value if key in store else k * value
        for k, p in used:
            for c in CLASSES:
                out.class_ti[c] += k * p.class_ti[c]
                out.class_tv[c] += k * p.class_tv[c]
            for vc in VARIANT_CLASSES:
                out.class_sites[vc] += k * p.class_sites[vc]
            out.control_obs.update(p.control_obs)
            out.novel_sites.extend(p.novel_sites)
            out.n_sites += k * p.n_sites
            out.n_skipped += k * p.n_skipped
            out.n_off_target += k * p.n_off_target
            out.has_ad = out.has_ad or p.has_ad
        return out

    def take(self, samples: np.ndarray, trios: np.ndarray) -> "Counters":
        """A new ``Counters`` restricted to (or resampling) samples and trios.

        Per-sample arrays (and ``chrom_nonref``) are indexed by ``samples``,
        per-trio arrays by ``trios``; repeated indexes duplicate a sample, as a
        bootstrap draw does. Site-level fields (frequency-class Ti/Tv, carrier
        histograms, window counts) are kept unchanged: they were computed over
        the original founders and cannot be recomputed without the sites.

        Parameters
        ----------
        samples
            ``int`` indexes into the sample axis, shape ``(n,)``.
        trios
            ``int`` indexes into the trio axis, shape ``(t,)``.
        """
        samples = np.asarray(samples, dtype=np.int64)
        trios = np.asarray(trios, dtype=np.int64)
        out = Counters(len(samples), self.n_founders, len(trios), self.ab_bins, self.n_spectrum, self.strata,
                       self.n_pairs)
        for name in self._PER_SAMPLE + self._PER_SAMPLE_AB:
            setattr(out, name, getattr(self, name)[samples])
        for name in self._PER_TRIO:
            setattr(out, name, getattr(self, name)[trios])
        # Pair counts describe fixed pairs, like the site-level fields.
        for name in self._PER_PAIR:
            setattr(out, name, getattr(self, name).copy())
        out.chrom_nonref = {k: v[samples] for k, v in self.chrom_nonref.items()}
        out.chrom_het = {k: v[samples] for k, v in self.chrom_het.items()}
        out.chrom_homalt = {k: v[samples] for k, v in self.chrom_homalt.items()}
        out.carrier_hist = dict(self.carrier_hist)
        out.window_counts = dict(self.window_counts)
        out.kb_sites = dict(self.kb_sites)
        out.class_ti, out.class_tv = dict(self.class_ti), dict(self.class_tv)
        out.class_sites = dict(self.class_sites)
        out.control_obs = dict(self.control_obs)
        out.novel_sites = list(self.novel_sites)
        out.n_sites, out.n_skipped, out.has_ad = self.n_sites, self.n_skipped, self.has_ad
        out.n_off_target = self.n_off_target
        return out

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
    """

    def __init__(self, pedigree: Pedigree, config: RunConfig, controls: ControlSet | None = None):
        self.config = config
        self.controls = controls
        self.founder_idx = np.flatnonzero(pedigree.founders)
        spectrum = pedigree.spectrum_mask
        self.strata = [(ALL, np.flatnonzero(spectrum))] + [
            (name, np.flatnonzero(mask & spectrum)) for name, mask in (pedigree.strata or {}).items()
        ]
        self.child = pedigree.trios[:, 0]
        self.father = pedigree.trios[:, 1]
        self.mother = pedigree.trios[:, 2]
        self.merged = config.input_type == "merged"
        self.counters = Counters(
            n_samples=len(pedigree.samples),
            n_founders=pedigree.n_founders,
            n_trios=len(pedigree.trios),
            ab_bins=config.ab_bins,
            n_spectrum=pedigree.n_spectrum,
            strata={name: len(idx) for name, idx in self.strata},
            n_pairs=len(pedigree.relatives),
        )
        # Rare-variant sharing: for each sample, the (pair, direction) entries
        # in which it is the carrier, and each pair's family and rare cap.
        self.family = families(len(pedigree.samples), pedigree.relatives)
        outside = len(pedigree.samples) - self.family.sum(axis=1)
        self.rare_cap = np.maximum(1, np.floor(SHARING_RARE_FRACTION * outside)).astype(np.int64)
        self.as_carrier: dict[int, list[tuple[int, int, int]]] = {}
        for p, (a, b, _) in enumerate(pedigree.relatives):
            self.as_carrier.setdefault(a, []).append((p, 0, b))
            self.as_carrier.setdefault(b, []).append((p, 1, a))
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

    def add(self, site: Site | None) -> None:
        """Update the counters with one site (``None`` marks a skipped record)."""
        c = self.counters
        if site is None:
            c.n_skipped += 1
            return
        if not self.config.genome.analyzed(site.chrom):
            return
        targets = self.config.targets
        if targets is not None and not targets.contains(site.chrom, site.pos):
            c.n_off_target += 1
            return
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

        if self.controls is not None:
            hits = self.controls.index.get((site.chrom, site.pos, site.ref, site.alt))
            if hits:
                for number, s in hits:
                    ad = (int(site.ad_ref[s]), int(site.ad_alt[s])) if has_ad else (-1, -1)
                    c.control_obs[number] = (int(raw[s]), *ad)

        if site.chrom not in c.chrom_nonref:
            c.chrom_nonref[site.chrom] = np.zeros(c.n_samples, dtype=np.int64)
        c.chrom_nonref[site.chrom] += nonref

        known = self.config.known
        novel = known is not None and not known.contains(site.chrom, site.pos, site.ref, site.alt)
        if novel:
            n_carriers = int(nonref.sum())
            if n_carriers:
                c.novel_sites.append((site.chrom, site.pos, site.ref, site.alt, n_carriers))

        # Non-PAR X is kept apart: its hets feed the hemizygous estimator and
        # its frequencies are not comparable with the autosomes.
        if self.config.genome.is_hemizygous_x(site.chrom, site.pos):
            c.x_het += het
            c.x_homalt += g == HOM_ALT
            if has_ad:
                idx, bins = self._ab_bins(site, np.flatnonzero(het))
                np.add.at(c.x_ab, (idx, bins), 1)
            return

        c.het += het
        c.homalt += g == HOM_ALT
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

        # Frequency class from founders only; the carrier spectrum from the
        # spectrum set, which also leaves out close relatives (decision 0012).
        fg = g[self.founder_idx]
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
            window = c.window_counts[key] = np.zeros(2, dtype=np.int64)
        window += (1, int(nonref.sum()))
        if self.as_carrier:
            self._sharing(g)
        if carriers == 0:
            return  # seen only in non-founders; nothing more to count
        af = fg[fg > 0].sum() / (2 * called) if called else 0.0
        cls = SINGLETON if carriers == 1 else (COMMON if af >= self.config.common_af else RARE)

        if site.is_snv:
            if site.is_transition:
                c.class_ti[cls] += 1
                c.ti += nonref
            else:
                c.class_tv[cls] += 1
                c.tv += nonref

        if cls == SINGLETON:
            s = int(self.founder_idx[np.argmax(fg > 0)])
            c.single[s] += 1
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

        if c.n_trios and cls != RARE:
            if cls == SINGLETON:
                self._transmission(g, c.rare_inf, c.rare_tx)
                if self.merged:
                    self._transmission(g_unknown, c.rare_inf_u, c.rare_tx_u)
            else:
                self._transmission(g, c.common_inf, c.common_tx)
                if self.merged:
                    self._transmission(g_unknown, c.common_inf_u, c.common_tx_u)

    def _sharing(self, g: np.ndarray) -> None:
        """Count rare-variant sharing for every relative pair with a carrier at this site."""
        carriers = np.flatnonzero(g > 0)
        if len(carriers) == 0 or len(carriers) > self.max_carriers:
            return  # too common for any pair's rare class
        c = self.counters
        dose = g[carriers].astype(np.int64)  # 1 or 2 alternate alleles per carrier
        for i in carriers.tolist():
            for p, d, j in self.as_carrier.get(i, ()):
                if g[j] < 0:
                    continue
                shared = int(g[j] > 0)
                inside = self.family[p, carriers]
                others = len(carriers) - int(inside.sum())
                if others == 0:
                    c.private_inf[p, d] += 1
                    c.private_shared[p, d] += shared
                elif others <= self.rare_cap[p] and g[i] == HET:
                    alt = int(dose[~inside].sum())
                    c.rare_shared_inf[p, d] += 1
                    c.rare_shared[p, d] += shared
                    c.rare_alt[p, d] += alt
                    c.rare_alt_sq[p, d] += alt * alt

    def _transmission(self, g: np.ndarray, informative_out: np.ndarray, transmitted_out: np.ndarray) -> None:
        """Add informative parental hets (one parent het, the other hom-ref,
        child called) and how many the child inherited, per trio."""
        gf, gm, gc = g[self.father], g[self.mother], g[self.child]
        informative = (((gf == HET) & (gm == HOM_REF)) | ((gm == HET) & (gf == HOM_REF))) & (gc >= 0)
        informative_out += informative
        transmitted_out += informative & (gc > 0)


#: Block key for records with no position (skipped multi-allelic records).
UNPLACED = ("", -1)


def block_key(chrom: str, pos: int, block_size: int) -> tuple[str, int]:
    """Bootstrap block of a 1-based position: ``(contig, (pos - 1) // size)``."""
    return chrom, (pos - 1) // block_size


class BlockAccumulator:
    """Feeds sites into one :class:`Counters` per genomic block.

    The comparison bootstrap resamples genomic blocks, so it needs each
    block's counters rather than only their sum. The blocks partition the
    sites, so merging them gives exactly what :class:`Accumulator` gives for
    the same stream (this is a property test).

    Parameters
    ----------
    block_size
        Block length in base pairs.
    """

    def __init__(self, pedigree: Pedigree, config: RunConfig, controls: ControlSet | None,
                 block_size: int):
        self.pedigree, self.config, self.controls = pedigree, config, controls
        self.block_size = block_size
        self.blocks: dict[tuple[str, int], Accumulator] = {}

    def add(self, site: Site | None) -> None:
        key = UNPLACED if site is None else block_key(site.chrom, site.pos, self.block_size)
        acc = self.blocks.get(key)
        if acc is None:
            acc = self.blocks[key] = Accumulator(self.pedigree, self.config, self.controls)
        acc.add(site)

    @property
    def counters(self) -> dict[tuple[str, int], Counters]:
        """Block key to that block's counters."""
        return {key: acc.counters for key, acc in self.blocks.items()}


def merge_blocks(
    into: dict[tuple[str, int], Counters], other: dict[tuple[str, int], Counters]
) -> dict[tuple[str, int], Counters]:
    """Merge per-block counters from two parts of a scan, key by key."""
    for key, c in other.items():
        if key in into:
            into[key].merge(c)
        else:
            into[key] = c
    return into
