"""Difficult regions: places where short-read calls are least trustworthy.

Segmental duplications, falsely duplicated sequence, centromeres, telomeres,
the X pseudoautosomal regions and named loci (for example 17q21.31) are set
aside from the main estimates and reported as their own slice. A
:class:`DifficultRegions` holds one :class:`Region` per category or named
locus. A region's intervals are a genome :class:`~vcq.scan.territory.Territory`,
so overlap, subtraction and base counts reuse that code. Regions may overlap
each other; :meth:`DifficultRegions.union` counts shared bases once.
"""

from __future__ import annotations

import gzip
import hashlib
from dataclasses import dataclass
from functools import cached_property
from importlib import resources

from vcq.config import GenomeConfig, UsageError, core_name
from vcq.scan.territory import Territory

CATEGORIES = ("segdup", "false_dup", "centromere", "telomere", "par", "locus", "user")

_SKIP_PREFIXES = ("track", "browser", "#")
_SHIPPED_BUILDS = {"GRCh37": "GRCh37", "b37": "GRCh37", "GRCh38": "GRCh38"}


@dataclass(frozen=True)
class Region:
    """One difficult region.

    Parameters
    ----------
    key
        The category for a category region, ``locus:<name>`` for a named locus.
    category
        One of :data:`CATEGORIES`.
    label
        Human text for the report, e.g. ``17q21.31 (MAPT, KANSL1, LRRC37A)``.
    intervals
        Genome territory (1-based inclusive, keyed by core contig name).
    """

    key: str
    category: str
    label: str
    intervals: Territory


def _union(parts: list[Territory], genome: GenomeConfig) -> Territory:
    spans = [(core, int(s), int(e)) for t in parts for core, iv in t.intervals.items() for s, e in iv]
    return Territory.from_regions(spans, genome)


def _read_bed_lines(path: str) -> list[str]:
    try:
        with open(path, "rb") as raw:
            gz = raw.read(2) == b"\x1f\x8b"  # magic bytes, so a misnamed file still reads
        opener = gzip.open if gz else open
        with opener(path, "rt", encoding="utf-8") as fh:
            return fh.read().splitlines()
    except (OSError, UnicodeDecodeError, EOFError) as exc:
        raise UsageError(f"{path}: cannot read difficult-region BED ({exc})") from exc


@dataclass(frozen=True)
class DifficultRegions:
    """The difficult regions of a build.

    Parameters
    ----------
    genome
        Build; its analysed contigs and PAR apply.
    regions
        Regions in report order; :meth:`classify` returns indexes into this.
    sources
        Provenance strings (file paths, or ``shipped:<build>``).
    full_fingerprint
        Fingerprint before :meth:`restricted` cut the regions to a run's
        contigs, so a bundle built on the whole genome still matches a
        ``--chroms`` run. ``None`` until restricted.
    """

    genome: GenomeConfig
    regions: tuple[Region, ...]
    sources: tuple[str, ...]
    full_fingerprint: str | None = None

    @classmethod
    def from_beds(cls, paths: list[str], genome: GenomeConfig, with_par: bool = True) -> DifficultRegions:
        """Regions from BED files (plain or gzip).

        Columns are ``chrom start end [category [name [label]]]``. A missing
        category is ``user``. Fields split on tabs when the line has one (so a label
        may hold spaces), else on whitespace. A line with a ``name`` always becomes
        ``locus:<name>``, whatever its category column. A ``name`` makes a ``locus:<name>`` region whose
        label is the sixth column, else the name. BED is 0-based half-open.
        ``track``, ``browser``, ``#`` and blank lines are skipped. Contigs the
        build does not analyse are dropped silently.

        Parameters
        ----------
        paths
            BED files, merged by region key.
        genome
            Build.
        with_par
            Add a ``par`` region from ``genome.par`` on X.

        Raises
        ------
        UsageError
            Unreadable file, malformed line (message gives ``path:line``),
            unknown category, or ``locus`` without a name.
        """
        spans: dict[str, list[tuple[str, int, int]]] = {}
        meta: dict[str, tuple[str, str]] = {}  # key -> (category, label)
        if with_par and genome.par:
            spans["par"] = [(core_name(genome.x_chrom), s, e) for s, e in genome.par]
            meta["par"] = ("par", "Pseudoautosomal regions")
        for path in paths:
            for number, raw in enumerate(_read_bed_lines(path), start=1):
                line = raw.strip()
                if not line or line.startswith(_SKIP_PREFIXES):
                    continue
                cols = line.split("\t") if "\t" in line else line.split()
                where = f"{path}:{number}"
                if len(cols) < 3:
                    raise UsageError(f"{where}: expected chrom, start, end; got {len(cols)} column(s)")
                try:
                    start, end = int(cols[1]), int(cols[2])
                except ValueError:
                    raise UsageError(f"{where}: start and end must be integers") from None
                if start < 0 or end <= start:
                    raise UsageError(f"{where}: need 0 <= start < end, got {start} and {end}")
                category = cols[3].strip() if len(cols) > 3 and cols[3].strip() not in ("", ".") else "user"
                name = cols[4].strip() if len(cols) > 4 and cols[4].strip() not in ("", ".") else ""
                if name:
                    category = "locus"
                    key = f"locus:{name}"
                    label = cols[5].strip() if len(cols) > 5 and cols[5].strip() else name
                else:
                    if category not in CATEGORIES:
                        raise UsageError(f"{where}: unknown category {category!r}; use one of {', '.join(CATEGORIES)}")
                    if category == "locus":
                        raise UsageError(f"{where}: a locus line needs a name in column 5")
                    key, label = category, category
                if not genome.analyzed(cols[0]):
                    continue
                spans.setdefault(key, []).append((cols[0], start + 1, end))
                meta.setdefault(key, (category, label))
        regions = tuple(
            Region(key, meta[key][0], meta[key][1], Territory.from_regions(sp, genome)) for key, sp in spans.items()
        )
        return cls(genome, regions, tuple(paths))

    @classmethod
    def shipped(cls, genome: GenomeConfig) -> DifficultRegions | None:
        """The regions vcq ships for ``genome``, or ``None``.

        ``None`` for builds other than GRCh37/GRCh38 (``b37`` is GRCh37) and
        when the packaged ``data/difficult/<build>.bed.gz`` is absent.
        """
        build = _SHIPPED_BUILDS.get(genome.name)
        if build is None:
            return None
        path = resources.files("vcq").joinpath("data", "difficult", f"{build}.bed.gz")
        if not path.is_file():
            return None
        found = cls.from_beds([str(path)], genome, with_par=True)
        return cls(found.genome, found.regions, (f"shipped:{build}",))

    @classmethod
    def combine(cls, a: DifficultRegions | None, b: DifficultRegions | None) -> DifficultRegions | None:
        """Shipped plus user regions: same keys are unioned, new keys appended.

        Either argument may be ``None``; both ``None`` gives ``None``. The
        first region's category and label win for a shared key.
        """
        if a is None or b is None:
            return a if b is None else b
        merged: dict[str, Region] = {r.key: r for r in a.regions}
        for r in b.regions:
            if r.key in merged:
                old = merged[r.key]
                merged[r.key] = Region(old.key, old.category, old.label, _union([old.intervals, r.intervals], a.genome))
            else:
                merged[r.key] = r
        return cls(a.genome, tuple(merged.values()), a.sources + b.sources)

    @cached_property
    def _union(self) -> Territory:
        return _union([r.intervals for r in self.regions], self.genome)

    def union(self) -> Territory:
        """All regions together; a base in several regions counts once."""
        return self._union

    def fingerprint(self) -> str:
        """MD5 hex over every region's key and intervals, sorted by key.

        Independent of ``chr`` naming and of region order.
        """
        h = hashlib.md5()
        for r in sorted(self.regions, key=lambda r: r.key):
            h.update(f"{r.key}\t{r.intervals.fingerprint()}\n".encode())
        return h.hexdigest()

    def bundle_fingerprint(self) -> str:
        """Fingerprint of the whole-genome regions, for matching bundles.

        A ``--chroms`` run restricts the regions, which changes
        :meth:`fingerprint`; this stays the same.
        """
        return self.full_fingerprint or self.fingerprint()

    def classify(self, chrom: str, pos: int) -> tuple[int, ...]:
        """Indexes into ``regions`` of every region holding 1-based ``chrom:pos``.

        Empty for a site in the main (non-difficult) genome. The scan calls
        it once per record, so it uses :meth:`Territory.contains` (bisect on
        Python lists), not arrays.
        """
        return tuple(i for i, r in enumerate(self.regions) if r.intervals.contains(chrom, pos))

    def restricted(self, territory: Territory) -> DifficultRegions:
        """Each region intersected with ``territory`` (exome targets, ``--chroms``).

        Regions stay in place, possibly empty, so indexes from
        :meth:`classify` keep meaning the same region.
        """
        regions = tuple(Region(r.key, r.category, r.label, r.intervals.intersect(territory)) for r in self.regions)
        return DifficultRegions(self.genome, regions, self.sources, self.bundle_fingerprint())

    def to_meta(self) -> dict:
        """JSON-ready summary: fingerprint, sources and per region key, category, label, bp."""
        return {
            "fingerprint": self.fingerprint(),
            "sources": list(self.sources),
            "regions": [
                {
                    "key": r.key,
                    "category": r.category,
                    "label": r.label,
                    "bp": r.intervals.total_bp(),
                }
                for r in self.regions
            ],
        }
