"""The territory a run is measured over: whole contigs (genome) or capture targets (exome).

A :class:`Territory` is a set of non-overlapping 1-based inclusive intervals
per contig. The scan keeps only sites inside it and the per-Mb denominators
are its size, so a call per Mb means the same thing for a genome and an exome.
Contigs are keyed by their core name (no ``chr``), so a BED named ``chr1``
matches a VCF named ``1`` and the reverse.
"""

from __future__ import annotations

import hashlib
from bisect import bisect_right
from collections.abc import Iterable
from dataclasses import dataclass, field
from functools import cached_property

import numpy as np

from vcq.config import GenomeConfig, UsageError, core_name
from vcq.scan.plan import Region, scanned_mb

_SKIP_PREFIXES = ("track", "browser", "#")


def _merge(spans: np.ndarray) -> np.ndarray:
    """Sort ``(k, 2)`` int64 spans and merge those that overlap or touch.

    Adjacent spans (``end + 1 == next start``) merge too, so base counts and
    fingerprints do not depend on how a BED happened to split an exon.
    """
    if len(spans) == 0:
        return spans.reshape(0, 2).astype(np.int64)
    spans = spans[np.lexsort((spans[:, 1], spans[:, 0]))]
    # Running maximum of earlier ends: a span starts a new group only if it lies
    # beyond everything before it (including a long span that swallows later ones).
    prev_end = np.maximum.accumulate(spans[:, 1])[:-1]
    new_group = np.concatenate(([True], spans[1:, 0] > prev_end + 1))
    group = np.cumsum(new_group) - 1
    starts = spans[new_group, 0]
    ends = np.zeros(len(starts), dtype=np.int64)
    np.maximum.at(ends, group, spans[:, 1])
    return np.stack([starts, ends], axis=1).astype(np.int64)


def _sweep(a: np.ndarray, b: np.ndarray, keep_overlap: bool) -> np.ndarray:
    """Overlap (or remainder) of merged ``(k, 2)`` spans ``a`` with merged spans ``b``.

    Both inputs are sorted, non-overlapping and non-adjacent. With
    ``keep_overlap`` the result is ``a`` inside ``b``; otherwise ``a`` outside it.
    """
    out: list[tuple[int, int]] = []
    j = 0
    for s, e in a.tolist():
        while j < len(b) and b[j, 1] < s:  # b spans wholly before this span stay behind
            j += 1
        cur = s  # first base of the span not yet accounted for
        k = j
        while k < len(b) and b[k, 0] <= e:
            lo, hi = max(int(b[k, 0]), s), min(int(b[k, 1]), e)
            if keep_overlap:
                out.append((lo, hi))
            elif lo > cur:
                out.append((cur, lo - 1))
            cur = hi + 1
            k += 1
        if not keep_overlap and cur <= e:
            out.append((cur, e))
    return _merge(np.array(out, dtype=np.int64))


# eq=False: identity equality, since the interval arrays have no scalar ==.
@dataclass(frozen=True, eq=False)
class Territory:
    """Genomic territory of an assay.

    Parameters
    ----------
    assay
        ``"genome"`` or ``"exome"``.
    intervals
        Per core contig name (no ``chr``), an int64 array of shape ``(k, 2)``
        of 1-based inclusive ``(start, end)`` in bp; sorted, non-overlapping
        and non-adjacent.
    genome
        Build, for the analysed contigs, X and its PAR.
    source
        Provenance for the report. Exome: ``targets`` (basename), ``path``,
        ``padding`` (bp), ``n_intervals`` (after merging), ``n_contigs``,
        ``dropped_contigs`` (sorted names as written in the BED),
        ``n_dropped_intervals``, ``n_clipped``; after :meth:`covering`, also
        ``full_autosome_mb`` and ``full_x_mb``. Empty for a genome.
    full_fingerprint
        Fingerprint before :meth:`covering` restricted the contigs, so a
        bundle built on the whole territory still matches a ``--chroms`` run.
        ``None`` until set.
    """

    assay: str
    intervals: dict[str, np.ndarray]
    genome: GenomeConfig
    source: dict = field(default_factory=dict)
    full_fingerprint: str | None = None

    @classmethod
    def from_regions(
        cls,
        regions: Iterable[Region],
        genome: GenomeConfig,
        assay: str = "genome",
        source: dict | None = None,
    ) -> Territory:
        """Territory from ``(contig, start, end)`` spans, 1-based inclusive.

        Keeps analysed contigs only and merges overlapping and adjacent spans.
        Does not compute ``full_fingerprint``.
        """
        by_core: dict[str, list[tuple[int, int]]] = {}
        for contig, start, end in regions:
            if genome.analyzed(contig):
                by_core.setdefault(core_name(contig), []).append((start, end))
        intervals = {
            core: _merge(np.array(spans, dtype=np.int64)) for core, spans in by_core.items()
        }
        return cls(assay, intervals, genome, dict(source or {}))

    @classmethod
    def from_bed(cls, path: str, padding: int, genome: GenomeConfig) -> Territory:
        """Exome territory from a capture-target BED.

        Parameters
        ----------
        path
            BED file; ``track``, ``browser`` and ``#`` lines and blank lines
            are skipped, CRLF is tolerated, columns past the third are ignored.
        padding
            bp added to both ends of each target before merging (>= 0).
        genome
            Build. Contigs it does not analyse are dropped and counted; ends
            past a known contig length are clipped and counted.

        Raises
        ------
        UsageError
            Unreadable file, a malformed line (message gives the line number),
            negative padding, or no interval left on analysed contigs.
        """
        if padding < 0:
            raise UsageError(f"{path}: padding must be >= 0, got {padding}")
        try:
            with open(path, "rb") as raw_fh:
                magic = raw_fh.read(2)
            if magic == b"\x1f\x8b" or path.endswith(".gz"):
                raise UsageError(f"{path}: the targets BED is gzip-compressed; decompress it first (gunzip)")
            with open(path, encoding="utf-8") as fh:
                lines = fh.read().splitlines()
        except (OSError, UnicodeDecodeError) as exc:
            raise UsageError(f"{path}: cannot read targets ({exc})") from exc

        kept: dict[str, list[tuple[int, int]]] = {}
        dropped: set[str] = set()
        n_dropped = 0
        n_clipped = 0
        for number, raw in enumerate(lines, start=1):
            line = raw.strip()  # also removes a stray \r
            if not line or line.startswith(_SKIP_PREFIXES):
                continue
            cols = line.split()
            if len(cols) < 3:
                raise UsageError(f"{path}:{number}: expected chrom, start, end; got {len(cols)} column(s)")
            name = cols[0]
            try:
                start, end = int(cols[1]), int(cols[2])
            except ValueError:
                raise UsageError(f"{path}:{number}: start and end must be integers") from None
            if start < 0 or end <= start:
                raise UsageError(f"{path}:{number}: need 0 <= start < end, got {start} and {end}")
            if not genome.analyzed(name):
                dropped.add(name)
                n_dropped += 1
                continue
            core = core_name(name)
            # BED is 0-based half-open; (s, e] is 1-based inclusive (s + 1, e).
            lo, hi = max(1, start + 1 - padding), end + padding
            length = genome.reference_length(core)
            if length > 0 and hi > length:
                hi = length
                n_clipped += 1
                if lo > hi:  # target lies wholly beyond the contig
                    continue
            kept.setdefault(core, []).append((lo, hi))

        if not kept:
            raise UsageError(
                f"{path}: no intervals on analysed contigs (only autosomes 1-22 and X)"
            )
        intervals = {c: _merge(np.array(v, dtype=np.int64)) for c, v in kept.items()}
        source = {
            "targets": path.replace("\\", "/").rsplit("/", 1)[-1],
            "path": path,
            "padding": padding,
            "n_intervals": int(sum(len(a) for a in intervals.values())),
            "n_contigs": len(intervals),
            "dropped_contigs": sorted(dropped),
            "n_dropped_intervals": n_dropped,
            "n_clipped": n_clipped,
        }
        t = cls("exome", intervals, genome, source)
        return cls(t.assay, t.intervals, t.genome, t.source, t.fingerprint())

    def contains_many(self, chrom: str, pos: np.ndarray) -> np.ndarray:
        """Boolean mask of 1-based positions ``pos`` (shape ``(n,)``) inside the territory."""
        pos = np.asarray(pos)
        iv = self.intervals.get(core_name(chrom))
        if iv is None:
            return np.zeros(pos.shape, dtype=bool)
        idx = np.searchsorted(iv[:, 0], pos, side="right") - 1
        return (idx >= 0) & (pos <= iv[np.maximum(idx, 0), 1])

    @cached_property
    def _lists(self) -> dict[str, tuple[list[int], list[int]]]:
        """Per-contig starts and ends as Python lists, for the scalar :meth:`contains`."""
        return {c: (iv[:, 0].tolist(), iv[:, 1].tolist()) for c, iv in self.intervals.items()}

    def contains(self, chrom: str, pos: int) -> bool:
        """True if 1-based ``chrom:pos`` is inside the territory.

        Scalar fast path (no arrays): the scan calls it once per record.
        """
        lists = self._lists.get(core_name(chrom))
        if lists is None:
            return False
        starts, ends = lists
        i = bisect_right(starts, pos) - 1
        return i >= 0 and pos <= ends[i]

    def bases(self, chrom: str, start: int, end: int) -> int:
        """Territory bp inside the 1-based inclusive span ``chrom:start-end``."""
        iv = self.intervals.get(core_name(chrom))
        if iv is None:
            return 0
        lo = np.searchsorted(iv[:, 1], start, side="left")  # first interval ending at or after start
        hi = np.searchsorted(iv[:, 0], end, side="right")  # intervals starting at or before end
        part = iv[lo:hi]
        if len(part) == 0:
            return 0
        return int((np.minimum(part[:, 1], end) - np.maximum(part[:, 0], start) + 1).sum())

    def _combine(self, other: Territory, keep_overlap: bool) -> Territory:
        empty = np.zeros((0, 2), dtype=np.int64)
        intervals = {}
        for core, iv in self.intervals.items():
            res = _sweep(iv, other.intervals.get(core, empty), keep_overlap)
            if len(res):
                intervals[core] = res
        return Territory(self.assay, intervals, self.genome, dict(self.source), self.full_fingerprint)

    def subtract(self, other: Territory) -> Territory:
        """Territory outside ``other``; keeps ``assay``, ``genome``, ``source`` and ``full_fingerprint``.

        Contigs with nothing left are omitted from ``intervals``.
        """
        return self._combine(other, keep_overlap=False)

    def intersect(self, other: Territory) -> Territory:
        """Territory inside ``other``; keeps ``assay``, ``genome``, ``source`` and ``full_fingerprint``.

        Contigs with nothing left are omitted from ``intervals``.
        """
        return self._combine(other, keep_overlap=True)

    def total_bp(self) -> int:
        """Territory size in bp, over every contig held (including X's PAR)."""
        return int(sum((iv[:, 1] - iv[:, 0] + 1).sum() for iv in self.intervals.values()))

    def _cores(self, names: Iterable[str]) -> list[tuple[str, str]]:
        return [(n, core_name(n)) for n in names if core_name(n) in self.intervals]

    def lengths(self, names: Iterable[str]) -> dict[str, int]:
        """Territory bp per VCF contig name; names with no territory are omitted."""
        out = {}
        for name, core in self._cores(names):
            iv = self.intervals[core]
            out[name] = int((iv[:, 1] - iv[:, 0] + 1).sum())
        return out

    def spans(self, names: Iterable[str]) -> list[Region]:
        """Intervals under the given VCF contig names, in ``names`` order."""
        return [
            (name, int(s), int(e))
            for name, core in self._cores(names)
            for s, e in self.intervals[core]
        ]

    def covering(self, names: Iterable[str]) -> Territory:
        """Territory restricted to the contigs in ``names`` (matched by core name).

        ``full_fingerprint`` is kept, computed from the unrestricted territory
        first when it was not set. ``source`` gains ``full_autosome_mb`` and
        ``full_x_mb``, the unrestricted sizes, so a report shows both the
        whole BED and the part the run covered (kept on repeated calls).
        """
        full = self.full_fingerprint or self.fingerprint()
        keep = {core_name(n) for n in names}
        sub = {c: iv for c, iv in self.intervals.items() if c in keep}
        source = dict(self.source)
        if "full_autosome_mb" not in source:
            source["full_autosome_mb"], source["full_x_mb"] = self._mb()
        return Territory(self.assay, sub, self.genome, source, full)

    def _mb(self) -> tuple[float, float]:
        regions = [(core, int(s), int(e)) for core, iv in self.intervals.items() for s, e in iv]
        return scanned_mb(regions, self.genome)

    @cached_property
    def autosome_mb(self) -> float:
        """Autosomal territory in megabases."""
        return self._mb()[0]

    @cached_property
    def x_mb(self) -> float:
        """Non-PAR X territory in megabases (the PAR is removed)."""
        return self._mb()[1]

    def fingerprint(self) -> str:
        """MD5 hex over contigs (sorted by core name) and their intervals.

        Independent of ``chr`` naming, so the same targets give the same value
        against either VCF convention.
        """
        h = hashlib.md5()
        for core in sorted(self.intervals):
            for s, e in self.intervals[core]:
                h.update(f"{core}\t{s}\t{e}\n".encode())
        return h.hexdigest()

    def to_dict(self) -> dict:
        """JSON-ready summary: assay, size in Mb, fingerprints and ``source``."""
        return {
            "assay": self.assay,
            "autosome_mb": self.autosome_mb,
            "x_mb": self.x_mb,
            "fingerprint": self.fingerprint(),
            "full_fingerprint": self.full_fingerprint,
            **self.source,
        }
