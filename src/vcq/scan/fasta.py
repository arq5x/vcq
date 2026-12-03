"""Read stretches of a reference FASTA through its ``.fai`` index.

Plain (uncompressed) FASTA only, so vcq needs no new dependency; the
index is what ``samtools faidx`` writes.
"""

from __future__ import annotations

import os


class Fasta:
    """Random access to an indexed, uncompressed FASTA file.

    Parameters
    ----------
    path
        FASTA path; ``path + ".fai"`` must exist.

    Raises
    ------
    ValueError
        When the index is missing or the file is compressed.
    """

    def __init__(self, path: str):
        index = path + ".fai"
        if not os.path.exists(index):
            raise ValueError(f"{path}: no {index}; index the reference with 'samtools faidx {path}'")
        with open(path, "rb") as handle:
            if handle.read(2) == b"\x1f\x8b":
                raise ValueError(f"{path}: compressed; vcq reads an uncompressed FASTA with a .fai index")
        self.path = path
        #: contig -> (length, byte offset of the first base, bases per line, bytes per line)
        self.contigs: dict[str, tuple[int, int, int, int]] = {}
        with open(index) as handle:
            for line in handle:
                name, length, offset, bases, width = line.split("\t")[:5]
                self.contigs[name] = (int(length), int(offset), int(bases), int(width))

    def _name(self, chrom: str) -> str | None:
        """The index's name for ``chrom``, with or without a ``chr`` prefix."""
        bare = chrom[3:] if chrom.startswith("chr") else chrom
        for name in (chrom, bare, "chr" + bare):
            if name in self.contigs:
                return name
        return None

    def fetch(self, chrom: str, start: int, end: int) -> str | None:
        """Bases ``start`` to ``end`` (1-based, inclusive), uppercase.

        The range is clipped to the contig. Returns ``None`` when the contig
        is not in the index.
        """
        name = self._name(chrom)
        if name is None:
            return None
        length, offset, bases, width = self.contigs[name]
        start, end = max(start, 1), min(end, length)
        if end < start:
            return ""
        first = offset + (start - 1) // bases * width + (start - 1) % bases
        last = offset + (end - 1) // bases * width + (end - 1) % bases
        with open(self.path, "rb") as handle:
            handle.seek(first)
            raw = handle.read(last - first + 1)
        return raw.replace(b"\n", b"").replace(b"\r", b"").decode("ascii").upper()
