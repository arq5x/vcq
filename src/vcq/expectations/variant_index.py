"""Every variant a gnomAD bundle holds, stored by position (bundle version 10).

A run asks two things of a bundle about each of its own variants: is it in
gnomAD, and did gnomAD's filters fail it (docs/expectations/gnomad.md). It
also asks whether gnomAD has any record near a position
(:meth:`VariantIndex.within`). Versions 4 to 9 answered the first two with
sorted 64-bit hashes of ``contig:pos:ref:alt`` (8 bytes a variant, which do
not compress) and the third with a list of occupied 10 bp bins. This module
answers all three from one table per contig, sorted by position, with one
16-bit word per variant, and a second 16-bit word for variants other than
SNVs (docs/decisions/0031):

* the alleles (:func:`allele_code`). An SNV between A, C, G and T is coded
  exactly as ``4 * ref + alt`` (0 to 15). Any other variant gets a 30-bit
  hash of ``ref>alt``: 14 bits in the first word (16 to 16,383) and 16 in
  the second. Two such variants at one position share a code about once in
  a billion pairs; a cohort variant absent from gnomAD is then read as
  known.
* bits 0 and 1 of the first word: the status, :data:`PASS`,
  :data:`FILTERED` or :data:`MARGIN` (a record read past an exome's targets
  for occupancy only, never reported as known).

Positions are stored as gaps from the previous variant, byte-shuffled and
compressed with zstd in blocks of :data:`BLOCK` bp, so a lookup decodes only
the block it falls in. The second word is stored for non-SNVs only. On
gnomAD v4.1 genome records this takes about 1.4 bytes a variant on disk; a
decoded block takes 8 bytes a variant in memory.

Variants match only when written the same way: split multi-allelic records
(``bcftools norm -m-``) and left-align indels (``bcftools norm -f ref.fa``),
as gnomAD's sites VCFs are.
"""

from __future__ import annotations

import hashlib
import json
import os
import struct
from array import array
from collections import OrderedDict

import numpy as np

from vcq.config import core_name

try:  # Python 3.14 and later
    from compression import zstd as _zstd

    def compress(data: bytes) -> bytes:
        return _zstd.compress(data, level=19)

    def decompress(data: bytes) -> bytes:
        return _zstd.decompress(data)

except ImportError:  # pragma: no cover - exercised on Python < 3.14
    import zstandard as _zstandard

    def compress(data: bytes) -> bytes:
        return _zstandard.ZstdCompressor(level=19).compress(data)

    def decompress(data: bytes) -> bytes:
        return _zstandard.ZstdDecompressor().decompress(data)


#: Status of a variant in the index; 0 means absent.
ABSENT, PASS, FILTERED, MARGIN = 0, 1, 2, 3

#: Width in bp of the blocks compressed, and decoded, separately.
BLOCK = 1_000_000

#: Width in bp of the occupancy bins :meth:`VariantIndex.within` uses, as in version 9.
OCCUPANCY_BIN = 10

#: Decoded blocks kept per index; a scan reads positions in order, so few are needed.
CACHE_BLOCKS = 8

MAGIC = b"VCQSITES2\n"
_BASES = {"A": 0, "C": 1, "G": 2, "T": 3}
_N_LOW = (1 << 14) - 16
_LOW = (1 << 14) - 1


def allele_code(ref: str, alt: str) -> int:
    """The 30-bit code of a variant's alleles at its position (see the module docstring).

    Bits 0 to 13 go in a variant's first word (0 to 15 for an SNV, 16 to
    16,383 otherwise) and bits 14 to 29 in its second (0 for an SNV).
    """
    r, a = _BASES.get(ref.upper()), _BASES.get(alt.upper())
    if len(ref) == 1 and len(alt) == 1 and r is not None and a is not None:
        return 4 * r + a
    digest = hashlib.blake2b(f"{ref.upper()}>{alt.upper()}".encode(), digest_size=8).digest()
    h = int.from_bytes(digest, "little")
    return (16 + h % _N_LOW) | (((h >> 32) & 0xFFFF) << 14)


def _empty() -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    return np.zeros(0, np.uint32), np.zeros(0, np.uint16), np.zeros(0, np.uint16)


def _shuffle(a: np.ndarray) -> bytes:
    """Byte-shuffle: byte 0 of every value, then byte 1, ... (compresses far better)."""
    return np.ascontiguousarray(a.view(np.uint8).reshape(-1, a.itemsize).T).tobytes()


def _unshuffle(data: bytes, dtype: type, n: int) -> np.ndarray:
    size = np.dtype(dtype).itemsize
    return np.ascontiguousarray(np.frombuffer(data, dtype=np.uint8).reshape(size, n).T).view(dtype).ravel()


class IndexBuilder:
    """Collects variants while a panel is read, about 8 bytes each."""

    def __init__(self) -> None:
        self._pos: dict[str, array] = {}
        self._word: dict[str, array] = {}
        self._ext: dict[str, array] = {}

    def _start(self, core: str) -> None:
        if core not in self._pos:
            self._pos[core], self._word[core], self._ext[core] = array("I"), array("H"), array("H")

    def add(self, chrom: str, pos: int, ref: str, alt: str, status: int) -> None:
        core = core_name(chrom)
        self._start(core)
        code = allele_code(ref, alt)
        self._pos[core].append(pos)
        self._word[core].append(((code & _LOW) << 2) | status)
        self._ext[core].append(code >> 14)

    def merge(self, other: "IndexBuilder") -> None:
        """Add another builder's variants (from another part of the panel)."""
        for core in other._pos:
            self._start(core)
            self._pos[core].extend(other._pos[core])
            self._word[core].extend(other._word[core])
            self._ext[core].extend(other._ext[core])

    def finish(self) -> "VariantIndex":
        contigs = {}
        for core in self._pos:
            pos = np.frombuffer(self._pos[core], dtype=np.uint32)
            word = np.frombuffer(self._word[core], dtype=np.uint16)
            ext = np.frombuffer(self._ext[core], dtype=np.uint16)
            contigs[core] = _sorted_unique(pos, word, ext)
        return VariantIndex(contigs)


def _sorted_unique(pos: np.ndarray, word: np.ndarray, ext: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Sort by position then code; one entry per ``(pos, code)``.

    A variant listed twice keeps its highest status (FILTERED over PASS),
    as version 9 reported a variant in both key sets as filtered.
    """
    code = (ext.astype(np.uint32) << 14) | (word >> 2)
    order = np.lexsort((word & 3, code, pos))
    pos, word, ext, code = pos[order], word[order], ext[order], code[order]
    if len(pos) > 1:
        last = np.ones(len(pos), dtype=bool)
        last[:-1] = (pos[1:] != pos[:-1]) | (code[1:] != code[:-1])
        pos, word, ext = pos[last], word[last], ext[last]
    return (
        np.ascontiguousarray(pos, dtype=np.uint32),
        np.ascontiguousarray(word, dtype=np.uint16),
        np.ascontiguousarray(ext, dtype=np.uint16),
    )


class VariantIndex:
    """Variants by contig and position, each with a status; see the module docstring.

    Held either in memory (after a build) or as files written by
    :meth:`save`, read one block at a time. It pickles as its directory, so
    scan workers each read the files instead of receiving a copy.

    Parameters
    ----------
    contigs
        Core contig name to ``(pos, word, ext)``: sorted ``uint32``
        positions, ``uint16`` first words and ``uint16`` second words (0 for
        SNVs), shape ``(n,)`` each. ``None`` when ``directory`` is given.
    directory
        Folder of ``<contig>.sites`` files written by :meth:`save`.
    """

    has_filtered = True

    def __init__(
        self, contigs: dict[str, tuple[np.ndarray, np.ndarray, np.ndarray]] | None = None, directory: str | None = None
    ):
        self._contigs = contigs
        self.directory = directory
        self._headers: dict[str, dict | None] = {}
        self._cache: OrderedDict[tuple[str, int], tuple[np.ndarray, np.ndarray, np.ndarray]] = OrderedDict()

    # ------------------------------------------------------------ lookups
    def status(self, chrom: str, pos: int, ref: str, alt: str) -> int:
        """:data:`PASS` or :data:`FILTERED` for a variant the panel holds, else :data:`ABSENT`."""
        positions, words, exts = self._block(core_name(chrom), (pos - 1) // BLOCK)
        i = int(np.searchsorted(positions, pos, side="left"))
        code = allele_code(ref, alt)
        low, high = code & _LOW, code >> 14
        while i < len(positions) and positions[i] == pos:
            if int(words[i]) >> 2 == low and int(exts[i]) == high:
                s = int(words[i]) & 3
                return ABSENT if s == MARGIN else s
            i += 1
        return ABSENT

    def within(self, chrom: str, pos: np.ndarray, d: int) -> np.ndarray:
        """Whether any record (PASS, filtered or margin) lies within ``d`` bp of each position.

        As in version 9, positions are compared by :data:`OCCUPANCY_BIN` bp
        bins: True where a bin holding a record overlaps ``[pos - d, pos + d]``.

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
        ndarray of bool, shape ``(n,)``.
        """
        core = core_name(chrom)
        pos = np.asarray(pos, dtype=np.int64)
        out = np.zeros(pos.shape, dtype=bool)
        lo = (np.maximum(pos - d, 1) - 1) // OCCUPANCY_BIN
        hi = (pos + d - 1) // OCCUPANCY_BIN
        first = lo * OCCUPANCY_BIN + 1  # first and last bp the bins cover
        last = (hi + 1) * OCCUPANCY_BIN
        for block in np.unique(np.concatenate([(first - 1) // BLOCK, (last - 1) // BLOCK])):
            positions = self._block(core, int(block))[0]
            if len(positions):
                out |= np.searchsorted(positions, first, side="left") < np.searchsorted(positions, last, side="right")
        return out

    def contigs(self) -> list[str]:
        """Core names of the contigs that hold at least one variant."""
        if self._contigs is not None:
            return [c for c, parts in self._contigs.items() if len(parts[0])]
        return sorted(f[: -len(".sites")] for f in os.listdir(self.directory) if f.endswith(".sites"))

    def counts(self) -> dict[str, int]:
        """Number of variants by status name (``pass``, ``filtered``, ``margin``)."""
        totals = np.zeros(4, dtype=np.int64)
        for core in self.contigs():
            if self._contigs is not None:
                words = self._contigs[core][1]
                totals += np.bincount(words & 3, minlength=4)
            else:
                totals += np.array(self._header(core)["status_counts"])
        return {"pass": int(totals[PASS]), "filtered": int(totals[FILTERED]), "margin": int(totals[MARGIN])}

    def __len__(self) -> int:
        c = self.counts()
        return c["pass"] + c["filtered"]

    # -------------------------------------------------------------- blocks
    def _block(self, core: str, block: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        if self._contigs is not None:
            pos, word, ext = self._contigs.get(core, _empty())
            lo, hi = np.searchsorted(pos, [block * BLOCK + 1, (block + 1) * BLOCK + 1])
            return pos[lo:hi], word[lo:hi], ext[lo:hi]
        key = (core, block)
        hit = self._cache.get(key)
        if hit is not None:
            self._cache.move_to_end(key)
            return hit
        decoded = self._read_block(core, block)
        self._cache[key] = decoded
        if len(self._cache) > CACHE_BLOCKS:
            self._cache.popitem(last=False)
        return decoded

    def _header(self, core: str) -> dict | None:
        if core not in self._headers:
            path = os.path.join(self.directory, f"{core}.sites")
            if not os.path.exists(path):
                self._headers[core] = None
            else:
                with open(path, "rb") as handle:
                    if handle.read(len(MAGIC)) != MAGIC:
                        raise ValueError(f"{path}: not a vcq sites file")
                    (size,) = struct.unpack("<I", handle.read(4))
                    header = json.loads(handle.read(size))
                header["data_start"] = len(MAGIC) + 4 + size
                header["blocks"] = {b[0]: b[1:] for b in header["blocks"]}
                self._headers[core] = header
        return self._headers[core]

    def _read_block(self, core: str, block: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        header = self._header(core)
        entry = header["blocks"].get(block) if header is not None else None
        if entry is None:
            return _empty()
        n, offset, n_pos, n_word, n_ext = entry
        with open(os.path.join(self.directory, f"{core}.sites"), "rb") as handle:
            handle.seek(header["data_start"] + offset)
            raw = handle.read(n_pos + n_word + n_ext)
        gaps = _unshuffle(decompress(raw[:n_pos]), np.uint32, n)
        word = _unshuffle(decompress(raw[n_pos : n_pos + n_word]), np.uint16, n)
        hashed = (word >> 2) >= 16
        ext = np.zeros(n, dtype=np.uint16)
        ext[hashed] = _unshuffle(decompress(raw[n_pos + n_word :]), np.uint16, int(hashed.sum()))
        pos = (np.cumsum(gaps, dtype=np.int64) + block * BLOCK).astype(np.uint32)
        return pos, word, ext

    # --------------------------------------------------------------- files
    def save(self, directory: str) -> dict[str, int]:
        """Write one ``<contig>.sites`` file per contig into ``directory``.

        Each file is :data:`MAGIC`, a little-endian ``uint32`` header length,
        a JSON header (contig, block width, per-status counts, and per block
        ``[block, n, offset, bytes of positions, bytes of words, bytes of
        second words]``), then each block's three zstd frames: shuffled
        position gaps (``uint32``, the first from the block's start),
        shuffled first words (``uint16``) and shuffled second words of the
        non-SNVs only (``uint16``).

        Returns
        -------
        dict
            Core contig name to number of variants written.
        """
        os.makedirs(directory, exist_ok=True)
        written = {}
        for core in self.contigs():
            pos, word, ext = self._all(core)
            blocks, frames, offset = [], [], 0
            ids = (pos.astype(np.int64) - 1) // BLOCK
            for block in np.unique(ids):
                lo, hi = np.searchsorted(ids, [block, block + 1])
                p = pos[lo:hi].astype(np.int64)
                gaps = np.diff(p, prepend=int(block) * BLOCK).astype(np.uint32)
                w = word[lo:hi]
                hashed = np.ascontiguousarray(ext[lo:hi][(w >> 2) >= 16])
                a, b, c = compress(_shuffle(gaps)), compress(_shuffle(w)), compress(_shuffle(hashed))
                blocks.append([int(block), int(hi - lo), offset, len(a), len(b), len(c)])
                frames += [a, b, c]
                offset += len(a) + len(b) + len(c)
            header = json.dumps(
                {
                    "contig": core,
                    "block": BLOCK,
                    "n": int(len(pos)),
                    "status_counts": np.bincount(word & 3, minlength=4).tolist(),
                    "blocks": blocks,
                }
            ).encode()
            with open(os.path.join(directory, f"{core}.sites"), "wb") as out:
                out.write(MAGIC + struct.pack("<I", len(header)) + header)
                for frame in frames:
                    out.write(frame)
            written[core] = int(len(pos))
        return written

    @classmethod
    def load(cls, directory: str) -> "VariantIndex":
        if not os.path.isdir(directory):
            raise ValueError(f"{directory}: the bundle's sites folder is missing; keep the bundle's files together")
        return cls(directory=directory)

    def _all(self, core: str) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        if self._contigs is not None:
            return self._contigs[core]
        header = self._header(core)
        parts = [self._read_block(core, b) for b in sorted(header["blocks"])]
        return tuple(np.concatenate([part[i] for part in parts]) for i in range(3))

    def __getstate__(self) -> dict:
        if self.directory is not None:
            return {"directory": self.directory}
        return {"contigs": self._contigs}

    def __setstate__(self, state: dict) -> None:
        self.__init__(contigs=state.get("contigs"), directory=state.get("directory"))
