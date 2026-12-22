"""Variants a reference panel holds, so a cohort's variants can be marked known or novel.

Each variant is stored as a 64-bit key: the first eight bytes of a BLAKE2b
hash of ``contig:pos:ref:alt``, with the contig's ``chr`` prefix removed so
``chr1`` and ``1`` match. The keys are kept sorted and looked up by binary
search, about 8 bytes per variant (30 million variants take 240 MB). Two
different variants share a key with probability about ``n / 2**64`` per
lookup (under 1e-11 for 100 million variants), so a novel variant is
reported as known essentially never.

Variants match only when written the same way: split multi-allelic records
(``bcftools norm -m-``) and left-align indels against the reference
(``bcftools norm -f ref.fa``), as gnomAD's sites VCFs are.
"""

from __future__ import annotations

import hashlib
from array import array
from collections.abc import Iterable
from typing import Protocol

import numpy as np

from vcq.config import core_name


class VariantLookup(Protocol):
    """What a scan asks of a bundle's variants (:class:`KeyLookup`, or a version 10 ``VariantIndex``)."""

    #: Whether :meth:`status` can return 2 (the bundle records gnomAD's filtered variants).
    has_filtered: bool

    def status(self, chrom: str, pos: int, ref: str, alt: str) -> int:
        """0 if the panel lacks the variant, 1 if it holds it as PASS, 2 if gnomAD filtered it."""
        ...


def variant_key(chrom: str, pos: int, ref: str, alt: str) -> int:
    """The 64-bit key of one variant; ``chr1`` and ``1`` give the same key."""
    text = f"{core_name(chrom)}:{pos}:{ref}:{alt}".encode()
    return int.from_bytes(hashlib.blake2b(text, digest_size=8).digest(), "little")


class KeyCollector:
    """Accumulates variant keys compactly (8 bytes each) while a panel is read."""

    def __init__(self) -> None:
        self._keys = array("Q")

    def add(self, chrom: str, pos: int, ref: str, alt: str) -> None:
        self._keys.append(variant_key(chrom, pos, ref, alt))

    def __len__(self) -> int:
        return len(self._keys)

    def finish(self) -> "KnownVariants":
        return KnownVariants.from_keys(np.frombuffer(self._keys, dtype=np.uint64))


class KnownVariants:
    """A sorted set of variant keys with exact-match lookup.

    Loaded from disk the array is memory-mapped, and it pickles as its path,
    so scan workers each map the same file instead of receiving a copy.

    Parameters
    ----------
    keys
        Sorted, unique ``uint64`` keys, shape ``(n,)``.
    path
        The ``.npy`` file the keys were loaded from, if any.
    """

    def __init__(self, keys: np.ndarray, path: str | None = None):
        self.keys = keys
        self.path = path

    @classmethod
    def from_keys(cls, keys: Iterable[int] | np.ndarray) -> "KnownVariants":
        return cls(np.unique(np.asarray(keys, dtype=np.uint64)))

    @classmethod
    def from_variants(cls, variants: Iterable[tuple[str, int, str, str]]) -> "KnownVariants":
        """From ``(chrom, pos, ref, alt)`` tuples."""
        collector = KeyCollector()
        for chrom, pos, ref, alt in variants:
            collector.add(chrom, pos, ref, alt)
        return collector.finish()

    def __len__(self) -> int:
        return len(self.keys)

    def contains(self, chrom: str, pos: int, ref: str, alt: str) -> bool:
        """True if the variant is in the set."""
        return self.contains_key(variant_key(chrom, pos, ref, alt))

    def contains_key(self, key: int) -> bool:
        """True if a key from :func:`variant_key` is in the set."""
        key = np.uint64(key)
        i = int(np.searchsorted(self.keys, key))
        return i < len(self.keys) and self.keys[i] == key

    def save(self, path: str) -> None:
        np.save(path, np.asarray(self.keys, dtype=np.uint64), allow_pickle=False)

    @classmethod
    def load(cls, path: str) -> "KnownVariants":
        keys = np.load(path, mmap_mode="r", allow_pickle=False)
        if keys.dtype != np.uint64 or keys.ndim != 1:
            raise ValueError(f"{path}: not a variant-key file (expected a 1-D uint64 array)")
        return cls(keys, path)

    def __getstate__(self) -> dict:
        if self.path is not None:
            return {"path": self.path}
        return {"keys": np.asarray(self.keys), "path": None}

    def __setstate__(self, state: dict) -> None:
        if state.get("keys") is None:
            loaded = KnownVariants.load(state["path"])
            self.keys, self.path = loaded.keys, loaded.path
        else:
            self.keys, self.path = state["keys"], None


class KeyLookup:
    """The :class:`vcq.expectations.variant_index.VariantIndex` lookup over version 4-9 key files.

    Parameters
    ----------
    known
        Every variant the panel holds.
    filtered
        The subset that failed gnomAD's filters; ``None`` before version 6.
    """

    def __init__(self, known: KnownVariants, filtered: KnownVariants | None = None):
        self.known = known
        self.filtered = filtered
        self.has_filtered = filtered is not None

    def status(self, chrom: str, pos: int, ref: str, alt: str) -> int:
        """1 (PASS) or 2 (filtered) for a variant the panel holds, else 0, as ``VariantIndex.status``."""
        key = variant_key(chrom, pos, ref, alt)
        if not self.known.contains_key(key):
            return 0
        return 2 if self.filtered is not None and self.filtered.contains_key(key) else 1

    def __len__(self) -> int:
        return len(self.known)
