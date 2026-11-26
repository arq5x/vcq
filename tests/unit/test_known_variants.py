"""The variant-key set a gnomAD bundle uses to mark a cohort's variants as known or novel."""

from __future__ import annotations

import pickle

import numpy as np

from vcq.expectations.known import KnownVariants, variant_key


def test_keys_ignore_the_chr_prefix_and_nothing_else():
    assert variant_key("chr7", 100, "A", "G") == variant_key("7", 100, "A", "G")
    assert variant_key("chr7", 100, "A", "G") != variant_key("chr7", 100, "A", "T")
    assert variant_key("chr7", 100, "A", "G") != variant_key("chr7", 101, "A", "G")
    assert variant_key("chr7", 100, "AT", "A") != variant_key("chr7", 100, "A", "AT")
    assert variant_key("chr1", 100, "A", "G") != variant_key("chr10", 100, "A", "G")


def test_contains_finds_exactly_the_stored_variants():
    stored = [("chr1", p, "C", "T") for p in range(10, 1000, 7)] + [("chrX", 5, "G", "GA")]
    known = KnownVariants.from_variants(stored + stored[:3])  # duplicates collapse
    assert len(known) == len(stored)
    assert all(known.contains(*v) for v in stored)
    assert not known.contains("chr1", 11, "C", "T")
    assert not known.contains("chrX", 5, "G", "GAA")
    assert not KnownVariants.from_keys([]).contains("chr1", 10, "C", "T")


def test_a_loaded_set_is_memory_mapped_and_pickles_as_its_path(tmp_path):
    known = KnownVariants.from_variants([("chr2", p, "A", "C") for p in range(1, 5000)])
    path = str(tmp_path / "keys.npy")
    known.save(path)
    loaded = KnownVariants.load(path)
    assert isinstance(loaded.keys, np.memmap)
    blob = pickle.dumps(loaded)
    assert len(blob) < 1000  # the path, not 5,000 keys
    back = pickle.loads(blob)
    assert back.contains("2", 4999, "A", "C") and not back.contains("2", 5000, "A", "C")
    in_memory = pickle.loads(pickle.dumps(known))
    assert in_memory.contains("chr2", 1, "A", "C") and in_memory.path is None
