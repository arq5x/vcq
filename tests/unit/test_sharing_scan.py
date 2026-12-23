"""The vectorized rare-variant sharing count equals the per-entry loop it replaced."""

from __future__ import annotations

from dataclasses import replace

import numpy as np
import pytest

from vcq.config import BUILDS, RunConfig
from vcq.scan.counters import Accumulator
from vcq.scan.reader import HET
from vcq.scan.sketch import Pedigree

FIELDS = ("private_inf", "private_shared", "rare_shared_inf", "rare_shared", "rare_alt", "rare_alt_sq")


def loop_sharing(acc: Accumulator, c, g: np.ndarray, kind: int) -> None:
    """The original per-entry loop, kept as the reference."""
    as_carrier: dict[int, list[tuple[int, int, int]]] = {}
    for p, (a, b, _) in enumerate(acc.ped.relatives):
        as_carrier.setdefault(a, []).append((p, 0, b))
        as_carrier.setdefault(b, []).append((p, 1, a))
    carriers = np.flatnonzero(g > 0)
    if len(carriers) == 0 or len(carriers) > acc.max_carriers:
        return
    dose = g[carriers].astype(np.int64)
    for i in carriers.tolist():
        for p, d, j in as_carrier.get(i, ()):
            if g[j] < 0:
                continue
            shared = int(g[j] > 0)
            inside = acc.family[p, carriers]
            others = len(carriers) - int(inside.sum())
            if others == 0:
                c.private_inf[p, d, kind] += 1
                c.private_shared[p, d, kind] += shared
            elif acc.rare_floor[p] <= others <= acc.rare_cap[p] and g[i] == HET:
                partner_label = None if acc.ped.labels is None else acc.ped.labels[j]
                near = acc.family[p]
                peers = 0 if partner_label in (None, "UNKNOWN") else int((acc.ped.labels[~near] == partner_label).sum())
                counted = ~inside if peers < 10 else ~inside & (acc.ped.labels[carriers] == partner_label)
                alt = int(dose[counted].sum())
                c.rare_shared_inf[p, d, kind] += 1
                c.rare_shared[p, d, kind] += shared
                c.rare_alt[p, d, kind] += alt
                c.rare_alt_sq[p, d, kind] += alt * alt


def random_relatives(rng, n: int) -> tuple:
    """Families of 3 to 12 people with random close-relative pairs among them."""
    out, start = [], 0
    while start < n - 2:
        size = min(int(rng.integers(3, 13)), n - start)
        members = np.arange(start, start + size)
        for a in members:
            for b in members:
                if a < b and rng.random() < 0.5:
                    out.append((int(a), int(b), "siblings"))
        start += size + int(rng.integers(0, 4))  # some unrelated samples between families
    return tuple(out)


@pytest.mark.parametrize("labelled", [False, True])
@pytest.mark.parametrize("seed", range(5))
def test_vectorized_sharing_matches_the_loop(seed, labelled):
    rng = np.random.default_rng(seed)
    n = 120
    samples = tuple(f"s{i}" for i in range(n))
    labels = rng.choice(["AFR", "EUR", "SAS", "UNKNOWN"], n, p=[0.5, 0.3, 0.08, 0.12]) if labelled else None
    ped = replace(Pedigree.unrelated(samples), relatives=random_relatives(rng, n), labels=labels)
    acc = Accumulator(ped, RunConfig(genome=BUILDS["sim"]), None)
    acc.ped = ped
    fast, slow = acc.counters, Accumulator(ped, RunConfig(genome=BUILDS["sim"]), None).counters
    for _ in range(3000):
        # Mostly rare sites (1 to 15 carriers), some common, with missing calls.
        g = np.zeros(n, dtype=np.int8)
        k = int(rng.integers(1, 16)) if rng.random() < 0.9 else int(rng.integers(16, 60))
        g[rng.choice(n, size=k, replace=False)] = rng.choice([1, 2], size=k, p=[0.8, 0.2])
        g[rng.random(n) < 0.05] = -1
        kind = int(rng.integers(3))
        acc._sharing(fast, g, kind)
        loop_sharing(acc, slow, g, kind)
    for name in FIELDS:
        np.testing.assert_array_equal(getattr(fast, name), getattr(slow, name), err_msg=name)
    assert fast.private_inf.sum() > 0 and fast.rare_shared_inf.sum() > 0  # both branches exercised


def test_no_relatives_counts_nothing():
    samples = tuple(f"s{i}" for i in range(10))
    acc = Accumulator(Pedigree.unrelated(samples), RunConfig(genome=BUILDS["sim"]), None)
    assert len(acc._e_carrier) == 0
