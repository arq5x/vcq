"""Transmission rates split by class of site (``details["by_class"]``)."""

from __future__ import annotations

import numpy as np

from vcq.estimators.transmission import by_class
from vcq.scan.counters import TX_CLASSES


def test_rates_and_error_fraction_per_class():
    counts = np.zeros((2, 3, 4), dtype=np.int64)
    counts[0, 0] = [100, 48, 1000, 500]  # snv: 0.48 of 0.50
    counts[1, 0] = [100, 48, 1000, 500]
    counts[0, 2] = [50, 20, 400, 200]  # shared position: 0.40 of 0.50
    rows = {r["class"]: r for r in by_class(counts)}
    assert list(rows) == list(TX_CLASSES)
    assert rows["snv"]["singleton_informative"] == 200 and rows["snv"]["t_singleton"] == 0.48
    assert abs(rows["snv"]["error_fraction"] - 0.04) < 1e-12
    assert abs(rows["shared_position"]["error_fraction"] - 0.2) < 1e-12
    # A class with nothing informative has no rates.
    assert rows["indel"]["t_singleton"] is None and rows["indel"]["error_fraction"] is None


def test_singletons_transmitted_more_often_than_common_give_zero_error():
    counts = np.zeros((1, 3, 4), dtype=np.int64)
    counts[0, 1] = [10, 6, 100, 50]
    assert by_class(counts)[1]["error_fraction"] == 0.0
