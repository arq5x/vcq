"""The headline's precision line reads a real run's JSON."""

from __future__ import annotations

import math

import vcq
from vcq.headline import precision


def test_precision_from_a_run(tiny, tiny_kwargs):
    d = vcq.run(tiny["modes"]["balanced"]["vcf"], **tiny_kwargs).to_dict()
    assert d["meta"]["singletons_per_mb"] > 0 and math.isfinite(d["meta"]["singletons_per_mb"])
    assert all(e["label"] for e in d["estimates"])
    p = precision(d["estimates"], d["meta"], d["fit"])
    assert p["rows"] and all(r["private_share"] is not None for r in p["rows"])
    assert p["hemizygous"] is not None


def test_run_fit_has_an_autosomal_part_without_hemizygous(tiny, tiny_kwargs):
    d = vcq.run(tiny["modes"]["balanced"]["vcf"], **tiny_kwargs).to_dict()
    names = [i["estimator"] for i in d["fit"]["autosomal"]["heterogeneity"]["fp_per_mb"]["influence"]]
    assert "hemizygous" not in names
    assert "hemizygous" in [i["estimator"] for i in d["fit"]["heterogeneity"]["fp_per_mb"]["influence"]]
