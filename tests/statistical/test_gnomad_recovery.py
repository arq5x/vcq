"""Statistical recovery on coalescent simulations (slow; needs msprime)."""

import sys
from pathlib import Path

import pytest

msprime = pytest.importorskip("msprime")
# The panel simulator is shared with benchmarks/validate_gnomad_projection.py.
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "benchmarks"))

from simulate_panel import inject_errors, simulate  # noqa: E402

from vcq.config import SIMULATED  # noqa: E402
from vcq.expectations.gnomad import build_provider  # noqa: E402
from vcq.scan.territory import Territory  # noqa: E402
from vcq.stats.sfs_fit import bin_spectrum, default_bins, fit_errors, scale_fit, shape_fit  # noqa: E402

pytestmark = pytest.mark.slow
WINDOWS, WINDOW_MB = 12, 1.0
MB = WINDOWS * WINDOW_MB


@pytest.fixture(scope="module", params=["one group", "two groups"])
def case(request):
    if request.param == "one group":
        panel, cohort = {"A": 2000}, {"A": 40}
    else:
        panel, cohort = {"A": 2000, "B": 2000}, {"A": 20, "B": 20}
    n = sum(cohort.values())
    sites, spectra, genotypes, carriers = simulate(panel, cohort, WINDOWS, WINDOW_MB, seed=21)
    exp = build_provider(sites, {g: c / n for g, c in cohort.items()},
                         Territory.from_regions([("chr1", 1, round(MB * 1e6))], SIMULATED))
    return n, exp, spectra, genotypes, carriers


def test_projection_predicts_an_independent_cohort(case):
    n, exp, spectra, (het, hom, novel), _ = case
    bins = default_bins(n)
    obs, expected = bin_spectrum(spectra.sum(axis=0), bins), bin_spectrum(exp.carrier_spectrum(n), bins)
    assert scale_fit(obs, expected, MB).ratio == pytest.approx(1.0, abs=0.06)
    assert shape_fit(obs, expected).kl_bits < 5e-3
    assert het == pytest.approx(exp.genotypes["het"], rel=0.06)
    assert hom == pytest.approx(exp.genotypes["homalt"], rel=0.06)
    assert novel == pytest.approx(exp.novel_per_mb, rel=0.25)


@pytest.mark.parametrize("fp, miss", [(5.0, 0.0), (0.0, 0.05), (20.0, 0.10)])
def test_injected_errors_are_recovered(case, fp, miss):
    n, exp, _, _, carriers = case
    observed = inject_errors(carriers, n, WINDOW_MB, fp, miss, seed=4).sum(axis=0)
    e, m = fit_errors(observed, lambda x: exp.carrier_spectrum(n, x), n, MB)
    assert e == pytest.approx(fp, abs=1.0)
    assert m == pytest.approx(miss, abs=0.03)
