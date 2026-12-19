"""titv calibrated from gnomAD recovers injected errors when rare variants have lower Ti/Tv (slow; needs msprime)."""

import sys
from pathlib import Path

import numpy as np
import pytest

msprime = pytest.importorskip("msprime")
# The panel simulator is shared with benchmarks/validate_gnomad_projection.py.
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "benchmarks"))

from simulate_panel import simulate  # noqa: E402

from vcq.config import SIMULATED  # noqa: E402
from vcq.estimators.titv import ERROR_TI_FRACTION, error_fraction  # noqa: E402
from vcq.expectations.gnomad import build_provider  # noqa: E402
from vcq.scan.territory import Territory  # noqa: E402

pytestmark = pytest.mark.slow
WINDOWS, WINDOW_MB = 24, 1.0
ERROR_SHARE = 0.10
# Cohort AF >= 5% under Hardy-Weinberg is a carrier fraction >= 1 - 0.95^2.
COMMON_CARRIER_FRACTION = 1 - 0.95**2


def ti_fraction(panel_af: np.ndarray) -> np.ndarray:
    """Rare variants are transitions less often than common ones, as in real exomes."""
    return np.where(panel_af < 0.01, 0.60, 0.70)


def test_calibrated_titv_recovers_injected_errors_when_rare_variants_have_lower_titv():
    panel, cohort = {"A": 5000}, {"A": 100}
    n = sum(cohort.values())
    sites, _, _, carriers, transitions = simulate(panel, cohort, WINDOWS, WINDOW_MB, seed=21, ti_fraction=ti_fraction)
    exp = build_provider(sites, {"A": 1.0}, Territory.from_regions([("chr1", 1, WINDOWS * 1_000_000)], SIMULATED))
    assert n <= exp.max_n

    count = np.concatenate([c.sum(axis=1) for c in carriers])
    is_ti = np.concatenate(transitions)
    single = count == 1
    common = count >= COMMON_CARRIER_FRACTION * n

    # False singletons, a tenth of all singletons, are transitions one time in three.
    rng = np.random.default_rng(5)
    n_false = round(single.sum() * ERROR_SHARE / (1 - ERROR_SHARE))
    ti_false = rng.binomial(n_false, ERROR_TI_FRACTION)
    p_single = (is_ti[single].sum() + ti_false) / (single.sum() + n_false)
    p_common = is_ti[common].mean()

    assert error_fraction(p_single, exp.singleton_ti_fraction(n)) == pytest.approx(ERROR_SHARE, abs=0.03)
    assert error_fraction(p_single, p_common) > ERROR_SHARE + 0.05  # the uncalibrated reading overshoots
