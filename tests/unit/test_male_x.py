"""Male X calls are used only where they can show an error (docs/decisions/0041)."""

from __future__ import annotations

from dataclasses import replace

import numpy as np
import pytest

from vcq.config import SIMULATED, RunConfig
from vcq.estimators.allele_fraction import MIN_ERROR_HETS, mixture_fraction, shapes
from vcq.estimators.base import Context, Skipped
from vcq.estimators.hemizygous import HemizygousHets
from vcq.headline import UNINFORMATIVE, cohort, red_flags, tags
from vcq.scan.counters import Counters
from vcq.scan.sketch import (
    FEMALE,
    MALE,
    Pedigree,
    PedigreeCheck,
    infer_sex,
    reset_contradicted_sex,
    sex_check,
)

N, BINS = 8, 20
#: Four recorded males, then four recorded females; the last has too few X hets for a female.
RECORDED = np.array([MALE] * 4 + [FEMALE] * 4, dtype=np.int8)
ODD = 7


def cohort_counters(male_hets) -> Counters:
    c = Counters(n_samples=N, n_founders=N, n_trios=0, ab_bins=BINS)
    c.x_het[:4] = male_hets
    c.x_het[4:] = 9000
    c.x_het[ODD] = 1000
    c.x_homalt[:] = 6000
    c.x_homalt[ODD] = 12000
    return c


def cleaned(c: Counters) -> Pedigree:
    """The pedigree as a run leaves it: sex checked, reset where contradicted, then inferred."""
    ped = Pedigree(samples=tuple(f"s{i}" for i in range(N)), founders=np.ones(N, dtype=bool),
                   trios=np.zeros((0, 3), dtype=np.int64), sex=RECORDED.copy())
    check = PedigreeCheck(status="ok", sex=tuple(sex_check(ped.samples, ped.sex, c.x_het, c.x_homalt)))
    ped, reset = reset_contradicted_sex(ped, check)
    assert reset == [f"s{ODD}"]
    return replace(ped, sex=infer_sex(c.x_het, c.x_homalt, ped.sex))


def context(c: Counters, ped: Pedigree) -> Context:
    return Context(c, ped, RunConfig(genome=SIMULATED), autosome_mb=10.0, x_mb=10.0)


def test_a_person_whose_recorded_sex_disagrees_with_x_is_shown_but_not_used_as_male():
    ped = cleaned(cohort_counters([1, 2, 3, 4]))
    assert ped.sex[ODD] == MALE
    assert ped.males.tolist() == [True] * 4 + [False] * 4


def test_hemizygous_leaves_that_person_out():
    c = cohort_counters([10, 20, 30, 40])
    (e,) = HemizygousHets().estimate(context(c, cleaned(c)))
    assert e.n == 4 and e.value == pytest.approx(2.5)


def test_allele_fraction_does_not_learn_errors_from_that_person():
    c = cohort_counters([1, 1, 1, 1])
    c.x_ab[ODD, BINS // 2] = 5 * MIN_ERROR_HETS
    _, error, learned = shapes(c, cleaned(c).males)
    assert not learned and error[BINS // 2] < 0.2


def test_hemizygous_is_skipped_when_no_male_has_a_heterozygous_x_call():
    c = cohort_counters([0, 0, 0, 0])
    out = HemizygousHets().estimate(context(c, cleaned(c)))
    assert isinstance(out, Skipped)
    assert "no male has a heterozygous X call" in out.reason


def test_less_than_half_a_call_is_no_errors():
    real, error = np.array([0.1, 0.9]), np.array([0.2, 0.8])
    # Fewer low-fraction hets than even the real shape has: the fit runs down towards zero.
    assert mixture_fraction(np.array([10.0, 990.0]), real, error) == 0.0
    assert mixture_fraction(np.array([150.0, 850.0]), real, error) == pytest.approx(0.5, abs=0.01)


def test_a_zero_lower_end_reads_as_uninformative():
    e = {"estimator": "allele_fraction", "quantity": "fp_per_mb", "value": 0.0, "low": 0.0, "high": 0.1}
    assert UNINFORMATIVE in tags(e, {}, {})


def people(**counts) -> dict:
    return {"samples": [{"sample": f"{s}{i}", "sex": s} for s, n in counts.items() for i in range(n)],
            "meta": {"x_mb": 138.9}}


@pytest.mark.parametrize(
    "counts, note",
    [
        ({"male": 1598}, "all 1,598 are male and none female; if you expected both, check how the samples were chosen"),
        ({"female": 20}, "all 20 are female and none male; if you expected both, check how the samples were chosen"),
        ({"male": 30, "unknown": 2},
         "30 are male, 2 unknown and none female; if you expected both, check how the samples were chosen"),
        ({"male": 19}, None),
        ({"male": 500, "female": 1}, None),
    ],
)
def test_a_one_sex_cohort_gets_a_note(counts, note):
    result = people(**counts)
    assert cohort(result)["sex_note"] == note
    assert red_flags(result) == []
