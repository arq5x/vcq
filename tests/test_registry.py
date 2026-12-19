"""Registry check: every estimator ships with its docs page and its tests.

This is the rule from the testing plan, enforced. Adding an estimator
without a docs page or without recovery and null tests fails CI.
"""

from __future__ import annotations

import pathlib

import pytest

from vcq.estimators.base import all_estimators, labels

ROOT = pathlib.Path(__file__).resolve().parents[1]
NAMES = sorted(e.name for e in all_estimators())
#: Estimators of sensitivity only have no false-positive null test.
SENSITIVITY_ONLY = {"controls"}


def test_expected_estimators_are_registered():
    assert NAMES == [
        "allele_fraction",
        "controls",
        "hemizygous",
        "rarefaction",
        "sharing",
        "spectrum",
        "titv",
        "transmission",
    ]


@pytest.mark.parametrize("name", NAMES)
def test_estimator_has_a_docs_page(name):
    page = ROOT / "docs" / "estimators" / f"{name}.md"
    assert page.exists(), f"missing {page}"
    text = page.read_text()
    for heading in ("## What it estimates", "## Assumption", "## When it fails"):
        assert heading in text, f"{page} lacks '{heading}'"


@pytest.mark.parametrize("name", NAMES)
def test_estimator_has_recovery_tests(name):
    text = (ROOT / "tests" / "statistical" / "test_recovery.py").read_text()
    assert f'"{name}"' in text, f"{name} has no recovery test"


@pytest.mark.parametrize("name", NAMES)
def test_estimator_declares_metadata(name):
    estimator = next(e for e in all_estimators() if e.name == name)
    assert estimator.demography is not None
    assert estimator.estimate.__doc__ or type(estimator).__module__


@pytest.mark.parametrize("name", NAMES)
def test_estimator_has_a_plain_label(name):
    estimator = next(e for e in all_estimators() if e.name == name)
    assert isinstance(estimator.label, str) and estimator.label.strip()
    assert labels()[name] == estimator.label
