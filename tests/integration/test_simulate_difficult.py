"""``simulate(..., difficult_errors=...)``: errors planted in difficult windows."""

from __future__ import annotations

import gzip

import pytest

from vcq.config import UsageError
from vcq.simulate import simulate

KWARGS = dict(
    seed=3,
    n_unrelated=12,
    n_families=3,
    n_panel=20,
    n_autosomes=3,  # chr3 carries the dropout anomaly, whose code shares names with this feature
    chrom_length=300_000,
    n_controls=20,
    modes={"balanced": {"fp_per_mb": 8.0, "fn": 0.05}},
)


def _records(path):
    with gzip.open(path, "rt") as fh:
        return [line for line in fh if not line.startswith("#")]


def _windows(bed):
    rows = [line.split("\t") for line in open(bed).read().splitlines()]
    return {r[0]: (int(r[1]), int(r[2])) for r in rows}, [r[3] for r in rows]


def _inside(line, windows):
    chrom, pos = line.split("\t")[:2]
    return chrom in windows and windows[chrom][0] < int(pos) <= windows[chrom][1]


@pytest.fixture(scope="module")
def pair(tmp_path_factory):
    base = tmp_path_factory.mktemp("sim_difficult")
    plain = simulate(str(base / "plain"), **KWARGS)
    planted = simulate(str(base / "planted"), difficult_errors=400.0, **KWARGS)
    return plain, planted


def test_zero_writes_nothing_new(tmp_path, pair):
    """The default leaves the output as it was: no BED, no new keys, the same VCF bytes."""
    plain, _ = pair
    explicit = simulate(str(tmp_path), difficult_errors=0.0, **KWARGS)
    assert not (tmp_path / "difficult.bed").exists()
    assert "difficult" not in explicit
    assert "main_autosome_mb" not in explicit["modes"]["balanced"]
    for name in ("panel", "controls"):
        assert open(explicit[name], "rb").read() == open(plain[name], "rb").read()
    with gzip.open(explicit["modes"]["balanced"]["vcf"]) as a, gzip.open(plain["modes"]["balanced"]["vcf"]) as b:
        assert a.read() == b.read()


def test_planted_errors_only_change_the_windows(pair):
    """Records outside the windows are unchanged; inside, the planted ones are added."""
    plain, planted = pair
    windows, categories = _windows(planted["difficult"])
    assert sorted(windows) == ["chr1", "chr2", "chr3"] and set(categories) == {"user"}
    before, after = _records(plain["modes"]["balanced"]["vcf"]), _records(planted["modes"]["balanced"]["vcf"])
    assert [r for r in after if not _inside(r, windows)] == [r for r in before if not _inside(r, windows)]
    inside_before = [r for r in before if _inside(r, windows)]
    inside_after = [r for r in after if _inside(r, windows)]
    assert set(inside_before) < set(inside_after)


def test_truth_counts_errors_outside_the_windows(pair):
    plain, planted = pair
    windows, _ = _windows(planted["difficult"])
    info = planted["modes"]["balanced"]
    window_mb = sum(end - start for start, end in windows.values()) / 1e6
    assert info["main_autosome_mb"] == pytest.approx(3 * 0.3 - window_mb)
    assert info["difficult_fp_per_mb"] > 400.0 / 2
    assert info["whole_fp_per_mb"] > info["fp_per_mb"]
    assert info["sensitivity"] == plain["modes"]["balanced"]["sensitivity"]


def test_difficult_errors_is_validated(tmp_path):
    with pytest.raises(UsageError):
        simulate(str(tmp_path / "a"), difficult_errors=-1.0, **KWARGS)
    with pytest.raises(UsageError):
        simulate(str(tmp_path / "b"), difficult_errors=10.0, assay="exome", **KWARGS)
