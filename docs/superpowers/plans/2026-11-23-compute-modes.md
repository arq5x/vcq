# Compute Modes Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Add `sketch`, `quick`, and `full` compute modes so a large-cohort VCF can be triaged in seconds or estimated from a seeded genomic-window sample in minutes, with `full` unchanged.

**Architecture:** A new pure planner turns (declared contigs, mode, window budget, seed) into a list of 1 Mb windows to scan. The scan runs those windows as region queries; sampled per-Mb rates divide by the scanned window span. Full mode keeps its current scan path and denominator untouched. The score carries a `sampled` flag that lowers the evidence grade.

**Tech Stack:** Python 3.10+, numpy, cyvcf2 (region queries), pytest, hypothesis.

---

## File structure

- Create `src/vcq/scan/plan.py` — pure window planner and the windows→Mb denominator. No VCF access.
- Modify `src/vcq/scan/reader.py` — add `contig_names(path)` (all declared contigs).
- Modify `src/vcq/scan/__init__.py` — `scan(..., regions=None)`: region-query a plan, or (no index) single-pass and filter to the selected windows.
- Modify `src/vcq/scoring/__init__.py` — `Score.sampled`, grade lowered when sampled, `score(..., sampled=False)`, bump `SCORE_VERSION`.
- Modify `src/vcq/api.py` — `run(..., mode, windows, seed, max_related_samples)`: plan, scan, sampled denominator, per-mode estimator selection, sampled score, meta.
- Modify `src/vcq/cli.py` — `--mode/--windows/--seed/--max-related-samples`.
- Modify `src/vcq/results.py` — one sampled-mode banner line in `summary()`.
- Tests: `tests/unit/test_plan.py`, `tests/integration/test_modes.py`, additions to `tests/unit/test_builds.py` is not needed; scoring test in `tests/unit/test_scoring_grade.py`.

Modes are strings `"sketch" | "quick" | "full"`. Window size is `RunConfig.window` (default 1_000_000). Window index `i` (0-based) covers 1-based inclusive `[i*window + 1, min((i+1)*window, length)]`, matching `(pos-1)//window` used in `counters.py`.

---

## Task 1: Window planner and sampled denominator

**Files:**
- Create: `src/vcq/scan/plan.py`
- Test: `tests/unit/test_plan.py`

- [ ] **Step 1: Write failing tests**

```python
# tests/unit/test_plan.py
"""The window planner is pure and seeded; the denominator sums scanned spans."""

from __future__ import annotations

import pytest

from vcq.config import BUILDS, GRCH38
from vcq.scan.plan import plan_windows, scanned_mb

WIN = 1_000_000


def _plan(mode, windows, seed=0, declared=None, header=None, genome=GRCH38):
    declared = declared if declared is not None else ["chr1", "chr2", "chrX"]
    header = header if header is not None else {"chr1": 5_000_000, "chr2": 3_000_000, "chrX": 4_000_000}
    return plan_windows(declared, header, genome, mode, windows, WIN, seed)


def test_full_mode_returns_every_window():
    regions = _plan("full", None)
    # chr1 5 + chr2 3 + chrX 4 = 12 windows
    assert len(regions) == 12
    assert ("chr1", 1, 1_000_000) in regions
    assert ("chr1", 4_000_001, 5_000_000) in regions


def test_quick_mode_respects_budget():
    regions = _plan("quick", 4)
    assert len(regions) == 4


def test_budget_larger_than_genome_returns_all():
    regions = _plan("quick", 999)
    assert len(regions) == 12


def test_same_seed_is_deterministic():
    assert _plan("quick", 5, seed=7) == _plan("quick", 5, seed=7)


def test_different_seed_changes_selection():
    assert _plan("quick", 5, seed=1) != _plan("quick", 5, seed=2)


def test_reference_length_fallback_when_header_missing():
    # FreeBayes-style: declared chr22 but no header length; use the build length.
    regions = _plan("full", None, declared=["chr22"], header={})
    assert regions and all(c == "chr22" for c, _, _ in regions)
    assert len(regions) == 51  # ceil(50_818_468 / 1_000_000)


def test_excluded_contigs_are_never_planned():
    regions = _plan("full", None, declared=["chr1", "chrY", "chrM"], header={"chr1": 1_000_000})
    assert {c for c, _, _ in regions} == {"chr1"}


def test_scanned_mb_sums_spans_and_subtracts_par():
    autosome_mb, x_mb = scanned_mb([("chr1", 1, 1_000_000), ("chr2", 1, 2_000_000)], GRCH38)
    assert autosome_mb == pytest.approx(3.0)
    assert x_mb == 0.0


def test_scanned_mb_subtracts_par_overlap_on_x():
    # PAR1 is 10_001..2_781_479; a 0..3 Mb window overlaps it.
    (autosome_mb, x_mb) = scanned_mb([("chrX", 1, 3_000_000)], GRCH38)
    overlap = 2_781_479 - 10_001 + 1
    assert autosome_mb == 0.0
    assert x_mb == pytest.approx((3_000_000 - overlap) / 1e6)
```

- [ ] **Step 2: Run tests, verify they fail**

Run: `pytest tests/unit/test_plan.py -q`
Expected: FAIL / ImportError `cannot import name 'plan_windows'`.

- [ ] **Step 3: Implement the planner**

```python
# src/vcq/scan/plan.py
"""Pure window planning for the sampled compute modes.

A plan is a list of 1-based inclusive ``(contig, start, end)`` windows to
scan. The sketch and quick modes scan a seeded random subset; full mode scans
every window. The matching per-Mb denominator sums the scanned spans, so
sampled rates divide by the genome actually looked at (decision 0005).
"""

from __future__ import annotations

import math

import numpy as np

from vcq.config import GenomeConfig

Region = tuple[str, int, int]


def _resolved_length(contig: str, header_lengths: dict[str, int], genome: GenomeConfig) -> int:
    """Header length if present and positive, else the build's reference length."""
    return header_lengths.get(contig) or genome.reference_lengths.get(contig, 0)


def _windows_of(contig: str, length: int, window: int) -> list[Region]:
    """Every 1-based inclusive window tiling ``contig``."""
    n = math.ceil(length / window)
    return [(contig, i * window + 1, min((i + 1) * window, length)) for i in range(n)]


def plan_windows(
    declared: list[str],
    header_lengths: dict[str, int],
    genome: GenomeConfig,
    mode: str,
    windows: int | None,
    window: int,
    seed: int,
) -> list[Region]:
    """Plan which windows to scan.

    Parameters
    ----------
    declared
        Every contig named in the VCF header, in header order.
    header_lengths
        Contig lengths from the header (may omit contigs or lengths).
    genome
        Build, for excluded contigs and the reference-length fallback.
    mode
        ``"full"`` scans every window; ``"sketch"`` and ``"quick"`` sample.
    windows
        Window budget for sampled modes; ``None`` means "no cap" (full).
    window
        Window size in base pairs (``RunConfig.window``).
    seed
        Seed for window selection.

    Returns
    -------
    list of (contig, start, end)
        1-based inclusive windows, grouped by contig in ``declared`` order.
    """
    candidates: list[Region] = []
    for contig in declared:
        if contig in genome.excluded:
            continue
        length = _resolved_length(contig, header_lengths, genome)
        if length > 0:
            candidates.extend(_windows_of(contig, length, window))

    if mode == "full" or windows is None or windows >= len(candidates):
        return candidates

    rng = np.random.default_rng(seed)
    chosen = rng.choice(len(candidates), size=windows, replace=False)
    return [candidates[i] for i in sorted(chosen.tolist())]


def scanned_mb(regions: list[Region], genome: GenomeConfig) -> tuple[float, float]:
    """Autosomal and non-PAR X megabases over the scanned windows.

    X windows have their overlap with the pseudoautosomal regions removed, so
    the hemizygous denominator matches the sites the scan keeps.
    """
    autosome = x = 0
    for contig, start, end in regions:
        if contig in genome.excluded:
            continue
        span = end - start + 1
        if contig == genome.x_chrom:
            par = sum(max(0, min(end, pe) - max(start, ps) + 1) for ps, pe in genome.par)
            x += max(0, span - par)
        else:
            autosome += span
    return autosome / 1e6, x / 1e6
```

- [ ] **Step 4: Run tests, verify they pass**

Run: `pytest tests/unit/test_plan.py -q`
Expected: PASS (9 tests).

- [ ] **Step 5: Lint and commit**

```bash
cd /Users/arq5x/src/quinlan/vcq
ruff check src tests
git add src/vcq/scan/plan.py tests/unit/test_plan.py
git commit -m "Add window planner and scanned-span denominator for sampled modes"
```

---

## Task 2: Reader exposes declared contigs

**Files:**
- Modify: `src/vcq/scan/reader.py` (add after `contig_lengths`, around line 66)
- Test: `tests/integration/test_modes.py`

- [ ] **Step 1: Write the failing test**

```python
# tests/integration/test_modes.py
"""Compute modes: sketch, quick, full."""

from __future__ import annotations

import math

import pytest

import vcq
from vcq.scan import reader


def test_contig_names_lists_every_declared_contig(tiny):
    path = tiny["modes"]["balanced"]["vcf"]
    names = reader.contig_names(path)
    assert "chr1" in names and "chrX" in names
```

- [ ] **Step 2: Run test, verify it fails**

Run: `pytest tests/integration/test_modes.py::test_contig_names_lists_every_declared_contig -q`
Expected: FAIL `module 'vcq.scan.reader' has no attribute 'contig_names'`.

- [ ] **Step 3: Implement `contig_names`**

```python
# src/vcq/scan/reader.py  (add below contig_lengths)
def contig_names(path: str) -> list[str]:
    """Every contig declared in the VCF header, in header order.

    Unlike :func:`contig_lengths`, this keeps contigs whose header line has no
    length, so the planner can still fall back to the build's reference length.
    """
    vcf = VCF(path)
    try:
        names = list(vcf.seqnames)
    except (AttributeError, ValueError):
        names = []
    vcf.close()
    return names
```

- [ ] **Step 4: Run test, verify it passes**

Run: `pytest tests/integration/test_modes.py::test_contig_names_lists_every_declared_contig -q`
Expected: PASS.

- [ ] **Step 5: Commit**

```bash
git add src/vcq/scan/reader.py tests/integration/test_modes.py
git commit -m "reader: list all declared contig names for the planner"
```

---

## Task 3: Scan a region plan

**Files:**
- Modify: `src/vcq/scan/__init__.py`
- Test: `tests/integration/test_modes.py`

- [ ] **Step 1: Write the failing tests**

```python
# tests/integration/test_modes.py  (append)
def test_scan_with_regions_covers_only_those_windows(tiny):
    from vcq.config import BUILDS, RunConfig
    from vcq.scan import scan
    from vcq.scan.sketch import Pedigree

    path = tiny["modes"]["balanced"]["vcf"]
    ped = Pedigree.unrelated(reader.sample_names(path))
    cfg = RunConfig(genome=BUILDS["sim"], window=200_000)
    full = scan(path, ped, cfg).counters
    one_window = scan(path, ped, cfg, regions=["chr1:1-200000"]).counters
    assert 0 < one_window.n_sites < full.n_sites


def test_scan_with_regions_is_deterministic(tiny):
    from vcq.config import BUILDS, RunConfig
    from vcq.scan import scan
    from vcq.scan.sketch import Pedigree

    path = tiny["modes"]["balanced"]["vcf"]
    ped = Pedigree.unrelated(reader.sample_names(path))
    cfg = RunConfig(genome=BUILDS["sim"], window=200_000)
    regions = ["chr1:1-200000", "chr2:1-200000"]
    a = scan(path, ped, cfg, regions=regions).counters
    b = scan(path, ped, cfg, regions=regions).counters
    import numpy as np
    assert np.array_equal(a.het, b.het) and a.n_sites == b.n_sites
```

- [ ] **Step 2: Run tests, verify they fail**

Run: `pytest tests/integration/test_modes.py -k scan_with_regions -q`
Expected: FAIL `scan() got an unexpected keyword argument 'regions'`.

- [ ] **Step 3: Implement `regions` in `scan`**

Replace the body of `scan` in `src/vcq/scan/__init__.py` (the function starting at the current `def scan(`). Keep the full-mode branch byte-for-byte; add a regions branch:

```python
def scan(
    path: str,
    pedigree: Pedigree,
    config: RunConfig,
    controls: ControlSet | None = None,
    regions: list[str] | None = None,
) -> ScanResult:
    """Read ``path`` once and return its counters.

    With ``regions`` (a list of ``"contig:start-end"`` strings), only those
    windows are scanned: via the index when present, otherwise in a single
    pass that skips sites outside the selected windows (no decode saving).
    Without ``regions`` the whole file is scanned, as before.
    """
    contigs = {
        name: length
        for name, length in reader.contig_lengths(path).items()
        if name not in config.genome.excluded
    }
    if regions is not None:
        if reader.has_index(path):
            jobs = [(path, r, pedigree, config, controls) for r in regions]
            if config.threads > 1 and len(jobs) > 1:
                with Pool(min(config.threads, len(jobs))) as pool:
                    parts = pool.map(_scan_region, jobs)
            else:
                parts = [_scan_region(job) for job in jobs]
            counters = parts[0]
            for part in parts[1:]:
                counters.merge(part)
        else:
            counters = _scan_selected(path, pedigree, config, controls, _selected(regions, config.window))
        return ScanResult(counters=counters, contigs=contigs)

    if config.threads > 1 and reader.has_index(path) and contigs:
        jobs = [(path, name, pedigree, config, controls) for name in contigs]
        with Pool(min(config.threads, len(jobs))) as pool:
            parts = pool.map(_scan_region, jobs)
        counters = parts[0]
        for part in parts[1:]:
            counters.merge(part)
    else:
        counters = _scan_region((path, None, pedigree, config, controls))
    return ScanResult(counters=counters, contigs=contigs)
```

Add these helpers above `scan`:

```python
def _selected(regions: list[str], window: int) -> set[tuple[str, int]]:
    """(contig, window-index) set from ``contig:start-end`` region strings."""
    out: set[tuple[str, int]] = set()
    for region in regions:
        contig, span = region.split(":")
        start = int(span.split("-")[0])
        out.add((contig, (start - 1) // window))
    return out


def _scan_selected(path, pedigree, config, controls, selected):
    """Single pass that keeps only sites inside the selected windows."""
    acc = Accumulator(pedigree, config, controls)
    for site in reader.iter_sites(path):
        if site is not None and (site.chrom, (site.pos - 1) // config.window) not in selected:
            continue
        acc.add(site)
    return acc.counters
```

- [ ] **Step 4: Run tests, verify they pass**

Run: `pytest tests/integration/test_modes.py -k scan_with_regions -q && pytest tests/integration/test_pipeline.py -q`
Expected: PASS (new tests pass; existing pipeline tests unchanged).

- [ ] **Step 5: Commit**

```bash
git add src/vcq/scan/__init__.py tests/integration/test_modes.py
git commit -m "scan: accept a region plan (indexed region queries or filtered pass)"
```

---

## Task 4: Score carries a sampled flag that lowers the grade

**Files:**
- Modify: `src/vcq/scoring/__init__.py` (`SCORE_VERSION` line 20; `Score` lines 68-92; `grade` lines 99-113; `score` lines 116-155)
- Test: `tests/unit/test_scoring_grade.py`

- [ ] **Step 1: Write the failing test**

```python
# tests/unit/test_scoring_grade.py
"""A sampled run is graded below an otherwise identical full run."""

from __future__ import annotations

from vcq.estimators.base import Dependence, Estimate, Quantity
from vcq.scoring import score


def _fp(name, demo):
    return Estimate(name, Quantity.FP_PER_MB, 1.0, 0.5, 1.5, 100, demo, "n")


def _sens(name, demo):
    return Estimate(name, Quantity.SENSITIVITY, 0.95, 0.9, 0.99, 100, demo, "n")


def _grade_a_estimates():
    return [
        _fp("hemizygous", Dependence.NONE), _fp("titv", Dependence.LOW), _fp("af", Dependence.NONE),
        _sens("transmission", Dependence.NONE), _sens("controls", Dependence.NONE),
    ]


def test_full_run_keeps_its_grade():
    s, _ = score(_grade_a_estimates(), calls_per_mb=20.0, sampled=False)
    assert s.grade == "A" and s.sampled is False


def test_sampled_run_is_capped_below_a():
    s, _ = score(_grade_a_estimates(), calls_per_mb=20.0, sampled=True)
    assert s.sampled is True
    assert s.grade in ("B", "C") and s.grade != "A"
```

- [ ] **Step 2: Run test, verify it fails**

Run: `pytest tests/unit/test_scoring_grade.py -q`
Expected: FAIL `score() got an unexpected keyword argument 'sampled'`.

- [ ] **Step 3: Implement the sampled grade**

Bump the version (line 20):

```python
SCORE_VERSION = "0.2"
```

Add `sampled` to `Score` (after `grade_reason`, before `version`):

```python
    grade: str
    grade_reason: str
    sampled: bool = False
    version: str = SCORE_VERSION
```

Add a one-level demotion helper after `grade` (after line 113):

```python
_LOWER = {"A": "B", "B": "C", "C": "C"}


def _demote(letter: str) -> str:
    """One grade lower; sampled runs never earn the top grade."""
    return _LOWER[letter]
```

Change `score`'s signature and the grade block. Replace `def score(estimates: list[Estimate], calls_per_mb: float) -> tuple[Score | None, dict]:` with:

```python
def score(estimates: list[Estimate], calls_per_mb: float, sampled: bool = False) -> tuple[Score | None, dict]:
```

and replace the `letter, reason = grade(fp, sens)` / `return Score(...)` block (lines 145-155) with:

```python
    letter, reason = grade(fp, sens)
    if sampled:
        reason = f"{reason}; sampled run, grade lowered"
        letter = _demote(letter)
    return (
        Score(
            value=_f(precision[0], sensitivity[0]),
            low=_f(precision[1], sensitivity[1]),
            high=_f(precision[2], sensitivity[2]),
            precision=precision, sensitivity=sensitivity,
            grade=letter, grade_reason=reason, sampled=sampled,
        ),
        pooled,
    )
```

- [ ] **Step 4: Run tests, verify they pass**

Run: `pytest tests/unit/test_scoring_grade.py tests/integration/test_pipeline.py -q`
Expected: PASS. (The pipeline test asserts grade "A" on a full run; `sampled` defaults False, so it is unaffected.)

- [ ] **Step 5: Commit**

```bash
git add src/vcq/scoring/__init__.py tests/unit/test_scoring_grade.py
git commit -m "scoring: lower the evidence grade for sampled runs; bump SCORE_VERSION to 0.2"
```

---

## Task 5: Wire modes through the API

**Files:**
- Modify: `src/vcq/api.py` (`run` signature lines 35-45; body lines 76-123)
- Test: `tests/integration/test_modes.py`

- [ ] **Step 1: Write the failing tests**

```python
# tests/integration/test_modes.py  (append)
def test_sketch_mode_has_tables_but_no_score(tiny):
    r = vcq.run(tiny["modes"]["balanced"]["vcf"], build="sim", mode="sketch", window=200_000)
    assert r.score is None
    assert r.estimates == []
    assert len(r.samples) == r.meta["n_samples"]
    assert r.meta["mode"] == "sketch"


def test_quick_mode_is_deterministic_and_records_sampling(tiny):
    kw = dict(build="sim", mode="quick", windows=3, seed=5, window=200_000)
    a = vcq.run(tiny["modes"]["balanced"]["vcf"], **kw)
    b = vcq.run(tiny["modes"]["balanced"]["vcf"], **kw)
    assert a.meta["windows_scanned"] == b.meta["windows_scanned"] == 3
    assert a.meta["mode"] == "quick" and 0 < a.meta["sampled_fraction"] <= 1
    assert a.meta["scanned_mb"] == pytest.approx(b.meta["scanned_mb"])


def test_quick_estimate_is_near_full_but_wider(tiny, tiny_kwargs):
    full = vcq.run(tiny["modes"]["balanced"]["vcf"], **tiny_kwargs)
    quick = vcq.run(tiny["modes"]["balanced"]["vcf"], mode="quick", windows=6, seed=1, **tiny_kwargs)
    ti_full = next(e for e in full.estimates if e.estimator == "titv")
    ti_quick = next(e for e in quick.estimates if e.estimator == "titv")
    assert ti_quick.value == pytest.approx(ti_full.value, rel=0.6)
    assert (ti_quick.high - ti_quick.low) >= (ti_full.high - ti_full.low)
    if quick.score is not None:
        assert quick.score.sampled is True
```

Note: `tiny_kwargs` already sets `window=200_000`; passing `mode`/`windows`/`seed` alongside it is fine because `run` accepts them as keywords.

- [ ] **Step 2: Run tests, verify they fail**

Run: `pytest tests/integration/test_modes.py -k "sketch or quick" -q`
Expected: FAIL `run() got an unexpected keyword argument 'mode'`.

- [ ] **Step 3: Implement modes in `run`**

In `src/vcq/api.py`, add imports near the top (with the existing `from vcq.scan ...` lines):

```python
from vcq.scan.plan import plan_windows, scanned_mb
```

Change the `run` signature to add the new keywords (after `window: int = 1_000_000,`):

```python
    mode: str = "full",
    windows: int | None = None,
    seed: int = 0,
    max_related_samples: int = 1000,
```

Replace the scan-and-denominator block. The current code is:

```python
    result = scan(vcf, ped, config, control_set)
    counters = result.counters
    ped = replace(ped, sex=infer_sex(counters.x_het, counters.x_homalt, ped.sex))

    for message in check_build(result.contigs, config.genome):
        warnings.warn(f"vcq: {message}", stacklevel=2)
    autosome_mb, x_mb, unknown = _scanned_mb(set(counters.chrom_nonref), result.contigs, config.genome)
    if unknown:
        warnings.warn(...)
    if autosome_mb <= 0:
        warnings.warn(...)
    ctx = Context(counters, ped, config, autosome_mb, x_mb, provider, control_set)
```

Replace it with (keep the two existing `warnings.warn` bodies for `unknown` and `autosome_mb <= 0` exactly as they are today):

```python
    sampled = mode in ("sketch", "quick")
    default_windows = {"sketch": 30, "quick": 300}
    if sampled:
        budget = windows if windows is not None else default_windows[mode]
        plan = plan_windows(reader.contig_names(vcf), reader.contig_lengths(vcf),
                            config.genome, mode, budget, config.window, seed)
        result = scan(vcf, ped, config, control_set, regions=[f"{c}:{s}-{e}" for c, s, e in plan])
        counters = result.counters
        autosome_mb, x_mb = scanned_mb(plan, config.genome)
        windows_scanned, windows_total = len(plan), _total_windows(vcf, config)
    else:
        result = scan(vcf, ped, config, control_set)
        counters = result.counters
        autosome_mb, x_mb, unknown = _scanned_mb(set(counters.chrom_nonref), result.contigs, config.genome)
        if unknown:
            warnings.warn(
                f"vcq: no contig length for {unknown} (not in the VCF header or the "
                f"{config.genome.name} reference); these contigs are excluded from per-Mb rates",
                stacklevel=2,
            )
        if autosome_mb <= 0:
            warnings.warn(
                "vcq: no usable autosomal length was found, so per-Mb rates are unavailable; "
                "check that the VCF's contigs match --build",
                stacklevel=2,
            )
        windows_scanned = windows_total = 0

    for message in check_build(result.contigs, config.genome):
        warnings.warn(f"vcq: {message}", stacklevel=2)
    ped = replace(ped, sex=infer_sex(counters.x_het, counters.x_homalt, ped.sex))
    ctx = Context(counters, ped, config, autosome_mb, x_mb, provider, control_set)
```

Replace the estimator loop so sketch runs none. The current loop:

```python
    estimates: list[Estimate] = []
    skipped: list[Skipped] = []
    for estimator in all_estimators():
        outcome = estimator.estimate(ctx)
        ...
```

becomes:

```python
    estimates: list[Estimate] = []
    skipped: list[Skipped] = []
    if mode == "sketch":
        skipped = [Skipped(e.name, "sketch mode runs no estimators") for e in all_estimators()]
    else:
        for estimator in all_estimators():
            outcome = estimator.estimate(ctx)
            if isinstance(outcome, Skipped):
                skipped.append(outcome)
            else:
                estimates.extend(outcome)
```

Change the score call to pass `sampled`:

```python
    calls_per_mb = float((counters.het + counters.homalt).mean() / autosome_mb) if autosome_mb > 0 else 0.0
    overall, pooled = score(estimates, calls_per_mb, sampled=sampled)
```

Add the mode/sampling fields to `meta` (inside the `meta={...}` dict, after the `"x_mb": x_mb,` entry):

```python
            "mode": mode, "windows_scanned": windows_scanned, "windows_total": windows_total,
            "sampled_fraction": (windows_scanned / windows_total) if windows_total else 1.0,
            "seed": seed, "scanned_mb": autosome_mb,
```

Add a helper near `_scanned_mb` (for the total-window count used in `sampled_fraction`):

```python
def _total_windows(vcf: str, config: RunConfig) -> int:
    """How many windows the full genome would tile, for the sampled fraction."""
    plan = plan_windows(reader.contig_names(vcf), reader.contig_lengths(vcf),
                        config.genome, "full", None, config.window, 0)
    return len(plan)
```

- [ ] **Step 4: Run tests, verify they pass**

Run: `pytest tests/integration/test_modes.py -q && pytest -q`
Expected: PASS (modes tests pass; full suite stays green).

- [ ] **Step 5: Commit**

```bash
git add src/vcq/api.py tests/integration/test_modes.py
git commit -m "api: sketch/quick/full modes with seeded window sampling and sampled score"
```

---

## Task 6: CLI flags and summary banner

**Files:**
- Modify: `src/vcq/cli.py` (`_add_common` lines 15-22; `run`/`compare` dispatch lines 62-84)
- Modify: `src/vcq/results.py` (`summary`, near line 113)
- Test: `tests/integration/test_modes.py`

- [ ] **Step 1: Write the failing test**

```python
# tests/integration/test_modes.py  (append)
def test_cli_quick_mode_runs_and_prints_sampling(tiny, tmp_path, capsys):
    from vcq.cli import main

    out = str(tmp_path / "q")
    code = main(["run", tiny["modes"]["balanced"]["vcf"], "--build", "sim",
                 "--mode", "quick", "--windows", "4", "--seed", "2",
                 "--window", "200000", "--out", out])
    assert code == 0
    printed = capsys.readouterr().out
    assert "quick" in printed
```

- [ ] **Step 2: Run test, verify it fails**

Run: `pytest tests/integration/test_modes.py::test_cli_quick_mode_runs_and_prints_sampling -q`
Expected: FAIL `unrecognized arguments: --mode`.

- [ ] **Step 3: Add the flags and banner**

In `src/vcq/cli.py` `_add_common`, add after the `--window` argument:

```python
    p.add_argument("--mode", choices=["sketch", "quick", "full"], default="full",
                   help="compute mode: sketch (triage), quick (sampled), full (default)")
    p.add_argument("--windows", type=int, help="window budget for sketch/quick modes")
    p.add_argument("--seed", type=int, default=0, help="seed for window sampling")
    p.add_argument("--max-related-samples", type=int, default=1000,
                   help="cap on samples used for relatedness (when implemented)")
```

In `main`, extend both `run(...)` and `compare(...)` calls to forward the new args. The `run` call becomes:

```python
        result = run(args.vcf, build=args.build, pedigree=args.ped, controls=args.controls,
                     bundle=args.bundle, threads=args.threads, label=args.label, truth=args.truth,
                     window=args.window, mode=args.mode, windows=args.windows, seed=args.seed,
                     max_related_samples=args.max_related_samples)
```

and the `compare` call gains `mode=args.mode, windows=args.windows, seed=args.seed,
max_related_samples=args.max_related_samples` alongside its existing keywords.

In `src/vcq/results.py` `summary`, the first statement is `lines = [f"vcq  {self.label}"]`. Immediately after that line, insert:

```python
        if self.meta.get("mode", "full") != "full":
            pct = 100 * self.meta.get("sampled_fraction", 1.0)
            lines.append(f"  {self.meta['mode']} mode: {pct:.0f}% of the genome "
                         f"(seed {self.meta.get('seed', 0)}); rerun full before reporting")
```

(`RunResult.summary` builds a `lines` list and returns `"\n".join(lines)`, so appending is correct; leave the rest unchanged.)

- [ ] **Step 4: Run tests, verify they pass**

Run: `pytest tests/integration/test_modes.py -q && pytest -q`
Expected: PASS.

- [ ] **Step 5: Lint and commit**

```bash
ruff check src tests
git add src/vcq/cli.py src/vcq/results.py tests/integration/test_modes.py
git commit -m "cli: --mode/--windows/--seed flags and a sampled-run banner"
```

---

## Task 7: Documentation

**Files:**
- Modify: `docs/ROADMAP.md`, `CHANGELOG.md`

- [ ] **Step 1: Record the feature**

Add a short entry to `CHANGELOG.md` under the current version: "Add sketch/quick/full compute modes (`--mode`); sampled runs carry a lowered evidence grade (SCORE_VERSION 0.2)."

Add a line to `docs/ROADMAP.md` noting compute modes exist and that sketch mode's ancestry/relatedness panels await the relatedness and bundle work (items 2 and 4).

- [ ] **Step 2: Verify the suite and lint once more**

Run: `pytest -q && pytest -m slow -q && ruff check src tests`
Expected: all PASS, lint clean.

- [ ] **Step 3: Commit**

```bash
git add docs/ROADMAP.md CHANGELOG.md
git commit -m "docs: compute modes in CHANGELOG and ROADMAP"
```

---

## Self-review notes

- **Spec coverage:** classification (Task 1 denominator + mode routing), three modes (Tasks 1,5), window unit = `RunConfig.window` (Task 1), interface flags (Task 6), window planner (Task 1), scanned-span normalization (Tasks 1,5), scoring/grade + SCORE_VERSION bump (Task 4), meta fields + banner (Tasks 5,6), testing (every task), out-of-scope respected (no numba, no relatedness impl, no per-stratum). `--max-related-samples` is accepted and threaded but has no effect yet (documented no-op, matching the spec).
- **Determinism:** window selection uses `np.random.default_rng(seed)`; tests assert same-seed stability and different-seed divergence.
- **Type consistency:** `plan_windows` / `scanned_mb` / `Region` used identically in Tasks 1 and 5; `score(..., sampled=...)` and `Score.sampled` consistent between Tasks 4 and 5; `scan(..., regions=...)` consistent between Tasks 3 and 5; `reader.contig_names` consistent between Tasks 2 and 5.
- **No placeholders:** every code step shows complete code; existing `warnings.warn` bodies are reproduced in full in Task 5 so the engineer does not need to reconstruct them.
