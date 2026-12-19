# Answer First Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Classify gnomAD-absent sites, count near-miss controls, calibrate titv from gnomAD, and lead vcq's terminal summary and report with a plain-language headline (false calls per sample, recall, spectrum fit, not measured, red flags).

**Architecture:** Phase 1 adds additive per-site genotype tallies to the scan, two new arrays to the gnomAD bundle (version 9: 10 bp occupancy bins over a widened territory, and transition/transversion densities per spectrum cell), a pure classification module, and a calibrated titv. Phase 2 adds a pure `headline` module that reads the run's JSON-ready dict and writes a `headline` block; the terminal summary and a new Summary report tab render only that block.

**Tech Stack:** Python 3, numpy, cyvcf2 (reader only), pytest, msprime (slow tests), plain JS in `src/vcq/report/template.html`, node for `tests/report_smoke.js`.

**Spec:** `docs/superpowers/specs/2026-12-19-answer-first-design.md`

## Global Constraints

- Only `src/vcq/scan/reader.py` imports cyvcf2. Estimators receive `Counters`.
- Counters are sums: every new `Counters` field merges by addition; extend `tests/property/test_counters.py` for it.
- Estimators still return `FP_PER_MB` or `SENSITIVITY`; per-sample framings are derived in `headline.py`, never in an estimator.
- `results.SCHEMA_VERSION` 16 → 17 (additive), documented in the comment above it and in `CHANGELOG.md`.
- gnomAD `BUNDLE_VERSION` 8 → 9. Empirical bundle stays version 3.
- A version 8 gnomAD bundle still runs: no occupancy (no blind-spot or gnomAD-neighbour evidence; those rules never fire), titv uncalibrated; one warning: `gnomAD bundle version 8 has no transition densities or occupancy bins: titv is uncalibrated and absent sites are not compared with gnomAD's neighbourhood; rebuild with 'vcq bundle gnomad' for both`.
- Skipping is a value: missing inputs give `Skipped` or a `{"status": "off", "reason": ...}` block, never an exception.
- The report does no statistics: everything on the Summary tab comes from `headline`.
- Decision 0021 holds: no number is formed from several estimators.
- Classification constants (exact): `RECURRENT_FRACTION = 0.01`, `RECURRENT_MIN = 5`, `AB_LOW = 0.35`, `AB_HIGH = 0.65`, `AB_MIN_READS = 20`, `F_LIMIT = 0.3`, `F_MIN_EXPECTED_HOMALT = 5`, `MIN_CARRIERS_SHAPE = 10`, `NEAR_BP = 10`, `BLIND_BP = 200`. Bundle: `OCCUPANCY_BIN = 10`, `OCCUPANCY_MARGIN = 200`.
- Class names (exact): `artifact-shaped`, `other representation`, `gnomAD blind spot`, `unexplained`, first match wins in that order.
- Status tags (exact, listed in this order when several apply): `uninformative`, `lower bound only`, `outlier`, `biased high on exomes`, `panel-dependent`, `unreliable: no singletons`, and `unknown as <missing_as>` for merged readings.
- Estimator labels (exact): allele_fraction "allele balance of rare hets", sharing "concordance in duplicates and relatives", titv "Ti/Tv of singletons", spectrum "gnomAD frequency-spectrum fit", rarefaction "gnomAD discovery curve", controls "positive controls", transmission "transmission in trios", hemizygous "hemizygous X calls".
- No-recall message (exact): `Recall not measurable for this cohort: add positive controls (--controls), a pedigree with trios (--ped), or a gnomAD bundle (--bundle).`
- Commit messages end with `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`. Never stage `AGENTS.md`, `brca_positive_controls.txt` or `.superpowers/`.

## Review Focus

1. A VCF with no FORMAT/AD: absent sites keep depth sums at 0, allele-balance rule never fires, nothing raises (Task 1 and Task 3 tests).
2. A run with no gnomAD bundle, or an empirical bundle, or a version 8 gnomAD bundle: `novel` block is `{"status": "off", ...}` or classes without gnomAD rules, headline still renders every section (Tasks 3, 7).
3. Merged input (two readings per bounded estimator): tags carry `unknown as ...`, precision range and recall choice don't crash on duplicate estimator names (Tasks 6, 7).
4. A cohort where every estimator is skipped or uninformative: precision line falls back to "at most" or "not estimated", recall prints the no-recall message (Tasks 6, 7).
5. Old `report.json` (schema 16, no `headline`) opened in the new template: Summary tab shows a "rerun vcq to get the summary" note instead of throwing (Task 9 smoke test).

---

### Task 1: Per-site genotype tallies for gnomAD-absent sites

**Files:**
- Modify: `src/vcq/scan/counters.py` (the `novel_sites` field, docstring at ~243, append at ~609)
- Modify: `src/vcq/api.py:362-365` (the `(*s, "main")` concatenation keeps working with longer tuples)
- Modify: `src/vcq/results.py:338-349` (`write_novel_sites` accepts the longer tuples; columns are extended in Task 3)
- Test: `tests/property/test_counters.py`, `tests/unit/test_novel_tallies.py` (new)

**Interfaces:**
- Produces: `Counters.novel_sites: list[tuple[str, int, str, str, int, int, int, int, int, int]]` = `(chrom, pos, ref, alt, carriers, hom_ref, het, hom_alt, het_alt_reads, het_total_reads)`. `hom_ref`, `het`, `hom_alt` count called genotypes in the counted genotype array (`g`, after the merged-input handling); depth sums are over het carriers with AD ≥ 0, zero when the site has no AD. `NovelSite` is a type alias for this tuple, exported from `vcq.scan.counters`.

- [ ] **Step 1: Write the failing tests**

```python
# tests/unit/test_novel_tallies.py
def test_absent_site_records_genotypes_and_het_depths(make_site, counting):
    # 3 samples: het (ref 6, alt 4), hom-alt, hom-ref; variant absent from the known set
    c = counting([make_site(gt=[1, 2, 0], ad_ref=[6, 0, 9], ad_alt=[4, 8, 0])])
    assert c.novel_sites == [("chr1", 100, "A", "G", 2, 1, 1, 1, 4, 10)]

def test_absent_site_without_ad_keeps_depths_zero(make_site, counting):
    c = counting([make_site(gt=[1, 1, 0], ad_ref=None, ad_alt=None)])
    assert c.novel_sites[0][5:] == (1, 2, 0, 0, 0)
```

Build `make_site`/`counting` fixtures from the helpers `tests/integration/test_novelty.py` already uses (a `KnownVariants` that lacks the site, a `SiteCounter` over one site). In `tests/property/test_counters.py`, extend the merge property so `novel_sites` of a split scan equals the serial scan's (order-insensitive), with the new tuple length.

- [ ] **Step 2: Run to verify they fail**

Run: `pytest tests/unit/test_novel_tallies.py tests/property/test_counters.py -q`
Expected: FAIL (tuples have 5 entries).

- [ ] **Step 3: Implement** the extended append in `_count` (only when `novel` and `n_carriers > 0`), using `g` for the genotype counts and `site.ad_ref`/`site.ad_alt` at het positions (clip −1 to 0). Update the field docstring and `write_novel_sites` (still writing the first five columns plus `slice` until Task 3).

- [ ] **Step 4: Run the fast suite**

Run: `pytest -q`
Expected: PASS.

- [ ] **Step 5: Commit** `git commit -m "Scan: genotype and het-depth tallies for gnomAD-absent sites"`

---

### Task 2: gnomAD bundle version 9 (occupancy bins, transition densities)

**Files:**
- Modify: `src/vcq/expectations/gnomad.py` (`BUNDLE_VERSION`, `build_provider`, `GnomadProvider` fields, `carrier_spectrum`, `save`/`load`)
- Modify: `src/vcq/api.py:870-890` (`all_sites` reads spans widened by `OCCUPANCY_MARGIN`, clipped at 1)
- Modify: `src/vcq/api.py` (where the bundle is loaded for a run: the version 8 warning from Global Constraints)
- Modify: `README.md` ("Build a gnomAD exome bundle": the bcftools subset step widens targets by 250 bp, so occupancy sees 200 bp past the 50 bp padding)
- Test: `tests/unit/test_gnomad_v9.py` (new)

**Interfaces:**
- Produces:
  - `OCCUPANCY_BIN = 10`, `OCCUPANCY_MARGIN = 200` in `vcq.expectations.gnomad`.
  - `build_provider(..., margin: int = 0)`: with `margin > 0`, a site whose position lies outside `territory` only records occupancy (it enters no sum, spectrum, known or filtered set). Occupancy records every site read, PASS or filtered.
  - `GnomadProvider.occupancy: dict[str, np.ndarray] | None` (core contig name → sorted unique `uint32` bin indexes, bin = `(pos - 1) // OCCUPANCY_BIN`), saved beside the bundle like `variants_file` (meta key `occupancy_file`).
  - `GnomadProvider.gnomad_within(chrom: str, pos: np.ndarray, d: int) -> np.ndarray | None`: boolean per position, True when any occupied bin overlaps `[pos - d, pos + d]`; `None` without occupancy.
  - `GnomadProvider.cells_ti_per_mb`, `cells_tv_per_mb: np.ndarray | None`, aligned with `cells_per_mb`: density of transition and transversion SNV sites in each spectrum cell (main slice only, same sites as the spectrum).
  - `GnomadProvider.carrier_spectrum(n, miss=0.0, density: np.ndarray | None = None)`: `density` replaces `cells_per_mb`.
  - `GnomadProvider.singleton_ti_fraction(n: int) -> float | None`: `ti[1] / (ti[1] + tv[1])` from `carrier_spectrum(n, density=...)` of each; `None` without the densities.
  - `with_weights` carries all new fields.

- [ ] **Step 1: Write the failing tests**

```python
def test_occupancy_reaches_past_the_territory():
    # territory chr1:1000-2000; a filtered site at 2150 (outside) and a PASS site at 1500
    p = build_provider(sites, weights, territory, margin=200)
    assert p.gnomad_within("chr1", np.array([1990]), 200).tolist() == [True]   # sees 2150
    assert p.meta["n_sites"] == 1                                              # 2150 not in sums
    assert not p.known.contains("chr1", 2150, "C", "T")

def test_singleton_ti_fraction_weights_cells_by_singletons():
    # rare cell: 3 transitions, 1 transversion; common cell: 1 ti, 1 tv
    p = build_provider(rare_and_common_sites, {"nfe": 1.0}, territory)
    assert p.singleton_ti_fraction(50) == pytest.approx(expected_from_hand_projection, rel=1e-6)

def test_version_9_round_trips(tmp_path):
    p.save(tmp_path / "b.json"); q = GnomadProvider.load(tmp_path / "b.json")
    assert q.meta["bundle_version"] == 9
    np.testing.assert_array_equal(q.occupancy["1"], p.occupancy["1"])
    np.testing.assert_allclose(q.cells_ti_per_mb, p.cells_ti_per_mb)

def test_version_8_bundle_loads_without_new_fields(v8_bundle_path):
    q = GnomadProvider.load(v8_bundle_path)
    assert q.occupancy is None and q.singleton_ti_fraction(50) is None
    assert q.gnomad_within("chr1", np.array([5]), 200) is None
```

Compute `expected_from_hand_projection` in the test with `scipy.stats.binom` for the two cells (that is the only algorithm detail: a cell's singleton weight is its probability of exactly one carrier among `n`).

- [ ] **Step 2: Run to verify they fail**

Run: `pytest tests/unit/test_gnomad_v9.py -q`
Expected: FAIL.

- [ ] **Step 3: Implement.** Transition = SNV with `{ref, alt}` equal to `{A, G}` or `{C, T}`. Cells become `[sites, qsum, n_ti, n_tv]`. The version 8 warning is issued once per run where the bundle is loaded, via the run's existing warnings mechanism.

- [ ] **Step 4: Run** `pytest -q` — Expected: PASS (existing bundle tests still pass; fixtures that assert version 8 move to 9).

- [ ] **Step 5: Commit** `git commit -m "gnomAD bundle 9: occupancy bins and transition densities"`

---

### Task 3: Absent-site classification and outputs

**Files:**
- Create: `src/vcq/novel.py`
- Modify: `src/vcq/api.py` (after the scan: classify main and difficult `novel_sites`; attach `novel` to `RunResult`)
- Modify: `src/vcq/results.py` (`RunResult.novel: dict | None`, `to_dict` key `"novel"`, `write_novel_sites` columns)
- Test: `tests/unit/test_novel_classes.py` (new), `tests/integration/test_novelty.py` (extend)

**Interfaces:**
- Consumes: `NovelSite` (Task 1); `GnomadProvider.gnomad_within` (Task 2).
- Produces:
  - Constants from Global Constraints, in `vcq.novel`.
  - `inbreeding_f(hom_ref: int, het: int, hom_alt: int) -> tuple[float | None, float]`: `(F, expected_hom_alt)`; F `None` when expected het is 0.
  - `target_edge_distance(chrom: str, pos: int, targets: Territory) -> int | None`: distance to the nearest unpadded target edge, ≥ 0 inside a target, negative outside.
  - `classify(sites: list[tuple[NovelSite, str]], gnomad_within: Callable[[str, np.ndarray, int], np.ndarray | None] | None, targets: Territory | None) -> list[dict]`: one row per site with keys `chrom, pos, ref, alt, carriers, slice, het, hom_alt, hom_ref, het_ab, inbreeding_f, gnomad_within_10bp, gnomad_within_200bp, target_edge_distance, class` (`het_ab` and `inbreeding_f` rounded to 4 places, `None` when undefined; gnomAD columns `None` without occupancy; `target_edge_distance` `None` on genomes).
  - `summarize(rows: list[dict], n_samples: int) -> dict`: `{"status": "on", "recurrent_min_carriers": int, "all": {cls: {"sites": int, "calls_per_sample": float}}, "recurrent": {same}}`, main slice only; `recurrent_min_carriers = max(RECURRENT_MIN, ceil(RECURRENT_FRACTION * n_samples))`.
  - `RunResult.novel`: the summary, or `{"status": "off", "reason": "no gnomAD bundle with variant positions"}`.
  - `novel_sites.tsv` columns, in order: `chrom pos ref alt carriers slice het hom_alt hom_ref het_ab inbreeding_f gnomad_within_10bp gnomad_within_200bp target_edge_distance class` (empty cell for `None`).

Rules, in order (first match wins):
1. `artifact-shaped` when `carriers >= MIN_CARRIERS_SHAPE` and (`het_total_reads >= AB_MIN_READS` and `het_ab` outside `[AB_LOW, AB_HIGH]`, or `expected_hom_alt >= F_MIN_EXPECTED_HOMALT` and `|F| > F_LIMIT`).
2. `other representation` when `gnomad_within(.., NEAR_BP)` is True, or `carriers >= MIN_CARRIERS_SHAPE` and another absent site on the same contig within `NEAR_BP` has the same carrier count.
3. `gnomAD blind spot` when `gnomad_within(.., BLIND_BP)` is False (not `None`).
4. `unexplained`.

- [ ] **Step 1: Write the failing tests**

```python
def test_low_allele_balance_is_artifact_shaped():
    site = ("chr1", 500, "A", "G", 40, 2881, 40, 0, 200, 1000)   # AB 0.2
    assert classify([(site, "main")], None, None)[0]["class"] == "artifact-shaped"

def test_hom_alt_excess_is_artifact_shaped():
    site = ("chr1", 500, "A", "G", 168, 2753, 83, 85, 2000, 4000)  # exp hom ~5.8, F >> 0.3
    assert classify([(site, "main")], None, None)[0]["class"] == "artifact-shaped"

def test_hardy_weinberg_site_with_no_gnomad_nearby_is_a_blind_spot():
    site = ("chr1", 8438266, "T", "TG", 2377, 544, 1379, 998, 34000, 68000)
    nowhere = lambda chrom, pos, d: np.zeros(len(pos), bool)
    assert classify([(site, "main")], nowhere, None)[0]["class"] == "gnomAD blind spot"

def test_split_complex_variant_is_other_representation():
    a = ("chr1", 32672759, "AT", "A", 289, 2632, 279, 10, 2700, 5900)
    b = ("chr1", 32672762, "T", "A", 289, 2632, 279, 10, 2700, 5900)
    rows = classify([(a, "main"), (b, "main")], None, None)
    assert [r["class"] for r in rows] == ["other representation"] * 2

def test_co_carried_singletons_are_not_matched():
    a = ("chr1", 10, "A", "G", 1, 99, 1, 0, 5, 10); b = ("chr1", 15, "C", "T", 1, 99, 1, 0, 5, 10)
    assert {r["class"] for r in classify([(a, "main"), (b, "main")], None, None)} == {"unexplained"}

def test_no_occupancy_never_calls_blind_spot():
    site = ("chr1", 500, "A", "G", 300, 2500, 280, 20, 3000, 6000)
    assert classify([(site, "main")], lambda c, p, d: None, None)[0]["class"] == "unexplained"

def test_no_ad_skips_allele_balance():
    site = ("chr1", 500, "A", "G", 40, 2881, 40, 0, 0, 0)
    assert classify([(site, "main")], None, None)[0]["het_ab"] is None

def test_recurrent_threshold_is_one_percent_with_a_floor_of_five():
    assert summarize([], 2921)["recurrent_min_carriers"] == 30
    assert summarize([], 100)["recurrent_min_carriers"] == 5

def test_target_edge_distance_is_negative_in_the_padding(): ...
```

Integration (`tests/integration/test_novelty.py`): a run with a gnomAD bundle writes `novel_sites.tsv` with the 15 columns and a `novel` block with `status == "on"`; a run without a bundle has `novel["status"] == "off"`.

- [ ] **Step 2: Run** `pytest tests/unit/test_novel_classes.py -q` — Expected: FAIL.
- [ ] **Step 3: Implement** `vcq/novel.py` and wire it in `api.py` (targets for the edge distance: `Territory.from_bed(config.targets, 0, genome)` on exomes).
- [ ] **Step 4: Run** `pytest -q` — Expected: PASS.
- [ ] **Step 5: Commit** `git commit -m "Classify gnomAD-absent sites by likely cause"`

---

### Task 4: Control misses with a call nearby

**Files:**
- Modify: `src/vcq/estimators/controls.py` (details), `docs/estimators/controls.md`
- Test: `tests/unit/test_controls_nearby.py` (new)

**Interfaces:**
- Produces: controls estimate details gain `n_missed_nearby: int` (missed controls whose sample has a call with `|pos - control pos| <= 5`) and `recall_setting_aside_nearby: float | None` = detected / (usable − `n_missed_nearby`), `None` when that denominator is 0. Value, low and high unchanged.

- [ ] **Step 1: Write the failing test:** 10 usable controls, 7 detected, 2 missed with a call 1 bp away, 1 missed with nothing nearby → `n_missed_nearby == 2`, `recall_setting_aside_nearby == pytest.approx(7 / 8)`, `value == wilson(7, 10)[0]`. A miss with a nearby call 6 bp away does not count.
- [ ] **Step 2: Run** — Expected: FAIL.
- [ ] **Step 3: Implement** from `ctx.counters.control_nearby` positions (if the collector's radius is under 5 bp, widen it to at least 5 in `counters.py` and say so in the commit).
- [ ] **Step 4: Run** `pytest -q` — Expected: PASS.
- [ ] **Step 5: Commit** `git commit -m "Controls: count misses with a call nearby"`

---

### Task 5: titv calibrated from gnomAD

**Files:**
- Modify: `src/vcq/estimators/titv.py`, `docs/estimators/titv.md`
- Modify: `benchmarks/simulate_panel.py` (optional per-site transition flags)
- Test: `tests/unit/test_titv.py` (new or extend), `tests/statistical/test_titv_calibration.py` (new, `slow`)

**Interfaces:**
- Consumes: `GnomadProvider.singleton_ti_fraction(n)` (Task 2).
- Produces:
  - `error_fraction(p_singleton: float, p_reference: float) -> float` (unclipped `(p_reference - p_singleton) / (p_reference - 1/3)`), used by the estimator.
  - Details gain `reference: "gnomad" | "common"`, `ti_fraction_expected: float | None`; existing keys kept. With `reference == "gnomad"` the SE term for the reference is dropped (the expectation is not sampled from the cohort). `n` for the projection is `ctx.n_spectrum`, capped at `exp.max_n`; if `singleton_ti_fraction` is `None` or `n < 2`, fall back to `"common"`.
  - The note reads, for gnomad: "Compares singletons with gnomAD's expected transition fraction for singletons in a cohort of this size and ancestry; assumes errors are transitions one time in three."
  - `simulate_panel.simulate(..., ti_fraction: Callable[[np.ndarray], np.ndarray] | None = None)`: when given, each panel site gets `"variant": ("chr1", pos, ref, alt)` with a transition drawn with probability `ti_fraction(panel_af)`, and the function also returns per-window per-site transition flags for the cohort sites (a sixth return value only when `ti_fraction` is given).

- [ ] **Step 1: Write the failing tests**

```python
def test_calibrated_reference_is_used_with_a_v9_bundle(ctx_with_v9):
    e = TiTvMixture().estimate(ctx_with_v9)[0]
    assert e.details["reference"] == "gnomad"
    assert e.details["ti_fraction_expected"] == pytest.approx(ctx_with_v9.expectations.singleton_ti_fraction(ctx_with_v9.n_spectrum))

def test_falls_back_to_common_without_densities(ctx_with_v8):
    assert TiTvMixture().estimate(ctx_with_v8)[0].details["reference"] == "common"

# tests/statistical/test_titv_calibration.py (slow)
def test_calibrated_titv_recovers_injected_errors_when_rare_variants_have_lower_titv():
    # ti fraction 0.60 for panel AF < 0.01, 0.70 otherwise; inject 10% false singletons at 1/3
    assert error_fraction(p_single, exp.singleton_ti_fraction(n)) == pytest.approx(0.10, abs=0.03)
    assert error_fraction(p_single, p_common) > 0.10 + 0.05   # the uncalibrated reading overshoots
```

- [ ] **Step 2: Run** — Expected: FAIL.
- [ ] **Step 3: Implement.** Update `docs/estimators/titv.md`: the exome bias, the calibration, the fallback, and the Wang et al. 2015 citation (Bioinformatics 31:318, exome Ti/Tv about 3.0 against about 2.0 outside exomes).
- [ ] **Step 4: Run** `pytest -q && pytest -m slow tests/statistical/test_titv_calibration.py tests/statistical/test_recovery.py -q` — Expected: PASS.
- [ ] **Step 5: Commit** `git commit -m "titv: calibrate against gnomAD's expected singleton Ti/Tv"`

---

### Task 6: Labels, tags, precision framings and the agreement sentence

**Files:**
- Modify: every `src/vcq/estimators/*.py` estimator class (`label` attribute), `src/vcq/estimators/base.py` (`labels()`; `Estimate.to_dict` adds `"label"`)
- Modify: `src/vcq/api.py` (`meta["singletons_per_mb"] = ctx.singletons_per_mb`)
- Create: `src/vcq/headline.py` (first half)
- Test: `tests/unit/test_headline_precision.py` (new), `tests/test_registry.py` (every estimator has a non-empty `label`)

**Interfaces:**
- Produces:
  - `vcq.estimators.base.labels() -> dict[str, str]` (name → label).
  - `headline.tags(e: dict, meta: dict, fit: dict) -> list[str]` (`e` is an `Estimate.to_dict()`): rules from the spec; `uninformative` when FP and `low == 0`; `lower bound only` when SENSITIVITY, `high >= 0.999` and `low < 0.9`; `outlier` when this estimator's `Influence.outlier` is true in `fit["heterogeneity"][quantity]`; `biased high on exomes` when titv, `details.reference == "common"` and `meta["assay"] == "exome"`; `panel-dependent` for spectrum and rarefaction; `unreliable: no singletons` when `details.singletons_flagged`; `unknown as X` when `missing_as`.
  - `headline.precision(estimates: list[dict], meta: dict, fit: dict) -> dict`:
    - `rows`: per FP estimate except hemizygous: `estimator, label, value, low, high, per_sample, per_sample_low, per_sample_high, per_1000_calls, private_share, tags`. `per_sample = value * meta["autosome_mb"]`; `per_1000_calls = 1000 * value / meta["calls_per_mb"]`; `private_share = value / meta["singletons_per_mb"]` (`None` when 0 or absent).
    - `range`: `[min, max]` of `per_sample` over rows without `uninformative`; with exactly one such row, its value; with none, `{"at_most": min(per_sample_high over all rows)}`; with no rows at all, `None`.
    - `hemizygous`: `{"value", "low", "high", "text"}` with text `recurrent errors, from X in males: {value:.2f} false calls per male per Mb of X`, or `None`.
    - `agreement`: `{"text": str | None}` from the cases below.
  - Agreement sentence (copy exact; `{k}`, labels and numbers filled in; numbers from `fit["heterogeneity"]["fp_per_mb"]`, `I2_FLAG` from `vcq.agreement`):
    - fewer than 2 estimators: `None`;
    - not flagged: `The {k} estimates agree within their intervals.`;
    - flagged, exactly one `outlier`, and its `loo_i2 < I2_FLAG`: `The estimates disagree by more than their intervals allow. Without {label} the other {k-1} agree at {loo_value:.2f} per Mb, about {loo_value * autosome_mb:.0f} false calls per sample.`;
    - flagged with one or more outliers otherwise: `The estimates disagree by more than their intervals allow; {labels joined with ", " and " and "} stand apart.`;
    - flagged with none: `The estimates disagree by more than their intervals allow; no single estimate accounts for it.`

- [ ] **Step 1: Write the failing tests** using estimate dicts shaped like the real run:

```python
REAL = [  # FP per Mb; autosome_mb 36.05, calls_per_mb 736.35, singletons_per_mb 5.90
    fp("allele_fraction", 0.119, 0.102, 0.138), fp("sharing", 0.115, 0.026, 0.184),
    fp("titv", 0.402, 0.342, 0.462), fp("spectrum", 0.490, 0.225, 1.388), fp("rarefaction", 0.698, 0.0, 2.483)]

def test_per_sample_framings():
    row = precision(REAL, META, FIT)["rows"][0]
    assert row["per_sample"] == pytest.approx(4.29, abs=0.01)
    assert row["per_1000_calls"] == pytest.approx(0.162, abs=0.001)
    assert row["private_share"] == pytest.approx(0.0202, abs=0.0005)

def test_range_leaves_out_uninformative():
    p = precision(REAL, META, FIT)
    assert [r["tags"] for r in p["rows"] if r["estimator"] == "rarefaction"][0] == ["uninformative", "panel-dependent"]
    assert p["range"] == pytest.approx([4.15, 17.66], abs=0.01)

def test_all_uninformative_gives_an_upper_bound():
    p = precision([fp("sharing", 0.01, 0.0, 0.05), fp("titv", 0.02, 0.0, 0.08)], META, {})
    assert p["range"] == {"at_most": pytest.approx(0.05 * 36.05)}

def test_one_outlier_sentence(): ...        # FIT with titv outlier, loo_i2 0.0, loo_value 0.12 → exact sentence
def test_several_outliers_sentence(): ...
def test_not_flagged_sentence(): ...
def test_titv_uncalibrated_on_exome_is_tagged(): ...
def test_hemizygous_is_its_own_line_and_out_of_the_range(): ...
def test_merged_readings_are_tagged(): ...
```

- [ ] **Step 2: Run** — Expected: FAIL.
- [ ] **Step 3: Implement.**
- [ ] **Step 4: Run** `pytest -q` — Expected: PASS.
- [ ] **Step 5: Commit** `git commit -m "Headline: plain labels, status tags, false calls per sample"`

---

### Task 7: Recall, spectrum, cohort, not measured, red flags; `headline` in the JSON

**Files:**
- Modify: `src/vcq/headline.py` (second half and `build`)
- Modify: `src/vcq/results.py` (`RunResult.headline: dict | None`, `to_dict` key `"headline"`, `SCHEMA_VERSION = 17` with its comment), `src/vcq/api.py` (set `result.headline = headline.build(result.to_dict())`)
- Test: `tests/unit/test_headline_sections.py` (new), `tests/integration/test_pipeline.py` (headline present, schema 17)

**Interfaces:**
- Consumes: Tasks 3, 4, 6.
- Produces:
  - `headline.recall(estimates: list[dict]) -> dict`: `{"chosen": row | None, "others": [rows], "text": str}`. Row: `estimator, label, value, low, high, tags`, plus for controls `n_missed_nearby` and `recall_setting_aside_nearby`. Order controls (needs `n >= 10`), transmission, sharing, spectrum; informative = ran and no `lower bound only`; merged input: the reading with the lower value stands for its estimator. When none is informative but a lower-bound reading exists, it is chosen as the last resort with its tag; when nothing ran, `chosen` is `None` and `text` is the exact no-recall message.
  - `headline.spectrum(estimates: list[dict]) -> dict`: from the spectrum estimate's details: `{"scale_ratio", "bin_ratio_range": [min, max] over finite bin ratios, "not_covered": [labels with status "not covered" in by_label], "text"}`; text `{abs(scale-1):.0%} {'more' if scale >= 1 else 'fewer'} sites than expected; each frequency bin within {max |ratio-1|:.0%} of expected`; `{"status": "not run", "reason": ...}` when spectrum was skipped.
  - `headline.cohort(result: dict) -> dict`: `{"n_samples", "sex": {"female": n, "male": n, "unknown": n}, "sex_fraction": {...}, "ancestry": {label: n}, "ancestry_fraction": {...}}` (ancestry empty when not inferred).
  - `headline.not_measured(result: dict) -> list[dict]`: items `{"key", "text"}`: `recurrent_errors` when hemizygous is in `skipped` (text `recurrent errors: the X-based check did not run ({reason})`); `recurrent_absent` from `novel.recurrent` (text `~{u+a:.0f} gnomAD-absent calls per sample at sites in at least {min} samples are unexplained or artifact-shaped; ~{b:.0f} more lie where gnomAD has no data (not comparable)`).
  - `headline.red_flags(result: dict) -> list[str]`: duplicate pairs, unexpected relative pairs (from `pedigree_check` as `results.summary` counts them today), `excess_het` samples, samples with a non-empty `outlier`, `meta.singletons.flagged`, controls `n_missed_nearby > 0` (text `{n} control misses have a call nearby: check the controls file or pass --reference`). An all-one-sex cohort is not a flag.
  - `headline.build(result: dict) -> dict`: `{"precision", "recall", "spectrum", "not_measured", "cohort", "red_flags"}`.

- [ ] **Step 1: Write the failing tests:** controls with 54 scored → chosen; controls with 8 scored and sharing present → sharing chosen, controls in `others`; only spectrum with `lower bound only` → spectrum chosen as last resort; nothing → exact no-recall message; spectrum text for scale 1.07 and bin ratios 0.92–1.02 is `7% more sites than expected; each frequency bin within 8% of expected`; cohort of 2,921 female gives `sex_fraction == {"female": 1.0, "male": 0.0, "unknown": 0.0}` and no sex red flag; `build` on a result with every estimator skipped returns all six keys without raising; integration run JSON has `schema_version == 17` and a `headline`.
- [ ] **Step 2: Run** — Expected: FAIL.
- [ ] **Step 3: Implement.**
- [ ] **Step 4: Run** `pytest -q` — Expected: PASS.
- [ ] **Step 5: Commit** `git commit -m "Headline: recall fallback, spectrum, cohort, not measured, red flags (schema 17)"`

---

### Task 8: Terminal summary

**Files:**
- Modify: `src/vcq/results.py` (`summary`), `src/vcq/cli.py` (report path printed without a double slash: `os.path.join`)
- Test: `tests/unit/test_summary.py` (new or extend the existing summary tests)

**Interfaces:**
- Consumes: `RunResult.headline` (Task 7).

Order of lines (content fixed, column layout the implementer's): cohort line with assay and set-aside lines (keep `_set_aside_lines`); `calls per sample` (~calls_per_mb × autosome_mb, and per Mb); `FALSE calls/sample` (range or at-most, plus the agreement sentence); `MISSED calls` (chosen recall with interval, near-miss note, others; or the no-recall message); `frequency spectrum` (spectrum text, or not run); `not measured` items; the per-method table (`false calls per sample, by method`: label, per-sample value and interval, tags in brackets; sensitivity rows as %); `samples` (red flags); `sex` (fractions with counts); `ancestry` (fractions); `not run`; existing pedigree/merged/mode lines. The agreement index line is removed. A result without `headline` (built outside `vcq.run`) falls back to today's summary.

- [ ] **Step 1: Write the failing tests** against a fixture result: output contains `FALSE calls/sample`, `allele balance of rare hets`, `female 100% (2,921)`, the agreement sentence; does not contain `agreement    `; with no sensitivity estimates it contains the exact no-recall message.
- [ ] **Step 2: Run** — Expected: FAIL.
- [ ] **Step 3: Implement.**
- [ ] **Step 4: Run** `pytest -q` — Expected: PASS.
- [ ] **Step 5: Commit** `git commit -m "Terminal summary leads with the headline"`

---

### Task 9: Report Summary tab and plain wording

**Files:**
- Modify: `src/vcq/report/template.html`, `tests/report_smoke.js`, the report tests that call it (`tests/integration/test_pipeline.py` or wherever `report_smoke.js` runs)

**Interfaces:**
- Consumes: `headline` JSON (Task 7), estimate `label` (Task 6).

Requirements:
- New tab key `summary`, label `Summary`, first in `TABS` and the default when the hash names no tab (old deep links keep working). Contents: cohort line; precision (range or at-most, agreement sentence); recall (chosen, others, near-miss note, or the no-recall message); spectrum line with the spectrum observed-over-expected plot (reuse the existing spectrum counts view's drawing code with a new element id); not measured; red flags; then the two estimate plots (FP and sensitivity) with points labelled by `label` and tags shown in hover; a table of the precision rows (label, false calls per sample with interval, per 1,000 calls, share of private calls, tags).
- A report without `headline` (schema ≤ 16) shows `This report predates the summary; rerun vcq to get it.` on the Summary tab.
- The red-flag strip keeps its current singleton alert.
- Wording across the report: "main slice" → "the rest of the territory" (or "rest of the exome" on exomes); "territory" in visible copy → "analysed region"; "KL bits" → drop from titles, keep in hover; "jackknife SE" → "standard errors"; colour scales of the chromosome heatmap and window plot label their ends `fewer calls than expected` and `more calls than expected`; plot titles state a conclusion when the JSON gives one (window plot: `{n} dropout windows, {m} excess` from window flags; chromosome heatmap: `No chromosome-wide loss` when no chromosome column is flagged). Empty-state boxes such as "No trios" are hidden rather than drawn.
- Smoke test: `TAB_LABELS` order `["Summary", "Genome summary", "Sample Summary", "Popgen Summary", "Relatedness", "Error Profiles"]`; every tab renders for a schema 17 report and a schema 16 report; `SMOKE_SHOW=summary_precision` prints text containing `false calls per sample`.

- [ ] **Step 1: Update the smoke test assertions** (new tab order; schema 16 fixture renders the predates note).
- [ ] **Step 2: Run** `pytest -q -k report` — Expected: FAIL.
- [ ] **Step 3: Implement.**
- [ ] **Step 4: Run** `pytest -q` — Expected: PASS.
- [ ] **Step 5: Commit** `git commit -m "Report: Summary tab first, plain wording"`

---

### Task 10: Decision records, docs, validation

**Files:**
- Create: `docs/decisions/0027-absent-site-classes.md`, `docs/decisions/0028-titv-calibrated-from-gnomad.md`, `docs/decisions/0029-headline.md`
- Modify: `CHANGELOG.md`, `docs/architecture.md` (`novel.py`, `headline.py`), `docs/ROADMAP.md` (phases 1–2 done; phase 3 next), `docs/validation.md` (regenerate), `README.md` (drop "Nothing here has been run on real genomes yet"; summary example), `CLAUDE.md` (decisions list: headline, classes, titv calibration, bundle 9), `docs/expectations/gnomad.md` (version 9)

Requirements:
- 0027 records the classes, every threshold, that they are provisional (one real run), and the real-run figures from the investigation (366 sites over 100 carriers, 277 with no gnomAD record within 200 bp, about 25 artifact-shaped).
- 0028 records the calibration, the fallback, and the citation.
- 0029 records framings, tags, recall fallback, the agreement sentence, and that 0021 and 0008 stand.
- `docs/validation.md`: rerun `python benchmarks/validate_simulation.py` and paste its output; do not quote real-run numbers that were not regenerated with this code (say they predate it).

- [ ] **Step 1: Write the records and doc changes.**
- [ ] **Step 2: Run** `python benchmarks/validate_simulation.py` and `pytest -q && pytest -m slow -q && ruff check src tests && ruff format --check src tests` — Expected: all pass.
- [ ] **Step 3: Commit** `git commit -m "Docs: decisions 0027-0029, changelog, validation for answer-first"`
