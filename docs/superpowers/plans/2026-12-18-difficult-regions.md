# Difficult Regions Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Set segmental duplications, false duplications, centromeres, telomeres, the PAR and six named loci aside from vcq's main estimates, and report them as their own inspectable slice.

**Architecture:** A `DifficultRegions` object (shipped per build, extendable by BED) splits the run territory into `main` and `difficult`. The scan's `Accumulator` routes each site to one of two `Counters` and adds it to additive per-region tallies; everything existing reads the `main` counters over the `main` territory. gnomAD and empirical bundles are built with the same split and carry its fingerprint. A new `difficult` JSON section feeds a report panel with a per-region detail view.

**Tech Stack:** Python 3, numpy, cyvcf2 (reader only), Plotly in the self-contained HTML report, pytest + hypothesis.

**Spec:** `docs/superpowers/specs/2026-12-18-difficult-regions-design.md` (approved 2026-12-18). Read it before any task.

## Global Constraints

- Only `src/vcq/scan/reader.py` imports cyvcf2; estimators receive `Counters` only.
- Every `Counters` and `RegionTallies` field merges by addition; `tests/property/test_counters.py` must compare parallel and serial scans for every new field.
- The report reads JSON only (`report/` does no statistics).
- JSON schema becomes 16 (`results.SCHEMA_VERSION`); gnomAD `BUNDLE_VERSION` becomes 8; empirical `BUNDLE_VERSION` becomes 3. Old versions stay loadable.
- Default on for GRCh37 and GRCh38; `--difficult BED` (repeatable) and `--no-difficult` on `vcq run`, `vcq bundle gnomad`, `vcq bundle build`.
- Named loci (owner-approved): 17q21.31 (MAPT, KANSL1, LRRC37A), 5q13 (SMN1, SMN2, NAIP, SERF1), 7p22 (PMS2, PMS2CL), 22q13 (CYP2D6, CYP2D7), 1p36 (RHD, RHCE), 6p21.3 (MHC). Each spans its whole structural extent; every coordinate from a cited source, never typed from memory.
- Bin sizes in the detail view: 10 kb for a named locus, 100 kb for a category.
- A site belongs to a region by its POS (as the targets filter does).
- Interpreter: `.venv/bin/python`, `.venv/bin/pytest` (the system Python does not have vcq installed).
- Commit after each task on branch `difficult-regions` (created from `counts-at-pass` in Task 1, since it builds on decision 0025).

## Review Focus

1. **`chr` naming:** a VCF named `1` with the shipped `chr1` BED (and the reverse) must split identically; regions match by core name. Test in Task 2.
2. **`--chroms` runs:** a run on `chr17` only must still match a bundle built over all contigs; the difficult fingerprint is always of the full set. Test in Task 6.
3. **Windows and targets wholly inside difficult regions:** no division by zero, no ratio of 0 reported as dropout; such windows have no `main` bases and are left out (exome: fewer than 5,000 main bases). Test in Task 5.
4. **Overlapping regions:** a site in both `segdup` and the 17q21.31 locus counts once in the `difficult` counters and the union's Mb, and once in each region's tally. Test in Task 4.
5. **Old bundle with the split on:** the run turns the split off before scanning, warns once, and records `meta.difficult.status = "off: bundle predates the split"`; a mismatched split fingerprint raises `UsageError` before scanning. Test in Task 6.

---

### Task 1: Interval arithmetic on `Territory`

**Files:**
- Modify: `src/vcq/scan/territory.py`
- Test: `tests/unit/test_territory.py` (create if absent), `tests/property/test_territory_props.py`

**Interfaces:**
- Produces: `Territory.subtract(other: Territory) -> Territory`, `Territory.intersect(other: Territory) -> Territory`, `Territory.total_bp() -> int`. Both keep `self.assay`, `self.genome`, `self.source`; `full_fingerprint` is carried over unchanged (the fingerprint of what the bundle was built on stays the unsplit one).

- [ ] **Step 1:** `git checkout -b difficult-regions` (from `counts-at-pass`).
- [ ] **Step 2: Write the failing tests**

```python
def test_subtract_and_intersect_split_a_territory_exactly():
    t = Territory.from_regions([("chr1", 1, 100), ("chr2", 1, 50)], GENOME)
    d = Territory.from_regions([("1", 41, 60), ("chr1", 91, 200), ("chr3", 1, 10)], GENOME)
    main, hard = t.subtract(d), t.intersect(d)
    assert main.intervals["1"].tolist() == [[1, 40], [61, 90]]
    assert main.intervals["2"].tolist() == [[1, 50]]
    assert hard.intervals["1"].tolist() == [[41, 60], [91, 100]]
    assert "2" not in hard.intervals and "3" not in hard.intervals
    assert main.total_bp() + hard.total_bp() == t.total_bp()
```

  Property test (hypothesis, random interval sets on one contig): `subtract` and `intersect` are disjoint, their union equals the original, and `contains` agrees with a brute-force set of positions.
- [ ] **Step 3:** Run `.venv/bin/pytest tests/unit/test_territory.py tests/property/test_territory_props.py -q`; expect FAIL (no attribute `subtract`).
- [ ] **Step 4:** Implement with a sweep over the two merged, sorted `(k, 2)` arrays per contig; results go through `_merge`.
- [ ] **Step 5:** Run the tests; expect PASS. Commit: `Territory: subtract, intersect, total_bp`.

### Task 2: `DifficultRegions`

**Files:**
- Create: `src/vcq/scan/difficult.py`
- Test: `tests/unit/test_difficult.py`

**Interfaces:**
- Consumes: Task 1.
- Produces:
  - `CATEGORIES = ("segdup", "false_dup", "centromere", "telomere", "par", "locus", "user")`
  - `@dataclass(frozen=True) class Region: key: str; category: str; label: str; intervals: Territory` (`key` is the category for category regions, `locus:<name>` for named loci, e.g. `locus:17q21.31`; `label` is human text, e.g. `17q21.31 (MAPT, KANSL1, LRRC37A)`).
  - `@dataclass(frozen=True) class DifficultRegions: genome: GenomeConfig; regions: tuple[Region, ...]; sources: tuple[str, ...]`
  - `DifficultRegions.from_beds(paths: list[str], genome: GenomeConfig, with_par: bool = True) -> DifficultRegions`. BED columns: `chrom start end [category [name [label]]]`; missing category → `user`; `name` present → a `locus:<name>` region whose label is the 6th column or the name. `with_par` adds a `par` region from `genome.par` on X.
  - `DifficultRegions.shipped(genome: GenomeConfig) -> DifficultRegions | None` (GRCh37/GRCh38 only; Task 3 adds the files).
  - `.union() -> Territory`, `.fingerprint() -> str` (MD5 over every region's key and intervals, sorted; independent of `chr` naming), `.classify(chrom: str, pos: int) -> tuple[int, ...]` (indexes into `regions`, empty when main; scalar bisect fast path as `Territory.contains`), `.restricted(territory: Territory) -> DifficultRegions` (each region intersected with a territory), `.to_meta() -> dict` (`fingerprint`, `sources`, per region `key`, `category`, `label`, `bp`).
  - `DifficultRegions.combine(a, b) -> DifficultRegions` (shipped + user BEDs).

- [ ] **Step 1: Write the failing tests:** `test_bed_columns_make_categories_and_named_loci`, `test_par_is_added_from_the_build`, `test_classify_returns_every_region_holding_a_site` (a site in `segdup` and `locus:17q21.31` gets both indexes; a site outside gets `()`), `test_chr_and_bare_names_give_one_fingerprint` (Review Focus 1), `test_union_counts_overlap_once` (Review Focus 4: two overlapping regions of 100 bp sharing 50 give a union of 150 bp).
- [ ] **Step 2:** Run; expect FAIL (module missing).
- [ ] **Step 3:** Implement. Region intervals are `Territory` objects with `assay="genome"`, so `bases`, `contains`, `subtract` and `intersect` come from Task 1.
- [ ] **Step 4:** Run; expect PASS. Commit: `DifficultRegions: categories and named loci from BED`.

### Task 3: Shipped region files with provenance

**Files:**
- Create: `scripts/build_difficult_regions.py`, `src/vcq/data/difficult/GRCh38.bed.gz`, `src/vcq/data/difficult/GRCh37.bed.gz`, `src/vcq/data/difficult/README.md`, `src/vcq/data/difficult/loci.tsv`
- Modify: `pyproject.toml` (`[tool.setuptools.package-data]` gains `data/difficult/*`)
- Test: `tests/unit/test_difficult_shipped.py`

**Interfaces:**
- Consumes: Task 2's BED format.
- Produces: `DifficultRegions.shipped(GRCH38)` returns the regions below.

- [ ] **Step 1: Write the failing tests**

```python
@pytest.mark.parametrize("build", ["GRCh38", "GRCh37"])
def test_shipped_regions_have_every_category_and_locus(build):
    d = DifficultRegions.shipped(BUILDS[build])
    keys = {r.key for r in d.regions}
    assert {"segdup", "false_dup", "centromere", "telomere", "par"} <= keys
    assert {"locus:17q21.31", "locus:5q13", "locus:7p22", "locus:22q13",
            "locus:1p36", "locus:6p21.3"} <= keys

def test_grch38_loci_hold_their_genes():
    d = DifficultRegions.shipped(BUILDS["GRCh38"])
    holds = lambda key, chrom, pos: any(d.regions[i].key == key for i in d.classify(chrom, pos))
    assert holds("locus:17q21.31", "chr17", 45_960_000)   # inside MAPT
    assert holds("locus:6p21.3", "chr6", 29_943_000)      # inside HLA-A
    assert holds("locus:5q13", "chr5", 70_925_000)        # inside SMN1
```

  Gene positions in the test must be checked against the same GENCODE release the script cites; adjust them if the release differs, never the locus extents to fit the test.
- [ ] **Step 2:** Run; expect FAIL (`shipped` returns `None`).
- [ ] **Step 3:** Write `scripts/build_difficult_regions.py`: downloads each source by URL, checks a recorded SHA-256, and writes the BED and README. Sources: GIAB genome stratifications (latest v3.x release) for `segdup`, `false_dup` (false and collapsed duplications), `centromere` and `telomere` (gaps with telomere entries; choose and record the flank); GRCh37 from the same release's GRCh37 files. Named loci come from `loci.tsv` (`build`, `name`, `label`, `chrom`, `start`, `end`, `citation`): the whole structural extent of each locus, each row citing the publication or GRC record its extent comes from (the MHC: the GRC's MHC region; 17q21.31: the published H1/H2 inversion region with its flanking duplications). Telomere flank size and the GIAB release are your call; record both in the README.
- [ ] **Step 4:** Run the script, then the tests; expect PASS. Commit (script, data, README, `pyproject.toml`): `Ship difficult-region BEDs for GRCh37 and GRCh38`.

### Task 4: Split scan counters

**Files:**
- Modify: `src/vcq/config.py` (`RunConfig.difficult: DifficultRegions | None = None`), `src/vcq/scan/counters.py`, `src/vcq/scan/__init__.py`
- Create: `src/vcq/scan/tallies.py`
- Test: `tests/property/test_counters.py`, `tests/unit/test_tallies.py`

**Interfaces:**
- Consumes: Task 2.
- Produces:
  - `RegionTallies` (dataclass, `merge(other) -> RegionTallies`, additive): for `n_regions` regions and `n_samples` samples, per-sample arrays `(n_regions, n_samples)` `nonref`, `het`, `homalt`, `filtered`, `absent`; `(n_regions, 2)` `ti_tv` (cohort, over non-reference calls); `(n_regions, ab_bins)` `het_ab`; dicts `intervals: dict[(int, int), np.ndarray(4)]` (region, interval index → sites, calls, filtered, absent) and `bins: dict[(int, str, int), np.ndarray(4)]` (region, contig, bin → same), bin width 10 kb for `locus:` regions and 100 kb otherwise (`tallies.bin_width(region) -> int`).
  - `ScanResult` gains `difficult: Counters | None` and `tallies: RegionTallies | None`; `ScanResult.counters` stays the main slice, so existing callers keep working.
  - `Accumulator` holds `counters` (main) and, when `config.difficult` is set, `difficult` (a second `Counters`) and `tallies`. `add(site)`: controls are recorded on every site as today (into the main counters); after the targets filter, `config.difficult.classify` decides; a difficult site goes through the same counting body into `self.difficult` and into the tallies, and `n_sites`/`kb_sites` follow the site. Factor today's counting into `_count(c: Counters, site)`.
- [ ] **Step 1: Write the failing tests:** in `test_counters.py`, extend the parallel-versus-serial test to `difficult` and every `RegionTallies` field; add `test_main_plus_difficult_equals_unsplit` (per-sample `het`, `homalt`, `chrom_nonref` sums, `n_sites`); add `test_overlapping_regions_count_once_in_the_slice` (Review Focus 4). In `test_tallies.py`, `test_bins_are_10kb_for_loci_and_100kb_for_categories`.
- [ ] **Step 2:** Run `.venv/bin/pytest tests/property/test_counters.py tests/unit/test_tallies.py -q`; expect FAIL.
- [ ] **Step 3:** Implement; worker functions in `scan/__init__.py` return the three parts and `_combine` merges each.
- [ ] **Step 4:** Run the full fast suite; expect PASS (no behaviour change while `config.difficult` is `None`). Run `.venv/bin/python benchmarks/performance.py` before and after; report both throughputs in the commit message. Commit: `Scan: split counters into main and difficult slices`.

### Task 5: Run on the main slice

**Files:**
- Modify: `src/vcq/api.py` (`run`, `_window_table`, `_contig_lengths` use), `src/vcq/estimators/controls.py`, `src/vcq/estimators/base.py` (`Context.difficult: DifficultRegions | None = None`)
- Test: `tests/integration/test_difficult_run.py`, `tests/unit/test_window_table.py`

**Interfaces:**
- Consumes: Tasks 1, 2, 4.
- Produces: `vcq.run(..., difficult: list[str] | None = None, split: bool = True)` (`difficult` are extra BED paths; `split=False` is `--no-difficult`). Inside, when `split`: `regions = DifficultRegions.combine(DifficultRegions.shipped(genome), DifficultRegions.from_beds(difficult, genome, with_par=False))` (`shipped` already includes the PAR; either part may be absent; neither → the split is off with status `off: no difficult regions for this build`); `config.difficult = regions` (restricted to `--chroms` contigs for scanning, fingerprint of the unrestricted set). The run's territory becomes `territory.subtract(regions.union())` for every denominator, the chromosome table, the sample table and the windows; sampled modes subtract difficult bases from each contig length. `_window_table` uses each window's main bases (`territory.bases`) on genome runs as well as exomes when the split is on; a window with fewer than `MIN_WINDOW_TARGET_BP` main bases is left out (Review Focus 3). Controls: a control whose position is in the difficult union gets status `difficult region` (added to `_SET_ASIDE`), and the estimate's details gain `n_difficult` and `difficult_recall` (detected / present among them). `meta.territory` gains `main_autosome_mb`, `difficult_autosome_mb`.
- [ ] **Step 1: Write the failing tests** on the simulated build with a user BED covering one window of the tiny simulated chromosome: `test_main_rates_divide_by_main_bases`, `test_split_off_matches_todays_numbers` (`split=False` gives today's `estimates` exactly), `test_window_inside_a_difficult_region_is_left_out`, `test_controls_in_difficult_regions_are_set_aside`.
- [ ] **Step 2:** Run; expect FAIL.
- [ ] **Step 3:** Implement.
- [ ] **Step 4:** Run the full fast suite; expect PASS. Commit: `Run: main estimates over the territory minus difficult regions`.

### Task 6: Bundles carry the split

**Files:**
- Modify: `src/vcq/expectations/gnomad.py` (`build_provider`, `GnomadProvider`, `BUNDLE_VERSION = 8`), `src/vcq/expectations/empirical.py` (`build_bundle`, `BUNDLE_VERSION = 3`), `src/vcq/expectations/base.py` (`check_difficult`), `src/vcq/api.py` (bundle build entry points and the check in `run`)
- Test: `tests/unit/test_gnomad_difficult.py`, `tests/integration/test_difficult_bundle.py`

**Interfaces:**
- Consumes: Tasks 2, 4, 5.
- Produces:
  - `build_provider(sites, weights, territory, min_people=100, source="", difficult: DifficultRegions | None = None)`: `territory` is the unsplit territory; sites in the difficult union are recorded in `known`/`filtered` as today but leave the main sums, and their carrier frequencies `q` add to `sums["by_region"]` (regions × groups), `by_region_interval` and `by_region_bin` (same keys as `RegionTallies`). `callable_mb`, `by_contig` and `by_window` are over the main territory. `meta["difficult"] = regions.to_meta()`; no split → `meta["difficult"] = None`.
  - `GnomadProvider.nonref_by_region(group: str | None = None) -> dict | None` returning `{"regions": {key: per_person}, "intervals": {(key, i): per_person}, "bins": {(key, contig, bin): per_person}}`.
  - Empirical `build_bundle(panel_vcf, config, targets=None)` reads `config.difficult`, divides by main bases, records `meta["difficult"]`.
  - `check_difficult(meta: dict, regions: DifficultRegions | None) -> str` returns `"on"` when fingerprints match, `"off"` when the bundle predates the split (gnomAD < 8, empirical < 3; the caller then turns the split off and warns once), and raises `UsageError` naming both sets when the fingerprints differ or one side split and the other did not. Called in `run` before relatedness and the scan.
- [ ] **Step 1: Write the failing tests:** `test_main_sums_leave_out_difficult_sites`, `test_region_sums_per_person`, `test_old_bundle_turns_the_split_off` and `test_mismatched_split_is_refused_before_the_scan` (Review Focus 5), `test_chroms_run_matches_a_whole_genome_bundle` (Review Focus 2), `test_empirical_bundle_carries_the_split`.
- [ ] **Step 2:** Run; expect FAIL.
- [ ] **Step 3:** Implement; old bundles stay loadable (extend each `LOADABLE_VERSIONS`).
- [ ] **Step 4:** Run the full fast suite; expect PASS. Commit: `Bundles: build with the difficult-region split (gnomAD v8, empirical v3)`.

### Task 7: The `difficult` table and exports

**Files:**
- Create: `src/vcq/difficult_table.py`
- Modify: `src/vcq/api.py` (call it in `run`), `src/vcq/results.py` (`RunResult.difficult: dict | None = None`, `to_dict`, `write`, `SCHEMA_VERSION = 16` with its comment)
- Test: `tests/unit/test_difficult_table.py`, `tests/integration/test_difficult_run.py`, schema-version asserts in `tests/integration/test_pipeline.py`, `test_merged.py`, `test_assay.py`

**Interfaces:**
- Consumes: Tasks 4, 5, 6.
- Produces: `difficult_table(main: Counters, difficult: Counters, tallies: RegionTallies, regions: DifficultRegions, territory: Territory, samples: list[str], provider, ancestry) -> dict`, JSON shape:

```text
{"status": "on" | "off: <reason>", "fingerprint": str, "sources": [...],
 "rows": [ {"key": "main"|key, "category", "label", "mb",
            "calls_per_person_per_mb", "expected_per_person_per_mb" | null,
            "ratio", "ratio_pass" | null, "filtered", "absent",
            "titv", "het_hom", "median_het_ab", "doc": "docs/difficult-regions.md#<anchor>"} ],
 "intervals": {key: [ {"chrom","start","end","calls_per_person","expected_per_person","ratio","filtered","absent"} ]},
 "bins": {key: [ {"chrom","start","end", ...same...} ]},
 "samples": {key: {"calls_per_mb": [...], "ratio": [...]}}}
```

  `write` adds `difficult_regions.tsv` (rows), `difficult_intervals.tsv` (every interval, with `key`), `difficult_samples.tsv` (sample × region `ratio`). `meta.difficult` is `regions.to_meta()` plus `status`.
- [ ] **Step 1: Write the failing tests:** `test_rows_compare_each_region_with_main`, `test_ratio_pass_leaves_out_filtered_and_absent`, `test_intervals_rank_by_excess` (sorted by `ratio`, descending), `test_off_status_when_split_is_off` (table is `{"status": "off: ..."}` only), `test_exports_are_written`.
- [ ] **Step 2:** Run; expect FAIL.
- [ ] **Step 3:** Implement as pure functions over the counters (no estimators run on the difficult slice).
- [ ] **Step 4:** Run the full fast suite; expect PASS. Commit: `difficult table, exports and JSON schema 16`.

### Task 8: CLI

**Files:**
- Modify: `src/vcq/cli.py`
- Test: `tests/integration/test_cli_difficult.py`

**Interfaces:**
- Consumes: Tasks 2, 5, 6.
- Produces: `vcq run`, `vcq bundle gnomad` and `vcq bundle build` gain `--difficult BED` (`action="append"`) and `--no-difficult`. New `vcq regions [--build GRCh38] [--difficult BED ...] [--targets BED --padding N]` prints one line per region: key, category, label, Mb in the genome, and with targets, Mb of the targets it takes and their share. The `vcq run` summary gains `set aside: X.X Mb in difficult regions (Y% of the territory)` followed by one indented line per category and named locus with its Mb and share (the spec's anti-goal: an exome must not quietly lose targets), or the reason the split is off.
- [ ] **Step 1: Write the failing tests:** `test_regions_command_lists_every_region`, `test_regions_with_targets_reports_their_share`, `test_run_no_difficult_turns_the_split_off`, `test_run_summary_lists_set_aside_mb_per_region`.
- [ ] **Step 2:** Run; expect FAIL.
- [ ] **Step 3:** Implement; update `RUN_DESCRIPTION` and the bundle help text.
- [ ] **Step 4:** Run; expect PASS. Commit: `CLI: --difficult, --no-difficult and vcq regions`.

### Task 9: Report panel and detail view

**Files:**
- Modify: `src/vcq/report/template.html`
- Test: `tests/report_smoke.js` (via `tests/integration/test_pipeline.py`), `tests/report_docs.js`

**Interfaces:**
- Consumes: Task 7's JSON.
- Produces, in the Genome summary tab after the window plot: a section "Which regions were set aside, and how does the caller do there?" with the rows table (main row first, then categories, then loci; each label links to its `doc` anchor), and a detail view for the clicked row: its numbers beside main; calls per person along its bins against gnomAD with the filtered-or-absent share as a right-axis line (as the zoomed window plot draws it; categories laid out by chromosome); for a category, its intervals ranked by excess (top 50, rest in the CSV export); its samples ranked by ratio, clicking one calls `select(sample)`. It follows the `countView` switch from decision 0025 where `ratio_pass` exists. With `status` off, the section says why. Help text (`DOCS` entry) for each plot, as the other plots have.
- [ ] **Step 1:** Add a `difficult` fixture to the smoke run (a run with a user BED on the simulated build) and `SMOKE_SHOW=difficult_rows` expectation that the table lists `main` and the user region; run, expect FAIL.
- [ ] **Step 2:** Implement.
- [ ] **Step 3:** Run `node tests/report_smoke.js` against the new run's JSON and against `out/dv-unfiltered/report/report.json` (schema 15, no `difficult`: section says the run predates it); then the full fast suite; expect PASS. Commit: `Report: difficult regions panel and per-region detail`.

### Task 10: Region documentation, generated

**Files:**
- Create: `scripts/difficult_regions_doc.py`, `docs/difficult-regions.md`
- Test: `tests/test_difficult_doc.py`

**Interfaces:**
- Consumes: Task 3's data and README.
- Produces: `docs/difficult-regions.md` generated from the shipped files: per build, per region an anchor `#<build>-<key>`, what it is, why it is set aside, source and version (or citation), Mb in total and per chromosome, and the full interval list for named loci. The anchors are the `doc` links of Task 7.
- [ ] **Step 1:** Test `test_doc_matches_the_shipped_regions`: regenerating into a temp file equals the committed page; run, expect FAIL.
- [ ] **Step 2:** Write the script; generate the page.
- [ ] **Step 3:** Run; expect PASS. Commit: `Document every difficult region (generated)`.

### Task 11: Simulated recovery

**Files:**
- Modify: `src/vcq/simulate.py` (`simulate(..., difficult_errors: float = 0.0)`: plants that many extra false calls per Mb in one window per autosome and writes `difficult.bed` listing those windows)
- Test: `tests/statistical/test_difficult_recovery.py` (`@pytest.mark.slow`)

**Interfaces:**
- Consumes: Tasks 5 and 7.
- [ ] **Step 1: Write the failing test** `test_main_estimates_ignore_errors_in_difficult_regions`: with `difficult_errors` high, a run with `--difficult difficult.bed` recovers the truth's `fp_per_mb` within the existing recovery tolerance, a run with `--no-difficult` does not, and the panel's `user` row reads `ratio` well above `main`.
- [ ] **Step 2:** Run `.venv/bin/pytest -m slow tests/statistical/test_difficult_recovery.py`; expect FAIL.
- [ ] **Step 3:** Implement the simulator option; the truth file counts errors outside `difficult.bed` only.
- [ ] **Step 4:** Run; expect PASS; run `.venv/bin/pytest -m slow` in full. Commit: `Simulate errors in difficult regions; recovery test`.

### Task 12: Real data, records and docs

**Files:**
- Create: `docs/decisions/0026-difficult-regions.md`
- Modify: `docs/validation.md`, `docs/architecture.md`, `docs/ROADMAP.md`, `README.md`, `CHANGELOG.md`, `CLAUDE.md` (decisions list), `docs/expectations/gnomad.md`
- Data (not committed): `out/v8-v8/` (new bundle), `out/dv-unfiltered/report/`

- [ ] **Step 1:** Copy `out/v8-v7/run.sh` to `out/v8-v8/run.sh`, building `gnomad.exome.v8.v8.bundle.json` (bundle version 8, shipped regions); run it (about 16 minutes); check `bundle.log`.
- [ ] **Step 2:** Copy `out/dv-unfiltered/report/` to `report-before-0026/`; point `out/dv-unfiltered/run.sh` at the new bundle; run it.
- [ ] **Step 3:** From the new `report.json`, record: Mb set aside per category and locus (exome targets); main-slice share of calls at gnomAD-filtered and absent variants (before and after); the spectrum's `scale_ratio`; the singleton check's observed over expected; the median het and hom-alt observed over expected; the rows for 17q21.31, 5q13 and 6p21.3; window flags before and after; controls in difficult regions. These go in decision 0026 and `docs/validation.md`, quoted from the run.
- [ ] **Step 4:** Write decision 0026 (the split, sources, bundle compatibility rule, the measurements, and the open question for the spectrum and residuals); update the other docs; regenerate `benchmarks/validate_simulation.py` output if any README number changed.
- [ ] **Step 5:** Full fast and slow suites, `ruff check src tests`; commit: `Decision 0026: difficult regions; validation on the exome callset`.
