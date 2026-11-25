# Exome and genome assays (`--assay`) Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** `vcq run`, `compare`, `bundle` and `simulate` give correct per-Mb rates, bundles and control recall for exome VCFs (restricted to a padded capture BED) as well as genome VCFs, with genome output unchanged.

**Architecture:** One frozen `Territory` (per-contig sorted, merged 1-based intervals) replaces whole-contig lengths everywhere: the scan drops sites outside it and counts them, denominators, compare blocks, per-contig and per-window tables are measured over it, bundles record its fingerprint, and controls outside it get their own status. Genome mode is the territory of whole contigs, so there is one code path.

**Tech Stack:** Python 3, numpy, cyvcf2 (reader only), pytest + hypothesis, argparse.

**Spec:** `docs/superpowers/specs/2026-11-25-assay-exome-genome-design.md` (read it first; this plan argues from it).

## Global Constraints

- Only `src/vcq/scan/reader.py` imports cyvcf2. No `bcftools`/temp-VCF filtering, no per-interval index queries.
- Every new `Counters` field merges by addition; extend `tests/property/test_counters.py` (`assert_equal`, `merge`, `weighted_sum`, `take`).
- Genome results must stay identical: the full suite passes, `benchmarks/validate_simulation.py` output is unchanged, and `vcq simulate --assay genome` writes byte-identical files for a given seed.
- Flags: `--assay genome|exome` (default `genome`), `--targets BED` (required with `exome`, rejected with `genome`), `--padding N` (default `50`, applied before merging). API keywords: `assay=`, `targets=`, `padding=`.
- `--mode sketch|quick` with `--assay exome` is a usage error naming `--mode full`.
- Contig matching ignores a `chr` prefix (`config.core_name`); only `GenomeConfig.analyzed` contigs are kept (decision 0015).
- Usage errors raise `vcq.config.UsageError` (a `ValueError`); the CLI prints them without a traceback.
- JSON `SCHEMA_VERSION` 4 → 5. No `SCORE_VERSION` change. Empirical `BUNDLE_VERSION` 1 → 2, gnomAD 2 → 3; old versions still load, as `assay: "genome"` with no fingerprint.
- Never state a validation number that was not run (CLAUDE.md rule 9).
- Use `.venv/bin/pytest`, `.venv/bin/ruff`, `.venv/bin/vcq`. Run `ruff check src tests` (not `ruff format --check`, which already fails on untouched files).

## Review Focus

1. **A BED and a VCF with different naming** (`chr1` BED, `1` VCF on b37, or the reverse): the territory must match and give the same Mb. Test in Task 1 (`test_from_bed_matches_either_naming`) and Task 4 (`test_exome_run_unprefixed_vcf_with_chr_bed`).
2. **Messy BEDs** (`track`/`browser`/`#` lines, CRLF line endings, extra columns, unsorted and overlapping intervals, alt/decoy/Y/M contigs, intervals running past the contig end): parse, merge, drop and clip with counts in `source`. Test in Task 1 (`test_from_bed_tolerates_headers_crlf_extra_columns`, `test_from_bed_clips_past_contig_end`).
3. **An exome run restricted by `--chroms`, or a VCF with no X records:** the bundle still matches (full fingerprint), the denominator covers only the contigs run, and `x_mb == 0` makes `hemizygous` skip instead of dividing by zero. Test in Task 6 (`test_exome_bundle_accepted_under_chroms`) and Task 4 (`test_exome_without_x_records_has_zero_x_mb`).
4. **Genome-mode tiny or synthetic VCFs** (a handful of records): the exome-looking warning must not fire on them. Test in Task 5 (`test_assay_warning_needs_enough_sites`).
5. **A malformed `--targets` file** (missing file, non-integer coordinates, `end <= start`, nothing left on analysed contigs) must be a one-line usage error naming the file and line, not a traceback. Test in Task 1 (`test_from_bed_errors`) and Task 7 (`test_cli_bad_targets_is_usage_error`).

---

### Task 1: The `Territory` object

**Files:**
- Create: `src/vcq/scan/territory.py`
- Modify: `src/vcq/config.py` (add `UsageError`)
- Test: `tests/unit/test_territory.py`, `tests/property/test_territory_props.py`

**Interfaces:**
- Produces (`vcq.config`): `class UsageError(ValueError)`: a mistake in the user's inputs or flags.
- Produces (`vcq.scan.territory`):
  - `Region = tuple[str, int, int]` (re-use `vcq.scan.plan.Region`).
  - `@dataclass(frozen=True) class Territory` with fields
    `assay: str` (`"genome"`/`"exome"`),
    `intervals: dict[str, np.ndarray]` (key: **core** contig name, no `chr`; value shape `(k, 2)` int64, 1-based inclusive, sorted, non-overlapping, non-adjacent),
    `genome: GenomeConfig`,
    `source: dict` (exome: `{"targets": basename, "path": path, "padding": int, "n_intervals": int, "n_contigs": int, "dropped_contigs": sorted list, "n_dropped_intervals": int, "n_clipped": int}`; genome: `{}`),
    `full_fingerprint: str | None = None` (fingerprint before `covering`; `None` until set).
  - `Territory.from_regions(regions: Iterable[Region], genome: GenomeConfig, assay: str = "genome", source: dict | None = None) -> Territory`: keeps analysed contigs, merges overlapping and adjacent spans.
  - `Territory.from_bed(path: str, padding: int, genome: GenomeConfig) -> Territory`: assay `"exome"`; `full_fingerprint = fingerprint()`.
  - `contains(chrom: str, pos: int) -> bool`, `contains_many(chrom: str, pos: np.ndarray) -> np.ndarray[bool]`: `np.searchsorted` on starts; accepts either naming.
  - `bases(chrom: str, start: int, end: int) -> int`: territory bp inside a 1-based inclusive span.
  - `lengths(names: Iterable[str]) -> dict[str, int]`: territory bp per VCF contig name (names with 0 bp omitted).
  - `spans(names: Iterable[str]) -> list[Region]`: the intervals under the given VCF contig names, in `names` order.
  - `covering(names: Iterable[str]) -> Territory`: only those contigs (by core name); `full_fingerprint` is carried over (computed first if `None`).
  - `autosome_mb: float`, `x_mb: float` (properties): `vcq.scan.plan.scanned_mb` over the intervals, so X has the PAR removed.
  - `fingerprint() -> str`: md5 hex of `f"{core}\t{start}\t{end}\n"` over contigs sorted by core name, then intervals in order.
  - `to_dict() -> dict`: `{"assay", "autosome_mb", "x_mb", "fingerprint", "full_fingerprint", **source}`.

Parsing rules (`from_bed`): skip blank lines and lines starting with `track`, `browser` or `#`; strip `\r`; use the first three tab- or space-separated columns; BED `(s, e)` becomes `(s + 1, e)`; pad to `(max(1, s + 1 - padding), e + padding)`; drop contigs `genome.analyzed` rejects (record names and interval count); clip ends past `genome.reference_length(core)` when that is known (> 0) and count them in `n_clipped` (my call: clip with a note rather than reject); merge after padding. `UsageError` (message starts with the path, and the 1-based line number for a bad line): missing/unreadable file, fewer than 3 columns, non-integer start/end, `end <= start`, `padding < 0`, nothing left after filtering.

- [ ] **Step 1: Write failing unit tests** in `tests/unit/test_territory.py`:

```python
from vcq.config import GRCH38, B37, SIMULATED, UsageError
from vcq.scan.territory import Territory

def write(tmp_path, text, name="t.bed"):
    p = tmp_path / name; p.write_text(text); return str(p)

def test_from_bed_pads_then_merges(tmp_path):
    t = Territory.from_bed(write(tmp_path, "chr1\t100\t200\nchr1\t290\t400\n"), 50, GRCH38)
    assert t.intervals["1"].tolist() == [[51, 450]]       # 101-200 and 291-400 padded by 50 touch
    assert t.autosome_mb == pytest.approx(400 / 1e6)

def test_from_bed_zero_padding_keeps_bed_coordinates(tmp_path):
    t = Territory.from_bed(write(tmp_path, "chr1\t0\t10\n"), 0, GRCH38)
    assert t.intervals["1"].tolist() == [[1, 10]]

def test_from_bed_matches_either_naming(tmp_path):
    a = Territory.from_bed(write(tmp_path, "chr1\t100\t200\nchrX\t5000000\t5000100\n", "a.bed"), 50, GRCH38)
    b = Territory.from_bed(write(tmp_path, "1\t100\t200\nX\t5000000\t5000100\n", "b.bed"), 50, B37)
    assert a.fingerprint() == b.fingerprint()
    assert a.contains("1", 150) and a.contains("chr1", 150) and not a.contains("chr1", 1000)

def test_x_mb_removes_par(tmp_path):
    t = Territory.from_bed(write(tmp_path, "chrX\t10000\t10100\nchrX\t5000000\t5000100\n"), 0, GRCH38)
    assert t.x_mb == pytest.approx(100 / 1e6)               # the first interval is in PAR1

def test_from_bed_drops_unanalysed_contigs(tmp_path):
    t = Territory.from_bed(write(tmp_path, "chr1\t0\t10\nchrY\t0\t10\nchrUn_x\t0\t5\nchrM\t1\t5\n"), 0, GRCH38)
    assert list(t.intervals) == ["1"]
    assert t.source["dropped_contigs"] == ["chrM", "chrUn_x", "chrY"] and t.source["n_dropped_intervals"] == 3

def test_from_bed_tolerates_headers_crlf_extra_columns(tmp_path):
    text = "track name=x\r\nbrowser position chr1\r\n# c\r\nchr1 300 400 exon1 0 +\r\nchr1\t100\t250\tx\r\n"
    assert Territory.from_bed(write(tmp_path, text), 0, GRCH38).intervals["1"].tolist() == [[101, 250], [301, 400]]

def test_from_bed_clips_past_contig_end(tmp_path):
    t = Territory.from_bed(write(tmp_path, "chr21\t46709900\t46709983\n"), 50, GRCH38)
    assert t.intervals["21"][-1, 1] == 46_709_983 and t.source["n_clipped"] == 1

@pytest.mark.parametrize("text, where", [("chr1\tx\t10\n", ":1"), ("chr1\t10\t10\n", ":1"),
                                         ("chr1\t5\n", ":1"), ("chrY\t0\t10\n", "no interval")])
def test_from_bed_errors(tmp_path, text, where):
    with pytest.raises(UsageError, match=where):
        Territory.from_bed(write(tmp_path, text), 0, GRCH38)
    with pytest.raises(UsageError):
        Territory.from_bed(str(tmp_path / "missing.bed"), 0, GRCH38)

def test_genome_territory_equals_whole_contigs():
    t = Territory.from_regions([("chr1", 1, 1_000_000), ("chrX", 1, 3_000_000)], GRCH38)
    assert (t.autosome_mb, t.x_mb) == scanned_mb([("chr1", 1, 1_000_000), ("chrX", 1, 3_000_000)], GRCH38)
    assert t.assay == "genome" and t.spans(["chr1"]) == [("chr1", 1, 1_000_000)]

def test_covering_keeps_full_fingerprint(tmp_path):
    t = Territory.from_bed(write(tmp_path, "chr1\t0\t10\nchr2\t0\t10\n"), 0, GRCH38)
    c = t.covering(["chr2"])
    assert list(c.intervals) == ["2"] and c.full_fingerprint == t.fingerprint() != c.fingerprint()
    assert c.lengths(["chr1", "chr2"]) == {"chr2": 10}

def test_bases_counts_overlap():
    t = Territory.from_regions([("chr1", 101, 200), ("chr1", 301, 400)], SIMULATED, assay="exome")
    assert t.bases("chr1", 150, 350) == 51 + 50 and t.bases("chr2", 1, 10) == 0
```

- [ ] **Step 2: Write a failing property test** in `tests/property/test_territory_props.py`: for hypothesis-drawn lists of `(start, length)` on `chr1` (start 1-5000, length 1-300), `padding` 0-60 and query positions 1-6000, `contains_many` and `contains` equal a brute-force loop over the padded raw intervals, and `bases(chr1, a, b)` equals a brute-force count. Build the BED in `tmp_path` via `tmp_path_factory` (hypothesis forbids function-scoped `tmp_path`).

- [ ] **Step 3: Run and see them fail**

Run: `.venv/bin/pytest tests/unit/test_territory.py tests/property/test_territory_props.py -q`
Expected: FAIL (`ModuleNotFoundError: vcq.scan.territory`).

- [ ] **Step 4: Implement** `UsageError` in `src/vcq/config.py` and `src/vcq/scan/territory.py` per the Interfaces block. NumPy docstrings with units.

- [ ] **Step 5: Run and see them pass**

Run: `.venv/bin/pytest tests/unit/test_territory.py tests/property/test_territory_props.py -q && .venv/bin/ruff check src tests`
Expected: all pass, ruff clean.

- [ ] **Step 6: Record the genome baseline** before any behaviour changes (used by Tasks 4 and 9):

```bash
B=/tmp/vcq-baseline; mkdir -p $B
.venv/bin/python benchmarks/validate_simulation.py > $B/validate.txt
.venv/bin/vcq simulate --out $B/sim --seed 3
.venv/bin/vcq run $B/sim/balanced.vcf.gz --build sim --ped $B/sim/cohort.ped --controls $B/sim/controls.tsv --out $B/run
(cd $B/sim && for f in *.vcf.gz; do gzip -dc $f | md5; done) > $B/sim.md5
```

Expected: files exist. Do not commit them.

- [ ] **Step 7: Commit**

```bash
git add src/vcq/config.py src/vcq/scan/territory.py tests/unit/test_territory.py tests/property/test_territory_props.py
git commit -m "territory: capture-BED territory with padding, merging and either naming"
```

---

### Task 2: Scan drops off-target sites; occupancy counter

**Files:**
- Modify: `src/vcq/config.py` (`RunConfig.targets`), `src/vcq/scan/counters.py`
- Test: `tests/property/test_counters.py`, `tests/unit/test_territory.py`

**Interfaces:**
- Consumes: `Territory.contains` (Task 1).
- Produces:
  - `RunConfig.targets: Territory | None = None`: when set, the scan keeps only sites inside it. Genome runs leave it `None`. (Type it as `"Territory | None"` with a `TYPE_CHECKING` import to avoid a cycle.)
  - `Counters.n_off_target: int`: analysed-contig sites dropped for being outside `config.targets`.
  - `Counters.kb_sites: dict[tuple[str, int], np.ndarray]`: key `(chrom, pos // 1_000_000)`, value int64 array of 1,000 site counts, one per 1-kb bin of that Mb (`(pos % 1_000_000) // 1000`). Counted for every kept site. Merges like `window_counts`.
  - `Counters.occupied_kb() -> int`: number of 1-kb bins with at least one site (`sum((a > 0).sum())`).

In `Accumulator.add`, after the `genome.analyzed` check and before `n_sites += 1`: if `config.targets` is set and `not targets.contains(site.chrom, site.pos)`, increment `n_off_target` and return (so controls on off-target records are never matched, and no other counter moves). Add `n_off_target` and `kb_sites` everywhere `n_skipped` and `window_counts` appear: `merge`, `weighted_sum`, `take` (copy, site-level), and `assert_equal` in the property test.

- [ ] **Step 1: Write failing tests.** In `tests/property/test_counters.py`: add `kb_sites` to the dict loop and `n_off_target` to the scalar check in `assert_equal`; add

```python
TARGETED = replace(CONFIG, targets=Territory.from_regions([("chr1", 1, 2000), ("chrX", 3000, 4000)], SIMULATED, assay="exome"))

@settings(max_examples=60, deadline=None)
@given(st.lists(sites(), min_size=0, max_size=40), st.integers(0, 40))
def test_merge_equals_single_pass_with_targets(stream, cut):
    # same shape as test_merge_equals_single_pass, with config=TARGETED

@given(st.lists(sites(), min_size=0, max_size=40))
def test_off_target_sites_are_counted_not_scanned(stream):
    c = counters_of(stream, TARGETED)
    kept = [s for s in stream if s is not None and TARGETED.targets.contains(s.chrom, s.pos)]
    assert c.n_sites == len(kept) and c.n_off_target == sum(s is not None for s in stream) - len(kept)
    assert sum(int(a.sum()) for a in c.kb_sites.values()) == c.n_sites
```

Also extend the existing blocked and weighted-sum tests' equality (they go through `assert_equal`, so this is automatic).

- [ ] **Step 2: Run and see them fail**

Run: `.venv/bin/pytest tests/property/test_counters.py -q`
Expected: FAIL (`RunConfig` has no `targets`; `Counters` has no `kb_sites`).

- [ ] **Step 3: Implement** the fields, the filter in `Accumulator.add`, and `occupied_kb`.

- [ ] **Step 4: Run the full fast suite**

Run: `.venv/bin/pytest && .venv/bin/ruff check src tests`
Expected: all pass (genome runs have `targets=None`, so nothing else changes).

- [ ] **Step 5: Commit**

```bash
git commit -am "counters: drop and count off-target sites; 1-kb site occupancy"
```

---

### Task 3: Positive controls outside the targets

**Files:**
- Modify: `src/vcq/estimators/base.py` (`Context.territory`), `src/vcq/estimators/controls.py`, `docs/estimators/controls.md`
- Test: `tests/unit/test_controls_territory.py`

**Interfaces:**
- Consumes: `Territory.contains`.
- Produces:
  - `Context.territory: Territory | None = None` (new last field; document it).
  - `classify(row: dict, observed, sample_present: bool, on_target: bool = True) -> str`: order is `"sample absent"`, then `"outside targets"` when `not on_target`, then the existing statuses.
  - The `controls` estimate: `n` and the Wilson interval use only rows whose status is neither `"sample absent"` nor `"outside targets"`. `details` gains `n_outside_targets: int` and `recall_including_outside: float` (= detected / (usable + outside), outside counted as missed; `None` when the denominator is 0). Only exome territories (`ctx.territory is not None and ctx.territory.assay == "exome"`) mark rows outside; genome behaviour is unchanged. If every row is outside, return `Skipped(name, "every positive control falls outside the targets")`.

- [ ] **Step 1: Write failing tests**: build a `Context` (copy the construction used in an existing estimator unit test) with a `ControlSet` of 4 rows on `chr1` at 150, 160, 5000, 6000, all in samples present; observations show 150 detected, 5000 detected; territory `from_regions([("chr1", 101, 200)], SIMULATED, assay="exome")`. Assert statuses `["detected", "site absent", "outside targets", "outside targets"]`, `estimate.n == 2`, `estimate.value` equals the Wilson point estimate of 1/2, `details["n_outside_targets"] == 2`, `details["recall_including_outside"] == 0.25`. A second test: same rows with `territory=None` gives no `"outside targets"` status and `n == 4`.

- [ ] **Step 2: Run and see them fail**: `.venv/bin/pytest tests/unit/test_controls_territory.py -q`, FAIL.

- [ ] **Step 3: Implement**, and add one paragraph to `docs/estimators/controls.md` on the new status and the two details fields.

- [ ] **Step 4: Run**: `.venv/bin/pytest -q && .venv/bin/ruff check src tests`, all pass.

- [ ] **Step 5: Commit**: `git commit -am "controls: report controls outside exome targets separately from misses"`

---

### Task 4: `run` measures everything over the territory

**Files:**
- Modify: `src/vcq/api.py`, `src/vcq/results.py`, `src/vcq/scan/plan.py` (docstring only)
- Test: `tests/integration/test_assay.py` (new), `tests/unit/test_normalization.py`, `tests/integration/test_merged.py`, `tests/integration/test_pipeline.py` (schema 5)

**Interfaces:**
- Consumes: Tasks 1-3.
- Produces:
  - `vcq.run(..., assay: str = "genome", targets: str | None = None, padding: int = 50)`; same keywords on `_run`, passed through `compare(**kwargs)`.
  - `api.check_assay(assay: str, targets: str | None, padding: int, mode: str) -> None`: raises `UsageError` for an unknown assay, exome without targets, genome with targets, negative padding, or exome with `mode` in `("sketch", "quick")` (message names `--mode full`).
  - `api._whole_contigs(scanned: set[str], header_lengths: dict[str, int], genome) -> tuple[list[Region], list[str]]`: `(contig, 1, length)` spans in sorted order and the sorted unknown-length names. Replaces `_scanned_mb` and `_contig_spans` (delete both; move `test_normalization.py` to `_whole_contigs` + `Territory.from_regions`).
  - In `_run`, the run's territory:
    - genome full: `Territory.from_regions(_whole_contigs(set(counters.chrom_nonref), result.contigs, genome)[0], genome)`, keeping the existing unknown-length and zero-length warnings;
    - genome sampled: `Territory.from_regions(plan, genome)`;
    - exome: `targets = Territory.from_bed(targets, padding, genome)` before the scan, put on `config` (`replace(config, targets=targets)`); after the scan, `territory = targets.covering(set(counters.chrom_nonref))`. If `targets.covering(result.contigs)` is empty, raise `UsageError` "targets share no contig with the VCF".
  - `autosome_mb, x_mb = territory.autosome_mb, territory.x_mb`; `block_mb(territory.spans(result.contigs), genome, block_size)`; `Context(..., territory=territory)`.
  - `_chromosome_table(c, ped, lengths: dict[str, int], genome, provider, ancestry)` and `_with_expectations(rows, c, lengths: dict[str, int], genome, provider, ancestry)` take bp per contig (`territory.lengths(c.chrom_nonref)`) instead of header lengths. Drop their internal header/reference lookups.
  - `meta` gains `"assay"`, `"territory": territory.to_dict()`, `"n_off_target": counters.n_off_target`. `results.SCHEMA_VERSION = 5`, with a line in its history comment. `RunResult.summary()` prints `assay: exome, 49.5 Mb of targets (autosomes), 2.1 Mb (X)` (genome: `assay: genome`), and for exome the off-target count.

- [ ] **Step 1: Write failing integration tests** in `tests/integration/test_assay.py`, on a small exome dataset made inline: take the `tiny` fixture's `balanced.vcf.gz` (sim build, contigs `chr1`, `chr2`, `chrX`, 800 kb each) and a BED written in the test covering `chr1:100000-300000`, `chr2:100000-300000`, `chrX:400000-500000` (0-based BED).

```python
def test_exome_rates_use_target_mb(tiny, tiny_kwargs, bed):
    r = vcq.run(tiny["modes"]["balanced"]["vcf"], **tiny_kwargs | {"bundle": None},
                assay="exome", targets=bed, padding=0)
    assert r.meta["assay"] == "exome"
    assert r.meta["autosome_mb"] == pytest.approx(0.4) and r.meta["x_mb"] == pytest.approx(0.1)
    assert r.meta["n_off_target"] > 0
    assert r.meta["n_sites"] + r.meta["n_off_target"] == genome_run.meta["n_sites"]  # genome run of the same file
    assert r.meta["territory"]["targets"] == "t.bed" and r.meta["territory"]["padding"] == 0
    assert r.to_dict()["schema_version"] == 5

def test_exome_rejects_sampled_modes(tiny, bed):
    with pytest.raises(UsageError, match="--mode full"):
        vcq.run(tiny["modes"]["balanced"]["vcf"], build="sim", assay="exome", targets=bed, mode="quick")

@pytest.mark.parametrize("kw", [dict(assay="exome"), dict(targets="x.bed"), dict(assay="wgs"), dict(assay="exome", targets="b", padding=-1)])
def test_assay_argument_errors(tiny, kw): ...  # UsageError

def test_exome_without_x_records_has_zero_x_mb(tiny, tmp_path):  # BED on chr1 only plus chrX; run with chroms=["chr1"]
    # x_mb == 0, hemizygous is in result.skipped, no exception

def test_exome_run_unprefixed_vcf_with_chr_bed(tmp_path):
    # write a 3-sample b37 VCF (contigs 1, X with GRCh37 lengths, ~200 records on 1 at positions 1_000_000 + 1000*i)
    # with a chr-prefixed BED chr1:1000000-1100000; run build="b37", peddy=False, assay="exome", padding=0
    # assert autosome_mb == 0.1 and n_sites == 100

def test_controls_outside_targets_reported(tiny, tiny_kwargs, bed):
    # exome run with tiny["controls"]: details n_outside_targets > 0, statuses include "outside targets"
```

Write the VCF in `test_exome_run_unprefixed_vcf_with_chr_bed` with the same helper `tests/unit/test_builds.py` uses (reuse, don't copy).

- [ ] **Step 2: Run and see them fail**: `.venv/bin/pytest tests/integration/test_assay.py -q`, FAIL (`run()` has no `assay`).

- [ ] **Step 3: Implement** per the Interfaces block. Bump the schema in `test_merged.py` and `test_pipeline.py` to 5. Update `vcq/scan/plan.py`'s module docstring: sampled windows are genome-only.

- [ ] **Step 4: Run the whole suite and check genome output is unchanged**

Run: `.venv/bin/pytest -q && .venv/bin/ruff check src tests`
Expected: all pass.

Then rerun the Task 1 Step 6 `vcq run` into `/tmp/vcq-baseline/run2` and compare:

```bash
.venv/bin/python - <<'EOF'
import json
a = json.load(open("/tmp/vcq-baseline/run/vcq.json")); b = json.load(open("/tmp/vcq-baseline/run2/vcq.json"))
for k in ("seconds", "assay", "territory", "n_off_target"): a["meta"].pop(k, None); b["meta"].pop(k, None)
a.pop("schema_version"); b.pop("schema_version")
assert a == b, "genome output changed"
print("genome output identical")
EOF
```

Expected: `genome output identical`. (Use the JSON file name `result.write` actually produces.)

- [ ] **Step 5: Commit**: `git commit -am "run: --assay/--targets/--padding; denominators, tables and blocks over the territory (schema 5)"`

---

### Task 5: Per-window table and the two warnings

**Files:**
- Modify: `src/vcq/api.py`
- Test: `tests/integration/test_assay.py`, `tests/unit/test_window_table.py` (new)

**Interfaces:**
- Consumes: `Territory.bases`, `Counters.n_off_target`, `Counters.occupied_kb()`.
- Produces:
  - `_window_table(c, config, provider, territory: Territory | None = None) -> list[dict]`: for an exome territory, each window's genotype count is divided by `territory.bases(chrom, idx*window + 1, (idx+1)*window)` before taking the median; windows with fewer than `MIN_WINDOW_TARGET_BP = 1000` target bases are left out; rows gain `"target_bp"`. Genome: unchanged.
  - Constants in `api.py`: `OFF_TARGET_WARN = 0.10` (share of analysed records outside the targets; the 2,924-sample cohort has about 2% outside V7 + 50 bp, so 10% means a wrong kit, a genome VCF or too little padding), `EXOME_OCCUPANCY = 0.25` (genome runs: share of 1-kb bins with a record; the cohort exome is 0.068 on chr1+chr17), `MIN_ASSAY_SITES = 5000` (fewer records say nothing either way).
  - Exome: warn `vcq: {share:.0%} of records are outside the targets ({n} records); check that --targets is the capture kit used, or increase --padding` when `n_off_target / (n_off_target + n_sites) > OFF_TARGET_WARN`.
  - Genome: when `n_sites >= MIN_ASSAY_SITES` and `occupied_kb / (territory bp / 1000) < EXOME_OCCUPANCY`, warn `vcq: records occupy only {occ:.1%} of 1-kb bins, as in an exome; rerun with --assay exome --targets BED`. Territory bp = `(autosome bp + X bp)`; use the territory's interval lengths (including PAR) so it matches the bins counted.
  - Both values go in `meta`: `"off_target_fraction"` (exome) and `"kb_occupancy"` (both assays).

- [ ] **Step 1: Write failing tests**: in `tests/unit/test_window_table.py`, a `Counters` with `window_counts` for two windows (counts 100 and 10) and an exome territory giving them 10,000 and 1,000 target bp: both get ratio 1.0; a third window with 500 bp is absent. In `test_assay.py`: `test_off_target_warning` (exome run of the tiny VCF with a BED covering only 1% of `chr1`, `pytest.warns(UserWarning, match="outside the targets")`); `test_assay_warning_needs_enough_sites` (genome run of a 50-record VCF emits no exome warning; use `warnings.catch_warnings(record=True)`); and `test_tiny_genome_run_has_no_assay_warning`.

- [ ] **Step 2: Run, see them fail.** `.venv/bin/pytest tests/unit/test_window_table.py tests/integration/test_assay.py -q`

- [ ] **Step 3: Implement.**

- [ ] **Step 4: Run** `.venv/bin/pytest -q && .venv/bin/ruff check src tests`, then rerun the genome baseline comparison from Task 4 Step 4, also dropping `kb_occupancy`. Expected: identical.

- [ ] **Step 5: Commit**: `git commit -am "run: per-window table over target bases; off-target and exome-looking warnings"`

---

### Task 6: Bundles record and enforce their territory

**Files:**
- Modify: `src/vcq/expectations/base.py`, `src/vcq/expectations/empirical.py`, `src/vcq/expectations/gnomad.py`, `src/vcq/api.py`, `docs/expectations/gnomad.md`
- Test: `tests/unit/test_bundle_territory.py` (new), the three gnomAD unit tests that call `build_provider(..., callable_mb=)`

**Interfaces:**
- Consumes: `Territory`.
- Produces:
  - `expectations.base.territory_meta(territory: Territory) -> dict`: `{"assay", "territory_fingerprint": territory.full_fingerprint or territory.fingerprint(), "territory_autosome_mb", "padding", "targets"}` (`padding`/`targets` `None` for genome).
  - `expectations.base.check_bundle(meta: dict, territory: Territory) -> None`: a bundle without `assay` is `"genome"`. Raises `UsageError` when: bundle exome and run genome; run exome and bundle genome; both exome and `meta["territory_fingerprint"] != territory.full_fingerprint`. The message names both territories (assay and `targets`/padding) and ends with `rebuild it with: vcq bundle build --panel PANEL --assay exome --targets BED --padding N`.
  - `empirical.build_bundle(panel_vcf: str, config: RunConfig, targets: Territory | None = None) -> EmpiricalProvider`: scans with `replace(config, targets=targets)`; the denominator is `targets.covering(scanned).autosome_mb` for exome, `Territory.from_regions(_whole_contigs(...)[0], genome).autosome_mb` for genome; meta adds `territory_meta(...)` (built from `targets` for exome, so the fingerprint is the full BED's). `BUNDLE_VERSION = 2`; `load` accepts 1 and 2.
  - `gnomad.build_provider(sites, weights, territory: Territory, min_people=100, source="")`: `callable_mb` is replaced by `territory.autosome_mb` (keep the `meta["callable_mb"]` key, which `novel_per_mb` reads); meta adds `territory_meta(territory)`. `BUNDLE_VERSION = 3`; `load` accepts 2 and 3. Update the existing tests to pass `territory=Territory.from_regions([("chr1", 1, 2_000_000)], SIMULATED)` for `callable_mb=2.0` (and `1_000_000` for `1.0`).
  - In `_run`, after the territory is known: `if provider is not None: check_bundle(provider.meta, territory)`. For exome, `territory.full_fingerprint` is the full BED's, so `--chroms` runs match.

- [ ] **Step 1: Write failing tests** in `tests/unit/test_bundle_territory.py`: the four `check_bundle` cases (genome/genome passes; old meta with no `assay` on genome passes; exome bundle on genome run raises; genome bundle on exome run raises; exome with another fingerprint raises with `match="vcq bundle build"`; same fingerprint passes); `test_empirical_exome_bundle_divides_by_target_mb` (build from the tiny panel with a BED of known size, padding 0: `meta["territory_autosome_mb"]` equals the BED's autosomal Mb and `nonref_per_mb` is larger than the genome bundle's); `test_old_bundle_versions_load` (write a v1 empirical and a v2 gnomAD JSON by hand from the existing save format, and both load). In `tests/integration/test_assay.py`: `test_exome_bundle_accepted_under_chroms` (bundle built with the BED, then a run with `chroms=["chr1"]` and the same BED succeeds) and `test_mismatched_bundle_is_an_error`.

- [ ] **Step 2: Run, see them fail.**

- [ ] **Step 3: Implement**, and add a section "Exomes" to `docs/expectations/gnomad.md`: build from gnomAD exomes (or the v4 joint file), read sites over `territory.spans(...)` of the padded capture BED, and pass the same territory to `build_provider`.

- [ ] **Step 4: Run** `.venv/bin/pytest -q && .venv/bin/ruff check src tests`. All pass.

- [ ] **Step 5: Commit**: `git commit -am "bundles: record assay and territory fingerprint; refuse a mismatched bundle"`

---

### Task 7: CLI flags for run, compare and bundle

**Files:**
- Modify: `src/vcq/cli.py`
- Test: `tests/integration/test_cli_assay.py` (new)

**Interfaces:**
- Consumes: `run`/`compare` keywords (Task 4), `build_bundle(..., targets=)` (Task 6), `UsageError`.
- Produces: `_add_common` gains `--assay {genome,exome}` (default `genome`), `--targets BED`, `--padding N` (int, default 50); `run` and `compare` pass them through. `bundle build` gains the same three flags and calls `check_assay(assay, targets, padding, "full")`, then `build_bundle(panel, config, Territory.from_bed(...) if exome else None)`. `main` catches `UsageError` (any command) and exits with `vcq {command}: {message}`; the existing `--chroms` `ValueError` handling stays.

- [ ] **Step 1: Write failing tests** with `cli.main([...])`: `test_cli_exome_run` (writes output, the JSON says `assay: exome`), `test_cli_exome_sketch_is_usage_error` (`SystemExit` whose message contains `--mode full`), `test_cli_bad_targets_is_usage_error` (a BED with `chr1\tx\t10` gives `SystemExit` with the path and `:1`), `test_cli_bundle_exome` (bundle meta has `assay: exome` and the fingerprint).

- [ ] **Step 2: Run, see them fail.** **Step 3: Implement.** **Step 4: Run** `.venv/bin/pytest -q && .venv/bin/ruff check src tests`.

- [ ] **Step 5: Commit**: `git commit -am "cli: --assay, --targets and --padding on run, compare and bundle"`

---

### Task 8: `vcq simulate --assay exome`

**Files:**
- Modify: `src/vcq/simulate.py`, `src/vcq/cli.py`, `tests/conftest.py`
- Test: `tests/integration/test_simulate_exome.py` (new)

**Interfaces:**
- Consumes: `Territory.from_bed`, `contains_many`.
- Produces:
  - `simulate(..., assay: str = "genome", target_fraction: float = 0.02, padding: int = 50)`. Genome: unchanged, and consumes no extra random numbers (byte-identical).
  - Exome, with a separate generator `np.random.default_rng(seed + 104_729)` for everything new:
    - `_targets(length: int, fraction: float, rng) -> np.ndarray` `(k, 2)` 1-based inclusive: genes at uniform starts, 4-12 exons each, exon length uniform 100-300 bp, intron length uniform 1,000-8,000 bp, added until exon bp ≥ `fraction * length`, then merged. Every contig, X included.
    - Writes `targets.bed` (0-based) and builds `territory = Territory.from_bed(targets.bed, padding, SIMULATED)`.
    - `_call_mode(..., territory: Territory | None = None)`: when set, true-variant rows are kept if on target, else with probability `OFF_TARGET_KEEP = 0.02`; false positives are drawn uniformly over the territory's bases; off-target errors are added at `0.02 * fp_per_mb` per Mb outside the territory. Tallies (`true`, `retained`, `fp`) count on-target sites only.
    - Truth `fp_per_mb` divides by `territory.autosome_mb`; truth JSON and manifest gain `assay`, `targets`, `padding`, `target_autosome_mb`.
  - CLI `simulate` gains `--assay`, `--target-fraction` (0.02), `--padding` (50); `--chrom-length` defaults to `None`, meaning 3,000,000 for genome and `EXOME_CHROM_LENGTH = 20_000_000` for exome (my call, from the spec's sizing note; if `vcq simulate --assay exome` takes more than about a minute, lower it and say so in the commit).
  - A session fixture `tiny_exome` in `tests/conftest.py`: `simulate(..., assay="exome", chrom_length=4_000_000, n_autosomes=2, target_fraction=0.05, seed=7)` plus an exome empirical bundle.

- [ ] **Step 1: Write failing tests**: `test_genome_simulation_is_byte_identical` (simulate with `seed=3` into `tmp_path`; the decompressed md5s equal `/tmp/vcq-baseline/sim.md5` when that file exists, else skip; also compare with a second run in the test with the same seed); `test_exome_simulation_writes_targets` (`targets.bed` exists; target bp is within 20% of `target_fraction` × contig bp; every FP position in the VCF that is not a true site lies inside the padded territory except the off-target errors, whose share is < 5%); `test_exome_like_genome_run_warns` (a genome-mode run of `tiny_exome`'s VCF warns `match="as in an exome"`, and `meta["kb_occupancy"] < 0.25`); `test_exome_truth_is_per_target_mb` (`manifest["modes"][m]["fp_per_mb"]` equals the planted FP count / sample / `target_autosome_mb`, to within Poisson noise of 25%).

- [ ] **Step 2: Run, see them fail.** **Step 3: Implement.** **Step 4: Run** `.venv/bin/pytest -q && .venv/bin/ruff check src tests`, then `time .venv/bin/vcq simulate --assay exome --out /tmp/vcq-exome-sim` (record the time).

- [ ] **Step 5: Commit**: `git commit -am "simulate: --assay exome writes capture targets and per-target-Mb truth"`

---

### Task 9: Exome recovery (slow) and genome regression

**Files:**
- Create: `tests/statistical/test_exome_recovery.py`
- Modify: `benchmarks/validate_simulation.py` (add `--assay`)

**Interfaces:**
- Consumes: Tasks 1-8.

- [ ] **Step 1: Write the slow test**, mirroring `tests/statistical/test_recovery.py`: same `MODES` and `FP_ESTIMATORS`, `simulate(..., assay="exome", chrom_length=EXOME_CHROM_LENGTH, n_autosomes=3, seed=11, anomalies=False)`, an exome empirical bundle, `vcq.run(..., assay="exome", targets=manifest["targets"])`. Same tolerances as the genome test (FP within ×1.5; sensitivity as in `test_recovery.py`), plus `test_controls_outside_counted` (`n_outside_targets > 0` and recall over on-target controls within 0.05 of the truth sensitivity).

- [ ] **Step 2: Run it**: `.venv/bin/pytest -m slow tests/statistical/test_exome_recovery.py -q`. If an estimator misses its tolerance, do **not** loosen it: mark that one case `xfail(strict=True, reason=...)` with the observed value and truth, and list it in the handoff to the owner. `hemizygous` is the likeliest (about 0.4 Mb of X target).

- [ ] **Step 3: Genome regression**: `.venv/bin/python benchmarks/validate_simulation.py > /tmp/vcq-baseline/validate2.txt && diff /tmp/vcq-baseline/validate.txt /tmp/vcq-baseline/validate2.txt` (ignore timing lines only). Expected: no other differences. Then `.venv/bin/pytest -m slow -q`, all pass.

- [ ] **Step 4: Add `--assay exome`** to `benchmarks/validate_simulation.py` (simulates an exome and prints the same table). Run it once and keep its output for Task 10; do not put the numbers in docs.

- [ ] **Step 5: Commit**: `git commit -am "tests: exome recovery on simulated data; benchmark --assay"`

---

### Task 10: Report, docs and the real-data rerun

**Files:**
- Modify: `src/vcq/report/template.html`, `docs/architecture.md`, `docs/ROADMAP.md`, `CLAUDE.md`, `docs/estimators/sharing.md`, `docs/estimators/rarefaction.md`, `docs/estimators/hemizygous.md`, `docs/decisions/0005-per-mb-denominator.md` (status line)
- Create: `docs/decisions/0016-assay-and-territory.md`
- Test: `tests/report_smoke.js` (existing; run it if the repo's instructions do)

- [ ] **Step 1: Report.** The header line shows `assay` and, for exome, target Mb and the targets file name (from `meta.assay`, `meta.territory`); the controls tab shows `n_outside_targets` next to the status counts (the `"outside targets"` status already renders through `status_counts`). The report does no arithmetic beyond formatting (rule 7). Check: `vcq run` on the exome simulation writes `vcq.html` and the smoke test passes.

- [ ] **Step 2: Decision 0016**: context (rates diluted about 50× on exomes), decision (territory object; capture BED required; padding 50; sampled modes genome-only; bundles matched by full-BED fingerprint, denominators over covered contigs; controls outside targets reported; off-target and exome-looking warnings with their thresholds and the evidence for them, as in the spec), consequences. One line each in the other docs: architecture (territory module and where it is used), ROADMAP (exome support done; strata still open), CLAUDE.md (the `--assay` rule under decisions and one command example), the estimator pages (rates are per territory Mb), 0005 (status: extended by 0016).

- [ ] **Step 3: Real-data rerun** (not a test; numbers go to the owner, not into docs):

```bash
.venv/bin/vcq run joint.bcf --assay exome --targets agilent_v7_covered_hg38.bed --threads 8 --out /tmp/vcq-exome-real
```

Report to the owner: seconds, `autosome_mb`, `x_mb`, `n_off_target` and the off-target share, `kb_occupancy`, `calls_per_mb` (compare with the genome-mode run's value), relatedness and ancestry (must equal the genome-mode run's), `sharing` sensitivity and FP/Mb, `hemizygous` (ran or skipped). Also rerun in genome mode and report whether the exome-looking warning fired and the occupancy value.

- [ ] **Step 4: Full checks**: `.venv/bin/pytest -q && .venv/bin/pytest -m slow -q && .venv/bin/ruff check src tests`. All pass.

- [ ] **Step 5: Commit**: `git commit -am "docs: decision 0016 (assay and territory); report shows assay and controls outside targets"`
