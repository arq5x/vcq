# vcq implementation, documentation, and testing plan

This plan turns the design into a codebase that someone who did not write it can read, change, and extend. It fixes a small public API early, keeps every estimator behind one interface, and treats documentation and tests as deliverables of each phase.

## Principles

Every later choice in this plan follows from six rules.

1. **One way in for the data.** Only the scan layer reads VCFs. Estimators receive counters and expectations, never file handles, so each can be understood and tested alone.
2. **Small, typed, documented interfaces.** Four public concepts (counters, estimators, expectation providers, results) carry all the flexibility. Everything else is private and free to change.
3. **Plain code over clever code.** Pure functions on numpy arrays, dataclasses for records, no metaclasses, no hidden global state. Compiled or numba code is confined to one module with a pure-Python reference implementation beside it.
4. **Every estimator explains itself.** Each ships with a documentation page stating its assumption, its formula, when it fails, and a citation, and the same text feeds the report.
5. **Tests are the specification.** An estimator is not merged without a simulation test showing it recovers a known error rate and a fixture test pinning its output.
6. **Decisions are written down.** Short architecture decision records in the repository explain why, so a future maintainer does not have to guess.

## Package layout

The repository uses a `src` layout with one directory per layer, so the dependency direction is visible from the tree: `cli` depends on `api`, which depends on `estimators`, `scan`, and `expectations`, and nothing depends upward.

```
vcq/
├── README.md
├── CONTRIBUTING.md
├── CHANGELOG.md
├── pyproject.toml
├── docs/                      # documentation site source
│   ├── estimators/            # one page per estimator
│   ├── tutorials/
│   └── decisions/             # architecture decision records
├── src/vcq/
│   ├── __init__.py            # re-exports the public API only
│   ├── api.py                 # run(), compare(): the two entry points
│   ├── cli.py                 # thin argument parsing over api.py
│   ├── config.py              # typed run and species configuration
│   ├── scan/
│   │   ├── reader.py          # the only module that imports cyvcf2
│   │   ├── counters.py        # additive, mergeable accumulators
│   │   ├── strata.py          # variant class, frequency bin, region context
│   │   ├── sketch.py          # sex, ancestry, relatedness (calls peddy)
│   │   ├── ibd.py             # IBS-based IBD1 and IBD2 segments
│   │   └── _fast.py           # numba kernels, each with a reference twin
│   ├── estimators/
│   │   ├── base.py            # Estimator protocol and registry
│   │   ├── hemizygous.py      # one file per estimator
│   │   ├── transmission.py
│   │   ├── allele_fraction.py
│   │   ├── titv.py
│   │   ├── rarefaction.py
│   │   ├── controls.py
│   │   └── ...
│   ├── expectations/
│   │   ├── base.py            # ExpectationProvider protocol
│   │   ├── empirical.py       # reference-bundle provider
│   │   └── bundle.py          # bundle format, versioning, builder
│   ├── scoring/
│   │   ├── pool.py            # meta-analytic pooling across estimators
│   │   ├── score.py           # overall score, evidence grade
│   │   ├── fit.py             # goodness-of-fit statistics
│   │   └── compare.py         # paired and unpaired comparisons
│   ├── report/
│   │   ├── build.py           # results to JSON to HTML
│   │   ├── template.html
│   │   └── static/            # bundled charting code and styles
│   └── results.py             # result dataclasses and their schema
└── tests/
    ├── unit/
    ├── statistical/
    ├── integration/
    ├── fixtures/              # tiny VCFs, pedigrees, mini bundle
    └── simulate.py            # shared simulation and error injection
```

Two boundaries matter most. `scan/reader.py` is the only module that imports cyvcf2, so a faster reader can replace it without touching anything else. `report/` reads only the results JSON, so the report can be rebuilt from a saved run and redesigned independently of the statistics.

## Public API

The public surface is two functions, two protocols, and a handful of result dataclasses. The command line is a thin wrapper over the same functions, so anything the CLI does can be done from Python or a notebook.

### Entry points

```python
import vcq

result = vcq.run(
    "cohort.vcf.gz",
    build="GRCh38",
    pedigree="families.ped",       # optional
    controls="controls.tsv",       # optional
    threads=16,
)
result.score                        # Score(value=91.4, low=89.8, high=92.7, grade="B")
result.estimates                    # tidy table: estimator, stratum, rate, interval
result.to_html("report.html")
result.to_json("report.json")

comparison = vcq.compare(
    {"wgs": "wgs_mode.vcf.gz", "exome": "exome_mode.vcf.gz"},
    build="GRCh38",
)
comparison.difference("wgs", "exome")   # score difference with interval
```

### The estimator interface

An estimator is a small class with declared needs and one pure method. This is the main extension point, and adding one should not require reading any other part of the codebase.

```python
class Estimator(Protocol):
    name: str                       # stable identifier used in outputs
    quantity: Quantity              # FALSE_POSITIVE_RATE or FALSE_NEGATIVE_RATE
    needs: frozenset[CounterKey]    # counters the scan must collect
    requires: frozenset[Input]      # e.g. PEDIGREE, CONTROLS, ALLELE_DEPTH
    demography: Dependence          # NONE, LOW, MEDIUM, HIGH

    def estimate(
        self,
        counters: Counters,
        expectations: ExpectationProvider,
        stratum: Stratum,
    ) -> Estimate | Skipped: ...
```

- **Declared needs drive the scan.** The scan collects only the counters that the selected estimators ask for, so a new estimator cannot slow down runs that do not use it.
- **Skipping is a value, not an exception.** An estimator that lacks data returns `Skipped(reason=...)`, and the reason appears in the report.
- **Registration by entry point.** Built-in and third-party estimators register the same way, under the `vcq.estimators` entry-point group.

### The expectation interface

```python
class ExpectationProvider(Protocol):
    def rarefaction(self, group: Ancestry, n: Sequence[int]) -> Curve: ...
    def frequency_spectrum(self, group: Ancestry, n: int) -> Spectrum: ...
    def transition_fraction(self, stratum: Stratum) -> float: ...
    def mutation_spectrum(self, stratum: Stratum) -> Spectrum: ...
    def known_sites(self, group: Ancestry) -> SiteFrequencies: ...
    def per_chromosome(self, group: Ancestry) -> ChromosomeCounts: ...
```

Version 1 ships only the empirical provider backed by the human bundle. Parametric and self-calibrated providers implement the same protocol later, with no change to estimators.

### Results

All results are frozen dataclasses with a `to_dict()` method and a versioned JSON schema: `Estimate` (rate, interval, informative-site count, assumptions checked), `Score`, `FitStatistic`, `SampleMetrics`, and `RunResult`, which holds them all plus the configuration and bundle version. The report and the TSV files are generated from `RunResult` and nothing else.

### Stability rules

- Only names exported from `vcq/__init__.py` are public. Everything else is prefixed or documented as internal.
- Semantic versioning applies to the Python API, the CLI flags, and the JSON schema.
- The score has its own version number, bumped whenever weights, strata, or pooling change, because a score is only comparable within a score version.
- Deprecations warn for one minor release before removal, and each is recorded in the changelog.

## Build order

Each phase ends with working software, its documentation, and its tests. Nothing is merged with documentation or tests owed.

| Phase | Code | Documentation | Tests |
| --- | --- | --- | --- |
| 0. Skeleton | Repository, packaging, CI, public API stubs, result dataclasses, JSON schema | README first draft, contributing guide, first decision records | CI runs lint, type check, and an empty test suite on every push |
| 1. Scan and counters | Reader, strata, additive counters, region-parallel scan, sketch pass with peddy | Counter reference, architecture overview | Counter unit tests, merge associativity, parallel equals serial |
| 2. First estimators | Hemizygous hets, allele-fraction mixture, Ti/Tv, rarefaction, transmission, positive controls | One page per estimator from a shared template | Simulation recovery test and fixture test per estimator |
| 3. Minimal report | Results to JSON to static HTML with the estimator-agreement plot and per-chromosome view | Report reading guide | Report builds from saved JSON; schema validation |
| 4. Human bundle | Bundle format and builder, empirical provider, recall, concordance, spectrum, and constraint estimators | Bundle provenance and rebuild instructions | Provider contract tests against a mini bundle |
| 5. Relatedness | IBS-based IBD segments, IBD discordance, private-variants regression | Method pages with worked examples | Simulated pedigrees with known segments |
| 6. Scoring and comparison | Pooling, overall score, evidence grade, fit statistics, paired and unpaired comparison, merged-input bounds | Score definition and versioning policy | Score invariants; comparison on callsets with known ordering |
| 7. Full report | Linked selection, filters, exports, MultiQC module | Screenshots and tutorial walkthroughs | Browser tests on the built report |
| 8. Validation and release | Benchmark harness against pedigree truth and GIAB, performance tuning | Validation write-up, citation file, release notes | Benchmarks in scheduled CI; release checklist |

Phase 0 fixes the public API and result schema before any statistics are written, so later phases fill in behaviour without changing shapes.

## Documentation plan

Documentation is written for three readers: someone running vcq for the first time, someone interpreting a report, and someone changing the code a year from now.

| Document | Reader | Contents |
| --- | --- | --- |
| README | First-time user | What vcq is, a report screenshot, install, a two-minute quick start, what the score means, links onward |
| Tutorials | New user | Running on the bundled example data; comparing two calling modes; using a pedigree; using positive controls |
| Report guide | Analyst | How to read each tab and plot, what a good and a bad result look like, common failure signatures |
| Estimator pages | Analyst, maintainer | One page each: what it estimates, the assumption, the formula, inputs needed, known failure modes, validation results, references |
| Score definition | Analyst | Exactly how the score, grade, and fit index are computed, and the score version history |
| API reference | Developer | Generated from docstrings for the public API only |
| Architecture overview | Maintainer | The layer diagram, data flow, and where each concept lives in the tree |
| How to add an estimator | Maintainer | A worked example from empty file to merged pull request, including the required tests and page |
| Decision records | Maintainer | Short dated notes: why additive counters, why peddy, why IBS-based IBD, why an F-score |
| Contributing guide | Contributor | Setup in one command, test commands, style rules, review checklist, release process |
| Changelog | Everyone | User-facing changes per release, with score-version changes called out |

### Conventions

- **Site.** MkDocs with the Material theme, built and link-checked in CI, published on every release.
- **Docstrings.** NumPy style on every public function and class, with units and array shapes stated. Type hints everywhere, checked in CI.
- **Single source for method text.** Each estimator's summary and caveat live in one place and are reused by the docs page and the report's plain-language verdicts, so they cannot drift apart.
- **Runnable examples.** Code blocks in the README and tutorials are executed in CI against the example data, so documented commands cannot silently break.
- **Comments explain why.** Code comments are reserved for reasoning and references to the relevant decision record or paper, not restating the code.

## Testing plan

The suite has five layers, ordered from fastest to slowest. The first three run on every push in a few minutes; the last two run nightly and before releases.

| Layer | What it proves | How | Runs |
| --- | --- | --- | --- |
| Unit | Each function does what its docstring says | pytest on pure functions with hand-computed cases: hypergeometric rarefaction terms, mixture fractions, interval calculations, allele normalization | Every push |
| Property | Invariants hold for arbitrary inputs | Hypothesis: counter merging is associative and order-independent; rates stay in \[0, 1\]; intervals contain point estimates; parallel scan equals serial scan | Every push |
| Integration | The pipeline runs end to end | Tiny fixture VCFs (a few thousand sites, a three-generation pedigree, a mini bundle) through `vcq run` and `vcq compare`; outputs validated against the JSON schema and pinned golden files | Every push |
| Statistical | Estimators recover the truth | Simulated cohorts with injected false positives and dropped genotypes at known rates; each estimator must recover the rate within tolerance, and intervals must cover at close to the nominal rate over repeated seeds | Nightly |
| Benchmark | Estimates track real error, and performance holds | Pedigree truth and GIAB callsets scored against hap.py; runtime and memory tracked against a stored baseline | Before release |

### Rules for estimator tests

Every estimator must ship with four tests, enforced by a registry check that fails CI if any is missing.

1. **Recovery.** Given simulated data with a known error rate, the estimate lands within tolerance.
2. **Null.** Given error-free simulated data, the estimate is near zero and its interval includes zero.
3. **Violation.** Given data that breaks its assumption, it either returns `Skipped` or raises its documented warning flag.
4. **Fixture.** Its output on the shared fixture VCF matches a pinned value, so refactors cannot change results silently.

### Shared test tooling

- **One simulator.** `tests/simulate.py` generates cohorts (optionally with pedigrees) and injects errors, and it is the same code the validation harness uses. Seeds are fixed, so failures reproduce.
- **Fixtures as code.** Small fixture VCFs are generated by a script checked into the repository, not committed as opaque binaries, so anyone can see and change what they contain.
- **Reference twins.** Every numba kernel in `_fast.py` is tested against its slow pure-Python twin on random inputs.
- **Golden-file updates are explicit.** Pinned outputs change only through a dedicated command, and the diff is reviewed like code.
- **Report tests.** The HTML is rebuilt from a saved results file and loaded in a headless browser to confirm that every tab renders and no script errors occur.

### Continuous integration

- Lint and format (ruff), type check (mypy or pyright), and tests on Linux and macOS across supported Python versions.
- Coverage reported per pull request, with a threshold on the `estimators`, `scoring`, and `scan` packages.
- Documentation build, link check, and execution of README and tutorial commands.
- Nightly statistical suite, with results posted as a trend so slow drift is visible.
- Release workflow that builds, runs the benchmark layer, and publishes to PyPI and Bioconda from a tag.

## README draft

The README answers four questions in order: what is this, what do I get, how do I run it, and can I trust it. Paths, the repository owner, and the example output are placeholders until the code exists.

```markdown
<p align="center">
  <img src="docs/img/vcq-logo.svg" width="220" alt="vcq">
</p>

<p align="center">
  <b>How good is your VCF? Find out without a truth set.</b>
</p>

<p align="center">
  [PyPI] [Bioconda] [tests] [docs] [license]
</p>

---

`vcq` estimates the precision and completeness of a multi-sample VCF
using population genetics, relatedness, and the data itself. It gives
you an overall score, shows where calls are missing or unreliable, and
tells you which of two callsets is better. The result is an interactive
HTML report.

![vcq report](docs/img/report-overview.png)

## Why

The same samples called in different modes can differ by a large
fraction of their variants, and without a truth set there is no direct
way to tell which callset is right. Real germline variants are
inherited, shared between relatives, and follow known patterns. Errors
are not. `vcq` measures the difference.

## Install

    pip install vcq
    # or
    conda install -c bioconda vcq

## Quick start

    # download the human reference bundle once
    vcq bundle fetch GRCh38

    # assess one callset
    vcq run cohort.vcf.gz --build GRCh38 --out report/

    # open report/vcq.html

No VCF to hand? Try the bundled example:

    vcq example --out example/

## What you get

| File            | Contents                                         |
|-----------------|--------------------------------------------------|
| `vcq.html`      | Interactive report; opens offline                |
| `estimates.tsv` | Every estimator, per stratum, with intervals     |
| `samples.tsv`   | Per-sample metrics and outlier flags             |
| `regions.bed`   | Windows with likely dropout or excess error      |
| `report.json`   | Everything above, plus configuration and versions |

The headline is a score from 0 to 100 with an interval and an evidence
grade (illustrative output):

    vcq score 91.4  (89.8 to 92.7)   grade B
      precision    0.987  (0.981 to 0.991)
      sensitivity  0.851  (0.829 to 0.870)

## Do more

**Compare callsets** of the same samples:

    vcq compare wgs.vcf.gz exome.vcf.gz --labels wgs,exome --out cmp/

**Add a pedigree** to unlock transmission-based estimates
(relatedness is checked with [peddy](https://github.com/brentp/peddy)):

    vcq run cohort.vcf.gz --ped families.ped --out report/

**Add positive controls**, variants you know are present in specific
samples, to measure recall directly:

    vcq run cohort.vcf.gz --controls controls.tsv --out report/

**Use it from Python:**

    import vcq
    result = vcq.run("cohort.vcf.gz", build="GRCh38")
    print(result.score)
    result.estimates.head()

## How it works

`vcq` reads the VCF once and applies a panel of independent estimators.
Each rests on a different assumption, so their agreement is itself
evidence.

| Idea                                   | Tells you about |
|----------------------------------------|-----------------|
| Het calls where none can exist (male X) | False positives |
| Do rare variants transmit to children? | False positives |
| Do relatives agree in shared segments? | Both            |
| Does discovery grow like a real population? | Both       |
| Are common known variants found?       | Missed variants |
| Are your positive controls found?      | Missed variants |

See the [estimator guide](docs/estimators/) for the full list, the
math, and when each one fails.

## Can I trust it?

`vcq` reports estimates, not ground truth. Every number comes with an
interval and a note on its main assumption. Validation against
pedigree-based truth sets and Genome in a Bottle is described in
[docs/validation.md](docs/validation.md). If you have a truth set, use
it; `vcq` is for the many cases where you do not.

## Requirements and limits

- Python 3.10 or later; Linux or macOS
- Human germline SNVs and short indels, GRCh38 (version 1)
- Multi-sample VCF or BCF, joint-genotyped or merged
- Not for somatic calls or structural variants

## Documentation

[Tutorials](docs/tutorials/) · [Reading the report](docs/report.md) ·
[Estimators](docs/estimators/) · [Score definition](docs/score.md) ·
[API reference](docs/api.md) · [Contributing](CONTRIBUTING.md)

## Citation

If you use vcq, please cite: (to be added on publication)

## License

MIT
```

Three choices to confirm: the tagline, the MIT license (matching your other tools is an assumption), and whether the example score block should appear before real validation numbers exist.

## Logo

The logo is the name itself: a lowercase vcq wordmark in which the bowl of the q holds a check mark, so the last letter doubles as a lens with a verified variant inside it.

&#91;embedded content: vcq logo concept · mark, wordmark, and icon size\]

- **Reading.** The check is also a v, so the mark carries the first and last letters of the name: v inside q, variants under quality control.
- **Construction.** All three letters are drawn from the same parts (straight strokes and one circle) at a single stroke weight with round ends, so the check sits inside the q without a change of style. It stays legible at icon size and can be drawn in a few lines of SVG kept in the repository.
- **Colour.** Two colours only: ink for the q, one accent for the check. The accent should be the report's own highlight colour, so the logo and the report read as one product. It works in a single colour for dark backgrounds and print.
- **Uses.** The full wordmark for the README header, docs site, and report header; the q alone for the favicon and the MultiQC module.

Two alternatives if this direction does not fit: a rarefaction curve bending away from a dashed expectation line, which is specific to the method but less legible at small sizes; or the check drawn through a small pedigree symbol, which ties to peddy but understates that a pedigree is optional.
