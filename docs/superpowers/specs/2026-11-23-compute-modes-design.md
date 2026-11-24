# Compute modes: sketch, quick, full

Date: 2026-11-23. Status: approved design, pending implementation plan.

## Problem

A large cohort VCF has millions of variants and thousands of samples. The scan
is O(sites × samples) genotype decodes and dominates runtime; a whole-genome,
thousands-sample callset is CPU-hours. Today vcq has one mode: scan every site
of every sample. Users need faster feedback for triage and iteration, without
giving up a thorough final run.

## Cost model and what can be sampled

The scan decodes every sample's genotype at every site it visits; everything
downstream works on compact additive counters. The only lever that saves real
wall-clock is **not visiting regions**: with an index, an unselected genomic
window is never decoded. Dropping *columns* saves little, because cyvcf2
decodes all samples per site regardless — so we keep all samples for
per-sample QC and cap only the quadratic relatedness work.

Analyses by data dependency:

| Class | Analyses | Site downsampling | Sample coverage |
| --- | --- | --- | --- |
| Site-subsample-safe (point estimate unbiased; interval widens) | Ti/Tv, allele-fraction mixture, hemizygous, per-sample `nonref_per_mb`, per-window and per-chromosome density ratios, SFS shape, rarefaction's fitted `e` and `miss` | safe | per-sample/per-chrom rows need all samples; ratios tolerate fewer sites |
| Site-hungry (subsampling starves the signal) | Transmission (rare informative trio sites; hard 200/50 thresholds) | only if enough survive, else skip | trios only |
| Sample-quadratic | Relatedness / IBD / all-pairs (not yet implemented) | a fixed informative panel suffices | cap to a random subset |
| Already cheap (targeted, no full scan) | Positive controls, the sketch sex/ancestry panel | targeted region queries | n/a |

Because per-Mb rates already divide by the *scanned* length (decision 0005),
most estimators need no change: the denominator shrinks with the sample, so
densities and FP/Mb stay correct and only the intervals widen.

## The three modes

The sampling unit is the existing 1 Mb `window` (`RunConfig.window`), which is
also the jackknife and bootstrap block, so sampled runs get wider intervals
for free. Window selection is seeded, so a mode run is reproducible.

- **sketch** (seconds): scan a small fixed window budget and emit only the
  gross-failure panel — per-sample counts, het/hom ratio, sex inference,
  per-chromosome distribution, and gross outliers. No error-rate estimators,
  no score. (Ancestry and relatedness slot in here once those subsystems
  exist; they are out of scope for this change.)
- **quick** (minutes): scan a seeded random set of windows, stratified across
  contigs by length, up to a window budget, so runtime is roughly flat
  regardless of genome size. Run every site-subsample-safe estimator;
  transmission runs only if enough informative sites survive the sample,
  otherwise it skips with "rerun in full mode." Relatedness, when it exists,
  runs on a capped sample subset. Produces a provisional score whose evidence
  grade is lowered and tagged `sampled`.
- **full** (default): scan every window of every contig. Today's behavior,
  unchanged.

## Interface

CLI (`run` and `compare`):

- `--mode {sketch,quick,full}`, default `full`.
- `--windows N`: window budget for sampled modes. Provisional defaults,
  calibrated by `benchmarks/performance.py` against the estimators' minimum
  informative counts: quick `300`, sketch `30`.
- `--seed N`: seed for window selection, default `0`.
- `--max-related-samples N`: cap for the quadratic relatedness step, default
  `1000` (no effect until relatedness is implemented).

API: `vcq.run(..., mode="full", windows=None, seed=0, max_related_samples=1000)`.
`None` windows resolves to the per-mode default. `compare` forwards the same.

## Window sampling

A pure, seeded planner turns (contig lengths, mode, budget, seed) into a list
of regions to scan:

- Enumerate candidate windows per non-excluded contig from its length (header
  length, or the build's reference length — decision 0005).
- `full`: every window (equivalently, scan whole contigs as today).
- `sketch`/`quick`: sample windows without replacement, allocated across
  contigs proportional to contig length (stratified), down to the budget;
  below the budget, take all windows.
- The planner is deterministic given the seed and is unit-tested
  independently of any VCF.

The scan runs the selected windows as region queries, reusing the existing
per-contig worker pool (jobs become per-contig batches of windows). Without an
index, sampled modes fall back to streaming every *k*-th record and warn that
the saving is limited (decode is not skipped).

## Normalization in sampled modes

The per-Mb denominator becomes the total base pairs of the **scanned
windows** (each clipped to its contig length), not whole contig lengths. In
full mode the scanned windows tile the whole contig, so this equals the
current `_scanned_mb` result and nothing changes. The scan returns the scanned
span per contig; `api.run` sums those spans (less PAR on X) for `autosome_mb`
and `x_mb`. `_scanned_mb` is generalized from "whole scanned contigs" to "sum
of scanned spans."

## Scoring and report

- `Score` gains a `sampled: bool` and the evidence grade is lowered one level
  (and never above `B`) when sampled. This changes grade rules, so
  `SCORE_VERSION` is bumped. Point estimates are the unbiased sample values;
  intervals widen on their own because fewer windows means fewer jackknife and
  bootstrap blocks.
- `RunResult.meta` records `mode`, `windows_scanned`, `windows_total`,
  `sampled_fraction`, `seed`, and `scanned_mb`.
- The report shows a banner in sampled modes: mode, fraction of the genome
  scanned, and seed, with "rerun in full mode before reporting."
- `sketch` mode writes the sample and chromosome tables and the skipped list,
  with `score = null` and an empty estimates list.

## Testing

- **Planner (unit):** determinism for a fixed seed; different seeds give
  different plans; budget respected; stratification roughly proportional to
  contig length; full mode returns every window; a budget larger than the
  genome returns every window.
- **Denominator (unit):** scanned-span sum, not whole-contig sum; full mode
  equals the current result.
- **Determinism (integration):** same mode and seed give identical counters.
- **Quick vs full (integration, simulated):** quick-mode point estimates are
  within a stated tolerance of full-mode estimates, and quick intervals are
  wider; the grade is lowered and tagged `sampled`; `meta` records the
  sampling.
- **Sketch (integration):** produces the sample and chromosome tables, no
  estimates, and `score is None`.
- **Property:** counters remain additive (unchanged).

## Out of scope

- Compiled or numba scan hot path (roadmap item 9).
- Implementing ancestry and relatedness (sketch mode uses only what exists).
- The full per-stratum estimation rework (roadmap item 3; decision 0006).
- Column-subset decoding of the VCF (cyvcf2 decodes all samples per site).

## Open items

- Calibrate the `--windows` defaults once `benchmarks/performance.py` reports
  throughput and the estimators' informative-count minimums on a sampled run.
