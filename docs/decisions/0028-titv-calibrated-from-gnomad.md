# 0028: titv is calibrated against gnomAD's expected singleton Ti/Tv

Date: 2026-12-19. Status: accepted (project owner). Design:
docs/superpowers/specs/2026-12-19-answer-first-design.md (phase 1c).

## Context

`titv` takes the share of singletons that are errors to be the mixture
fraction that pulls the real transition fraction down to the singletons'
observed one, errors being transitions one time in three. It took the
real fraction from the cohort's own common variants. That assumes real
singletons share common variants' transition fraction, and on exomes they
do not: rare coding variants are richer in nonsynonymous changes and so
have a lower Ti/Tv (exome Ti/Tv about 3.0 against about 2.0 outside
exomes; synonymous about 3.1, nonsynonymous about 2.1; Wang et al. 2015,
*Bioinformatics* 31:318). On the 2,921-sample exome callset (decision
0026) singleton Ti/Tv was 2.52 against 2.90 for common variants, and
`titv` read 14.5 false calls per sample against about 4 from
`allele_fraction` and `sharing`: part of that gap is biology counted as
error. These figures predate this change.

## Decision

1. **Bundle (gnomAD version 9).** Each spectrum cell (the joint
   carrier-frequency grid, per group) also stores the density of its
   transition (A<->G, C<->T) and transversion SNVs
   (`cells_ti_per_mb`, `cells_tv_per_mb`): the same main-slice PASS sites
   as the spectrum; indels count in neither.
2. **Provider.** `GnomadProvider.singleton_ti_fraction(n)` projects both
   through the carrier spectrum the `spectrum` estimator uses, weighting
   each cell by its chance of exactly one carrier among `n` people under
   the run's ancestry weights, and returns the expected transition
   fraction of singletons. `n` is the people in the spectrum set, capped
   at the bundle's `max_n`.
3. **Estimator.** With that expectation, `titv` uses it as the reference:
   `f = (p_expected - p_singleton) / (p_expected - 1/3)`. The expectation
   is not sampled from the cohort, so it adds no variance; the interval
   comes from the singletons' binomial variance alone. Details record
   `reference: "gnomad"` and `ti_fraction_expected`, and keep the cohort's
   common-variant fractions.
4. **Fallback.** Without the expectation (no bundle, an empirical bundle,
   a gnomAD bundle before version 9, or fewer than two people in the
   spectrum set) `titv` runs as before against the cohort's common
   variants (`reference: "common"`, `ti_fraction_expected` null). On an
   exome that reading carries the status tag `biased high on exomes`
   (decision 0029). A version 8 gnomAD bundle runs with one warning, shared
   with decision 0027: `gnomAD bundle version 8 has no transition
   densities or occupancy bins: titv is uncalibrated and absent sites are
   not compared with gnomAD's neighbourhood; rebuild with 'vcq bundle
   gnomad' for both`.

## Validation

`tests/statistical/test_titv_calibration.py` (slow) simulates, with
msprime (`benchmarks/simulate_panel.py`, which gained a per-site
transition draw), a 5,000-person panel and a 100-person cohort in which
variants with panel allele frequency below 1% are transitions 60% of the
time and the rest 70%, and adds false singletons, transitions one time in
three, at a tenth of all singletons. Against gnomAD's expected singleton
fraction the error fraction is recovered within 0.03; against the
cohort's common variants it overshoots by more than 0.05.
`vcq simulate` was not changed: its callsets have no frequency-dependent
Ti/Tv and its bundle is empirical, so the simulation tables in
docs/validation.md still show the common-variant reading.

## Consequences

- gnomAD `BUNDLE_VERSION` 9 (with decision 0027). Rebuild bundles with
  `vcq bundle gnomad` to calibrate.
- `titv` on an exome with a version 9 bundle reads lower than before. On
  the real exome callset (docs/validation.md, 2026-12-21) the expected
  singleton transition fraction is 0.718 against 0.716 observed, and
  `titv` fell from 0.402 to 0.025 false calls per Mb (about 14 to 0.91
  per sample). It now reads below the other estimates (about 0.12 per Mb)
  and is still the leave-one-out outlier; the fixed one-third transition
  fraction for errors may not fit this caller.
- The calibration follows frequency and the territory the bundle was
  built on, not finer context (CpG, coding class); and a cohort whose
  ancestry gnomAD does not cover is projected from the covered groups'
  weights only.
