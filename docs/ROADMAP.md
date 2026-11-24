# Roadmap

Status of each phase from the implementation plan. "Done" means implemented,
tested, and documented in this repository.

## Done in the prototype

| Phase | What exists |
| --- | --- |
| 0. Skeleton | `src` layout, `pyproject.toml`, public API (`vcq.run`, `vcq.compare`), result dataclasses, JSON schema v1, CI workflow |
| 1. Scan and counters | Single reader, additive counters, per-contig parallel scan, pedigree parsing, sex inference |
| 2. First estimators | `hemizygous`, `allele_fraction`, `titv`, `rarefaction`, `transmission`, `controls` |
| 3. Minimal report | Self-contained HTML with seven tabs, linked sample selection, deep links (`#genome:label`) |
| 4. Bundle (partial) | Bundle format, builder, and empirical provider, exercised on a simulated panel |
| 6. Scoring (partial) | Random-effects pooling, overall score, evidence grade, estimator-agreement statistics, unpaired comparison |
| Tooling | Simulator with known truth, 81 tests in four layers, two benchmarks |

## Next, in order

1. **Run on real data.** One pedigree callset (CEPH 1463) in each DeepVariant
   mode. Fix what breaks: multi-allelic handling (split or model them),
   indels as their own stratum, sites without AD, contigs to exclude.
2. **peddy integration.** Implemented: `scan/sketch.py:peddy_check` runs
   peddy's relatedness and sex checks on GRCh37/GRCh38, trios whose
   child-parent relatedness contradicts the pedigree are excluded before the
   scan, and the checks are recorded in `RunResult.pedigree_check` (JSON
   schema 2). See docs/decisions/0007-peddy-reads-the-vcf.md. Still to do:
   run on real data (tested only with peddy's output mocked), show the check
   in the report, and decide whether cryptic relatives among founders should
   leave the frequency classes.
3. **Strata.** Variant class (SNV, insertion, deletion), allele-frequency bin,
   and region context from BED files. Counters gain a stratum axis; estimators
   return one estimate per stratum. This is the largest structural change
   left, so do it before adding more estimators.
4. **Human bundle.** Build from public high-coverage panels per ancestry;
   infer ancestry by projection; add common-variant recall, frequency
   concordance, mutation spectrum, and constraint estimators.
5. **A sensitivity estimator that needs no extra input,** so a VCF-only run
   can produce a score.
6. **IBD segments from IBS** and the estimators that depend on them (IBD
   discordance, private variants versus IBD coverage).
7. **Scoring completion.** Estimator-agreement statistics exist (Q, I^2,
   tau^2, leave-one-out influence, agreement index; see
   docs/decisions/0008-estimator-agreement.md) but do not yet feed the grade.
   Merged-input detection and bounds exist
   (docs/decisions/0009-merged-input-bounds.md). Still to do: population
   goodness-of-fit statistics and the fit index (needs reference callsets),
   paired bootstrap for comparisons, per-stratum pooling; check the merged
   detection thresholds on real joint and merged callsets, simulate partially
   merged input (DeepVariant `RefCall` `0/0`s), and show the score range and
   `missing_as` readings in the report.
8. **Report completion.** Stratum filters, exports, MultiQC module, headless
   browser tests.
9. **Performance.** Compute modes exist (`--mode sketch|quick|full`): sampled
   modes scan a seeded subset of genomic windows and lower the evidence grade
   (see docs/superpowers/specs/2026-11-23-compute-modes-design.md). Sketch
   mode's ancestry and relatedness panels await items 2 and 4. Still to do:
   profile the per-site loop in `Accumulator.add`; move hot paths to numba
   with a pure-Python twin; consider a compiled reader; make the
   per-chromosome QC table divide by scanned (not whole-contig) length in
   sampled modes.
10. **Validation and release.** GIAB and pedigree truth against hap.py;
    documentation site; PyPI and Bioconda.

## Known gaps and biases in the prototype

- Validated on simulated data only.
- Singleton-based false-positive estimators (`allele_fraction`, `titv`,
  `rarefaction`, `transmission`) do not see errors that recur at the same
  site in several samples. In simulation they read about 10% low when a
  tenth of errors are recurrent; `hemizygous` does see them.
- `transmission` overestimates sensitivity by a few points: it cannot see
  dropout shared by parent and child, and a missed het in the "hom-ref"
  parent inflates the common transmission rate.
- `rarefaction` intervals are wide and depend on the panel matching the
  cohort.
- No sensitivity estimator runs on a bare VCF, so no score is produced
  without a pedigree, controls, or a bundle.
- Without a pedigree every sample is treated as unrelated; cryptic
  relatedness is not yet inferred. With a pedigree, peddy reports cryptic
  relatives but they stay in the founder set.
- Multi-allelic records are skipped and counted.
- Comparison intervals treat callsets as independent (conservative).
- Merged-input bounds cover only `transmission`; with a plain `./.` merge its
  "unknown" reading has no data, so the score range is one-sided there. The
  report does not yet draw the range.
- Throughput is a few million genotypes per second per core; a
  1,000-sample whole genome would take CPU-hours until the hot loop is
  optimized.
