# 0004: Estimators report in two shared units

Date: 2026-11-23. Status: accepted.

## Decision

Every estimator returns false-positive non-reference genotype calls per
sample per Mb (`FP_PER_MB`) or the fraction of true non-reference
genotypes detected (`SENSITIVITY`).

## Why

Estimators measure different things natively: a density on male X, an
error fraction among singletons, a slope of a curve. Converting inside
each estimator, where the meaning is understood, keeps pooling to a few
lines and makes estimators directly comparable in one plot.

## Consequences

- Estimators that measure an error fraction among singletons multiply by
  singleton density, which assumes errors are mostly singletons. Recurrent
  artifacts are therefore undercounted by those estimators; see
  docs/ROADMAP.md.
- When strata are added, both units become per-stratum.
