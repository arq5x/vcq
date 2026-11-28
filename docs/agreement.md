# Estimator agreement

vcq reports every estimator's own estimate with its 95% interval and does
not combine them into a score (docs/decisions/0021-no-summary-score.md).
`vcq.agreement` says whether the estimators of each quantity (false
positives per sample per Mb, sensitivity) agree beyond their own intervals,
and which one does not (docs/decisions/0008-estimator-agreement.md).

## Method

Each estimate gets a standard error from its interval, `(high - low) /
3.92`, floored at 2% of its value so one over-confident estimator cannot
dominate. A random-effects (DerSimonian-Laird) fit gives the
between-estimator variance `tau^2`; its weighted mean is only the reference
the residuals are measured from and is not reported as an estimate.

In `report.json` under `fit`:

| Field | Meaning |
| --- | --- |
| `heterogeneity.<quantity>.q`, `df`, `p` | Cochran's Q, k - 1, chi-square p-value |
| `heterogeneity.<quantity>.i2` | Share of the spread that is disagreement rather than noise, 0 to 1 |
| `heterogeneity.<quantity>.tau2`, `tau` | Between-estimator variance and SD, in the quantity's units |
| `heterogeneity.<quantity>.flagged` | `p < 0.05` and `i2 >= 0.5` |
| `heterogeneity.<quantity>.influence[]` | Per estimator: weight share, residual, leave-one-out mean, I^2, and residual, and `outlier` (Bonferroni over k) |
| `agreement.index` | `100 * (1 - I^2)` with Q and df summed over quantities; 100 is full agreement |
| `agreement.flagged` | Quantities whose estimators disagree |

## Reading it

A flagged quantity means at least one estimator's assumptions do not hold
for this callset. The outlier is the estimator that disagrees with the
rest, not necessarily the wrong one: in simulation, when the singleton
estimators share a blind spot (errors recurring across samples),
`hemizygous` is singled out while being closest to the truth
(docs/validation.md).

## Merged input

For a VCF merged from single-sample calls, a bounded estimator
(`transmission`) reports one estimate per reading of an unknown genotype
(`missing_as`: `"ref"` or `"unknown"`); the two bound the truth
(docs/decisions/0009-merged-input-bounds.md). Agreement uses the `"ref"`
reading, so an estimator is counted once.

## Not yet implemented

- Population goodness-of-fit statistics and the design's fit index, which
  standardizes them against reference callsets.
