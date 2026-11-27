# The overall score

Score version: **0.5** (`vcq.scoring.SCORE_VERSION`). Scores are comparable
only within one score version.

## Definition

The score is an estimated F-score on a 0 to 100 scale:

    score = 100 * 2 * P * S / (P + S)

`P` is pooled estimated precision and `S` is pooled estimated sensitivity.
It is always reported with both components, an interval, and an evidence
grade. A single number can hide a trade between precision and sensitivity,
so read the components.

## Pooling

Estimators of the same quantity are combined by random-effects
meta-analysis (DerSimonian-Laird):

1. Each estimate gets a standard error from its interval, floored at 2% of
   its value so one over-confident estimator cannot take all the weight.
2. A between-estimator variance `tau^2` is estimated from how much the
   estimates disagree beyond their own intervals.
3. Weights are `1 / (se^2 + tau^2)`.

When estimators disagree, `tau` grows, the weights even out, and the pooled
interval widens. Disagreement becomes uncertainty.

Estimates with `pooled: false` are reported as checks and left out of
pooling, the score, the grade and comparisons; they still enter the
agreement statistics. Only `spectrum` is (docs/decisions/0013).

Precision is `1 - pooled FP per Mb / calls per sample per Mb`. The score
interval is computed from the low and high ends of both components.

## Merged input

For a VCF merged from single-sample calls, estimators that need other
samples to be confidently reference (currently `transmission`) return one
estimate per reading of an unknown genotype (`missing_as`: `"ref"` or
`"unknown"`). The estimates are pooled once per reading, together with the
unaffected estimators. The score's value and components are the `"ref"`
reading. Its interval spans both readings, and both are in `score.views`. A
reading with no estimator for a component takes that side's no-information
limit. See docs/decisions/0009-merged-input-bounds.md.

## Evidence grade

| Grade | Requires |
| --- | --- |
| A | At least three false-positive and two sensitivity estimators, with a model-free estimator on each side |
| B | At least two false-positive estimators and one sensitivity estimator |
| C | Anything less |

The grade says how much independent evidence stands behind the score, not
how good the callset is. It is lowered one letter for a sampled run
(`--mode quick`) and one letter for merged input with bounded estimators.

## Estimator agreement

`vcq.scoring.fit` reports how well the estimators of each quantity agree,
using the same standard errors and fit as the pooling
(docs/decisions/0008-estimator-agreement.md). In `report.json` under `fit`:

| Field | Meaning |
| --- | --- |
| `heterogeneity.<quantity>.q`, `df`, `p` | Cochran's Q, k - 1, chi-square p-value |
| `heterogeneity.<quantity>.i2` | Share of the spread that is disagreement rather than noise, 0 to 1 |
| `heterogeneity.<quantity>.tau2`, `tau` | Between-estimator variance and SD, in the quantity's units |
| `heterogeneity.<quantity>.flagged` | `p < 0.05` and `i2 >= 0.5` |
| `heterogeneity.<quantity>.influence[]` | Per estimator: weight share, residual, leave-one-out value, I^2, and residual, and `outlier` (Bonferroni over k) |
| `agreement.index` | `100 * (1 - I^2)` with Q and df summed over quantities; 100 is full agreement |
| `agreement.flagged` | Quantities whose estimators disagree |

Agreement is reported beside the score and does not change it or the grade.
A flagged quantity means at least one estimator's assumptions do not hold
for this callset; the outlier is the one that disagrees with the rest, not
necessarily the wrong one.

## Comparing two callsets

`vcq compare` reports, for every pair of callsets, the score difference
with a 95% interval, and says how the interval was made:

- `paired_bootstrap`, when both callsets hold the same samples. Samples and
  genomic blocks (about 100 per genome) are resampled jointly, the same draw
  is applied to both callsets, every estimator is rerun on the resampled
  counters, and the replicate differences give a percentile interval.
  Precision and sensitivity differences get intervals too. Replicates pool
  with the full run's weights. Default 200 replicates, seeded by `--seed`
  (`--replicates` changes the count). The interval is deliberately
  conservative; see docs/decisions/0010-paired-bootstrap.md. With merged
  input, replicates use the hom-ref reading, the one the score's value
  reports.
- `unpaired`, otherwise (different samples, or results not produced by
  `vcq.compare`): the two score intervals are combined as if independent,
  and `reason` says why pairing was not possible.

The differences are written to `comparison.json` (its own
`schema_version`, currently 1) and printed after the per-callset summaries.
Comparison intervals do not change any single callset's score, so they do
not change `SCORE_VERSION`.

## Not yet implemented

- Pooling per stratum, weighted by expected true variants per stratum.
- Population goodness-of-fit statistics and the design's fit index, which
  standardizes them against reference callsets.
- Using estimator agreement in the evidence grade (see decision 0008).
- Rarefying both callsets to a common sample size before an unpaired
  comparison, and independent bootstraps in place of the unpaired formula.

## Changing the score

Any change to pooling, weights, floors, or grade rules must bump
`SCORE_VERSION`, be listed below, and be noted in the changelog.

| Version | Change |
| --- | --- |
| 0.1 | First definition |
| 0.2 | Sampled runs (`--mode quick`) are graded one letter lower |
| 0.3 | Merged input: bounded estimates pooled per reading, score interval spans both, grade one letter lower |
| 0.4 | `spectrum` is reported but not pooled (`Estimate.pooled`, decision 0013) |
| 0.5 | A callset that lacks singletons (`meta.singletons.flagged`) reports `rarefaction`, `spectrum` and `titv` but does not pool them (decisions 0018, 0019) |
