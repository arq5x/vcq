# The overall score

Score version: **0.1** (`vcq.scoring.SCORE_VERSION`). Scores are comparable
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

Precision is `1 - pooled FP per Mb / calls per sample per Mb`. The score
interval is computed from the low and high ends of both components.

## Evidence grade

| Grade | Requires |
| --- | --- |
| A | At least three false-positive and two sensitivity estimators, with a model-free estimator on each side |
| B | At least two false-positive estimators and one sensitivity estimator |
| C | Anything less |

The grade says how much independent evidence stands behind the score, not
how good the callset is.

## Not yet implemented

- Pooling per stratum, weighted by expected true variants per stratum.
- Goodness-of-fit statistics and the fit index.
- Paired bootstrap for comparing callsets of the same samples.
- Bounded estimates for merged single-sample input.

## Changing the score

Any change to pooling, weights, floors, or grade rules must bump
`SCORE_VERSION`, be listed below, and be noted in the changelog.

| Version | Change |
| --- | --- |
| 0.1 | First definition |
