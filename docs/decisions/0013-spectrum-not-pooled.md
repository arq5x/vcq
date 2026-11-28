# 0013: The spectrum estimator is reported, not pooled

Date: 2026-11-24. Status: superseded by 0021 (no summary score), 2026-11-27; accepted (the owner's decision, 2026-11-24).
Answers the open question in docs/design/popgen-expectations.md ("Should a
`spectrum` estimator enter the pooled score?"). Score version 0.4.

## Decision

`spectrum` still runs and reports both quantities, its shape and scale
diagnostics, and its fit by ancestry label. Its estimates carry
`pooled: false` and do not enter the pooled false-positive rate, the pooled
sensitivity, the score, the evidence grade, or the paired bootstrap
comparison. They do enter the estimator-agreement statistics (Q, I², the
leave-one-out residuals), where a disagreement with the pooled estimators
is informative.

Any estimator may set `Estimate.pooled = False`; `spectrum` is the only one
that does.

## Why

The fit has one miss rate for every genotype. Real dropout is mostly
concentrated (low-mappability regions, GC extremes, coverage dips, one bad
sample), and concentrated dropout barely changes the spectrum's shape, so
the fit reads it as a small uniform rate. On the validation simulation,
which plants such dropout, it overestimated sensitivity by 0.05 to 0.07 in
every mode. On the recovery simulation, which has none, it was within 0.01.

Its pull on the score does not come from narrow intervals. With the
estimators disagreeing, the between-estimator variance dominates and each
of the four main sensitivity estimators got about a quarter of the weight
(`rarefaction` about 5%). It moved the score because it was a full vote that
consistently read high: 1.0, 1.3 and 0.6 points above the truth in the
strict, balanced and unfiltered modes, against -0.1, +0.9 and 0.0 without
it. Its false-positive estimate barely moved the pooled precision and shares
the singleton estimators' blind spot to recurrent errors, so it was dropped
from the score too rather than kept as a special case.

It also depends on the bundle matching the cohort's ancestry and history,
which the simulation (panel drawn from the cohort's own population) does not
test.

## Consequences

- `SCORE_VERSION` 0.4. Scores from 0.3 with a bundle are not comparable.
- Without `spectrum`, score intervals are a little wider (strict mode
  87.9 to 94.9 instead of 89.5 to 95.4) and still contain the truth.
- The report draws unpooled estimates with hollow markers and labels them
  "not pooled"; the estimates table has a `pooled` column.
- If a later version models regional dropout (a miss rate per window, or a
  mixture), revisit this with a new record.
