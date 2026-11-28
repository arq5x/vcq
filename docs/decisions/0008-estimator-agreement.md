# 0008: Estimator agreement statistics, reported beside the score

Date: 2026-11-23. Status: accepted (the grade rule is left open); amended by 0021: there is no score or grade, and the module is `vcq.agreement`.

## Decision

`vcq.scoring.fit` computes, for each pooled quantity, the standard
random-effects meta-analysis diagnostics on the same standard errors and
DerSimonian-Laird fit that `pool` uses:

- Cochran's Q about the fixed-effect mean, with k - 1 degrees of freedom and
  a chi-square p-value;
- I^2 = max(0, (Q - df) / Q) (Higgins and Thompson 2002);
- tau^2, the DerSimonian-Laird between-estimator variance (`tau` equals
  `Pooled.tau`);
- per estimator: its share of the random-effects weight, its standardized
  residual `(y_i - mu) / sqrt(se_i^2 + tau^2)`, and leave-one-out influence:
  the pooled value and I^2 without it, and the externally standardized
  residual `(y_i - mu_(-i)) / sqrt(se_i^2 + tau^2_(-i) + var(mu_(-i)))`
  (as `rstudent` in metafor).

A quantity is **flagged** when p < 0.05 and I^2 >= 0.5. Both are required
so that a large Q from very tight intervals and a trivial difference does not
raise a flag. An estimator is an **outlier** when its leave-one-out residual
exceeds the Bonferroni two-sided normal threshold for k estimators
(`norm.ppf(1 - 0.05 / (2k))`, about 2.58 for k = 5).

The **agreement index** is `100 * (1 - I^2)` computed from Q and df summed
over both quantities, with the matching chi-square p-value. It runs from 100
(no more spread than the intervals predict) toward 0.

All of this goes in `RunResult.fit` and the top-level `fit` key of
`report.json` (schema version 2), and one line in the terminal summary.

## Why

The design document asks for goodness-of-fit statistics and a fit index,
and for the evidence grade to reflect how well the estimators agreed. Q,
I^2, and tau^2 are the standard, well-understood measures of agreement among
the inputs to a random-effects pool, and leave-one-out residuals say which
input is responsible. Each is a closed-form function of the values and
standard errors, so it is cheap and can be checked by hand.

## What this is not

The design's "fit index" summarizes **population fit** statistics (frequency
spectrum, rarefaction curve, trinucleotide spectrum, chromosome counts,
allele balance, frequency concordance), each standardized against its spread
across validated reference callsets. Those reference callsets do not exist
yet, and which ones to use is an open question in the design. The agreement
index is named differently so the two are never confused; the population fit
index will be a separate field when it exists.

## The grade is unchanged, for now

The design says the grade should depend on agreement. On the validation
simulation (docs/validation.md) five of six quantity-mode pairs are flagged,
because of biases already documented in the roadmap: the singleton-based
false-positive estimators share a blind spot for recurrent errors, and
`transmission` overestimates sensitivity. Lowering the grade on a flag would
take every mode from A to B, so the A grade would be unreachable. The grade
therefore does not use these flags, and `SCORE_VERSION` stays at 0.2.

Revisit once the known estimator biases are fixed, or once stratified
pooling (roadmap item 3) changes the inputs; folding agreement into the grade
will then be a `SCORE_VERSION` change.

## Consequences

- Q and the agreement p-value treat estimates as independent. They are not
  quite: `transmission` reports both quantities from the same trios, and the
  singleton estimators share singletons. Read p as approximate.
- The standard errors include `pool`'s floor of 2% of the value; flags are
  relative to the intervals the pooling actually uses.
- An outlier is the estimator that disagrees with the rest, not necessarily
  the wrong one. In simulation `hemizygous` is singled out in exactly the
  cases where it is right and the singleton estimators are not.
