# rarefaction: the discovery curve

## What it estimates

Both false-positive calls per sample per Mb (`fp_per_mb`) and sensitivity.

## Assumption

The cohort comes from the same population as the reference panel in the
expectations bundle. Real variants are shared, so distinct sites grow
sublinearly with the number of people; independent errors add a constant
number of new sites per person.

## Formula

For a site carried by `c` of `N` unrelated people, the chance it is variable
among a random `n` of them is `1 - C(N - c, n) / C(N, n)`. Summing over the
carrier histogram gives the observed curve `S_obs(n)` exactly, with no
resampling. The model is

    S_obs(n) = S_exp(n, miss) + e * n

`S_exp(n, miss)` is the panel's curve after each genotype is missed with
probability `miss`: a site survives only if at least one carrier is still
called. `e` is false-positive sites per person. Both are fitted by weighted
least squares over a grid of `miss`. Small `n` pins down `miss` (a single
genome loses a share `miss` of everything); large `n` pins down `e`. The
interval is a block jackknife over genomic windows.

## When it fails

- No bundle, or fewer than ten unrelated samples: skipped.
- A panel from a different ancestry or with different demography shifts the
  expected curve and biases both parameters. This is the estimator most
  dependent on a model.
- Unrecognized relatedness in the cohort lowers the observed curve.
- Recurrent artifacts behave like shared variants and are not counted in `e`.
- Intervals are wide; treat it as a cross-check on the others.
