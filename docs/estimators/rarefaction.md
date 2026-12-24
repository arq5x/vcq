# rarefaction: the discovery curve

## What it estimates

Both false-positive calls per sample per Mb (`fp_per_mb`; Mb of the run's territory, so target Mb on an exome) and sensitivity.

## Assumption

The cohort comes from the same population as the reference panel in the
expectations bundle. Real variants are shared, so distinct sites grow
sublinearly with the number of people; independent errors add a constant
number of new sites per person.

## Formula

The carrier histogram is counted over the spectrum set: the founders, with
duplicates and first- and second-degree relatives pruned when the
relatedness check ran (docs/decisions/0012). `N` is the size of that set.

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

`details["neutral"]` and `details["private_neutral"]` are the same curves
for a neutral population of constant size: `theta * a(2n)` distinct sites
per Mb, with `a(2n) = sum(1 / j, j < 2n)`, and the singleton class per
person. Theta is Watterson's estimate from the spectrum set's sites with two
or more carriers (`vcq.stats.neutral.theta_from_shared`), so false-positive
singletons do not inflate it; one theta serves every `n` because a random
subset of a neutral sample is itself neutral. Neither enters the fit.

When only some of a gnomAD bundle's autosomes were scanned, `S_exp` is scaled
to their density and the interval includes the scale's own error, as for
`spectrum` (docs/estimators/spectrum.md, docs/decisions/0040). The curve is
still too imprecise on a few chromosomes to measure false calls, so that
estimate is shown with the tag `not used: part of the genome` and is left out
of the headline's range and its agreement sentence.

`details["sfs"]` bins the carrier spectrum (1, 2, 3-5, 6-10, 11+) with the
observed and expected sites per Mb and, as a reference, the neutral
constant-size spectrum, with theta from the observed sites with two or more
carriers (`neutral`; see
`docs/estimators/spectrum.md`).

## When it fails

- No bundle, or fewer than ten unrelated samples: skipped.
- A callset that has lost its singletons (the missing-singletons flag,
  `meta.singletons`, decision 0018): still runs, and its estimates carry a
  caveat in their note (decision 0019).
- A panel from a different ancestry or with different demography shifts the
  expected curve and biases both parameters. This is the estimator most
  dependent on a model.
- Relatedness the check cannot resolve (third degree and beyond, or any
  relative when relatedness is skipped) lowers the observed curve. On the
  simulated example without a pedigree, leaving 40 children in read the
  balanced callset at 6.0 FP/Mb instead of 7.3 (truth 7.9).
- Recurrent artifacts behave like shared variants and are not counted in `e`.
- Intervals are wide; treat it as a cross-check on the others.
