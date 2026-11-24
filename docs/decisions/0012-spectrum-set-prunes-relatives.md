# 0012: The spectrum fit prunes close relatives

Date: 2026-11-24. Status: accepted (the owner's decision, 2026-11-24).
Narrows 0011 for `carrier_hist` only.

## Decision

The carrier spectrum is counted over a *spectrum set* of samples with no
close relatives in it. Samples are removed until no remaining pair is named
duplicate, parent-child, siblings or second-degree (relatedness above
0.17; `scan/sketch.py:relationship`). The sample in the most such pairs is
removed first; ties go to the sample with more missing genotypes. With a
pedigree, the spectrum set is the pruned set intersected with the founders.

Only `Counters.carrier_hist` and the sample count used with it (the number
of people the expected spectrum is projected to) use the spectrum set. That
covers the spectrum fit and `rarefaction`, which reads the same histogram.

## What stays as 0011 decided

Everything else. Founders stay founders: the frequency classes (singleton,
rare, common), the singleton counters, transmission, outlier flags,
per-sample tables and the relatedness report still use the founder mask, and
cryptic relatives are still reported, not excluded.

## Why

Relatives share rare variants, so they turn singletons into doubletons and
deplete the low end of the spectrum. A spectrum fit or a discovery curve
then reads that depletion as missed variants. Other estimators count each
sample's own calls and are not biased the same way, so the narrower change
avoids moving numbers that have no reason to move.

## Consequences

- Relatedness must finish before the scan pass that fills `carrier_hist`.
  It does: peddy reads only its ~24,000 sites through the index.
- When relatedness is skipped (other builds, a single chromosome, fewer
  than 5,000 of peddy's sites, `--no-peddy`), nothing is pruned and the
  spectrum set is the founders, as before.
- Third-degree and more distant relatives are not resolved at peddy's
  sites, so cohorts with many cousins keep some singleton depletion. The
  report gives the number of samples pruned.
- The pruned pairs are not wasted: the rare-variant sharing estimator runs
  on them (docs/design/popgen-expectations.md).
