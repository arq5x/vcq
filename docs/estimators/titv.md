# titv: transition/transversion mixture

## What it estimates

False-positive calls per sample per Mb (`fp_per_mb`; Mb of the run's territory, so target Mb on an exome, decision 0016), through the fraction
of singleton SNVs that look like random errors.

## Assumption

Real singletons have a known transition fraction, and random errors are
transitions one time in three (a Ti/Tv of 0.5).

The real transition fraction is not one number. Coding sequence is rich in
CpG transitions, so exome Ti/Tv is about 3.0 against about 2.0 outside exomes
(Wang et al. 2015, *Bioinformatics* 31:318). And rare variants are
transitions less often than common ones, so on an exome the cohort's common
variants overstate what real singletons should show, and an estimate built on
them reads too many errors.

## Reference

With a gnomAD bundle of version 9 or later, the reference is gnomAD's
expected transition fraction for singletons in a cohort of this size and
ancestry (`reference: "gnomad"`, `ti_fraction_expected` in the details). The
bundle keeps transition and transversion densities for each frequency cell;
each cell is weighted by its chance of exactly one carrier among `n` people,
the projection the `spectrum` estimator makes
(`GnomadProvider.singleton_ti_fraction`). `n` is the people in the spectrum
set, capped at the bundle's `max_n`. The expectation is not sampled from the
cohort, so it adds nothing to the interval.

Without one (no bundle, an empirical bundle, a gnomAD bundle before version
9, which `run` warns about, or fewer than two people), the reference falls
back to the cohort's own common variants (`reference: "common"`,
`ti_fraction_expected` null), as before. On an exome that fallback is biased
high. The cohort's common-variant fractions are reported either way.

## Formula

With `p_s` the transition fraction of singleton SNVs and `p_r` the reference
(gnomAD's expected singleton fraction, or the common-variant fraction):

    f = (p_r - p_s) / (p_r - 1/3)

(`vcq.estimators.titv.error_fraction`, unclipped; the estimate clips it to
[0, 1].) The estimate is `f` times singletons per member of the
unrelated set per Mb (founders without close relatives; decision 0033). The
interval comes from the binomial variance of `p_s`, plus that of `p_r` when
the reference is the cohort's common variants.

## Validation

`tests/statistical/test_titv_calibration.py` simulates a panel and cohort in
which variants with panel allele frequency below 1% are transitions 60% of
the time and the rest 70%, and adds false singletons, transitions one time in
three, at a tenth of all singletons. Against gnomAD's expected singleton
fraction the error fraction is recovered within 0.03; against the cohort's
common variants it overshoots by more than 0.05.

## When it fails

- A callset that has lost its singletons (the missing-singletons flag,
  `meta.singletons`, decision 0018): still runs, and its estimates carry a
  caveat in their note (decision 0019).
- Some artifacts are themselves transitions (cytosine deamination), which
  hides them.
- The real transition fraction varies with context (CpG sites, coding
  sequence) and with frequency. The gnomAD reference follows frequency and
  the territory the bundle was built on; the common-variant fallback follows
  neither, and on an exome it is biased high.
- Says nothing about indels.
- Counts singleton errors only; recurrent artifacts are missed.
