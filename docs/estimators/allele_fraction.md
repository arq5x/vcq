# allele_fraction: allele-fraction mixture

## What it estimates

False-positive calls per sample per Mb (`fp_per_mb`; Mb of the run's territory, so target Mb on an exome, decision 0016), through the fraction
of singleton heterozygotes that look like errors.

## Assumption

Real heterozygotes have alternate-allele fractions centred near one half.
Hets at common sites in the same cohort are nearly all real, so they show
what "real" looks like at this depth and with this caller. Errors have a
different shape, skewed toward low fractions.

## Formula

Singleton hets are modelled as a two-component mixture over
allele-fraction bins:

    test = f * error + (1 - f) * real

`real` is the histogram of hets at common sites. `error` is the histogram
of male X hets when at least 200 are available, otherwise a Beta(2, 6)
shape. Samples whose X genotypes contradict their recorded sex are left out
of it (decision 0041): a few women read as male would teach it real hets. `f` is fitted by EM, and is 0 when it is worth less than half a call. The estimate is `f` times het singletons per
member of the unrelated set per Mb (founders without close relatives;
decision 0033). The interval is a bootstrap over that set.

## When it fails

- No AD field: skipped.
- Callers that filter on allele balance truncate the error shape, so `f` is
  underestimated. Unfiltered callsets are where this estimator is strongest.
- Errors with balanced allele fractions (for example paralogous mapping) are
  invisible to it.
- Counts singleton errors only; recurrent artifacts are missed.
