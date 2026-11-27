# spectrum: the carrier spectrum against its expectation

## What it estimates

Both false-positive calls per sample per Mb (`fp_per_mb`; Mb of the run's territory, so target Mb on an exome, decision 0016) and sensitivity,
reported as a check: neither enters the pooled score
(docs/decisions/0013-spectrum-not-pooled.md), but both enter the
estimator-agreement statistics. It also reports two diagnostics that are not pooled: the spectrum's
**shape** (Kullback-Leibler divergence of observed from expected bin
proportions, in bits per site) and **scale** (observed over expected
variable sites).

## Assumption

The expectations bundle describes the cohort's population: an empirical
panel from the same population, or a gnomAD bundle weighted by the cohort's
ancestry labels (docs/expectations/gnomad.md). The spectrum is counted over
unrelated people: founders with duplicates and first- and second-degree
relatives pruned (docs/decisions/0012). With a gnomAD bundle only samples
whose ancestry it covers are counted (AMR and UNKNOWN are left out).
False positives are independent singletons; missed genotypes are missed
independently at one rate.

## Formula

The carrier spectrum `O_k` counts sites with `k` carriers among the `n`
people of the spectrum set. Its expectation over `L` Mb is

    E_k(miss, e) = L * Phi_k(miss) + e * n * L * [k == 1]

where `Phi_k(miss)` is the provider's spectrum per Mb after each true
genotype is missed with probability `miss`. Counts are binned (1, 2, 3-5,
6-10, 11-20, ...) and `miss` and `e` maximize the Poisson composite
likelihood (`vcq.stats.sfs_fit.fit_errors`): for each `miss` on a grid from
0 to 0.5, `e` has a closed form from the singleton bin. Sensitivity is
`1 - miss`.

A cohort larger than the bundle supports (`max_n`, 2% of the smallest
panel group) is projected down to `max_n` people by hypergeometric
subsampling; a singleton false positive survives with the same chance as
the person carrying it, so `e` keeps its meaning.

The interval is a block bootstrap: windows are grouped into at most 50
blocks and resampled 200 times. With a gnomAD bundle, the fit and both
diagnostics are repeated for each ancestry label against its own gnomAD
group (`details["by_label"]`): a misfit in one label points to the panel, a
misfit in every label to the call set.

## When it fails

- No bundle, or fewer than ten unrelated people the bundle covers: skipped.
- A callset that has lost its singletons (the missing-singletons flag,
  `meta.singletons`, decision 0018): still runs, but is reported with a
  caveat and not pooled (decision 0019).
- A panel from another population, or a gnomAD group that does not describe
  the cohort (fine-scale structure within `nfe`, for example), shifts the
  expected shape and biases both parameters. Its demography dependence is
  high.
- Dropout concentrated in a region or a sample is read as a smaller
  uniform miss rate. In the validation simulation (docs/validation.md),
  with 90% dropout over part of one chromosome, it overestimated
  sensitivity by 0.05 to 0.07. This is why it is not pooled.
- Errors that recur at a site across samples look like real shared
  variants and are not counted in `e` (about 10% low in simulation).
- Relatives that are not pruned (third degree and beyond, or all relatives
  when relatedness is skipped) deplete singletons and read as missed
  variants.
- Intervals cover sampling of the genome, not noise in the panel or the
  model errors above, so they are narrow and can exclude the truth. The
  fitted miss rate on error-free data is about 0 to 1%; treat values below
  about 2% as zero.
