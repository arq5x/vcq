# spectrum: the carrier spectrum against its expectation

## What it estimates

Both false-positive calls per sample per Mb (`fp_per_mb`; Mb of the run's territory, so target Mb on an exome, decision 0016) and sensitivity.
It also reports two diagnostics: the spectrum's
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
genotype is missed with probability `miss`. Missing each carrier
independently thins `k` carriers to `Binomial(k, 1 - miss)`, and thinning
commutes with subsampling and with summing ancestry groups, so `Phi(miss)`
is computed once at `miss = 0` and thinned for every grid point
(`vcq.stats.binomial.thin`); this is exact. Counts are binned (1, 2, 3-5,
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

### Runs of some chromosomes

The bundle's spectrum is pooled over the genome, and chromosomes differ in
density. When only some of a gnomAD bundle's autosomes were scanned,
`Phi_k` is multiplied by

    f = (calls per person per Mb on the scanned autosomes) / (the same, genome-wide)

from gnomAD's own per-chromosome sums, for the cohort's ancestry mix
(docs/decisions/0040). Example: gnomAD's chr22 holds 0.80 of the genome's
calls per person per Mb in Europeans, so 10,000 expected sites per Mb become
8,000; without this, a perfect chr22 callset would look 20% short. `f` is
measured mostly on common variants, and most sites are rare, so it has a
relative standard error (5% for chr22, less for more chromosomes, 0 for all
of them); every bootstrap replicate draws it, which widens the interval.
`details["partial_genome"]` gives `scale` and `sd`. Only the total is
corrected, not the shape. Empirical bundles, and gnomAD bundles before
version 5, have no such sums and are not scaled.

### The plotted curve

The fit's classes (1, 2, 3-5, 6-10, 11-20, 21-50, ...) differ in width, so
their summed counts zig-zag when drawn. For the report, `details["curve"]`
gives the observed, expected, fitted and neutral spectra as sites per Mb
*per carrier count*: carrier counts are grouped into log-spaced bins
(`vcq.stats.sfs_fit.log_bins`: single counts first, then about eight bins
per factor of ten, widths never shrinking, so a larger cohort gets more
bins), and each bin's sites are divided by its width
(`vcq.stats.sfs_fit.per_carrier`). Drawn on log axes this is the usual
site frequency spectrum. It is for plotting only; the fit and its
diagnostics keep the coarser classes.

`details["curve"]["sites"]` is each bin's observed site count and
`total_sites` their sum, rounded to whole sites (a projected spectrum has
fractional counts). The report's second spectrum plot divides each bin by
the total, as the share of variants per bin, with the count on hover; the
model curves are divided by their own totals, so it compares shape only.

### Neutral reference

Beside the panel's expectation, the details carry the spectrum of a neutral
population of constant size (`vcq.stats.neutral`). With `2n` chromosomes the
expected number of sites with `j` derived alleles is `theta / j`; pairing
the chromosomes at random into `n` people gives the chance of `c` carriers
given `j` alleles,

    P(c | j) = C(n, h) * C(n - h, c - h) * 2^(c - h) / C(2n, j),   h = j - c

(`h` homozygous and `c - h` heterozygous carriers). The non-reference allele
is taken as derived. `theta` is Watterson's estimate from the observed
sites with two or more carriers (Achaz 2008), because false positives are
almost all singletons and would inflate it; `neutral_per_mb` is the result
per Mb. `neutral_ratio` is its share in each bin over the expected share, on
the same axis as `ratio` (shape only, so theta cancels). It is a reference shape for the report; no estimate uses it.

## When it fails

- No bundle, or fewer than ten unrelated people the bundle covers: skipped.
- A callset that has lost its singletons (the missing-singletons flag,
  `meta.singletons`, decision 0018): still runs, and its estimates carry a
  caveat in their note (decision 0019).
- A panel from another population, or a gnomAD group that does not describe
  the cohort (fine-scale structure within `nfe`, for example), shifts the
  expected shape and biases both parameters. Its demography dependence is
  high.
- Dropout concentrated in a region or a sample is read as a smaller
  uniform miss rate. In the validation simulation (docs/validation.md),
  with 90% dropout over part of one chromosome, it overestimated
  sensitivity by 0.05 to 0.07.
- Errors that recur at a site across samples look like real shared
  variants and are not counted in `e` (about 10% low in simulation).
- Relatives that are not pruned (third degree and beyond, or all relatives
  when relatedness is skipped) deplete singletons and read as missed
  variants.
- Intervals cover sampling of the genome, not noise in the panel or the
  model errors above, so they are narrow and can exclude the truth. The
  fitted miss rate on error-free data is about 0 to 1%; treat values below
  about 2% as zero.
