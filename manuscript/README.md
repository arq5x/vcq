# Manuscript experiments

Branch `manuscript-experiments`. Working notes; no result here is final, and
a number is written down only once a script here has produced it.

## Data

NYGC 30x callset of the 1000 Genomes Project: 3,202 samples, 602 trios,
GATK joint genotyping, GRCh38 (Byrska-Bishop et al. 2022). The pilot is
chr22. `fetch_1kgp.sh` streams it and keeps GT, AD, DP and FILTER, splits
multi-allelic sites, left-aligns, and drops `*` alleles.
`fetch_panel_sites.sh` gets genotypes at vcq's ancestry and relatedness
sites genome wide, since chr22 alone has too few.

vcq ignores FILTER, so `chr22.all.bcf` (every variant) and `chr22.pass.bcf`
(VQSR PASS) are separate inputs.

**Circularity.** gnomAD v4 contains these samples, and vcq's ancestry panel
is 1000 Genomes. Only `transmission`, `allele_fraction`, `sharing` and
`hemizygous` are independent of gnomAD. Results that lean on gnomAD
(`spectrum`, `rarefaction`, calibrated `titv`, window ratios) need a bundle
with these samples subtracted before publication.

## Experiments

Each states its prediction before it is run, and has a control in which
nothing should be found.

| # | Question | Manipulation | Prediction | Control |
|---|---|---|---|---|
| 0 | Does vcq rank callsets? | all variants against PASS only | false calls fall in PASS, recall falls slightly | random half against the other half |
| 1 | Is an accidentally all-male cohort noticed? | keep the males, pedigree unchanged | 100% male shown; trios gone (no mothers), so `transmission` is skipped; autosomal estimates unchanged | the same number of samples, half of each sex |
| 2 | Are batch effects found, and how small? | errors injected into half the samples (below) | the injected batch, and the right metric, differ in the Groups tab | the same split, nothing injected; q-values should be uniform |
| 3 | Does the AFR spectrum differ? | AFR only, each other group, equal numbers | AFR has more sites and heterozygotes per person and a lower singleton share; it fits gnomAD's AFR expectation and not its NFE one | EUR against its own expectation; random mixed subset of the same size |
| 4 | Does a missing region show as a block? | remove a region from everyone, or from some samples | `dropout` over exactly that region, 1 Mb and larger | unmodified file: no flag there |

### 1. All-male cohort

Needs chrX. To watch: `hemizygous` uses males only, so it should
be unchanged or better, while anything read from female X calls is lost.

### 2. Batch effects

Injected into a random half of the unrelated samples, one at a time, over a
range of sizes to give a detection limit:

- **Oxidation damage:** false C>A singletons with low allele fraction.
  Expect the C>A share, `allele_fraction` and Ti/Tv to move.
- **Lost heterozygotes:** a fraction of het calls set to missing or
  reference, as low coverage does. Expect het/hom and missingness.
- **Reference bias:** alternate depth thinned at hets. Expect mean het
  allele fraction.
- **Capture dropout:** a region lost in one batch only. Expect the
  chromosome view, and windows only if the batch is large.

Two real batches, stronger than any injected one:

- **Sequencing round:** the 2,504 original samples against the 698 added
  later. Confounded with relatedness and population, so compare within a
  population.
- **Two callers:** half the samples from GATK and half from DRAGEN, merged
  as if one callset, the mistake labs really make.

### 3. AFR spectrum

"More heterozygosity" is a statement about counts per person; the spectrum's
*shape* also differs because non-African populations grew after a
bottleneck. Report both, at equal sample size, unrelated samples only, and
with and without the admixed ACB and ASW populations.

`ancestry_spectrum.py`, every group projected to 350 unrelated people (what
AMR has). Fit is shape only (bits per site), because the bundle's total is a
genome-wide density and chr22 is one chromosome. "Fits better" means the 95%
interval of the difference, resampling 1 Mb windows, excludes 0.

Predictions, written before the script was run (singletons per Mb of each
group at other sizes were already known from the pilot):

1. AFR has more variable sites and more heterozygotes per person than every
   other group, and a lower share of singletons.
2. AFR, EAS, EUR and SAS each fit their own gnomAD group better than the
   other three. AFR fits `afr` better than `nfe` by the widest margin.
3. This holds with singletons left out, so it is not made by false calls,
   which are mostly singletons.
4. More heterozygosity alone does not explain it: that scales every bin
   alike, and the shapes differ after scaling.
5. ACB and ASW fit `afr` better than the continental populations do, because
   most of gnomAD's `afr` is African American (compared at 100 people).
6. Control: an equal mix of the four groups fits the mixed expectation
   better than any single group's.

AMR is described only: the bundle has no admixed American group. gnomAD
includes the 1000 Genomes samples, which flatters every group's own fit,
most for EAS and SAS, whose gnomAD groups are smallest.

### 4. Missing regions

`remove_regions.sh` on the MIXED cohort (640 people), six regions in one
file: 0.25, 0.5, 1, 2 and 5 Mb, and 1 Mb that straddles two windows.
Found while planning: vcq hid windows with no record at all (decision 0037).

| condition | what is lost |
|---|---|
| all | every record in the regions, read with 1 Mb and with 100 kb windows |
| half, tenth | genotypes set to missing in 50% or 10% of people |
| halfref | the same 50%, set to homozygous reference instead: a silent loss |
| tenth1 | 10% of people lose the 1 Mb region only |

Predictions, written before the runs. A window's ratio falls by the share of
its calls lost, and the flag needs a ratio below 0.6, so a window is flagged
only when more than about 40% of its calls are gone:

- **all:** the 1, 2 and 5 Mb regions read 0 in exactly their windows; the
  0.5 Mb region and both straddled windows read about 0.5 and are flagged;
  the 0.25 Mb region reads about 0.75 and is missed with 1 Mb windows, found
  with 250 kb windows. (Run with 100 kb instead: gnomAD's
  expectation is kept in 100 kb bins, which 250 kb does not divide into.)
- **half, halfref:** the 1, 2 and 5 Mb windows read about 0.5 and are
  flagged; the smaller and straddling regions are missed.
- **tenth:** the windows read about 0.9 and nothing is flagged. The people
  who lost calls should show in the per-sample tables instead.
- **everywhere:** no window outside the regions changes its flag, and
  `halfref` lowers recall where `half` does not.

### Also worth doing

- **Truth:** NA12878 is in the cohort. Compare its false calls and misses
  against Genome in a Bottle with vcq's cohort estimates.
- **Same genomes, other callers:** DRAGEN 4.0.3, 4.2.7 and 4.4.7. The last
  stores depths as LAD, which vcq cannot read yet.
- **Known contamination or swaps:** mix reads of two samples in silico, swap
  two sample names, and check the relatedness flags.
- **Cohort size:** 100, 300, 1,000 and 2,500 unrelated samples, for bias and
  interval coverage.
