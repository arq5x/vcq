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

### 4. Missing regions

Sizes 0.25, 1, 2 and 5 Mb, placed away from difficult regions; removed from
100%, 50% and 10% of samples. Found while planning: vcq hid windows with no
record at all (decision 0037, fixed on this branch).

### Also worth doing

- **Truth:** NA12878 is in the cohort. Compare its false calls and misses
  against Genome in a Bottle with vcq's cohort estimates.
- **Same genomes, other callers:** DRAGEN 4.0.3, 4.2.7 and 4.4.7. The last
  stores depths as LAD, which vcq cannot read yet.
- **Known contamination or swaps:** mix reads of two samples in silico, swap
  two sample names, and check the relatedness flags.
- **Cohort size:** 100, 300, 1,000 and 2,500 unrelated samples, for bias and
  interval coverage.
