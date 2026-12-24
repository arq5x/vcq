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
| 1 | Is an accidentally all-male cohort noticed? | keep the males, pedigree unchanged | 100% male shown but not flagged; trios gone (no mothers), so `transmission` is skipped; autosomal estimates unchanged | the same number of samples, half of each sex |
| 2 | Are batch effects found, and how small? | errors injected into half the samples (below) | the injected batch, and the right metric, differ in the Groups tab | the same split, nothing injected; p-values should be uniform |
| 3 | Does the AFR spectrum differ? | AFR only, each other group, equal numbers | AFR has more sites and heterozygotes per person and a lower singleton share; it fits gnomAD's AFR expectation and not its NFE one | EUR against its own expectation; random mixed subset of the same size |
| 4 | Does a missing region show as a block? | remove a region from everyone, or from some samples | `dropout` over exactly that region, 1 Mb and larger | unmodified file: no flag there |

### 1. All-male cohort

`one_sex.sh`: chr22 plus chrX 100 to 120 Mb (`PASS`), pedigree unchanged.
20 Mb of X rather than all of it: the whole chromosome is a 61 GB file, and
sex needs only a few hundred X genotypes per person.

| condition | people |
|---|---|
| males | all 1,598 males |
| balanced1, balanced2 | 1,598 people each, two random draws: the males' number from every superpopulation, half of each sex |

The two balanced draws show how much a cohort of this size varies by chance.

Seen while planning, on 100 kb of X: this callset gives males one allele on X
(`0` or `1`), and vcq reads those as homozygous. A male X heterozygote, which
`hemizygous` counts, therefore cannot occur.

Predictions, written before the runs:

1. The report shows 1,598 males and no females, but raises no red flag for
   it, by design. The mistake is easy to miss.
2. `transmission` is skipped, because no trio has both parents. The headline's
   recall then comes from `sharing` (fathers with sons, and brothers), within
   2 points of the balanced cohorts'.
3. `hemizygous` reads 0 with an interval of no width in all three cohorts.
   That looks like a perfect callset and says nothing.
4. Sex read from X agrees with the project's record for at least 99% of
   people. For males this is circular, since they were called haploid.
5. Autosomal results do not notice: median calls per Mb, het/hom and Ti/Tv
   differ from the balanced cohorts by under 1%, and the intervals of
   `allele_fraction`, `spectrum` and `sharing` overlap theirs.

### 2. Batch effects

**Injected batches.** The MIXED cohort (640 people). Half of each
superpopulation, drawn at random without regard to family, is the altered
batch. One error type and one size per callset, all of chr22, with the same
people and the same random draws at every size, so larger doses contain the
smaller ones.

| type | what is done to the altered half | sizes | metric that should find it |
|---|---|---|---|
| oxidation | false C>A (G>T) calls at new sites, one person each, 20% of reads | 0.1, 0.3, 1, 3 per person per Mb | C>A share of singletons |
| lost to reference | heterozygous calls set to 0/0 | 0.5, 1, 2, 5% | het/hom ratio |
| lost to missing | heterozygous calls set to ./. | 0.5, 1, 2, 5% | missing genotypes |
| reference bias | alternate reads at heterozygous calls thinned | 1, 3, 5, 10% of them | mean het allele fraction |

"Found" means that metric's across-group test for `batch` has q < 0.05. A
region lost by one batch was covered by experiment 4. The controls are the
same split with nothing injected, and 50 further random splits of the
unaltered cohort. `spectrum` and `rarefaction` are skipped in these runs:
they are not split by group, and take much of the time.

Predictions, written before any of these runs:

1. **Control:** the split with nothing injected has no significant test. Over
   the 50 random splits at most about 5% have any test with q < 0.05, and
   p-values are close to uniform.
2. **Oxidation:** found from 0.3 per Mb. (People have about 17 singletons per
   Mb, and trios put real false calls near 0.8 per Mb.)
3. **Lost to reference:** found only at 5%. Het/hom differs so much between
   ancestries that a 1 or 2% change is hidden in a mixed cohort.
4. **Lost to missing:** found from 1%.
5. **Reference bias:** found from 3%, and probably at 1%.
6. **The right metric:** at the largest size the metric in the table has the
   smallest p-value of all, except where another metric measures the same
   change (calls per Mb falls with het/hom; Ti/Tv and `allele_fraction` move
   with oxidation).
7. **What is lost is not seen as error:** losing calls raises neither
   batch's `transmission` false-call rate significantly at 2% or less.

**A real batch: the sequencing round.** 2,504 people were sequenced first and
698, mostly their children, later. `--groups` compares the two directly, but
generation and ancestry differ between them as well. Two paired comparisons
remove ancestry:

- *child against parents*, in the 512 trios with a later child and two
  original parents: the child's value less the mean of the parents'. By
  descent the expected difference is 0 for calls per Mb, het/hom, Ti/Tv and
  spectrum shares, and any for missingness and allele fraction is technical.
- *parent against parent*, in the 76 couples (43 + 33) with one parent from
  each round: later less original. Generation is not involved.

Wilcoxon signed-rank tests, Benjamini-Hochberg over metrics within each
comparison. Singletons are left out, because only unrelated people have them.

Predictions, written without looking at the round's results, although the
report of the full cohort already holds them:

8. `--groups` calls several metrics different between rounds, mostly because
   ancestry and generation differ.
9. Paired, a technical difference remains in missingness and in het allele
   fraction, in the same direction in both comparisons.
10. Paired differences in calls per Mb, het/hom and Ti/Tv are under 1%.

**Not run:** two callers merged as if one callset (GATK and DRAGEN) needs the
DRAGEN callset downloaded.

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
