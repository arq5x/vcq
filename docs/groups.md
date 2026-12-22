# Results by group

`vcq run --groups groups.tsv` reports every result the run can split by
sample beside the cohort's, for each way of grouping the samples
(decision 0034).

## The file

Tab-separated, one row per sample, a `sample` column and any number of
other columns. Each other column is one grouping; each value a group.

    ## lines starting with ## are comments
    sample	sequencing_center	generation	sex	kindred
    100030	UofU_2025	3	female	K12
    150070	CIDR_failed	1	male	K07
    200095	CIDR	NA	female	K03

Empty cells, `NA`, `N/A`, `.`, `none` and `null` leave a sample out of
that column only. Samples not in the VCF are counted and listed (the
first 20) in `groups.not_in_vcf`; a sample listed twice is an error.

## What is reported for each group

| Field | Over | Notes |
|---|---|---|
| `n_samples`, `n_unrelated` | members; members of the unrelated set | |
| `metrics` | members | median of `nonref_per_mb`, `het_hom_ratio`, `titv`, `missing`, `mean_het_allele_fraction`, `novel_per_mb` |
| `singletons_per_mb` | unrelated members | per sample per Mb; scales the estimates |
| `allele_fraction` | singleton hets of unrelated members | the cohort's real and error shapes; 200-draw bootstrap over samples; needs 100 hets |
| `titv` | singleton SNVs of unrelated members | the run's reference fraction (gnomAD's, else common variants); bootstrap over samples; needs 200 SNVs |
| `transmission` | singletons a parent in the group carries | by het parent; bootstrap over het parents; needs 200 informative singletons and common variants |
| `transmission_by_class` | as `transmission` | rates, error fraction and its 95% interval per spectrum class (50 informative singletons needed) |
| `spectrum_calls`, `spectrum_singletons` | members; unrelated members | shares of the nine classes, with `_low` and `_high` (bootstrap over samples) |

Each column also has `labels`, every sample's group in VCF order (for the
report's box plots), and `tests`.

The three estimates are false non-reference calls per sample per Mb, the
run's unit; the cohort row repeats the run's own estimates.

The spectrum classes are the six substitutions written from the
pyrimidine (C>A counts G>T too), `ins`, `del` and `other` (MNVs, `*`,
symbolic and non-ACGT alleles). They count genotypes, not sites.

## Tests (decision 0035)

For every grouping, each quantity below is tested across groups and for
each group against the rest of the grouping (the other groups' samples
pooled):

| Quantity | Over | Across groups | Group against rest |
|---|---|---|---|
| per-sample metrics | all members | Kruskal-Wallis | Mann-Whitney U |
| singletons per Mb | unrelated members | Kruskal-Wallis | Mann-Whitney U |
| each sample's share of a spectrum class, all calls | all members | Kruskal-Wallis | Mann-Whitney U |
| each sample's share of a spectrum class, singletons | unrelated members | Kruskal-Wallis | Mann-Whitney U |
| allele balance, Ti/Tv error fractions | unrelated members | Wald, bootstrap variances | z, bootstrap variances |
| transmission error, overall and per class | het parents | Wald, bootstrap variances | z, bootstrap variances |

Groups with fewer than three values are left out of a per-sample test.
p-values are adjusted with Benjamini-Hochberg within each grouping, across
groups and against the rest separately; `significant` is q < 0.05. A test
entry has `metric`, `label`, `over`, `test`, `statistic`, `df`, `p`, `q`,
`significant` and `groups` (per group `n`, `value` (median or estimate),
`rest`, `difference`, `p`, `q`, `significant`). `group_tests.tsv` has one
row per test and group.

Relatives share genotypes, so in a pedigree cohort the tests over all
members treat correlated samples as independent and give p-values that are
too small. Tests over unrelated members and het parents do not have this
problem. With hundreds of samples, small differences are significant:
read the difference before the q-value.

## Reading it

- Compare groups with the cohort. Groups whose three estimates all sit
  above the cohort's have more false calls; a group high on one method
  only shows that method's blind spot (allele balance misses balanced
  errors).
- A batch with damaged DNA shows an excess of one class among its
  singletons and in its transmission error, C>A for oxidised guanine,
  C>T for deamination, while its common calls look like everyone's.
- Groupings that overlap cannot be separated: on the 980-sample WGS
  pedigree callset generation 1 was sequenced entirely at WashU.

## Not split

The spectrum, rarefaction and sharing estimators describe the whole
cohort's frequency spectrum, and positive controls are too few; none is
reported by group. Groups are not in the headline and are not judged
for agreement.
