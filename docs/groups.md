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
| `titv` | singleton SNVs of unrelated members | the run's reference fraction (gnomAD's, else common variants); needs 200 SNVs |
| `transmission` | singletons a parent in the group carries | by het parent; bootstrap over parent-trio units; needs 200 informative singletons and common variants |
| `transmission_by_class` | as `transmission` | rates and error fraction per spectrum class |
| `spectrum_calls`, `spectrum_singletons` | members; unrelated members | shares of the nine classes |

The three estimates are false non-reference calls per sample per Mb, the
run's unit; the cohort row repeats the run's own estimates.

The spectrum classes are the six substitutions written from the
pyrimidine (C>A counts G>T too), `ins`, `del` and `other` (MNVs, `*`,
symbolic and non-ACGT alleles). They count genotypes, not sites.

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
