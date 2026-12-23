# transmission: do parental variants reach the children?

## What it estimates

Both false-positive calls per sample per Mb (`fp_per_mb`; Mb of the run's territory, so target Mb on an exome, decision 0016) and sensitivity.

## Assumption

When one parent is heterozygous and the other is homozygous reference, a
real variant is inherited with probability one half. An error in the parent
is not inherited.

## Formula

Over informative parent-child pairs:

- `t_common`: share of common parental hets seen in the child. Common
  variants are almost surely real, so `t_common = 0.5 * sensitivity`, and
  `sensitivity = 2 * t_common`.
- `t_singleton`: the same for singletons, counted only when the het parent
  is the singleton's carrier in the unrelated set (founders without close
  relatives; decision 0033).

The error fraction compares each type of variant (`snv`, `indel`,
`shared_position`; see "By class of site") with common variants of the same
type (decision 0039):

    error_fraction = 1 - transmitted singletons
                         / sum over types (singletons of the type x its t_common)

Recall differs by type and singletons are mostly SNVs, so one pooled
`t_common` would be too low for them and hide errors. Example: 900 SNV
singletons and 100 at shared positions, with `t_common` 0.50 and 0.45. All
real, 900 x 0.50 + 100 x 0.45 = 495 would reach the child. If 470 do, 1 -
470/495 = 5% are errors. A type with fewer than 500 common observations uses
the pooled `t_common`.

The false-positive estimate is the error fraction times singletons of the
unrelated set per member per Mb. Intervals are a bootstrap over trios.

In a multi-generation pedigree a non-founder parent can be het at a
singleton site: it inherited the variant from the carrier, a grandparent.
Such a variant has already been transmitted once and is almost always
real, so counting it would dilute the error fraction (on a 980-sample WGS
pedigree callset, 0.019 in trios with two founder parents against 0.0065
in trios with none). These are counted apart: the details give
`n_inherited`, `t_inherited` and `error_fraction_vs_inherited` (`1 -
t_singleton / t_inherited`), which compares the carriers' singletons with
real variants of the same frequency and so cancels any difference in how
well children's rare and common variants are called. The estimate still
compares with `t_common`.

## Merged input

In a VCF merged from single-sample calls, a non-carrier is `./.` (or `0/0`
without depth), which may be a missed call. The estimate is then made twice
and tagged with `missing_as`:

- `"ref"`: unknown genotypes read as hom-ref. A `./.` parent counts as
  hom-ref and a `./.` child as not inheriting.
- `"unknown"`: unknown genotypes kept unknown. A pair is informative only
  if the other parent is a `0/0` with depth and the child is called.

A plain `./.` merge has no confidently hom-ref parents, so the `"unknown"`
reading is absent and the range is open on that side. Scoring then relies
on the other estimators for that side
(docs/decisions/0009-merged-input-bounds.md).

## By class of site

The details carry `by_class`: both rates and the error fraction for three
classes of site, pooled over trios.

- `snv`: biallelic SNVs.
- `indel`: other biallelic variants.
- `shared_position`: alleles whose record shares its position with
  another record. In practice these are multi-allelic records split by
  `bcftools norm -m-`, often several lengths of one repeat.

The estimate is matched by class but sums over all of them. A parent and child who
carry the same repeat called at different lengths count as an
untransmitted singleton in the `shared_position` class, so that class can
lift the estimate on its own while allele balance, which sees balanced
reads, does not move. On chr22 of a 980-sample WGS pedigree callset,
normalised, singletons in this class were transmitted at 0.397 against
0.486 for biallelic SNVs and 0.469 for biallelic indels (error fractions
0.22, 0.03 and 0.07). In trios where neither parent carried another
allele at the site, counting a child's other, non-parental allele at the
same site as inherited brought the split indels from 0.42 to 0.47
(docs/validation.md). Read a
high pooled estimate with a high `shared_position` error fraction as
genotype errors at repeats, mostly at real sites, rather than false
sites.

Unsplit multi-allelic records are skipped, so this class is empty unless
the VCF was normalised first. Records split from one multi-allelic record
but left-aligned to different positions are not recognised.

## By the parent's reads

`by_fraction` splits both rates by the share of the het parent's reads that
carry the allele (parents with 15 reads or more). Genotypes missed in
children lower every row alike. A shortfall of singletons at low fractions
only is in the parent's call: a false call, or a mutation in part of the
cells sequenced. Read it before trusting a high estimate: if rare variants
are missed in children more often than common ones, the estimate reads high.

## At a fixed cohort size

The rate counts errors among singletons, so it grows as a cohort shrinks: on
1000 Genomes chr22 the same calls gave 0.31 per Mb with 3,202 samples and
0.73 with 640. `fixed_size` gives the rate as if the cohort had 500
unrelated people. An allele `k` of `N` unrelated people carry is a given
carrier's singleton in a random subset of `n` with probability

    w(k) = C(N - k, n - 1) / C(N - 1, n - 1)

Informative and transmitted alleles of unrelated parents, and singletons per
person, are summed with these weights; everything else is as above. Example:
with N = 2,573 and n = 500, an allele two people carry keeps a weight of
0.81, one that 10 carry 0.14. It is `None` for cohorts under 500 unrelated
people, and corrects for size, not for ancestry.

## When it fails

- No trios: skipped.
- It conditions on the parent's het being called, so dropout shared by
  parent and child (a missing region, a shared batch effect) is invisible.
  In simulation this makes its sensitivity read a few points high.
- A missed het in the "hom-ref" parent lets the child inherit from that
  parent instead, inflating `t_common` slightly.
- Sample swaps or wrong pedigrees destroy it; validate the pedigree first.
  Trios the genotypes contradict are dropped (decision 0014), and so are
  trios with a member too thin to check (fewer than 5,000 usable
  relatedness sites; decision 0032). A failed sample as a parent reads as
  hom-ref at many real variants, so its child's hets look inherited from
  the other parent: common transmission near 0.65.
- Counts singleton errors only; recurrent artifacts are missed.
- Merged input: see above. Read as joint (`--input-type joint`), a `./.`
  merge has no hom-ref parents and the estimator is skipped.
