# 0014: vcq computes relatedness itself (KING-robust)

Date: 2026-11-24. Status: accepted. Supersedes the relatedness part of 0003,
0007 and 0011; ancestry (0011) is unchanged. Restores 0001 (single reader)
for relatedness.

## Decision

Relatedness and the pedigree check no longer call peddy.
`scan/sketch.py:relatedness_check` computes them from the genotypes that
`vcq.scan.reader` reads at the reference sites, the same read that ancestry
uses (`api._relatedness_and_ancestry`).

- **Estimator.** KING-robust kinship (Manichaikul et al. 2010), in the form
  PLINK 2 uses:
  `phi = (N_het,het - 2 * N_IBS0) / (N_het(a) + N_het(b))`, computed over
  sites called in both samples. vcq reports relatedness `2 * phi`: 1 for
  duplicates, 0.5 for first degree, 0.25 for second degree. That is the
  scale peddy used, so `REL_TOLERANCE` (0.17), the relationship thresholds
  and the IBS0 parent-child rule (0011) carry over unchanged.
  `scan/kinship.py:pair_counts` computes every pair at once with matrix
  products over indicator matrices, in blocks of 4,096 sites.
- **Depth.** Genotypes with FORMAT/DP below 5 are read as missing for both
  relatedness and ancestry (`MIN_RELATEDNESS_DEPTH`, peddy's default). When
  the VCF has no FORMAT/DP, nothing is filtered.
- **Sites.** These are the ~24,000 sites of the 1000 Genomes panel that
  peddy ships. A pair is judged only with at least 5,000 sites called in
  both samples (`MIN_RELATEDNESS_SITES`), the same bar as ancestry.
- **Pedigree expectations** come from the PED file by the standard kinship
  recursion (`kinship.pedigree_relations`).
- **Sex check.** This now runs after the scan, from the non-PAR X counts the
  scan already collects. A sample is called male below a 25% het share and
  needs at least 20 X genotypes for either call. A pedigree sex the
  genotypes contradict is reset to unknown, then inferred as before.

peddy stays a core dependency: its 1000 Genomes site lists and reference
genotypes are the ancestry panel, and `vcq simulate` draws founders from
them. `--no-peddy` (`vcq.run(peddy=False)`) keeps its name and still turns
off both relatedness and ancestry. Renaming it is a CLI change for a later
version.

## Why

- **One read instead of two.** Ancestry already read the reference sites
  through `reader.py` (0011). peddy then opened the VCF again for
  `ped_check`. Now one read feeds both.
- **0007 bent rule 1** so that peddy could open the VCF. That exception is
  gone: peddy's errors on inputs `reader.py` accepts (sample subsets,
  missing FORMAT/DP read as -1) no longer turn into skipped checks.
- **vcq already overrode peddy where it mattered.** It used its own
  relationship labels (0011) and its own contradiction rules (0007). What
  peddy still contributed was the pair counts, which take a few BLAS calls.
- **KING-robust needs no allele frequencies,** so it holds in cohorts of
  mixed ancestry. Pairs from different ancestries read negative, not
  related.

## Contaminated samples are not judged

KING-robust reads a sample with excess heterozygosity, most likely a
contaminated one, as related to everyone. Such a sample is het at many sites
where it is truly homozygous. Its IBS0 with any partner is therefore near
zero, `N_het,het` approaches the partner's het count, and the ratio lands
near second degree. peddy's relatedness has the same form, so this
predates the change.

On one real joint-genotyped exome cohort (2,924 samples, GLnexus,
2026-11-24; not committed), the first version of the check reported 16,075
unexpected related pairs on 19,838 reference sites:

- 16,021 were second degree, with 33 siblings, 13 duplicates and 8
  parent-child.
- 2,785 samples were involved.
- Six hub samples were each "related" to between 2,553 and 2,779 others.
  Their het share at the reference sites was 1.42 to 1.67 times the EUR
  median, and their median relatedness to the rest of EUR was 0.24 to 0.30.
  Across the whole callset their het/hom ratios were 3.5 to 4.3 (cohort
  median 1.6), and vcq already flagged them as `nonref,het_hom` outliers.
- Every other sample had a median relatedness to the cohort of at most
  0.055.

**Rule.** A sample's pairs are not judged when both of the following hold:

- its het share at the reference sites is more than 1.10 times its
  ancestry group's median (`EXCESS_HET_RATIO`);
- its median relatedness to the rest of its group is above 0.085
  (`EXCESS_MEDIAN_REL`, half of `REL_TOLERANCE`).

Groups are those used for the outlier flags: a predicted super-population
with at least 10 samples, or else the whole cohort.

Pairs that are not judged neither contradict the pedigree nor count as
relatives for `sharing` or the spectrum pruning. A pedigree pair involving
such a sample is kept with `relationship: "not judged"`. The samples are
listed in `pedigree_check.excess_het` (JSON schema 4), together with
`het_ratio`, `median_rel` and `group`. Both the run summary and the
Relatedness tab name them.

**Why both conditions.** Each one alone has an innocent cause:

- Admixture raises heterozygosity. In the 1000 Genomes test cohort two
  samples in the AFR group read 1.16 and 1.28, but their median
  relatedness was -0.11 and -0.005.
- A cohort that is mostly one large family raises median relatedness.

Contamination does both.

**On the same cohort, with the rule:** exactly the six hub samples are
flagged, and 14 pairs remain: 11 duplicates (relatedness 0.98 to 0.99), 2
sibling pairs and 1 second-degree pair at 0.171. A full rerun on the
cohort changed the estimates as follows:

| | Before the fix | With the fix |
|---|---|---|
| `sharing` sensitivity | 0.68 (from 16,075 pairs) | 0.967 (0.949 to 0.979) |
| `sharing` false positives | 0.27 per Mb | 0 per Mb |
| Founders pruned from the carrier spectrum | 20 | 14 |

`sharing` is the only estimator that ran: there was no bundle, pedigree or
controls file.

**What it misses:**

- Contamination light enough to stay under either threshold. Its inflation
  is also small: about 0.06 at a het ratio of 1.08 on that cohort.
- A contaminated sample in a group of fewer than 10, whose median is then
  taken over the whole cohort. Negative cross-ancestry pairs pull that
  median down.
- A true relationship involving a contaminated sample, for example a
  contaminated duplicate, is not reported.

## Tests

`tests/unit/test_relatedness.py`:

- Pair counts match a direct loop over pairs.
- On simulated genotypes, a duplicate, parent-child and sibling pairs, and
  unrelated pairs land in their relationship bands.
- The pedigree kinship follows the recursion.
- A false parent contradicts the pedigree.
- Without a pedigree, relatives are named and nothing is excluded.
- Too few sites gives a skip.
- A planted contaminated sample would read as related to everyone; it is
  flagged and its pairs are not judged. A pedigree trio with a contaminated
  child is not excluded.
- Simulated admixed samples with excess heterozygosity are still judged.
- Het share and median relatedness are compared within ancestry groups.
- `vcq.run` excludes contradicted trios, checks sex after the scan, and
  prunes relatives from the spectrum only.

`tests/integration/test_reference_cohort.py` runs the check on real 1000
Genomes genotypes (125 people from five super-populations, with planted
duplicates, parent-child pairs and siblings). It finds exactly the planted
relationships and flags no sample as contaminated.

## Consequences

- Relatedness results can differ slightly from peddy's: same sites, same
  formula, but vcq's depth handling and site intersection.
- Runs no longer depend on peddy being able to open the input VCF.
- The run summary labels relatedness "(KING)".
- JSON schema 4 (`pedigree_check.excess_het`).
- Not yet validated against peddy or PLINK 2 on a real cohort with known
  relationships (CEPH 1463 is the natural first test, ROADMAP item 2).
