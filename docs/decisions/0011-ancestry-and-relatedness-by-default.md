# 0011: Ancestry and relatedness run by default

Date: 2026-11-24. Status: accepted. Extends 0003 and 0007; narrowed by 0012
for the carrier spectrum (close relatives are pruned from `carrier_hist`).
Relatedness now comes from vcq's own KING-robust check, not peddy's
`ped_check` (0014); the rest of this record stands.

## Decision

Every run on a GRCh37/GRCh38 VCF, in every compute mode, estimates each
sample's genetic ancestry and checks relatedness between all samples, with or
without a pedigree. `--no-peddy` (`vcq.run(peddy=False)`) turns both off.
peddy and scikit-learn are core dependencies.

- **Ancestry** (`vcq.scan.ancestry`): genotypes at peddy's ~24,000 sites are
  projected onto the 1000 Genomes panel peddy ships (whitened 4-component
  PCA, support vector classifier over AFR, AMR, EAS, EUR, SAS; `UNKNOWN`
  below a top-class probability of 0.65). Recorded in the top-level
  `ancestry` field and per sample (`ancestry`, `ancestry_probability`).
- **Ancestry-aware outliers.** Per-sample robust z-scores (non-reference
  calls per Mb, het/hom-alt, Ti/Tv) are computed within each predicted
  super-population with at least 10 samples, and against the whole cohort
  for smaller groups and `UNKNOWN` samples. Each row records which
  (`outlier_reference`). The chromosome view's expected autosomal density
  is likewise the median of the sample's group when no bundle is given.
- **Relatedness without a pedigree.** peddy's `ped_check` runs against a
  temporary PED in which every sample is unrelated, so any related pair or
  duplicate is reported as unexpected. Nothing is excluded: founders stay
  founders (the owner's decision for cryptic relatives, 2026-11-23).
- **Skips, never errors.** Ancestry is skipped with a reason when fewer than
  5,000 reference sites are present (a single chromosome such as chr22 has
  about 600), on other builds, or with `--no-peddy`.

## Why

Heterozygosity differs by ancestry: people of recent African ancestry carry
roughly 20% more variants than people of European ancestry. Against a
pooled cohort median, a mixed-ancestry callset flags whole populations as
outliers and hides real outliers within them. Undeclared relatives and
duplicates are common in real cohorts and affect singleton-based
estimators, so they should be visible on every run, not only when a
pedigree is supplied.

## How the projection is built, and why not peddy's own

peddy 0.4.8's `het_check` cannot be used directly:

- It loads the reference panel with `np.fromstring`, whose binary mode
  NumPy 2 removed; on current NumPy it raises.
- It reads the VCF itself and drops genotypes below depth 8, which removes
  every genotype in a VCF without FORMAT/DP.

vcq therefore reads peddy's site lists and reference genotypes itself
(`np.frombuffer`), fetches the query genotypes through `vcq.scan.reader`
(keeping rule 1 for ancestry), and fits the same model. scikit-learn 1.9
deprecates the `SVC(probability=True)` peddy uses; vcq uses the
recommended `CalibratedClassifierCV(SVC(C=2), method="sigmoid",
ensemble=False)`.

Checked against the panel itself (500 held-out 1000 Genomes samples, model
fitted on the other 2,004): 99.8% of labels recovered with all 23,770
GRCh38 sites and 99.6% with a random 5,000; `tests/unit/test_ancestry.py`
keeps a 97% floor on 300 held-out samples.

Relatedness still uses peddy's `ped_check`, which reads only its site list
through the index (seconds, not a full pass). Its depth filter is set to 0
when the VCF has no FORMAT/DP, because cyvcf2 reports such depths as -1.

## Relationship labels

vcq names each judged pair from relatedness and IBS0 (the share of sites
with opposite homozygotes) rather than using peddy's `predicted_parents`:
duplicate above 0.85; first degree above 0.35, split into parent-child
when IBS0 is below 0.3% of sites and siblings otherwise; second degree
above 0.17. On the reference cohort fixture peddy called a full-sibling
pair (148 IBS0 sites of 23,770, 0.6%) parent-child; true parent-child pairs
had none. Unrelated pairs there have about 3% IBS0 and siblings about a
quarter of that, so 0.3% sits between parent-child (genotyping error only)
and siblings.

## Consequences

- Runs on human builds read ~24,000 extra sites (about 5 s on a 2,504-sample
  file) and fit a small classifier; the cost does not grow with genome
  length or mode.
- Outlier flags change for mixed-ancestry cohorts; flags in single-ancestry
  cohorts are unchanged.
- Not yet validated on a real mixed-ancestry callset. The projection's
  accuracy above is on the reference panel itself.
- Ancestry does not yet stratify estimators or the bundle (roadmap item 4).
