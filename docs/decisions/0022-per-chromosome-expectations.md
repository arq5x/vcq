# 0022: Per-chromosome expectations for the chromosome table

Date: 2026-12-02. Status: accepted (project owner).

## Context

The chromosome table (Genome summary heatmap) divides each sample's
non-reference genotype calls per Mb on each chromosome by one expected
density for every autosome: the bundle's genome-wide non-reference density,
or without a bundle the median autosomal density of the sample's ancestry
group. Chromosomes differ in GC and CpG content, gene density, selection
and recombination, so their real variant densities differ and a
genome-wide expectation paints whole columns hot or cold for biological
reasons. On an exome the mix of coding and flanking bases differs by
chromosome as well, so the report could only advise comparing cells within
a column.

## Decision

Each autosome gets its own expectation.

1. With a gnomAD bundle that records per-contig sums (bundle version 5),
   the expectation for a sample on chromosome *c* is the carrier frequencies
   of gnomAD's sites on *c*, summed over the bundle's territory on *c* and
   divided by that territory's Mb. It uses the sample's own gnomAD group
   when its ancestry label maps to one the bundle holds, and the run's
   ancestry-weighted mix otherwise. This captures every chromosome-level
   effect empirically, with no model, and for an exome it is computed over
   the same targets.
2. Without such a bundle (no bundle, an empirical panel bundle, or a gnomAD
   bundle of version 2 to 4), each chromosome is compared with the median
   density of the same chromosome in the sample's ancestry group (at least
   10 samples), else the whole cohort, as X already is. Chromosome biology
   then cancels, and the table shows sample-level events only; a problem
   every sample shares on one chromosome is not visible this way.
3. X keeps its same-sex median (gnomAD's hemizygous X sites are not in the
   bundle's sums).

The table records which reference it used (`reference`) and, per
chromosome, the cohort-level expectation (`expected_per_mb`, now a mapping
from chromosome to value) and the expectation per comparison group
(`expected_by_group`, group to chromosome to value).

## Not done, deliberately

- **Accessible-base denominators.** Observed and expected densities use the
  same territory, so the chromosome length cancels in their ratio and the
  table does not need them. Dividing genome-wide rates by accessible bases
  (N gaps, centromeres, a mappability mask) instead of contig length would
  change every genome-mode estimate and needs its own decision.
- **A GC residual diagnostic** (observed over expected against window GC)
  and **mutation-rate or covariate models** of window density. Both need a
  reference sequence or a shipped GC track; revisit when real-data
  residuals show structure the per-chromosome expectation leaves.

## Consequences

- gnomAD `BUNDLE_VERSION` 5 adds `sums["by_contig"]` (contigs × groups)
  and `meta["by_contig_names"]`. Versions 2 to 4 still load and fall back
  to rule 2; rebuild a bundle to get rule 1.
- JSON schema 9: the chromosome table's `expected_per_mb` and
  `expected_by_group` are per chromosome.
- The heatmap's columns become comparable with each other.

## Addendum: calls at variants gnomAD filtered or lacks

gnomAD's expectation counts PASS variants only, but the cohort's
observed density counts every call. On a real exome callset the hot
columns (chr7, chr15, chr21) matched gnomAD at PASS variants (0.96 to
1.01); their excess was calls at variants gnomAD filtered (AS_VQSR,
InbreedingCoeff: segmental duplications and paralogs) and, on chr21, at
variants gnomAD lacks in a region GRCh38 falsely duplicates. The ratio
is not changed: an excess where gnomAD's own QC failed is worth seeing.
Instead, gnomAD `BUNDLE_VERSION` 6 keeps the filtered variants' keys, the
scan counts calls per contig at filtered and at absent variants
(`Counters.chrom_gnomad_filtered`, `chrom_novel`), and the chromosome
table reports each chromosome's shares (`gnomad_status`, JSON schema 10),
drawn under the heatmap.
