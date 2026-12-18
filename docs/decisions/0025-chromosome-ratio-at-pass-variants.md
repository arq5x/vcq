# 0025: Chromosomes and windows compare calls at gnomAD PASS variants

Date: 2026-12-18. Status: accepted (project owner).

## Context

With a gnomAD bundle, the chromosome heatmap divides each sample's
non-reference calls per Mb on a chromosome by gnomAD's expected density
there (decision 0022). gnomAD's expectation sums its PASS variants only, but
the numerator counted every call, including calls at variants gnomAD
filtered (AS_VQSR, InbreedingCoeff: segmental duplications, paralogs) or
does not hold. The 0022 addendum kept that ratio and drew each chromosome's
filtered and absent shares below the heatmap.

On the 2,921-sample DeepVariant exome callset (`deepvariant-unfiltered`,
bundle v8/v7) the heatmap read warm almost everywhere: autosomal medians of
1.01 (chr20) to 1.21 (chr21), 1.08 over all autosomes. Each chromosome's
median ratio times its cohort-wide share of calls at gnomAD PASS variants
was 0.96 to 1.01 on every autosome. The warmth was the mismatch between
numerator and denominator, not more variation than gnomAD expects, and it
made the heatmap hard to read for the sample-level events it is for.

The window plot (decision 0023) has the same mismatch. In the same run,
54 windows were flagged as excess (above 1.6) and 3 as dropout (below 0.6);
at PASS variants alone (each window's ratio times its share of calls at
PASS variants, exact here because both are cohort-level) 2 would be excess
and 6 dropout. Calls at filtered variants had also lifted three dropout
windows above the threshold.

## Decision

1. The chromosome table gains `ratio_pass`: the same ratio with each
   sample's calls at variants gnomAD filtered or lacks
   (`Counters.chrom_gnomad_filtered`, `chrom_novel`) left out of the count.
   X is compared with the same sex's median at PASS variants. It is `None`
   unless the bundle is version 6 or later (no filtered keys, no split).
2. `ratio` is unchanged: every call, as before.
3. Window rows compared with gnomAD (a version 7 bundle, which also keeps
   the filtered keys) gain `ratio_pass` and `flag_pass`, the same with calls at filtered and absent variants
   left out. `ratio` and `flag` are unchanged. `regions.bed` is written
   from `flag_pass` and `ratio_pass` when present.
4. The report's heatmap and window plot show the PASS count by default,
   with one switch to all calls for both; titles say which. The bars and
   line of filtered and absent shares stay.
5. JSON schema 15.

Other comparisons with gnomAD's PASS-only sums still count every call:
the `spectrum` fit and singleton check (carrier spectrum), `rarefaction`,
and the per-sample het and hom-alt residuals. For an error estimator,
calls gnomAD's QC rejects are partly the point, so changing those needs
PASS-split counters and its own decision.

## Consequences

- A hot cell at PASS variants is a sample with more calls than gnomAD
  expects where gnomAD's QC agrees the variants are sound. Switching to all
  calls still shows where the callset holds what gnomAD's QC rejects.
- A real variant gnomAD lacks (a private or population-specific variant) is
  left out of the PASS count. Its expected share is small (gnomAD's
  novelty expectation is about 0.4 per Mb on this exome), so the PASS ratio
  may sit slightly below 1 for a correct callset.
- `regions.bed` from a version 6+ gnomAD bundle now lists windows flagged
  at PASS variants; a segmental duplication whose excess is all calls at
  variants gnomAD filtered is no longer listed as excess.
- Existing reports keep their meaning; rerun `vcq run` to get `ratio_pass`.
