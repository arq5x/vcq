# 0023: Genome windows against gnomAD's expectation

Date: 2026-12-02. Status: accepted (project owner).

## Context

"Where is the genome incomplete?" divided each window's non-reference
genotype calls by the median window's (per target base on an exome) and
flagged windows below 0.6 as dropout and above 1.6 as excess. The median
window is no reference for a region's real variation: gene-dense, diverse
regions (HLA, olfactory-receptor and other gene-family clusters) read as
excess, constrained genes as dropout, and on an exome the mix of coding and
flanking bases differs from window to window. On a real 2,924-sample exome
callset 936 of 2,393 windows (39%) were flagged, and about 30% even among
windows with more than 20,000 target bases, so the flags said little about
calling. Exome windows needed only 1,000 target bases, and those under
5,000 were flagged 55% of the time.

## Decision

1. **gnomAD's expectation per window.** A gnomAD bundle (version 7) also
   keeps, for each 100-kb bin of its territory and each group, the summed
   carrier frequency of its PASS sites: the expected number of non-reference
   genotypes one person carries there (`sums["by_window"]`,
   `GnomadProvider.nonref_by_window(window)`, which adds up bins for any
   window that is a multiple of 100 kb). Each window's ratio is its calls
   per person (non-reference genotypes over all samples, divided by the
   number of samples) over that expectation, under the run's ancestry
   weights, as the chromosome table uses (decision 0022). A window gnomAD
   expects nothing in has no ratio and no flag. The thresholds (0.6, 1.6)
   are unchanged; `regions.bed` still lists dropout windows.
2. **The median window stays the fallback**: without a version 7 gnomAD
   bundle, in sampled modes (where the sampled windows are not the
   bundle's), and when the window is not a multiple of 100 kb.
   `meta.window_reference` names the reference used.
3. **Calls by gnomAD status per window.** With a version 6+ bundle, window
   rows give the share of their calls at variants gnomAD filtered
   (`filtered`) and at variants it lacks (`absent`), counted in the scan as
   two more sums in `window_counts`. Excess windows in segmental
   duplications show a high filtered share, as hot chromosomes do.
4. **Exome windows need 5,000 target bases** (`MIN_WINDOW_TARGET_BP`, was
   1,000), whichever reference is used.

## Consequences

- Flags now mean a departure from gnomAD, not from the cohort's typical
  window, so they point at calling, capture or mapping problems.
- The cohort's overall level against gnomAD shifts every window (calls at
  gnomAD-filtered and absent variants are in the numerator and not the
  expectation), as in the chromosome heatmap; a window's filtered and
  absent shares separate that from dropout.
- gnomAD exomes mix capture kits, so a target few gnomAD kits capture well
  is low on both sides and may not flag.
- JSON schema 12; existing bundles need rebuilding to get the expectation
  (the status shares need version 6).
