# 0024: Positive controls matched as haplotypes on the reference

Date: 2026-12-03. Status: accepted (project owner).

## Context

The `controls` estimator found a control only at a record with exactly the
control's position, REF and ALT. On a real exome callset (2,921 samples,
DeepVariant and GLnexus in WGS mode, `bcftools norm -m- -f`) with 54 BRCA1
and BRCA2 controls on the targets, 44 were found that way. Of the ten
misses, eight had a call within a few bases in the same person. One was the
same variant written another way: the control `ATA>TT` was in the VCF as
`CA>C` plus `A>T`, which gives the same sequence. The others were near
misses with a different allele or a position one base off, most likely
mistakes in the control list. Exact matching counted the split allele as a
miss and gave no hint about the near misses.

## Decision

1. **`--reference FASTA`** (`api.run(reference=...)`): an uncompressed
   FASTA with a `.fai` index, read by `scan/fasta.py` with the standard
   library (no new dependency). It is used only with `--controls`.
2. **Nearby calls are a counter.** The scan keeps each control's sample's
   non-reference calls within 100 bases (`CONTROL_FLANK`) in
   `Counters.control_nearby`, as `(pos, ref, alt, genotype, ad_ref,
   ad_alt)`. Lists from disjoint parts of the file concatenate, so the
   parallel scan equals the serial one (the property tests compare them
   unordered). They are collected before the targets filter, so a
   left-aligned call just outside a target still counts.
3. **Haplotype match.** A control not detected at its own site is matched
   when some subset of its sample's nearby calls (the ten nearest, smallest
   subsets first, since genotypes are unphased) applied to the reference
   gives the same sequence as the control applied to it
   (`vcq.haplotype.matching_calls`). It is labelled `detected, different
   representation` and counts as detected; `matched_as` names the calls.
4. **Wrong controls are set aside.** A control whose REF is not the
   reference sequence at its position is labelled `reference differs` and
   left out of recall, as `outside targets` is: it says something about the
   control list (coordinates or build), not the caller.
5. **Misses show what is nearby.** Every missed control's row lists its
   sample's nearby calls (`nearby`), with or without a reference.
6. JSON schema 13: `meta.reference`, the table's `matched_as` and `nearby`,
   the two statuses, and `n_reference_differs` and `haplotype_matching` in
   the estimate's details.

## Consequences

- Recall no longer depends on how the caller or `bcftools norm` spelled a
  variant, as long as the spelling stays within 100 bases and ten calls.
- A near miss (a different allele or position) is still a miss: vcq cannot
  tell a caller error from a control error without the reads, so it shows
  the nearby calls and leaves the judgement to the user.
- Multi-allelic records are still skipped by the scan; split them first.
