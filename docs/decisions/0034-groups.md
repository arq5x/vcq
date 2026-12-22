# 0034: Results by group of samples, and variant spectra

Date: 2026-12-21. Status: accepted (project owner).

## Context

Cohorts are sequenced in batches, at several centres, from people of
several generations. Quality can differ between them, and vcq reported
only the cohort's numbers and each sample's. On the 980-sample WGS
pedigree callset a side analysis (docs/validation.md) found transmission
error three times higher in WashU-sequenced carriers than CIDR, and a
2025 batch with an excess of untransmitted C>A changes and indels, a
DNA-damage signature that allele balance cannot see because the false
calls are balanced. Finding that took scripts outside vcq.

## Decision

- `vcq run --groups FILE` (and `vcq.run(groups=...)`) takes a TSV with a
  `sample` column (any case, `#` allowed) and any number of other
  columns. Each column is one way of grouping the samples; each value
  names a group. Empty, `NA`, `N/A`, `.`, `none` and `null` leave a sample
  out of that column. Samples the file lists that the VCF lacks are
  counted, not an error; a sample listed twice is.
- The JSON gains `groups` (schema 20): the cohort row, always, and with a
  file one entry per column and group. A group reports its size, its
  members of the unrelated set, medians of six per-sample metrics,
  singletons per unrelated member per Mb, and three estimates in false
  calls per sample per Mb with intervals:
  - allele balance and Ti/Tv over the singletons of the group's unrelated
    members (the cohort's real and error allele-fraction shapes, and Ti/Tv's
    reference fraction, are reused);
  - transmission over the singletons a parent in the group carries
    (decision 0033), by the het parent's group, bootstrapped over parents;
  - transmission error by spectrum class.
  The cohort row repeats the run's own estimates. `groups.tsv` is written
  beside the report.
- Estimators built on the whole cohort's frequency spectrum (spectrum,
  rarefaction, sharing) and positive controls are not split: a group's
  spectrum is not a sample of the cohort's population, and controls are
  few.
- Variant spectra: the scan counts, per sample, every autosomal
  non-reference genotype and every singleton of the unrelated set into
  nine classes, the six pyrimidine-centred substitutions, insertions,
  deletions and other (`Counters.spectrum_calls`, `spectrum_single`), and
  transmission by het parent and class (`Counters.tx_parent`, shape
  `(trios, 2, 9, 4)`). All are sums (rule 2); the property tests check
  that they add up to the existing counts.
- The report gains a Groups tab: estimates by group, a metrics table,
  the cohort's spectrum (all calls and singletons), each group's spectrum
  as log2 of its share over the cohort's, and transmission error by class
  and group. Without a file the tab shows the cohort alone.

## Consequences

- Groups say where errors are, not why: groupings that overlap (on the
  pedigree callset, generation 1 is entirely WashU) cannot be separated.
- Group estimates are not headline numbers and are not judged by
  `vcq.agreement`.
- A 2025-sized batch of 14 carriers has wide intervals; spectra by class
  need tens of thousands of singletons to be stable.
