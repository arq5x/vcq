# 0037: A window that lost every record is dropout, not a gap

Date: 2026-12-22. Status: accepted 2026-12-23 (found while planning the manuscript's
region-exclusion experiment).

## Context

The window table held only windows with at least one record. A region
removed completely from a VCF therefore vanished from the table, the
report's genome view and `regions.bed`, unflagged, while a region that lost
70% of its calls was flagged. On simulated data, cutting 300 kb out of a
chromosome left three windows missing and no flag.

## Decision

- When gnomAD's per-window expectation is in use (decision 0023), an
  autosomal window with no record is listed with zero calls, ratio 0 and
  flag `dropout`, if gnomAD expects at least one non-reference call per
  person there and the chromosome has records in some other window.
- Windows with fewer than 5,000 main (or target) bases stay left out.
- Without that expectation nothing changes: a lost region cannot be told
  from an assembly gap. The same holds for sampled runs.

## Consequences

- `windows` rows can have `sites` 0. No schema field changes and no
  estimate changes.
- A chromosome with no record at all is not listed, so that a
  one-chromosome VCF does not report 21 lost chromosomes.
