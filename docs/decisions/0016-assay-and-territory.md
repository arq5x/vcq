# 0016: Assay and territory (exome and genome)

Date: 2026-11-25. Status: accepted. Extends 0005.

## Context

Every per-Mb rate was divided by contig length. On an exome the callable
territory is about 2% of that, so false-positive rates and calls per Mb
came out diluted about 50 times, and every reference density (bundles,
gnomAD projection) was on the wrong scale. The 2,924-sample exome cohort
in 0014 showed it.

## Decision

- **`--assay genome|exome`** (default `genome`; API `assay=`). The run holds
  a `Territory`: the assay, the analysed spans, `autosome_mb` and `x_mb`
  (`vcq.scan.territory`). Every per-Mb denominator comes from it.
- **Exome needs a capture BED** (`--targets`, API `targets=`), rejected with
  `genome`. Intervals are padded by `--padding` (default 50 bp) before
  merging, clipped to the contig, and kept only on analysed contigs (0015).
  `chr` prefixes are ignored. Header, CRLF, extra-column and unsorted lines
  are tolerated; counts of what was dropped go in `meta.territory`.
- **Records outside the padded targets** are counted (`meta.n_off_target`)
  and not scanned. Positive controls outside the targets are reported
  separately (`n_outside_targets`, status "outside targets"), not as
  misses; `recall_including_outside` gives the other reading.
- **Sampled modes (`quick`, `sketch`) are genome-only.** With `--assay
  exome` they are a usage error naming `--mode full`.
- **Bundles** record the assay and a fingerprint of the full (unrestricted)
  BED and are matched on it. Denominators cover only the contigs run, so
  `--chroms` keeps matching. Older bundles load as genome bundles with no
  fingerprint. Empirical bundle version 2, gnomAD 3. JSON schema 5.
- **Warnings.** An exome run warns when more than 10% of records fall
  outside the targets (`OFF_TARGET_WARN`). A genome run warns that the data
  look like an exome when 1-kb bin occupancy is below 25%
  (`EXOME_OCCUPANCY`), with at least 5,000 sites (`MIN_ASSAY_SITES`) so
  tiny inputs never trigger it. `meta.kb_occupancy` is reported for genome
  runs only; over target kb it would exceed 1, so an exome run reports `None`.

## Why these values

Measured on the 2,924-sample exome (Agilent SureSelect V7 targets, chr1 and
chr17): the targets hold 91.0% of records with no padding, 98.0% within
50 bp and 98.6% within 100 bp, so 50 bp takes nearly all of the gain.
Records occupy 6.8% of 1-kb bins, far under a whole genome, which makes
occupancy a usable exome detector. A 100-kb-bin rule was dropped: the top
5% of 100-kb bins hold only 32% of records, so it does not separate the
assays.

## Consequences

- Genome results are unchanged.
- Per-Mb rates on an exome are per target Mb, so they are not comparable
  with genome rates except through the territory.
- Known limitation: in sampled genome modes the chromosome and per-sample
  expectation tables still use whole-contig lengths while rates use the
  sampled windows. Kept so genome numbers do not move; a follow-up.
- Strata (for example coding versus flanking bases) remain open.
