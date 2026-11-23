# 0006: Variant class is the first axis of the per-stratum design

Date: 2026-11-23. Status: accepted (groundwork; estimators not yet split).

## Decision

Each biallelic site has a variant class: `snv`, `ins`, `del`, or `mnv`,
computed from allele lengths by `scan.counters.variant_class(ref, alt)` with
no left-alignment or trimming. `Counters.class_sites` counts sites per class
additively (merged in `Counters.merge`, checked by the additivity property
test), and the counts appear in `report.json` under `meta.class_sites`.

This is the first concrete member of the stratum axis from the design
(variant class, allele-frequency bin, genomic context). The per-sample
counters and the estimators are not yet split by it.

## Why

Running on real data showed indels present and silently mixed into
SNV-oriented statistics: a trio with 1,326 indels contributed them to the
allele-fraction, singleton, and transmission counters. The design calls for
indels as their own stratum, estimated separately, rather than excluded.
Establishing the classification and an additive per-class count first lets
the report show class composition and gives later work a tested vocabulary,
without the risk of rewiring every estimator at once.

## Consequences

- `variant_class` is length-based and representation-sensitive: an
  unnormalized indel and its left-aligned form may differ, and an MNV is one
  record rather than its constituent substitutions. Normalization is a
  separate concern (and multi-allelic records are still skipped upstream).
- Estimators still pool SNVs and indels together where they do not gate on
  `is_snv` (allele fraction, singleton counts, transmission). The next step
  is a `(sample, class)` axis on the per-sample counters and one estimate per
  class, which is the bulk of roadmap item 3 and a `SCORE_VERSION` change.
- `Ti/Tv` already gates on `is_snv`, so it is unaffected.
