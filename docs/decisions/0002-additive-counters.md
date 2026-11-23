# 0002: Counters are sums

Date: 2026-11-23. Status: accepted.

## Decision

Every field of `Counters` is an additive count. Two `Counters` from
disjoint parts of a VCF merge by addition into the counters of the whole.

## Why

- The scan parallelizes by contig (later by region) with a trivial merge.
- Memory does not grow with the number of sites.
- Parallel and serial results are identical, which is easy to test.

## Consequences

- Statistics that are not sums (medians, per-site lists) are derived from
  histograms, which are sums.
- The block jackknife uses per-window histograms that already exist.
- `tests/property/test_counters.py` must cover every new field.
