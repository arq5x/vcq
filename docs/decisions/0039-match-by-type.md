# 0039: Singletons are compared with variants of their own type

Date: 2026-12-23. Status: accepted (project owner).

## Context

`transmission` and `sharing` read false calls from singletons (or
family-private calls) that relatives share less often than real variants
would. "Real variants" were all common variants pooled. On chr22 of the
3,202-sample 1000 Genomes callset (`manuscript/recall_gap.py`), recall at
alleles 5 to 10% of people carry is 100% for SNVs, 91% for indels and 90%
for alleles that share their position with another record (split
multi-allelic sites). The last are 24% of common informative variants but
6.5% of singletons. The pooled recall is then too low for singletons, which
hides false calls, most of all in `sharing`, whose baseline is the 5 to 20%
band.

## Decision

- Both estimators compute the baseline per type (`snv`, `indel`,
  `shared_position`; `counters.TX_CLASSES`) and compare the calls they test
  with the sharing expected from their own mix of types:
  `false share = 1 - shared / sum over types (recall of the type x r x calls)`.
- A type with fewer than 500 baseline observations uses the pooled baseline,
  since its own would be noise.
- The reported recall stays pooled over the variants each method measures.
  The details and the report add recall by type.
- `--groups` matches the same way. Merged input's `"unknown"` reading has no
  counts by type and stays pooled.

## Consequences

- `sharing` and `transmission` false-call estimates change where recall
  differs by type and singletons have another mix. A callset of SNVs only
  does not change.
- Recall still differs between the two methods, because they measure it at
  different frequencies.
- The sharing counters gain a type axis, and `tx_parent_type` is new; all
  are sums. JSON schema 24.
