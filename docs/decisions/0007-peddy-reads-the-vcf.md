# 0007: peddy reads the VCF itself

Date: 2026-11-23. Status: superseded by 0014; rule 1 (single reader) holds again.

## Decision

`scan/sketch.py:peddy_check` hands peddy the VCF path. peddy opens it with
cyvcf2 for its relatedness (`Ped.ped_check`) and sex check
(`Ped.sex_check`). No vcq module other than `scan/reader.py` imports cyvcf2;
the exception is that a library vcq calls reads the file on its own.

Contradictions are decided by vcq, not by peddy, in pure functions
(`judge_pairs`, `judge_sex`, `apply_check`) that take plain rows, so they are
tested with peddy's output mocked. A pair contradicts the pedigree when peddy
saw at least 500 sites for it and it has a parent error, is a duplicate, or
its relatedness is more than 0.17 from the pedigree's expectation (peddy's
own threshold). A trio is dropped before the scan when the child contradicts
either listed parent. A known pedigree sex that contradicts peddy's call is
reset to unknown and re-inferred by vcq.

The check is skipped, never raised, when there is no pedigree, peddy is not
installed, the build is not GRCh37/GRCh38 (peddy's site lists are human
only), too few of peddy's sites are present, or peddy fails. The outcome is
recorded in `RunResult.pedigree_check` (JSON schema version 2).

## Why

Routing peddy through `Site` records would mean reimplementing its site
sampling and IBS computation, which is what 0003 decided against. peddy's
reads are a separate, bounded sketch pass over about 25,000 known sites; they
do not feed `Counters`, so the guarantees of 0001 and 0002 (estimators never
see a VCF; counters are sums) still hold.

## Consequences

- A second reader touches the file. A VCF that cyvcf2 can read through
  `reader.py` but peddy cannot (sample subsetting, missing index) yields a
  skipped check with peddy's error as the reason, not a failed run.
- Excluding trios changes `meta.n_trios`; `meta.n_trios_listed` keeps the
  count from the PED file.
- Founders are not changed by the check, and cryptic relatives among
  founders are reported but not removed from the frequency classes. Both
  are candidates for a later decision once real data shows how often it
  matters.
