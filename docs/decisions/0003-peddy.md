# 0003: Use peddy for relatedness when a pedigree is supplied

Date: 2026-11-23. Status: superseded by 0014 (vcq computes relatedness itself).

## Decision

The pedigree is optional. When one is supplied for human data, vcq calls
peddy as a library to compute relatedness and to check the pedigree and
reported sex. Pairs whose observed relatedness contradicts the pedigree
are flagged and excluded from pedigree-based estimators.

## Why

peddy already does this well, is built on cyvcf2, and is maintained by the
same lab. Reimplementing it would add code to maintain for no gain.

## State in the prototype

`scan/sketch.py:peddy_check` runs peddy and `apply_check` drops contradicted
trios before the scan; the outcome is in `RunResult.pedigree_check`. How
peddy reads the VCF, and the contradiction rules, are in
0007-peddy-reads-the-vcf.md. peddy's site lists are specific to human
builds, so the simulated test data skips the check and the logic is tested
with peddy's output mocked; it has not yet run on real data.
