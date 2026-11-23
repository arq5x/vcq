# 0003: Use peddy for relatedness when a pedigree is supplied

Date: 2026-11-23. Status: accepted, not yet implemented.

## Decision

The pedigree is optional. When one is supplied for human data, vcq calls
peddy as a library to compute relatedness and to check the pedigree and
reported sex. Pairs whose observed relatedness contradicts the pedigree
are flagged and excluded from pedigree-based estimators.

## Why

peddy already does this well, is built on cyvcf2, and is maintained by the
same lab. Reimplementing it would add code to maintain for no gain.

## State in the prototype

`scan/sketch.py:peddy_check` is a stub that returns `None`. The pedigree is
read and trusted as given. peddy's site lists are specific to human
builds, so the simulated test data cannot exercise it; test this on real
data.
