# titv: transition/transversion mixture

## What it estimates

False-positive calls per sample per Mb (`fp_per_mb`; Mb of the run's territory, so target Mb on an exome, decision 0016), through the fraction
of singleton SNVs that look like random errors.

## Assumption

Real singletons have the same transition fraction as the cohort's common
variants. Random errors are transitions one time in three (a Ti/Tv of 0.5).

## Formula

With `p_s` and `p_c` the transition fractions of singleton and common SNVs:

    f = (p_c - p_s) / (p_c - 1/3)

The estimate is `f` times singletons per founder per Mb. The interval comes
from the binomial variance of both fractions.

## When it fails

- A callset that has lost its singletons (the missing-singletons flag,
  `meta.singletons`, decision 0018): still runs, and its estimates carry a
  caveat in their note (decision 0019).
- Some artifacts are themselves transitions (cytosine deamination), which
  hides them.
- The real transition fraction varies with context (CpG sites, coding
  sequence) and slightly with frequency. Until strata exist, a callset
  enriched for one context can bias `p_c`.
- Says nothing about indels.
- Counts singleton errors only; recurrent artifacts are missed.
