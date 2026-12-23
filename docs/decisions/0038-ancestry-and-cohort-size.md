# 0038: Sharing in mixed cohorts, and rates that depend on cohort size

Date: 2026-12-23. Status: proposed (draft for the owner's review; nothing
is implemented).

## Context

Found on chr22 of the 3,202-sample 1000 Genomes callset, `PASS` variants
(`manuscript/results.md`; there is no truth set).

1. **`sharing` recall sits at 100% in mixed-ancestry cohorts** (3,202 and
   640 samples) and at 93 to 97% in each superpopulation alone. The chance
   of sharing not by descent is subtracted with the allele's frequency in
   the whole cohort, too low for an allele concentrated in one ancestry.
2. **False calls per Mb depend on cohort size.** The model-free methods see
   errors among singletons only, and a smaller cohort has more singletons.
   `transmission` gives 0.31 per Mb with 3,202 samples and 0.73 with 640,
   while the false share of singletons barely moves (4.9% and 5.7%).
3. **The `transmission` baseline may not suit rare variants.** Singletons
   reach the child 47.2% of the time, common variants 49.4%, and the
   difference is read as false calls. But alleles carried by 26 to 60 of
   2,573 unrelated people also transmit at 47.5%. Either about 4% of calls
   are false at every rare frequency, or genotypes of rare alleles are
   missed more often in children than those of common ones, or the common
   rate is raised by hets missed in the "hom-ref" parent. The last two
   would make most of the estimate an artifact: against the 26 to 60
   carrier alleles, 0.7% of singletons look false, not 4.4%.

## Decision (proposed)

**A. `sharing` subtracts the background with the partner's own ancestry
group's frequency.** Groups are those of the ancestry projection, with at
least 10 samples, as for outlier flags; otherwise the whole cohort, as now,
with a note when the cohort is mixed.

**B. `sharing` measures recall at alleles carried by 5 to 20% of the
samples outside the family**, not 1 carrier to 20%. With A, recall there is
97.4 to 98.2% in all seven cohorts (3 Mb, parent-child pairs). Using only
very rare alleles (1 to 5 carriers) was considered and rejected: recall
there falls as low as 88%, which would hide false calls.

**C. The report says that a false-call rate counts calls false in one
person of this cohort**, cannot be compared between cohorts of different
sizes, and shows the false share of singletons beside it.

**D. A rate at a fixed cohort size, once question 1 below is settled.** An
allele carried by `k` of `N` unrelated samples is a given carrier's
singleton in a random subset of `n` with probability
`C(N-k, n-1) / C(N-1, n-1)`. Weighting parents by that keeps every trio and
needs only counts by carrier number, which add across contigs. It works on
real data: the full cohort predicts 0.68 (0.54 to 0.84) for the 522
unrelated samples of the mixed cohort, where 0.72 (0.33 to 1.07) is
measured, and 17.6 singletons per Mb against 17.4 (`fixed_size.py`). It
corrects for size, not for ancestry makeup.

## Questions to settle first

1. **What should singletons be compared with?** Proposed test: simulate
   cohorts with known false calls and with recall that depends on allele
   frequency, and see which baseline recovers the truth. `sharing`, and so
   B, has the same question. Until then, read `transmission` as an upper
   estimate on this callset.
2. **What size should D use?** 100 unrelated samples would cover most
   cohorts. It should wait for question 1, because at that size any error
   in the baseline is multiplied by many more singletons (1.76 per Mb).
3. **Should bases that are N leave the denominator?** The main region of
   chr22 is 42.2 Mb, of which 11.4 Mb is N in GRCh38, so every per-Mb rate
   of the pilot is too low by a factor of 1.37. Calls per sample are not
   affected. The other chromosomes have not been measured. This belongs
   with accessible-base denominators, now deferred.

## Consequences

- A and B change `sharing` in mixed cohorts, and B in every cohort. The
  recovery tests, `docs/estimators/sharing.md` and
  `benchmarks/validate_simulation.py` must be rerun, and the simulator
  needs a mixed-ancestry cohort to test A.
- A adds per-group allele counts to the sharing counters. They stay sums.
- They will not make the two methods agree: within one superpopulation
  `sharing` already reads below `transmission`.
- C adds text to the report. D adds counters and JSON fields, so a schema
  bump.
