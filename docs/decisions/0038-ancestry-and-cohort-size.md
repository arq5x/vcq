# 0038: Sharing in mixed cohorts, and rates that depend on cohort size

Date: 2026-12-23. Status: accepted (project owner, 2026-12-23), with
500 unrelated samples for D. All of A to E are implemented (JSON schemas 23 and 25).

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
3. **The `transmission` baseline was questioned, and holds.** Singletons
   reach the child 47.2% of the time, but so do alleles dozens of people
   carry (47.5%), against 49.4% for common ones. The parents' reads and a
   simulation (`manuscript/results.md`) show that most of the singletons'
   shortfall is in the parent's call: 71% of it comes from parents with
   under 40% of reads carrying the allele, and balanced singletons transmit
   within about 1% of common alleles. The rarer class matched because 11%
   of its records are poorly covered.

## Decision (proposed)

**A. `sharing` subtracts the background with the partner's own ancestry
group's frequency.** Groups are those of the ancestry projection, with at
least 10 samples, as for outlier flags; otherwise the whole cohort, as now,
with a note when the cohort is mixed.

**B. `sharing` measures recall at alleles carried by 5 to 20% of the
samples outside the family**, not 1 carrier to 20%. With A, recall there is
97.4 to 98.2% in all seven cohorts (3 Mb, parent-child pairs). As built, on
all of chr22 with every kind of pair, it is 95.5 to 97.9%. Using only
very rare alleles (1 to 5 carriers) was considered and rejected: recall
there falls as low as 88%, which would hide false calls.

**C. The report says that a false-call rate counts calls false in one
person of this cohort**, cannot be compared between cohorts of different
sizes, and shows the false share of singletons beside it.

**D. A rate at a fixed cohort size of 500 unrelated samples.** An
allele carried by `k` of `N` unrelated samples is a given carrier's
singleton in a random subset of `n` with probability
`C(N-k, n-1) / C(N-1, n-1)`. Weighting parents by that keeps every trio and
needs only counts by carrier number, which add across contigs. It works on
real data: the full cohort predicts 0.68 (0.54 to 0.84) for the 522
unrelated samples of the mixed cohort, where 0.72 (0.33 to 1.07) is
measured, and 17.6 singletons per Mb against 17.4 (`fixed_size.py`). It
corrects for size, not for ancestry makeup.

**E. `transmission` keeps common alleles as its baseline**, and its details
add transmission by the parent's allele fraction where the VCF has read
depths. That is what tells the two readings apart: a shortfall at every
fraction means missed genotypes, one at low fractions means false calls. If
rare alleles are missed more often than common ones, the estimate reads high
(simulated: 4.3% where the truth is 0).

## Questions left

D is not reported for cohorts under 500 unrelated samples. 100 would cover
more cohorts, but at that size most "singletons" are alleles many people
carry, which include poorly covered sites.

1. **Should D and `transmission` require a minimum depth?** Asking 15 reads
   of all three people hardly changed singletons (2% dropped) and changed
   the 6 to 60 class a lot. It would leave errors at thinly covered sites
   uncounted, so the default would stay as it is.
2. **Should bases that are N leave the denominator?** The main region of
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
  bump. E adds counters by allele fraction, and JSON fields.
