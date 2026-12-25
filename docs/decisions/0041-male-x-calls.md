# 0041: Use male X calls only where they can show an error

Date: 2026-12-24. Status: accepted (project owner, 2026-12-24) and implemented
(JSON schema 27).

## Context

Two estimators take a male's heterozygous X call to be an error: `hemizygous`
counts them, and `allele_fraction` learns the error shape from them once there
are 200. An all-male cohort experiment with two sex-balanced controls
(`manuscript/results.md`, experiment 1) showed three ways this goes wrong.

1. A few women have so few X hets that they read as male. vcq reset their
   recorded sex and then counted their real hets as errors. Four women made up
   the whole `hemizygous` estimate, and `allele_fraction` learned the shape of
   real hets and reported about 1e-35 false calls per Mb.
2. Where the caller writes no male X het, `hemizygous` read 0 (0 to 0), which
   looks like a perfect callset.
3. The all-male cohort was shown but nothing drew attention to it.

## Decision

**A. A sample whose X genotypes contradict its recorded sex is left out of
both.** `Pedigree.males` is the mask to use. The report still shows the sex
read from X, and the sex mismatch, as before.

**B. `hemizygous` is skipped when no male has a heterozygous X call.** The rule
looks at the calls, not at how many alleles are written. 1000 Genomes writes
males with one allele (`1`); the 980-sample family cohort writes two (`1/1`)
and still has no male X het, so a test for one allele would have missed it.

**C. A mixture share worth less than half a call is 0.** EM approaches zero
without reaching it. At exactly 0 the headline tags the estimate
`uninformative` and leaves it out of the range.

**D. A cohort of 20 or more with only one sex gets a note** in place of the sex
counts. It is still not a red flag (0029).

## Results on 1000 Genomes (1,598 people each, chr22 and 20 Mb of X)

False calls per Mb, before and after:

| | all males | balanced 1 | balanced 2 |
|---|---|---|---|
| samples left out by A | 0 | 4 | 7 |
| `allele_fraction` before | 0.10 (0.09 to 0.12) | 1e-35 | 4e-27 |
| `allele_fraction` after | 0.10 (0.09 to 0.12) | 0.08 (0.07 to 0.10) | 0.09 (0.07 to 0.10) |
| `hemizygous` before | 0 (0 to 0) | 0.047 (0 to 0.11) | 0.055 (0 to 0.12) |
| `hemizygous` after | skipped | skipped | skipped |
| headline range, per sample, before | 4.3 to 13 | 4e-34 to 12 | 2e-25 to 20 |
| headline range, per sample, after | 4.3 to 13 | 3.4 to 12 | 3.6 to 20 |

`transmission`, `sharing` and `titv` are identical. `spectrum` and
`rarefaction` do not read X and were not rerun. The methods still disagree by
more than their intervals allow in all three cohorts.

## Consequences

- A callset truly without male X hets is skipped as well. The two cases cannot
  be told apart from the calls.
- Without recorded sexes A has nothing to compare with, so problem 1 remains.
  Supplying a pedigree with sexes avoids it.
- A needs the sex check, which runs only when relatedness was checked (0014).
