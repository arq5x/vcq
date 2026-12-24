# 0040: Scale gnomAD's expected number of sites to the chromosomes scanned

Date: 2026-12-24. Status: accepted (project owner, 2026-12-24) and implemented
(JSON schema 26).

## Context

`spectrum` and `rarefaction` compare the observed number of variable sites
per Mb with a gnomAD density pooled over all autosomes. On a run of some
chromosomes (`--chroms`, or a one-chromosome VCF) that density is wrong.
gnomAD's own chr22 has 0.80 to 0.83 of the genome-wide non-reference calls
per person per Mb, by group. The shortfall is read as missed calls, and it
hides false ones.

Decision 0022 already gives the chromosome table a density per chromosome.
The bundle has no frequency grid per chromosome, so only the total can be
corrected, not the shape.

## Decision

**A. Multiply the expected density by one factor per ancestry mix:** gnomAD's
non-reference calls per person per Mb on the scanned autosomes (each weighted
by its scanned Mb), over the same for the genome (`sums["by_contig"]`, bundle
version 5 and later). Every autosome together gives 1.000 in every group, so
a whole-genome run does not change. A bundle without the sums gets a warning.

**B. Intervals of partial runs include the factor's own error.** The factor
comes mostly from common variants. The density of all PASS sites, mostly
rare, differs from it by a standard deviation of 4 to 5% over the 22
autosomes, and by 13% on chr21 (chr22: 0.79 of the genome-wide density).
As built, the relative error is `0.048 * sqrt(sum(w^2) * (1 - share))`, with
`w` each scanned chromosome's share of the scanned Mb and `share` the scanned
part of the genome. Over 4,000 random sets each of 1 to 21 chromosomes it
matches the difference seen for `nfe` (one chromosome: 4.7% predicted, 4.9%
seen; eight: 1.5% and 1.4%) and is up to 1.5 times too wide for `afr`.
`spectrum` draws it in every bootstrap replicate; `rarefaction` adds it to
its standard error.

**C. `rarefaction` gets the factor, but its false-call rate is not used in
the headline of a partial run** (see the evidence).

## Evidence from the prototype (chr22 `PASS`, unrelated people)

| group | people fitted | recall before | recall after | false calls per Mb before | after |
|---|---|---|---|---|---|
| AFR | 405 | 71% | 91% (73 to 100) | 0 | 0 (0 to 0.15) |
| EAS | 50 | 80% | 98% (84 to 100) | 0 | 2.1 (0.0 to 4.7) |
| EUR | 525 | 98% | 98% (98 to 98) | 0 | 0.35 (0 to 1.2) |
| SAS | 47 | 81% | 100% (87 to 100) | 0 | 0.66 (0 to 4.1) |

Relatives give recall of 95 to 99% and trios 0.7 to 1.1 false calls per Mb.

Errors added to the real spectra:

- **1 false call per person per Mb.** Before, the estimate stays at 0 in all
  four groups. After, it rises by 1.0 in EAS, EUR and SAS and by 0.2 in AFR,
  whose total is 5% below expected.
- **10% of calls removed.** After, recall falls by 8 to 11 points in AFR, EAS
  and SAS, and by 5 in EUR.
- **A factor wrong by 5% either way** moves recall by up to 9 points (AFR 84
  to 99%) and false calls by up to 1.6 per Mb (SAS 0 to 2.2).

`rarefaction` recall goes from 68 to 70% to 100%, but its false calls go from
0 to 0 (AFR), 2.6 (EUR), 9.0 (EAS) and 9.1 (SAS), with intervals from 0 to as
much as 41. It is too imprecise on one chromosome to be useful.

## Limits

- One chromosome, no truth set, and gnomAD contains these samples.
- The intervals above leave the factor's error out. `manuscript/results.md`
  has the runs as built.
- Other genome-wide expectations have the same fault and are not covered:
  expected het and hom-alt per sample, and the novelty expectation. The main
  slice's expected calls in the difficult-region table are now scaled.
- Empirical bundles have no density per chromosome and are not scaled.
- A frequency grid per chromosome would correct shape as well, but needs a new
  bundle version and a rebuild.
