# Pilot results (provisional)

NYGC callset, chr22, 3,202 samples, 601 usable trios, 42.2 Mb outside
difficult regions. Run 2026-12-22 at commit e3fe1f0 with `pilot.py`; about
18 minutes a run. gnomAD contains these samples (see README.md).

**Every per-Mb rate from vcq below is too low by a factor of 1.37:** 11.4 of
the 42.2 Mb are N in GRCh38. Comparisons between runs are not affected.

## Experiment 0: all variants against PASS only

| | all | PASS |
|---|---|---|
| calls per sample per Mb | 1,451 | 1,417 |
| singletons per sample per Mb | 6.66 | 6.23 |
| false calls per Mb, `transmission` | 0.354 (0.287 to 0.421) | 0.306 (0.241 to 0.370) |
| false calls per Mb, `sharing` | 0.116 (0.050 to 0.174) | 0.311 (0.260 to 0.361) |
| false calls per Mb, `allele_fraction` | 0.000 | 0.009 (0.003 to 0.018) |
| false calls per Mb, `titv`, `spectrum` | 0 | 0 |
| recall, `transmission` | 98.2% (97.7 to 98.6) | 98.7% (98.2 to 99.1) |
| recall, `sharing` | 97.3% (96.6 to 98.1) | 100% (at its limit) |
| sites against gnomAD's expectation | 0.90 | 0.84 |

The prediction (false calls fall, recall falls slightly) held only in part.
`transmission` fell within its interval, `sharing` rose, and recall rose:
vcq's recall is measured at sites the callset contains, so removing a site
altogether does not count as a miss. The site count does show it.

## Why the difference is small

`filtered_transmission.py`, 17 Mb of chr22, no vcq estimator. Share of
parents' singletons reaching the child:

| | SNVs | indels |
|---|---|---|
| PASS | 0.464 (n = 131,604) | 0.470 (n = 9,250) |
| failed the filter | 0.359 (n = 2,776) | 0.395 (n = 6,180) |

Relative to PASS, about 23% (SNVs) and 16% (indels) of the failed
singletons look false; the rest are real. All against PASS is therefore a
weak contrast outside difficult regions.

## Open

- `transmission` finds about 5% of PASS singletons false; `titv` and
  `allele_fraction` find almost none. The excess that is not inherited has
  a low allele fraction (mostly 0.1 to 0.4) and is 58% transitions, between
  random errors (33%) and inherited singletons (69%). That fits a mix of
  errors and real mutations acquired in the cell lines the DNA came from.
- `allele_fraction` misses that low-fraction excess. It used an assumed
  error shape, because there was no chrX to learn one from.

## One ancestry at a time (PASS)

`one_ancestry.sh`: each superpopulation alone, and MIXED, whole families
drawn at random from all five, as the control for cohort size.

| cohort | samples | trios | recall, `sharing` | false per Mb, `sharing` | false per Mb, `transmission` | false share of singletons, `transmission` | singletons per Mb |
|---|---|---|---|---|---|---|---|
| all | 3,202 | 601 | 100% (at its limit) | 0.31 (0.26 to 0.36) | 0.31 (0.24 to 0.37) | 4.9% | 6.23 |
| MIXED | 640 | 115 | 100% (at its limit) | 0.59 (0.34 to 0.83) | 0.73 (0.48 to 0.99) | 5.7% | 12.93 |
| AFR | 893 | 201 | 96.6% | 0.30 (0.19 to 0.41) | 0.84 (0.65 to 1.07) | 9.7% | 8.65 |
| AMR | 490 | 137 | 95.5% | 0.00 (0.00 to 0.05) | 0.22 (0.00 to 0.72) | 1.8% | 11.99 |
| EAS | 585 | 72 | 94.8% | 0.13 (0.00 to 0.34) | 0.80 (0.49 to 1.08) | 9.0% | 8.83 |
| EUR | 633 | 107 | 93.4% | 0.44 (0.20 to 0.67) | 1.07 (0.71 to 1.41) | 13.6% | 7.82 |
| SAS | 601 | 84 | 94.3% | 0.06 (0.00 to 0.22) | 0.71 (0.51 to 0.91) | 7.9% | 9.00 |

**Mixed ancestry breaks the recall of `sharing`.** It is at its limit in
both mixed cohorts and below it in all five single ones, so cohort size is
not the cause. `sharing_background.py` (3 Mb, parent-child pairs) shows how:
the chance of sharing not by descent is subtracted with the whole cohort's
allele frequency. Recall is 102% that way and 97.2% with the frequency in
the pair's own superpopulation; for AFR pairs, 105% and 98.1%.

**It is not the only problem.** In single-ancestry cohorts `sharing` reads
below `transmission`, clearly so in AFR, EAS, EUR and SAS. Their agreement
on the full PASS cohort is therefore probably a coincidence. Its recall (93
to 97%) is also below that of `transmission` (98 to 99%), and a recall that
reads low hides false calls. Its "rare" sites are assumed real, but without
the filter, alleles with 33 to 160 carriers outside the family give 76 to
85% recall in the non-AFR groups, so some are repeated errors or poorly
called sites.

**The false-call rate depends on cohort size.** `transmission` counts false
calls among singletons only. MIXED has twice the singletons per Mb of the
full cohort with about the same false share, so its rate is 2.4 times as
high for the same calls. `cohort_size.py` (20 Mb) splits MIXED singletons by
how many unrelated people in the rest of the full cohort carry the allele:

| carriers elsewhere | informative | reach the child |
|---|---|---|
| 0 | 32,895 | 0.474 (+-0.005) |
| 1 | 10,788 | 0.480 (+-0.009) |
| 2 to 5 | 15,727 | 0.467 (+-0.008) |
| 6 to 20 | 7,479 | 0.495 (+-0.011) |

Common variants: 0.496. Alleles seen in 1 to 5 other people fall short about
as much as those seen in none. Rates from cohorts of different sizes cannot
be compared directly.

## Is the shortfall really false calls?

Perhaps mostly not. `fixed_size.py` (full PASS cohort, the same 20 Mb, 602
trios, 2,573 unrelated samples) gives transmission by carrier count:

| carriers | reach the child |
|---|---|
| 1 | 0.472 (0.466 to 0.478) |
| 2 | 0.483 (0.475 to 0.491) |
| 3 to 5 | 0.476 (0.468 to 0.483) |
| 6 to 10 | 0.470 (0.463 to 0.476) |
| 11 to 25 | 0.472 (0.466 to 0.478) |
| 26 to 60 | 0.475 (0.470 to 0.480) |
| 61 to 150 | 0.477 (0.472 to 0.482) |
| 151 to 600 | 0.486 (0.482 to 0.489) |
| vcq's common class | 0.494 |

Singletons transmit like alleles dozens of people carry, which suggested
that the shortfall was a problem with the common baseline. Two checks say it
mostly is not.

**The parents' reads** (`shortfall_reads.py`, 15 or more reads in all three
people). Share reaching the child, by the share of the parent's reads that
carry the allele:

| parent's allele fraction | share of singletons | singletons | 6 to 60 carriers | 258 or more |
|---|---|---|---|---|
| under 0.2 | 1.0% | 0.072 | 0.065 | 0.364 |
| 0.2 to 0.3 | 2.8% | 0.225 | 0.405 | 0.481 |
| 0.3 to 0.4 | 11.4% | 0.447 | 0.494 | 0.496 |
| 0.4 to 0.5 | 33.8% | 0.482 | 0.500 | 0.497 |
| 0.5 to 0.6 | 38.1% | 0.493 | 0.502 | 0.498 |
| 0.6 and over | 12.9% | 0.493 | 0.502 | 0.502 |
| all | | 0.472 | 0.490 | 0.497 |

- Genotypes missed in children would lower every row alike. Instead 71% of
  the singletons' shortfall is in parents with under 0.4, and balanced
  singletons transmit within about 1% of common alleles. So most of the
  shortfall is in the parent's call: a false call, or a mutation present in
  only some of the cells sequenced.
- With 15 reads the 6 to 60 class rises from 0.474 to 0.490. The 11% of its
  records dropped transmit at 0.34; only 2% of singletons are dropped. The
  match between the classes came from poorly covered sites.
- Against common alleles 5.0% of singletons look false, against 6 to 60
  carriers 3.7%. vcq's 4.9% on the full cohort is therefore about right, not
  an artifact.
- Singletons at 0.3 to 0.5 fall short where shared alleles do not. New
  mutations in one person's cells would do that. Not shown.
- The child's own reads cannot help: this callset records no reads with the
  allele in people called hom-ref.

**Simulation** (`simulate_baseline.py`, 32 cohorts of 600 trios; it tests
the formula, not vcq's code). Percent of singletons called false:

| simulated | truth | against common | against 2 to 60 carriers |
|---|---|---|---|
| 1.5% of hets missed | 0 | 0.4 +-0.8 | 0.0 +-0.8 |
| 5% missed | 0 | 1.8 +-0.7 | 0.4 +-0.8 |
| 4% false singletons, 1.5% missed | 3.9 | 3.4 +-0.7 | 2.9 +-0.7 |
| rare missed more (5% against 1.5%) | 0 | **4.3** +-0.7 | 0.4 +-0.8 |
| 4% false singletons, rare missed more | 3.8 | **6.9** +-0.6 | 3.1 +-0.6 |
| 4% false at every rare frequency | 4.0 | 3.5 +-0.8 | **-0.9** +-0.8 |

Each baseline fails in one case: common alleles when rare ones are missed
more often, rarer alleles when errors recur. The reads say this callset is
nearer the second case, so common alleles are the better baseline here.

## `sharing` after decision 0038 (PASS, all of chr22)

Same callsets, chance sharing from the partner's own ancestry group, recall
at variants carried by 5 to 20% of the people outside the family. No other
estimate changed.

| cohort | recall before | recall after | false per Mb before | false per Mb after | false per Mb, `transmission` |
|---|---|---|---|---|---|
| all | 100% (at its limit) | 97.5% (97.0 to 98.1) | 0.31 | 0.08 (0.03 to 0.13) | 0.31 |
| MIXED | 100% (at its limit) | 97.4% (96.5 to 98.3) | 0.59 | 0.11 (0.00 to 0.37) | 0.73 |
| AFR | 96.6% | 97.9% (97.3 to 98.5) | 0.30 | 0.39 (0.28 to 0.50) | 0.84 |
| AMR | 95.4% | 96.7% (95.7 to 97.8) | 0.00 | 0.02 (0.00 to 0.23) | 0.22 |
| EAS | 94.8% | 97.5% (93.0 to 100) | 0.13 | 0.37 (0.15 to 0.54) | 0.80 |
| EUR | 93.4% | 95.5% (94.3 to 96.5) | 0.44 | 0.63 (0.38 to 0.85) | 1.07 |
| SAS | 94.3% | 96.5% (95.0 to 97.7) | 0.06 | 0.28 (0.12 to 0.45) | 0.71 |

Recall is no longer at its limit in either mixed cohort. The estimate stays
below `transmission` in all seven, and in the mixed cohorts the gap is wider
than before, because the old agreement came from the overstated recall. Its
recall is also 1 to 3 points below that of `transmission`, which lowers its
false-call rate. The next section says why.

## Why the two recalls differ

`recall_gap.py` measures both on the same variants (full PASS cohort, 20 Mb,
parent-child pairs of the trios). Recall in percent:

| carried by | type | share of band | `transmission` | `sharing`, parent to child | `sharing`, child to parent |
|---|---|---|---|---|---|
| 5 to 10% | SNV | 65% | 99.9 | 100.8 | 99.7 |
| | indel | 8% | 90.8 | 92.0 | 91.5 |
| | shares a position | 28% | 90.3 | 91.3 | 89.3 |
| | all | | 96.6 | 97.5 | 96.2 |
| 10 to 20% | SNV | 65% | 99.3 | 100.5 | 100.2 |
| | indel | 6% | 95.7 | 97.1 | 97.0 |
| | shares a position | 28% | 94.6 | 95.4 | 94.2 |
| | all | | 97.8 | 98.9 | 98.3 |
| 20 to 40% | all | | 98.6 | 99.7 | 99.5 |
| 40% and over | all | | 100.0 | 100.4 | 100.5 |

On the same variants the methods agree within about a point. They differ
because 68% of `transmission`'s variants are carried by over 20% of people,
where recall is higher, while `sharing` uses 5 to 20%. The loss there is
nearly all in indels and in alleles that share a position with another
record (split multi-allelic sites).

**Consequence: singletons are compared with the wrong mix.** Alleles sharing
a position are 24% of common informative variants and 6.5% of singletons;
SNVs are 69% and 90%. A pooled recall is therefore too low for singletons,
which hides false calls. Matching by type:

- `transmission`, from its reported classes: 0.33 false calls per Mb, not
  0.31 (all), and 0.78, not 0.73 (MIXED). A small change.
- `sharing`: roughly 0.23, not 0.08 (all). This is an estimate by hand,
  using the recalls above, capped at 100%, and the singletons' mix of types
  for family-private calls. It would be close to `transmission`, 0.33
  matched the same way. As built it is 0.18 (next section).

## After matching by type (decision 0039, PASS, all of chr22)

False calls per Mb:

| cohort | `sharing` before | `sharing` after | `transmission` before | `transmission` after |
|---|---|---|---|---|
| all | 0.08 | 0.18 (0.13 to 0.23) | 0.31 | 0.33 (0.26 to 0.39) |
| MIXED | 0.11 | 0.26 (0.00 to 0.52) | 0.73 | 0.77 (0.52 to 1.02) |
| AFR | 0.39 | 0.47 (0.36 to 0.58) | 0.84 | 0.87 (0.67 to 1.09) |
| AMR | 0.02 | 0.21 (0.02 to 0.42) | 0.22 | 0.25 (0.00 to 0.75) |
| EAS | 0.37 | 0.55 (0.33 to 0.71) | 0.80 | 0.82 (0.51 to 1.09) |
| EUR | 0.63 | 0.76 (0.52 to 0.98) | 1.07 | 1.08 (0.73 to 1.42) |
| SAS | 0.28 | 0.45 (0.30 to 0.62) | 0.71 | 0.73 (0.53 to 0.93) |

The gap narrows in every cohort, and `sharing` stays below `transmission` in
every one. The intervals are still apart in the full cohort and in AFR. The
mix of types was part of the reason, not all of it. `sharing` in the full
cohort rose to 0.18, less than the 0.23 worked out by hand from 20 Mb.

Recall from relatives by type, over the seven cohorts: SNVs 98.2 to 100.9%,
indels 92.6 to 95.0%, shared positions 88.5 to 92.9%.

A lead, not tested: `transmission` tests parents' calls only, `sharing`
those of parents and children. If children had fewer false calls than
parents, or fewer mutations acquired in their cell lines, `sharing` would
read lower. Most children were sequenced in the second round.

## Children have fewer false calls than parents

`parent_or_child.py`, variants nobody outside the trio carries (full PASS
cohort, 20 Mb, 602 trios). A parent's real call reaches the child half the
time; a child's real call is in one of the parents.

| carrier | calls | false share, parents | calls | false share, children |
|---|---|---|---|---|
| all | 176,601 | 5.0% (3.7 to 6.3) | 87,029 | 2.9% (2.6 to 3.2) |
| under 30% of reads | 6,664 | 63% (60 to 66) | 2,572 | 54% (51 to 57) |
| 30 to 40% | 20,018 | 10.1% (8.2 to 12.1) | 9,671 | 5.4% (4.7 to 6.1) |
| 40 to 50% | 58,871 | 3.1% (1.7 to 4.4) | 29,537 | 1.1% (0.9 to 1.4) |
| 50 to 60% | 66,265 | 0.7% (-0.8 to 2.0) | 33,355 | 0.4% (0.2 to 0.6) |
| 60% and over | 22,741 | 0.6% (-1.1 to 2.4) | 11,010 | 0.2% (-0.1 to 0.4) |

- `transmission` tests parents only and `sharing` both, so they estimate
  different things. Averaging the two groups gives about 0.24 false calls per
  Mb, against 0.33 for `transmission` and 0.18 (0.13 to 0.23) for `sharing`:
  a little over half of the gap.
- The sequencing round does not look like the reason. Parents in the added
  round have 7.4% (3.0 to 11.6), not fewer than the 4.8% (3.5 to 6.1) of the
  first round. Nearly all children are in the added round, so children cannot
  be compared between rounds.
- A hypothesis, not tested: parents were older when sampled, and blood cells
  gather mutations with age, which a cell line can carry at a fraction below
  half. Those would be real mutations, not errors, and are not inherited.
- The child test has intervals about four times narrower, because it does not
  wait for a coin toss of inheritance. New germline mutations (about 0.3
  points here) count as false in it.

## The rate at 500 unrelated people (decision 0038, PASS, all of chr22)

False calls per Mb from `transmission`:

| cohort | unrelated | own size | at 500 | singletons per Mb, own | at 500 | false share at 500 |
|---|---|---|---|---|---|---|
| all | 2,573 | 0.33 (0.26 to 0.39) | 0.74 (0.63 to 0.85) | 6.23 | 13.33 | 5.6% |
| MIXED | 522 | 0.77 (0.52 to 1.02) | 0.79 (0.56 to 1.04) | 12.93 | 13.21 | 6.0% |
| AFR | 681 | 0.87 (0.67 to 1.09) | 1.02 (0.80 to 1.31) | 8.65 | 10.18 | 10.0% |
| EAS | 506 | 0.82 (0.51 to 1.09) | 0.82 (0.53 to 1.10) | 8.83 | 8.88 | 9.2% |
| EUR | 525 | 1.08 (0.73 to 1.42) | 1.11 (0.77 to 1.54) | 7.82 | 7.99 | 13.9% |
| SAS | 511 | 0.73 (0.53 to 0.93) | 0.74 (0.56 to 0.92) | 9.00 | 9.10 | 8.1% |
| AMR | 350 | 0.25 (0.00 to 0.75) | not given, under 500 | 11.99 | | |

The full cohort and MIXED, 2.4-fold apart at their own sizes, agree at 500:
each value is inside the other's interval, and singletons per Mb differ by
1%. The criterion was set before these runs finished. MIXED is part of the
full cohort, so this is a check of the size correction, not a replication.

## Experiment 4: removed regions (MIXED cohort, 640 people, chr22 PASS)

`remove_regions.sh`, read with `region_flags.py`; predictions were committed
first (6624ada). The table gives observed over expected calls at gnomAD PASS
variants. It was 0.94 to 1.00 in these windows before removal; below 0.6 is
flagged.

| region | everyone | half | a tenth |
|---|---|---|---|
| 0.25 Mb | 0.70, missed | 0.84, missed | 0.95, missed |
| 0.5 Mb | 0.50, **flagged** | 0.72, missed | 0.89, missed |
| 1 Mb across two windows | 0.59 and 0.49, **flagged** | 0.78 and 0.73, missed | 0.92 and 0.93, missed |
| 1 Mb | 0.00, **flagged** | 0.49, **flagged** | 0.89, missed |
| 2 Mb | 0.00, **flagged** | 0.48, **flagged** | 0.86 to 0.87, missed |
| 5 Mb | 0.00, **flagged** | 0.49, **flagged** | 0.88 to 0.90, missed |

- **As predicted** in every cell. No window outside the regions changed its
  flag or its ratio, in any condition.
- **The block had to be drawn.** A window with no calls had a bar of no
  height, so the plot looked like an assembly gap there although the title
  counted the windows. Each dropout window is now shaded up to 1.
- **100 kb windows** find all six regions when everyone lost them: all 99
  windows touching one are flagged, and none of the other 241 changes (2 are
  flagged before and after).
- **250 kb windows, the size planned, do not work.** gnomAD's expectation is
  kept in 100 kb bins, so vcq fell back to the median window without a
  warning, and removed regions vanished from the table instead of reading 0. vcq now
  warns about this before the scan.
- **Loss in a tenth of people is not visible by window.** The per-sample
  table flags all 64 people who lost all six regions (30% of their calls),
  but only 2 of the 64 for low call counts when they lost the 1 Mb region
  (3%). Given the batch in `--groups`, both are found (calls per Mb, q = 4e-38
  and 7e-5), but the report does not say where the loss is.
- **When half the people lost calls, the per-sample flags miss it too**
  (none flagged for low counts), because the loss moves the medians they are
  compared with.
- **Recall does not see a region that is gone.** With all six regions
  removed from everyone, `transmission` reads 99.2% (was 99.3%) and `sharing`
  97.3% (was 97.4%). The same holds for calls set to missing. False calls per
  Mb fall (`transmission` 0.77 to 0.65), because the lost bases stay in the
  denominator. Only the windows show the loss.

**Silent loss** (`halfref`: calls set to homozygous reference) does lower
recall, as predicted. Half the people lost 30% of their calls, so recall
should fall by about 15%. `sharing` falls from 97.4% to 84.1% (81.8 to 86.2)
and `transmission` only from 99.3% to 89.8% (86.4 to 93.1), while its
false-call rate rises from 0.77 to 1.39 with no false call added.

The cause is the other parent (`silent_loss.py`, 43 to 48 Mb). If that
parent's heterozygous call is lost, the site passes for one with a single
carrier parent, and the child inherits the allele from either: common
variants there transmit at 0.716 instead of 0.505. Singletons have no second
carrier, so they are compared with a baseline that is too high. The size of
this effect at ordinary error rates has not been measured.

Limits: one chromosome, one random choice of people, and one placement of
each region. The six regions share a file, so the per-sample results other
than the 1 Mb one are for losing all of them.

## Experiment 3: the AFR frequency spectrum (chr22 PASS)

`ancestry_spectrum.py`; predictions were committed first (45f6c97). Every
group is projected to 350 unrelated people, outside difficult regions. Misfit
is the difference in shape between observed and expected spectra, in
thousandths of a bit per site (0 is a perfect fit).

| group | sites per Mb | het per person per Mb | singleton share (95%) | misfit to `afr` | `eas` | `nfe` | `sas` |
|---|---|---|---|---|---|---|---|
| AFR | 13,578 | 1,129 | 31.8% (31.2 to 32.6) | **3.1** | 86.9 | 52.5 | 56.4 |
| AMR | 11,238 | 878 | 37.4% (36.6 to 38.2) | 26.1 | 26.1 | 34.6 | 9.1 |
| EAS | 8,862 | 793 | 41.1% (40.2 to 42.0) | 60.6 | **3.5** | 6.5 | 6.1 |
| EUR | 8,808 | 866 | 37.1% (36.2 to 38.0) | 32.8 | 18.5 | **2.7** | 12.5 |
| SAS | 9,909 | 882 | 38.3% (37.6 to 39.1) | 30.4 | 11.6 | 8.4 | **3.2** |

Bold is the group's own gnomAD group.

1. **Held.** AFR has 54% more variable sites than EUR and 30% more
   heterozygotes per person, and the lowest singleton share (the interval of
   every paired difference excludes 0).
2. **Held for AFR, EUR and SAS; not established for EAS.** AFR's misfit to
   `nfe` is 17 times its misfit to `afr` (difference 42 to 56). EAS fits
   `eas` best, but the intervals of its differences from `nfe` (-0.6 to 6.5)
   and `sas` (-0.2 to 5.1) include 0.
3. **Held** in the same three groups with singletons left out (AFR 3.5
   against 56.7), so false singletons do not make the result.
4. **Held.** Heterozygosity scales every bin alike and would leave the shape
   unchanged. Against the `nfe` shape AFR has 17% fewer singletons, 37 to 46%
   more variants with 6 to 50 carriers, and 38% fewer with over 200.
5. **Held.** At 100 people ACB and ASW (150 unrelated) misfit `afr` by 2.1
   and the continental populations by 5.3 (difference 1.8 to 4.5).
6. **Held.** An equal mix of the four groups misfits the mixed expectation by
   3.3 and the best single group by 19.6.

Not predicted, and exploratory:

- **The wrong ancestry hides a problem or invents one.** Judged against
  `nfe`, AFR has 33% more sites than expected, which vcq's `spectrum` reads
  as 1.1 false calls per Mb at 350 people and 7 to 9 at 100. With `afr` it
  reads none. vcq picks the group from inferred ancestry, which avoids this.
- **`spectrum`'s recall is wrong for a run of one chromosome.** Its expected
  number of sites is a genome-wide density. gnomAD's own chr22 has only 80 to
  83% of its genome-wide calls per person per Mb, in every group, and
  `spectrum` reads the shortfall as missed calls: recall 70.5% in AFR, 79.5%
  in EAS and 81.0% in SAS, where relatives give 95 to 99%. EUR reads 97.5% at
  525 people but 82% at 350, so the fit is unstable too. With the chr22
  density the observed totals are 95% (AFR) to 108% (EUR) of expected. Do not
  use `spectrum`'s recall, or its zero false calls, from any chr22 run here.
  Part of the shortfall is the N bases noted in decision 0038.

Limits: one chromosome; the expected shape is genome-wide. gnomAD includes
these samples, which flatters each group's own fit, most for EAS and SAS.
350 people is also past the size vcq allows for those two groups (2% of
gnomAD's group: 50 and 47 people; AFR 405), so their expected spectra here
are less certain than AFR's and EUR's.

## The expected number of sites on one chromosome (decision 0040, runs `v26-*`)

All seven chr22 cohorts were rerun after `spectrum` and `rarefaction` were
changed to expect chr22's own density. Intervals include the 5% standard error
of that correction.

| cohort | scale | `spectrum` recall before | after | false calls per Mb before | after |
|---|---|---|---|---|---|
| AFR | 0.83 | 71% (63 to 80) | 91% (72 to 100) | 0 | 0 (0 to 0.4) |
| AMR | 0.81 | 94% (92 to 96) | 98% (95 to 100) | 0 | 5.9 (0 to 20) |
| EAS | 0.80 | 80% (70 to 88) | 98% (84 to 100) | 0 (0 to 0.1) | 2.1 (0 to 5.2) |
| EUR | 0.80 | 98% (97 to 98) | 98% (98 to 98) | 0 | 0.4 (0 to 1.3) |
| SAS | 0.80 | 81% (73 to 90) | 100% (85 to 100) | 0 | 0.7 (0 to 4.9) |
| MIXED | 0.81 | 98% (97 to 98) | 99% (98 to 100) | 0 | 0 (0 to 2.4) |
| ALL | 0.81 | 99% (99 to 99) | 99% (99 to 100) | 0 | 0 (0 to 2.5) |

- The zeros with intervals of no width, which contradicted trios (0.3 to 1.1
  per Mb), are gone. Every interval now reaches 0, so on one chromosome
  `spectrum` gives an upper bound on false calls, not a measurement. AFR's
  upper end (0.4) is still below its trio interval (0.67 to 1.09): AFR has 5%
  fewer sites than expected, about one standard error of the correction.
- AMR's fit rests on the 13 people whose ancestry gnomAD's groups cover.
- `rarefaction` recall is 97 to 100% (was 68 to 73%). Its false calls are 0 to
  17 per Mb with upper ends of 3 to 113, and are left out of the headline.
- The headline's recall and range of false calls are unchanged in all seven;
  its agreement sentence changed in six. In all but AMR and ALL it had said
  that trios stand apart, because of the false zeros. It still does in ALL.
- For all 3,202 samples, calls outside difficult regions are 1.01 times
  gnomAD's expectation, not 0.82.
- No other estimate changed.

This replaces the warning under experiment 3 for `spectrum`'s recall, for runs
made with this version.

## Experiment 2: batch effects (chr22 PASS)

Design and predictions were committed first (ae8eee0).

### Injected into half of the MIXED cohort (640 people)

`batch_effects.sh`, `batch_flags.py`. "Found" is q < 0.05 for the metric named
in the design.

| error | metric | sizes tested | found at |
|---|---|---|---|
| oxidation (false C>A) | C>A share of singletons | 0.1, 0.3, 1, 3 per person per Mb | every size |
| het calls lost to missing | missing genotypes | 0.5, 1, 2, 5% | every size |
| reference bias | mean het allele fraction | 1, 3, 5, 10% of alternate reads | every size |
| het calls lost to reference | het/hom | 0.5, 1, 2, 5% | 5% only |

For the first three the smallest detectable size is therefore below what was
tested. One split of people and one draw of errors per type.

1. **Held.** The same split with nothing injected has no significant test. Of
   50 random halves 4 have any (8%; independent p-values would give 5%), and
   p < 0.05 in 4.2% of 1,700 tests.
2. **Better than predicted.** Oxidation was expected from 0.3 per Mb and was
   found at 0.1, about an eighth of the false-call rate trios give the
   unaltered cohort. The altered half began with a slightly higher C>A share
   (8.5% against 8.1%, p 0.16), which helped.
3. **Held** for het/hom (5% only). Calls per Mb, not the metric named, found
   the loss at 2%.
4. **Better than predicted:** missing calls were found at 0.5%, not only 1%.
5. **Held,** at 1% as well.
6. **Held.** At the largest size the named metric, or one that measures the
   same change, has the smallest p-value.
7. **Held.** Lost calls never make the batches differ in `transmission` error.

Not predicted, and exploratory:

- **False calls of known number are counted correctly.** Oxidation adds a known
  number of false calls to real data. Rise in the cohort's estimate, per
  person per Mb:

| added (cohort mean) | `sharing` | `transmission` | `allele_fraction` | `titv` |
|---|---|---|---|---|
| 0.05 | 0.05 | 0.06 | 0.07 | 0 |
| 0.50 | 0.50 | 0.56 | 0.64 | 0.22 |
| 1.50 | 1.51 | 1.68 | 1.96 | 2.42 |

  These are the errors the estimators assume: independent, seen in one
  person, and with a low allele fraction. Recurrent errors were not tested.
  `titv` starts from an estimate clipped at 0 and assumes one error in three
  is a transition, where these are none, so it was not expected to be right.
- **Silent loss hides behind ancestry** (`batch_by_ancestry.py`). Dividing each
  person's value by the median of their predicted ancestry group before the
  same test gives, for calls per Mb, p 5e-5 at a 1% loss (0.02 now) and 4e-13
  at 2% (2e-4 now). In the 50 random halves p < 0.05 then occurs in 12% for
  calls per Mb and 4% for het/hom, so the false-alarm rate needs checking
  before vcq does this.
- **Per-sample outlier flags do not find a batch; they fade.** Flagged people
  fall from 49 to 9 at 3 false calls per Mb, probably because half the cohort
  being altered widens the spread that people are judged against.

### The two real sequencing rounds (all 3,202 people)

`sequencing_round.py`. Differences are later less original, within families.

| metric | child against its parents' mean (512 trios) | parent against parent (75 couples) |
|---|---|---|
| calls per Mb | +0.20% (q 0.02) | +0.71% (q 0.14) |
| het/hom | +0.56% (q 0.10) | -1.89% (q 0.60) |
| Ti/Tv | -0.20% (q 5e-10) | -0.30% (q 0.14) |
| missing genotypes | -5.9% (q 5e-17) | -2.7% (q 0.14) |
| mean het allele fraction | 0.0% (q 0.13) | +0.2% (q 0.14) |
| gnomAD-absent calls | +22% (q 3e-27) | +6.1% (q 0.14) |

8. **Held.** `--groups` finds 13 of 34 tests significant without pairing.
9. **Half held.** Missingness differs, in the same direction in both
   comparisons but not significantly in couples. Allele fraction does not.
10. **Held in trios;** in couples het/hom differs by 1.9% with an interval
    from -5% to +2%, which settles nothing.

The design said 76 couples; there are 75, one with two children. The
gnomAD-absent excess is probably not technical: if gnomAD holds the parents
and leaves out children as relatives, a child's own new or false calls look
absent. That has not been checked. Spectrum shares were planned for the paired
comparison but are not in the per-sample table, so they were not tested.

## Experiment 1: an all-male cohort (chr22 and chrX 100 to 120 Mb, PASS)

`one_sex.sh`, `one_sex.py`, `error_shape.py`; design and predictions were
committed first (731246b). 1,598 people in each cohort.

| | all males | balanced 1 | balanced 2 |
|---|---|---|---|
| shown as male / female | 1,598 / 0 | 802 / 796 | 805 / 793 |
| unrelated people | 1,283 | 1,382 | 1,363 |
| trios | 0 | 74 | 83 |
| headline recall | 96.6% (`sharing`) | 98.5% (`transmission`) | 98.4% (`transmission`) |
| `sharing` recall | 96.6% (95.4 to 97.8) | 97.4% (96.1 to 98.8) | 96.5% (95.4 to 97.6) |
| `sharing` false calls per Mb | 0.31 (0.18 to 0.46) | 0.11 (0 to 0.23) | 0.16 (0.02 to 0.30) |
| `allele_fraction` false calls per Mb | 0.10 (0.09 to 0.12) | 1e-35 | 4e-27 |
| `hemizygous` false calls per Mb of X | 0 (0 to 0) | 0.047 (0 to 0.11) | 0.055 (0 to 0.12) |

1. **Held.** The males are counted, and no red flag mentions it. The PED check
   flags parents without a row in every cohort (313, 292 and 281), so it does
   not give the mistake away either.
2. **Held.** `transmission` is skipped and `sharing` leads, 1.8 to 1.9 points
   below the balanced cohorts' headline. The two methods differ by that much
   anyway: `sharing` itself is the same in all three.
3. **Held for the males, failed for the balanced cohorts** (below).
4. **Held.** 100% of the males, and 99.5% and 99.1% of the females.
5. **Held except for `allele_fraction`.** Calls per Mb, het/hom and Ti/Tv
   medians differ by at most 0.6%; `spectrum` and `sharing` overlap.

**Cause of both failures: a few recorded females are read as male.** 4 and 7
women have so few X heterozygotes in this 20 Mb that vcq resets their sex.
Their real X heterozygotes are then taken for false calls in males:

- `hemizygous`: the four have 5,280, which over 802 males and 138.9 Mb is
  0.047, the whole estimate.
- `allele_fraction` learns the error shape from male X heterozygotes once there
  are 200. It learned the shape of real ones: 24 to 30% of them have under 30%
  of reads, where the assumed error shape has 67%. It then cannot tell errors
  from real calls and reads none. With the assumed shape the balanced cohorts
  give 0.082 and 0.085, near the males' 0.10.

So the all-male cohort gave the better answer, and any cohort with X and a few
such women is open to this. Why they have few X heterozygotes was not
examined; a long homozygous stretch in this 20 Mb, or X loss in the cell line,
would both do it. All of X would leave fewer people misread by the first.

Two more problems in vcq:

- **`hemizygous` reports 0 (0 to 0) when it cannot measure anything.** Where the
  caller gives males one allele on X, as here, no male can be heterozygous.
- **A fit of 1e-35 is not treated as 0.** The `uninformative` tag needs an
  interval that reaches exactly 0, so the headline's range of false calls
  begins at 4e-34 per person.

Limits: `hemizygous` divides by all of X (138.9 Mb outside difficult regions)
although only 20 Mb was scanned, so its rates here are about 7 times too low.

**After decision 0041** (`one_sex.sh ... v27-sex --skip spectrum rarefaction`):
the balanced cohorts' `allele_fraction` reads 0.08 and 0.09, beside the males'
0.10; `hemizygous` is skipped in all three; and the all-male report says "all
1,598 are male and none female". The table above is from before it.
