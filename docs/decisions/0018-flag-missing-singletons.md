# 0018: Flag callsets that lack singletons

Date: 2026-11-27. Status: accepted and implemented (`vcq.singletons`,
schema 7, score version 0.5); the thresholds are still unchecked on real
data. Builds on 0013. The estimator handling is amended by 0019: flagged
estimates are reported but not pooled, not skipped.

## Context

In a cohort of unrelated people, the variants carried by exactly one
person (singletons) are the largest carrier class. Under a constant
population size the expected count of sites with `k` carriers falls as
`1/k`, so singletons are about twice the doubletons. Human populations have
grown, which raises that ratio further: gnomAD v4.1 exomes predict about
15,000 singleton sites per Mb for 2,723 people in the Agilent V7 targets.

The first full-exome run against a gnomAD bundle (2,924 samples, DeepVariant
`--model_type=WES`, then GLnexus v1.4.1 `DeepVariantWES`) found almost
none:

- chr22: 1 site with one carrier, 3,057 with two (two unrelated hets).
- chr1 and chr2: 6 single-carrier sites, 19,683 doubletons; the sample
  pairs at the doubletons are mostly distinct (15,648 of 17,161 pairs seen
  once), so this is not duplicated samples.
- Carrier spectrum in the spectrum set: 242 sites per Mb at one carrier,
  1,559 at two (a ratio of 0.15).

The cause here was GLnexus. Its `DeepVariantWES` preset keeps an allele
seen in one sample only if that sample's allele quality (AQ) is at least
35 (`min_AQ1`), but keeps one seen in two samples at AQ 20 each
(`min_AQ2`; GLnexus wiki, Configuration). AQ in this callset never exceeds
29 (chr1-2, every frequency class; het PL for 0/0 has median 24, maximum
29, at a median depth of 46). No singleton could pass. Why the input PLs
top out below 30 is not yet known.

vcq did not notice. Without singletons, `spectrum` and `rarefaction` fit a
miss rate pinned at the edge of their grid (sensitivity exactly 0.500 with
a zero-width interval), and `rarefaction` is pooled, so the run reported a
score of 84.4 (grade B) that means nothing. `titv` uses a singleton class
too.

Other ways to lose singletons: a minor-allele-count filter (`MAC >= 2`) in
a pipeline or a data release (some releases drop singletons for privacy),
site filters tuned on allele count, and merged single-sample callsets
filtered on cohort frequency.

## Decision

**A callset with too few singletons is flagged as a red flag**, in the
terminal output, in `report.json`, and at the top of the report, with the
counts and the likely causes (GLnexus `min_AQ1`, a minor-allele-count
filter). It is a property of the callset that the user must know about
before reading any estimate.

The flag is computed from the scan's carrier spectrum (the `carrier_hist`
counters of the spectrum set: unrelated, not-contaminated samples), so it
needs no bundle and costs nothing extra.

## Details (implemented as proposed)

- **Statistic.** `s1 / s2`, singleton sites over doubleton sites in the
  spectrum set, autosomes only. Flag when the spectrum set has at least 50
  people and `s1 / s2 < 1`. With a bundle, also report the observed over
  the expected singleton density, and flag when it is below 0.25 even if
  `s1 / s2 >= 1`. Both thresholds are guesses from one cohort (0.15 and
  0.016 here) and must be checked on callsets that keep singletons
  (1000 Genomes chr22, the CEPH 1463 runs in roadmap item 1) and on
  `vcq simulate` output with a `MAC >= 2` filter applied.
- **Estimators.** When the flag is raised, `spectrum` and `rarefaction`
  return `Skipped(name, "the callset has almost no singletons ...")`
  rather than fit a spectrum whose first class was removed upstream.
  `titv` skips its singleton class the same way. Fitting from two
  carriers up was considered: it would give a number, but it would hide
  the red flag behind an estimate and needs a truncated model the
  estimators do not have.
- **JSON.** `meta.singletons`: `{"s1", "s2", "ratio", "n_people",
  "expected_s1_per_mb" (with a bundle), "flagged"}`. A JSON schema bump.
- **Terminal and report.** One line under the score, and a banner on the
  report's first tab, naming the GLnexus preset check (`min_AQ1` against
  the cohort's AQ) as the first thing to look at.

## Implementation notes

- `vcq.singletons.check_singletons` is a pure function on the spectrum
  set's carrier histogram. `Context.singletons` computes it once per run,
  for the stratum the bundle describes (`spectrum_stratum`).
  `meta.singletons` also holds `s1_per_mb`, `observed_over_expected` and
  the `reason` text shown in the terminal and the report.
- The bundle comparison needs only 10 people (the `rarefaction` minimum),
  not 50: an expected singleton density is well defined at small `n`.
- On `vcq simulate` output (60 unrelated, 15 families, 8 FP/Mb), the ratio
  is 4.98 unfiltered and 0.75 after a `MAC >= 2` filter, and observed over
  expected falls from 1.82 to 0.28
  (`tests/statistical/test_singleton_flag.py`). The filter does not empty
  the singleton class: a founder's singleton that a child also carries has
  `MAC >= 2` and survives. With many families the ratio can stay above 1,
  so the flag would then rest on the bundle comparison.

## Open

- **The grade.** Whether a raised flag caps the evidence grade (for
  example at C). That is a grading rule, so it bumps `SCORE_VERSION`.
- **Partial loss.** A callset can lose part of its singletons (a high
  `min_AQ1` with a few strong calls passing). The ratio flags only gross
  loss; a graded statement ("about x% of expected singletons") needs the
  bundle.

## Consequences

- A cohort like this one gets a clear warning and no meaningless
  spectrum-based sensitivity. The score is then pooled from the remaining
  estimators (here `sharing`), or skipped if none remain.
- A JSON schema bump for `meta.singletons`, and a report change.
- A new recovery test: simulate, remove singletons, check the flag is
  raised and the two estimators skip; and the converse on unfiltered
  data.
