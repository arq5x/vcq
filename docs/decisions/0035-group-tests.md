# 0035: Test differences between groups

Date: 2026-12-22. Status: accepted (project owner). Extends 0034.

## Context

0034 reports each group beside the cohort with intervals, but leaves the
reader to judge which differences matter. With four groupings and a
dozen quantities each, judging by eye finds patterns in noise, and the
spectrum plots (a heatmap of log ratios) were hard to read.

## Decision

- For every grouping vcq tests whether the groups differ, and whether
  each group differs from the rest of the grouping (the other groups'
  samples pooled), for:
  - per-sample metrics (calls per Mb, het/hom, Ti/Tv, missing, het allele
    fraction, gnomAD-absent per Mb) over all members, and singletons per
    Mb over unrelated members: Kruskal-Wallis across groups, Mann-Whitney
    U against the rest;
  - each sample's share of each spectrum class, among all its calls
    (all members) and among its singletons (unrelated members): the same
    tests;
  - allele balance, Ti/Tv and transmission error fractions, overall and
    transmission by class: a Wald test across groups and a z test against
    the rest, with variances from a 200-draw bootstrap over samples (over
    het parents for transmission, each parent one unit).
- Groups with fewer than three values are left out of a per-sample test.
- p-values are adjusted with Benjamini-Hochberg within each grouping, in
  two families: the across-group tests, and the group-against-rest tests.
  A test is significant at q < 0.05.
- Tests are rank-based or bootstrap-based so that no distribution is
  assumed. Per-sample tests over all members treat relatives as
  independent; in pedigree cohorts they overstate certainty, and the
  report says so. Tests over unrelated members and parents do not.
- The report's Groups tab leads with a box plot of a chosen per-sample
  metric (non-reference calls per Mb by default), then the table of
  tests, then the false-call estimates. Every spectrum plot is a bar
  chart: the cohort always, beside a chosen group or every group, with
  bootstrap intervals and a * on classes that differ from the rest.
- JSON schema 21: per column `labels` and `tests`; spectrum shares gain
  intervals. `group_tests.tsv` holds every test and group.

## Consequences

- Effect sizes matter more than p-values: with hundreds of samples a
  0.1-point difference in a spectrum share can be significant.
- Group intervals for Ti/Tv now come from the bootstrap over samples, not
  the binomial, so they are wider and account for samples that differ.
- Overlapping groupings (centre and generation) still cannot be told
  apart; their tests are correlated.
