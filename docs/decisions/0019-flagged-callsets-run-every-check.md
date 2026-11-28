# 0019: A callset without singletons still runs every check

Date: 2026-11-27. Status: accepted (project owner). Amends 0018; amended by 0021: with no score, "not pooled" no longer applies; the caveat stays.

## Context

Decision 0018 had `spectrum`, `rarefaction` and `titv` return `Skipped`
when the missing-singletons flag is raised. On the first real flagged
callset (2,924 exomes, GLnexus `DeepVariantWES`), the report then showed
only `sharing` and three skipped estimators. The project owner wants every
check that can run to run, flagged or not: the fits still say something
(how far the spectrum is from the expectation, the singleton Ti/Tv), and a
reader comparing two callsets wants the same views for both.

## Decision

When the flag is raised, the three estimators run as usual and their
estimates are **reported but not pooled**: `pooled = False`, the note
starts with `vcq.singletons.CAVEAT`, and `details["singletons_flagged"]`
is `True` (`estimators.base.caveat_if_no_singletons`). The score therefore
stays what 0018 made it, pooled from the estimators that do not depend on
the singleton class; the unpooled estimates still enter the
estimator-agreement statistics, where their disagreement is informative.

Other skips are unchanged: an estimator still skips when its data are
absent (no bundle, no trios, no males, too few SNVs in a class).

## Consequences

- Score version 0.5 is redefined before release (same scores as 0018's
  skips; the estimates are now present in the JSON and the report).
- The terminal marks every unpooled estimate `[not pooled]`, including
  `spectrum` (decision 0013).
- The report banner says the estimates are shown but not pooled.
