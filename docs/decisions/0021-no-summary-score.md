# 0021: No summary score

Date: 2026-11-27. Status: accepted (project owner). Supersedes 0013;
amends 0008, 0009 and 0019.

## Context

vcq pooled the estimators of each quantity by random-effects meta-analysis
and combined pooled precision and sensitivity into an F-score from 0 to 100
with an evidence grade (docs/score.md, score versions 0.1 to 0.5). On the
first real cohorts the score hid more than it showed: on a 2,924-exome
callset whose singletons had been filtered away it read 98.0 (grade C)
from one estimator, and on the unfiltered callset of the same samples 99.0
(grade A) while the false-positive estimators disagreed by a factor of 30.
Several decisions (0013, 0019) existed only to keep particular estimates
out of the pool. The project owner judged that the score does not make
much sense and over-complicates the tool: the individual metrics are what
a reader needs.

## Decision

vcq reports each estimator's estimate with its interval and does not
combine them. Removed:

- the score, its components (pooled precision and sensitivity), its
  interval, the evidence grade, and score versions (`vcq.Score`,
  `vcq.scoring`, `SCORE_VERSION`, `docs/score.md`);
- pooling (`scoring.pool`) and the per-estimate `pooled` flag;
- from the JSON (schema 8): `score`, `pooled`, `meta.score_version`, and
  `pooled` on each estimate;
- from the simulated truth: `score` and `precision` (it keeps
  `fp_per_mb` and `sensitivity`).

Kept:

- every estimator, unchanged;
- the estimator-agreement statistics (decision 0008), now `vcq.agreement`
  (was `vcq.scoring.fit`). They still fit a random-effects mean, but only
  as the reference residuals are measured from;
- merged-input bounds (0009) as per-estimate readings (`missing_as`),
  with no score range;
- the missing-singletons caveat (0018, 0019): `rarefaction`, `spectrum`
  and `titv` fitted to a flagged callset carry the caveat in their note and
  `details["singletons_flagged"]`, and the terminal marks them
  `[unreliable: no singletons]`.

## Consequences

- Public API: `vcq.Score` is gone. CLI flags are unchanged; the terminal
  summary lists false positives and sensitivity per estimator instead of a
  score. JSON schema 8.
- `spectrum` is no longer different from the other estimators: 0013
  existed to keep it out of the score.
- Nothing tells a reader which estimate to believe when estimators
  disagree; the agreement statistics and each estimate's note say where
  they disagree and why. Comparing callsets means comparing estimators one
  by one.
