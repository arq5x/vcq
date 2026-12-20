# 0029: The headline: the run's answer first, in plain words

Date: 2026-12-19. Status: accepted (project owner). Keeps decisions 0021
and 0008. Design: docs/superpowers/specs/2026-12-19-answer-first-design.md
(phase 2).

## Context

A researcher who runs vcq should learn from the first lines of the
terminal and the first screen of the report about how many false calls
each sample carries, about how many real variants were missed, and what
vcq could not measure. The estimates sat on the report's last tab in false
positives per Mb, beside an agreement index that does not separate good
callsets from bad, and a run without controls, trios or a bundle said
nothing about recall.

## Decision

A `headline` block in the JSON (schema 17), built by `vcq.headline.build`
from the run's own JSON (estimates, `meta`, `fit`, checks): pure functions,
no VCF, no counters. The terminal summary (`RunResult.summary`) and a new
Summary tab, first and default in the report, render it and nothing else
on their first lines; the report does no statistics (rule 7).

1. **Plain labels.** Each estimator class has a `label`, carried in the
   JSON beside its unchanged name: `allele_fraction` "allele balance of
   rare hets", `sharing` "concordance in duplicates and relatives", `titv`
   "Ti/Tv of singletons", `spectrum` "gnomAD frequency-spectrum fit",
   `rarefaction` "gnomAD discovery curve", `controls` "positive controls",
   `transmission` "transmission in trios", `hemizygous` "hemizygous X
   calls".
2. **Status tags**, set by rule, listed in this order when several apply:
   `uninformative` (a false-positive interval whose lower end is exactly
   0, where the estimators clip); `lower bound only` (a sensitivity
   interval reaching 0.999 from below 0.9, `LOWER_BOUND_HIGH` and
   `LOWER_BOUND_LOW`, shown as "at least X%"); `outlier` (the existing
   leave-one-out flag of decision 0008, a Bonferroni test on the
   externally standardized residual; zero, one or several estimates may
   carry it; never a merged-input `unknown` reading, which the fit leaves
   out); `biased high on exomes` (`titv`
   against common variants on an exome, decision 0028); `panel-dependent`
   (`spectrum`, `rarefaction`); `unreliable: no singletons` (decisions
   0018, 0019); and `unknown as <missing_as>` for a merged-input reading
   (0009).
3. **Precision framings** (`headline.precision`). Each autosomal
   false-positive estimate is restated as false calls per sample (its
   value and interval times the autosomal Mb that is the per-Mb
   denominator), per 1,000 calls (over `meta.calls_per_mb`) and as the
   share of the sample's private calls that are false (over
   `meta.singletons_per_mb`, founder singletons per founder per Mb,
   clamped to [0, 1]). The
   framings are derived here, never in an estimator, which still returns
   `FP_PER_MB` (rule 4). The line gives the spread of the estimates not
   tagged `uninformative`: `[min, max]` of two or more, the value of one,
   and when none is left an upper bound, "at most X false calls per
   sample" with X the smallest upper end, so a clean callset reads as
   near error-free, not as unmeasured. `hemizygous` measures recurrent
   errors per Mb of X in males, a different quantity: it has its own line
   ("recurrent errors, from X in males: N false calls per male per Mb of
   X") and stays out of the rows and the spread.
4. **Agreement sentence**, from the leave-one-out fields of the fit over
   the autosomal estimates (`fit.autosomal`, `hemizygous` left out):
   - not flagged: "The N estimates agree within their intervals.";
   - flagged, exactly one outlier, and the rest no longer flagged once it
     is left out (leave-one-out I² below 0.5): "The estimates disagree by
     more than their intervals allow. Without A the other N-1 agree at V
     per Mb, about P false calls per sample.";
   - flagged with several outliers, or one whose removal leaves the rest
     flagged: "...; A and B stand apart." (a merged-input estimator named
     once);
   - flagged with none: "...; no single estimate accounts for it."
   The leave-one-out value quoted is the agreement statistics' own
   (0008), not a new combination. Q, I² and the agreement index stay in
   the JSON and the report's other tabs; they leave the terminal summary's
   lead and the Summary tab.
5. **Recall** (`headline.recall`): one reading leads, the others follow,
   and the line is never absent. The first informative reading wins in the
   order positive controls (with at least 10 scored, `MIN_CONTROLS`),
   transmission in trios, concordance in duplicates and relatives, gnomAD
   frequency-spectrum fit; a reading is informative when it ran and is not
   tagged `lower bound only`. With none informative, the last resort is
   the first sensitivity reading that ran, in the order controls (however
   few scored), transmission, sharing, spectrum, rarefaction: a
   lower-bound reading is reported as "at least X%", and controls with
   fewer than 10 scored as "N of M positive controls found: only M could
   be scored, too few to measure recall". Only when no sensitivity
   estimate ran does the line read: "Recall not measurable for this
   cohort: add positive controls (--controls), a pedigree with trios
   (--ped), or a gnomAD bundle (--bundle)." On merged input the lower of
   an estimator's two readings stands for it. The controls row also
   carries the misses with a call within 5 bp (`n_missed_nearby`) and
   recall with those set aside (`recall_setting_aside_nearby`); the
   controls estimate's value is unchanged. `recall.min_controls` carries
   the threshold so renderers do not repeat it.
6. **The rest of the headline.** `spectrum`: observed over expected
   sites (`scale_ratio`); the per-bin ratios are shares at equal totals,
   so excess singletons, where false calls collect, push every other bin
   below 1: the singleton bin's ratio is reported on its own
   (`singleton_ratio`, "singletons 1.62x their expected share") and the
   range (`bin_ratio_range`, "within X%") covers bins of two or more
   carriers, each counted only with at least 30 observed sites
   (`MIN_BIN_SITES`); and the ancestry groups the panel does not cover
   (or why it did not run). `not_measured`: recurrent
   errors when `hemizygous` was skipped (with its reason), and recurrent
   gnomAD-absent calls per sample that are unexplained or
   artifact-shaped, with blind-spot calls as "not comparable" (decision
   0027), or that gnomAD's neighbourhood was not checked when the bundle
   has no occupancy. `cohort`: samples, sex counts and fractions (female, male,
   unknown), ancestry counts and fractions. `red_flags`, each a `{"key",
   "text"}` like `not_measured`'s items: duplicate pairs (`duplicates`),
   unexpected related pairs or pairs contradicting the pedigree
   (`related`), samples with excess heterozygosity (`excess_het`),
   outlier samples (`outliers`), the missing-singletons flag
   (`no_singletons`, which renderers that show it elsewhere filter by
   key), and control misses with a call nearby (`controls_nearby`; the
   hint to pass `--reference` is left out when haplotype matching was
   already on). A cohort of one sex is not a flag.

## What stands

- **Decision 0021 stands.** No number is formed from several estimators.
  The precision line is the spread of the usable estimates plus a
  sentence on their agreement; the recall line is one estimator's
  reading, chosen by a fixed order, with the others listed.
- **Decision 0008 stands.** The agreement statistics are unchanged and
  still computed over every estimate; the headline adds `fit.autosomal`
  (the same statistics without `hemizygous`) and reads its sentence from
  that.

## Consequences

- JSON schema 17 (additive): `headline`, each estimate's `label`,
  `meta.singletons_per_mb`, `fit.autosomal`.
- The terminal summary is rewritten around the headline (cohort, calls
  per sample, false calls per sample with the agreement sentence, recall
  with its alternatives, frequency spectrum, not measured, red flags, the
  per-method table in false calls per sample with labels and tags, sexes
  and ancestry, what did not run, the report path).
- The rules in this record (the cut-offs 0.999 and 0.9, 10 controls, 30
  sites per spectrum bin, the recall order) are judgment calls, not
  fitted; they are named in `src/vcq/headline.py` (`LOWER_BOUND_HIGH`,
  `LOWER_BOUND_LOW`, `MIN_CONTROLS`, `MIN_BIN_SITES`).
- Not done: a heatmap title stating "no chromosome-wide loss" needs a
  chromosome flag the JSON does not yet carry (docs/ROADMAP.md).
