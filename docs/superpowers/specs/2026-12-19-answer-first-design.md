# Answer first: phases 1 and 2 of "Making vcq simpler to read"

Status: draft for the project owner's approval, 2026-12-19.
Source: the deep-dive doc "Making vcq simpler to read: a deep dive"
(claude.ai artifact 2a83yv6yUc5VoAoRvHnuwY), its Plan section, phases 1
and 2. Phase 3 (five tabs, metric renames, CLI flag changes, merging
rarefaction into spectrum, prebuilt bundles) is out of scope here.

## Why

A genetics researcher who runs vcq should learn, from the first screen of
the report and the first lines of the terminal, three things: about how
many false calls each sample carries, about how many real variants were
missed, and what vcq could not measure. Today the estimates sit on the
last report tab in FP per Mb, beside an agreement index that does not
separate good callsets from bad, and a bare run says nothing about
sensitivity.

Before the presentation changes, three things in the results themselves
change what the headline would say (phase 1):

- About 100 calls per sample on the real exome run (2,921 samples,
  DeepVariant unfiltered, Agilent v8) sit at gnomAD-absent sites carried
  by more than 100 samples, and no estimate accounts for them. A look at
  the 366 such sites showed that most are not errors: 277 have no gnomAD
  exome record of any kind within 200 bp (regions the kit captures but
  gnomAD v4 exomes did not call), with Hardy-Weinberg genotypes and
  carrier allele balance near 0.5; some are one variant written as
  several records (chr1:32672759-63, three records in the same 289
  people, where gnomAD has one TTTC>T); about 25 look like artifacts
  (low allele balance, or far too few or too many hom-alt calls).
- 7 of the 9 missed BRCA controls have a call within 5 bp.
- titv reads high on exomes: real exome singletons are richer in
  nonsynonymous changes and so have a lower Ti/Tv than common variants
  (exome Ti/Tv about 3.0 against about 2.0 outside exomes; synonymous
  about 3.1, nonsynonymous about 2.1; Wang et al. 2015, Bioinformatics
  31:318). titv assumes real singletons share the common variants'
  transition fraction, so part of the 2.52 against 2.90 gap is biology
  counted as error (titv 14.5 false calls per sample against about 4
  from allele_fraction and sharing).

## Goals

1. Classify every gnomAD-absent site by its likely cause, from evidence
   vcq already has or can record without new downloads, and report the
   classes for recurrent sites.
2. Count control misses that have a call nearby.
3. Calibrate titv against gnomAD's expected singleton transition
   fraction for the cohort's size and ancestry mix.
4. Lead the terminal summary and the report with: false calls per
   sample, recall, the frequency-spectrum fit, what was not measured, and
   red flags; each estimate labelled with plain words and a status tag;
   agreement stated as a sentence.

## Non-goals

- Phase 3 of the plan (tab restructure beyond adding a Summary tab,
  renames of metrics or JSON fields, CLI flag renames, merging
  rarefaction into spectrum, prebuilt bundles).
- Shipped annotation tracks (GIAB low-complexity, gnomAD calling
  intervals). Deferred; the owner chose evidence already in hand.
- Using the absent-site classes to change any estimate or the
  chromosome, window or difficult-region tables.
- Changing an estimator's unit. Estimators still return FP_PER_MB or
  SENSITIVITY (rule 4); the new framings are derived in the results layer.

## Anti-goals

- A headline that reads as a combined score. Decision 0021 stands: the
  precision line is the range of the usable estimates plus a sentence on
  agreement, never one number formed from several estimators.
- Hiding uncertainty: every number on the first screen keeps its
  interval or says it is a range or a bound.
- Statistics in the report. Everything the report shows comes from JSON
  fields Python writes (rule 7).

## Constraints

- Counters are sums (rule 2): any new per-site tally merges by addition;
  extend `tests/property/test_counters.py`.
- Only `scan/reader.py` imports cyvcf2 (rule 1).
- JSON: additive changes, `results.SCHEMA_VERSION` 16 to 17, CHANGELOG.
- gnomAD bundle `BUNDLE_VERSION` 8 to 9. The empirical bundle is
  unchanged (version 3).
- A version 8 bundle still runs: absent-site classes without the gnomAD
  neighbourhood evidence (class "unexplained" where it would decide), and
  titv uncalibrated; one warning naming what is missing and the rebuild
  command. Same pattern as decision 0026's older-bundle handling.
- Skipping is a value (rule 5); the headline handles every skipped
  estimator.
- Validation numbers in docs come from `benchmarks/` runs (rule 9).

## Approaches considered (for the absent-site classification)

1. **Evidence already in hand (chosen by the owner).** The scan tallies
   genotype evidence per absent site; the gnomAD bundle records where
   gnomAD has any record; the targets give probe-edge distance. No new
   downloads; needs a bundle rebuild (version 9, which titv's calibration
   needs anyway).
2. Option 1 plus shipped tracks (gnomAD calling intervals, GIAB
   low-complexity and homopolymer regions). More authoritative labels;
   more data to ship and keep current. Deferred.
3. A targeted second read of recurrent sites after the scan. Fuller
   genotype detail without counter changes, but the gnomAD neighbourhood
   still needs the bundle. Not chosen.

## Design

### Phase 1a. Absent-site classification

**Scan.** `Counters.novel_sites` entries gain, for each gnomAD-absent
site: called hom-ref, het and hom-alt counts, and for het carriers the
summed alternate and total allele depths (pooled allele balance; additive,
unlike a median). Sites whose records lack AD keep the depths at zero and
skip the allele-balance test. Records are already one ALT each after
`bcftools norm -m-`.

**Bundle (version 9).** At build time, record which 10 bp bins hold at
least one gnomAD record (PASS or filtered), per chromosome, over the
territory widened by 200 bp on each side. The widening is for occupancy
only: every sum, spectrum and known-variant set keeps today's territory
(my call: otherwise most 200 bp windows around exome sites run past what
the bundle saw, and sites near probe edges would be called blind spots
for want of looking). Encoding is the builder's call; it must stay small (the
exome territory is about 40 Mb, so 4 million bins) and must work for
genome bundles too. The provider exposes a query: does gnomAD have a
record within `d` bp of a position.

**Classes.** Each absent site gets exactly one class, first match wins:

1. `artifact-shaped`: pooled het allele balance below 0.35 or above 0.65
   (with at least 20 het reads in total), or a genotype inbreeding
   coefficient F = 1 - observed het / expected het (Hardy-Weinberg, from
   the called genotypes) beyond plus or minus 0.3 with at least 5 hom-alt
   expected. Only judged at sites with at least 10 carriers.
2. `other representation`: gnomAD has a record within 10 bp of the site
   (but not this allele), or, for sites with at least 10 carriers, another
   absent site within 10 bp has the same carrier count (a split complex
   variant; the carrier floor is my call, since counters hold counts, not
   carrier identities, and two singletons would otherwise match by
   chance).
3. `gnomAD blind spot`: gnomAD has no record within 200 bp.
4. `unexplained`: none of the above.

Thresholds are named constants in one place, documented as provisional
(untested beyond the one real run), and recorded in a new decision
record. Probe-edge evidence is a separate column, not a class: on exomes,
the site's distance to the nearest unpadded target edge, negative when the
site lies in the padding.

**Recurrent.** A site is recurrent when carried by at least 1% of the
analysed samples and at least 5 of them.

**Outputs.** `novel_sites.tsv` gains columns: `het`, `hom_alt`,
`hom_ref`, `het_ab`, `inbreeding_f`, `gnomad_within_10bp`,
`gnomad_within_200bp`, `target_edge_distance` (exome only), `class`.
JSON gains a `novel` block: for all absent sites and for recurrent ones,
sites and calls per sample by class, and the recurrence threshold used.

### Phase 1b. Control misses with a call nearby

The controls estimator already lists nearby calls for each miss and, with
`--reference`, matches haplotypes (decision 0024). Add to its details the
number of misses whose sample has a call within 5 bp, and a second recall
reading that sets those misses aside (labelled "if the nearby calls are
the controls written differently"). The estimate's value is unchanged.
The headline says "N misses have a call nearby: check the controls file
or pass --reference".

### Phase 1c. titv calibrated from gnomAD

**Bundle (version 9).** Store, per group and per frequency bin, the
transition fraction of PASS SNVs (main slice), alongside the existing
sums. Mixed-group expectations use the cohort's ancestry weights, as the
spectrum does.

**Provider.** A method giving the expected transition fraction of sites
seen as singletons among `n` people (weighting each bin's transition
fraction by its expected singleton count, the same projection
`carrier_spectrum` uses).

**Estimator.** With a version 9 bundle, titv replaces the cohort's common
transition fraction with the expected singleton transition fraction:
`f = (p_expected - p_singleton) / (p_expected - 1/3)`. The details keep
both reference fractions and say which was used (`reference: "gnomad"` or
`"common"`). Without a version 9 bundle, titv runs as today, and on
exomes gets the status tag `biased high on exomes`.

**Validation.** `simulate` gains a frequency-dependent transition
fraction (lower for rare variants), so a recovery test shows the
calibrated estimator recovering the true error rate and the uncalibrated
one overshooting. Docs page `docs/estimators/titv.md` updated;
`docs/validation.md` regenerated.

### Phase 2. Answer first

**A `headline` block in the JSON**, written by a new module (for example
`src/vcq/headline.py`, pure functions over the run's estimates, fit,
meta and checks). Everything the summary and the report's first screen
show comes from it. Contents:

- `precision`: per autosomal estimate, false calls per sample (FP per Mb
  times the autosomal main Mb that is the per-Mb denominator), per 1,000
  calls, and the share of the sample's private calls that are false; the
  range across estimates not tagged `uninformative`; the agreement
  sentence's numbers. When no estimate is left untagged, the line is an
  upper bound: "at most X false calls per sample", X the smallest upper
  end among the estimates (a clean callset reads as near-error-free, not
  as unmeasured). When one is left, its value and interval. (My call.)
  The hemizygous estimate is per Mb of X in males and measures recurrent
  errors, a different quantity: it gets its own line ("recurrent errors,
  from X in males: N false calls per male per Mb of X") and stays out of
  the range and the agreement sentence's arithmetic. (My call.)
- `recall`: the source and value chosen by the fallback order below, the
  other available readings, and when none is available, the message and
  what would fix it.
- `spectrum`: scale (observed over expected sites), the range of
  per-bin observed over expected, and the ancestry groups the panel does
  not cover.
- `not_measured`: recurrent errors when hemizygous was skipped (with its
  reason); recurrent absent calls per sample by class from phase 1a,
  with `gnomAD blind spot` worded as "not comparable to gnomAD".
- `cohort`: sample count; sex counts and fractions (female, male,
  unknown); ancestry counts and fractions.
- `red_flags`: duplicate pairs, unexpected relative pairs, possible
  contamination, ancestry outliers, singleton-class flag, control misses
  with a nearby call. A cohort that is all one sex is not a flag.

**Plain names.** Each estimator class gains a `label` attribute:
allele_fraction "allele balance of rare hets", sharing "concordance in
duplicates and relatives", titv "Ti/Tv of singletons", spectrum "gnomAD
frequency-spectrum fit", rarefaction "gnomAD discovery curve", controls
"positive controls", transmission "transmission in trios", hemizygous
"hemizygous X calls". The JSON carries the label beside the name; names
do not change.

**Status tags**, set by rule in Python, from a fixed set:

- `uninformative`: FP interval's lower end is exactly 0 (the estimators
  clip there).
- `lower bound only`: sensitivity interval's upper end at least 0.999 and
  lower end below 0.9 (shown as "at least X%").
- `outlier`: the existing leave-one-out flag (`agreement.Influence.outlier`,
  a Bonferroni test on the leave-one-out residual). Zero, one or several
  estimators may carry it. (My call: reuse the tested statistic rather
  than invent a second rule.)
- `biased high on exomes`: uncalibrated titv on an exome run.
- `panel-dependent`: spectrum and rarefaction.
- the existing `unreliable: no singletons` and merged-input readings.

**Agreement sentence**, from the fit's leave-one-out fields: for example
"The estimators disagree by more than their intervals allow. Without titv
the other four agree at 0.12 per Mb, about 4 false calls per sample." The
agreement index, Q and I² stay in the JSON and in an expert view; they
leave the terminal summary and the report's first screen. Cases (my
call): heterogeneity not flagged: "The N estimates agree within their
intervals." Flagged, exactly one outlier, and the rest no longer flagged
once it is left out: the example sentence. Flagged with several
outliers, or no single removal restoring agreement: "The estimates
disagree by more than their intervals allow; A and B stand apart" (or
"no single estimate accounts for it"), with no pooled value quoted.

**Recall fallback order**, first informative wins, others listed. A
reading is informative when it ran, is not tagged `lower bound only`,
and (controls) scored at least 10; a lower-bound reading is listed but
does not win, except as the last resort below. Merged input: the lower of
its two readings stands for the estimator. (My calls.)

1. positive controls (when supplied and at least 10 scored);
2. transmission in trios;
3. concordance in duplicates and relatives;
4. gnomAD frequency-spectrum fit, as a lower bound when tagged.

None informative: "Recall not measurable for this cohort: add positive
controls (--controls), a pedigree with trios (--ped), or a gnomAD bundle
(--bundle)." The recall line is never absent.

**Terminal summary** (`RunResult.summary`) rewritten to the deep-dive
mock-up: cohort line, calls per sample, false calls per sample with the
agreement sentence, missed calls with fallbacks, frequency spectrum, not
measured, the per-method table in false calls per sample with plain names
and tags, samples, sex and ancestry fractions, not run, report path
(fixing the double slash in it).

**Report.** A new Summary tab, first and default, rendering the headline
block, with the spectrum observed-against-expected plot (the existing
spectrum counts view) and the two estimate plots. The existing tabs stay,
including Genome summary. Across the report: plot titles state the
conclusion where the JSON gives one; "main slice", "territory", "KL bits",
"jackknife SE" and similar terms replaced with plain words; colour scales
label their ends ("fewer calls than expected", "more"); empty panels
(for example "No trios") hidden.

## Decision records

- New: absent-site classification (classes, thresholds, provisional
  status, bundle version 9).
- New: titv calibrated from gnomAD.
- New: the headline (framings, tags, recall fallback, agreement sentence;
  states that it keeps 0021 and 0008).

## Left to the builder

- Encoding of the bundle's 10 bp occupancy bins; bundle file layout.
- Module and function names beyond those given; how the summary is laid
  out within the mock-up's content.
- The exact plain-word replacements in the report, guided by the list
  above.
- Simulation details for the titv recovery test.
- Regenerating the real-run figures quoted in docs after the change.
