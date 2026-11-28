# 0009: Detecting merged input and bounding what it makes ambiguous

Date: 2026-11-23. Status: accepted; amended by 0021: the bounded readings are reported per estimate, with no score range.

## Context

The design requires both joint-genotyped VCFs and VCFs merged from
single-sample calls (`bcftools merge`). In merged input, a sample that did
not call a site is written `./.`, or `0/0` with no depth under
`bcftools merge --missing-to-ref`. That genotype is either homozygous
reference or a variant the sample's caller missed, and without gVCF blocks
(deferred) the file cannot say which. The design asks for detection with an
override (`--input-type`), bounded estimators computed "once treating missing
genotypes as reference and once as unknown", a score interval that uses the
range, and a lower grade.

## Decision

**Unknown genotype.** A genotype is *unknown* when it is `./.`, or `0/0`
with no read depth (AD missing or zero, when the file has AD).

**Detection** (`vcq.scan.input_type`). The statistic is the *unknown
fraction*: unknown genotypes over all non-variant (`0/0` plus `./.`)
autosomal genotypes. The input is merged when

1. the header has `##bcftools_mergeCommand` with `-0`/`--missing-to-ref`, or
2. the unknown fraction is at least 0.5, or
3. the header has `##bcftools_mergeCommand` and the fraction is at least 0.1;

otherwise joint. GATK `GenotypeGVCFs` and GLnexus header lines are recorded
as evidence but do not change the call. Detection must come before the scan,
because merged input changes what the scan counts, so it reads the first
20,000 records (`api.PRESCAN_RECORDS`). The whole scan's evidence is
recorded next to it (`RunResult.input.full_scan`), and a disagreement raises
a warning that names the override. `--input-type joint|merged` overrides;
`RunResult.input` keeps what detection said either way.

**Counting merged input.** The main counters read unknown genotypes as
hom-ref. Founder allele frequency therefore uses every founder as the
denominator (with `./.` skipped, every multi-carrier site would be
"common"). The transmission counters are also kept a second time with
unknown genotypes left unknown (`rare_inf_u`, ... in `Counters`). Raw
`missing`, `homref`, and `homref_nodepth` are counted as written, for
detection and the sample table. All new fields are sums.

**Which estimators are bounded.** Only those that need other samples to be
confidently reference:

- `transmission` returns one estimate per reading (`Estimate.missing_as`
  is `"ref"` or `"unknown"`). With unknown genotypes kept unknown, a parental
  het is informative only when the other parent is a `0/0` with depth and the
  child is called. A pure `./.` merge has no such trios, so that reading is
  absent, the estimate notes it, and that side of the range is open.
- `hemizygous`, `allele_fraction`, `titv`, and `controls` use called variants
  only (the design lists them as unaffected).
- `rarefaction` is listed as bounded in the design, but vcq's version reads
  only founder carrier counts, which are the same under both readings, so it
  is computed once.

**Scoring** (`SCORE_VERSION` 0.3). When the input is merged and any estimate
is bounded, the estimates are pooled twice: unaffected plus `"ref"`
estimates, and unaffected plus `"unknown"` estimates. The score's `value`
and pooled components are the `"ref"` reading, which matches the usual
`--missing-to-ref` convention. `low` and `high` (and the component
intervals) span both readings' intervals. If a reading has no estimator for a
component, it takes the no-information limit (sensitivity 1, precision 1) for
that side. Both readings are in `Score.views`. The grade is lowered one
letter, on top of any lowering for a sampled run.

## Why

- The unknown fraction measures the ambiguity itself. Joint callers write
  non-carriers as `0/0` with depth, so it sits near zero. A `./.` merge sits
  near one, and so does a `--missing-to-ref` merge once AD is checked. In
  the simulator the two cases come out at exactly 0.00 and 1.00. 0.5 is the
  midpoint; real data may need a different threshold (see consequences).
- Treating `0/0`-without-depth as unknown handles `--missing-to-ref` merges
  without relying on the header, and covers no-coverage `0/0` calls in joint
  data, which are just as uninformative.
- Pooling each reading separately and taking the envelope keeps the
  "disagreement becomes uncertainty" rule of the existing pooling. Averaging
  the readings into one pool would hide the ambiguity as false precision.
- Lowering the grade one letter reuses the sampled-run rule, so the grade
  stays a simple measure of evidence.

## Consequences

- In the simulator, a `./.` merge read as hom-ref gives exactly the joint
  callset's counters (the simulator writes dropped genotypes as `0/0`), so
  the `"ref"` reading reproduces the joint estimates. The test is
  `tests/statistical/test_merged_recovery.py`.
- The thresholds have only been checked on simulated data. Real joint
  callsets with many no-calls, and merges of a few joint-called batches, are
  the cases to check first.
- Bounds cover only the merged-input ambiguity. Biases that both readings
  share, such as singleton estimators missing recurrent errors, are not
  covered.
- Partially merged input (some `0/0` with depth, as DeepVariant `RefCall`
  records give) makes the `"unknown"` transmission reading informative. The
  simulator does not produce this yet.
- Comparing a joint and a merged callset of the same samples works with
  `vcq compare`, since each run detects its own type, but the paired
  bootstrap is separate work.
- JSON schema 2: `input` at the top level, `missing_as` on every estimate
  (and in `estimates.tsv`), and `input_type` and `views` on the score.
