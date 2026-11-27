# Roadmap

Status of each phase from the implementation plan. "Done" means implemented,
tested, and documented in this repository.

## Done in the prototype

| Phase | What exists |
| --- | --- |
| 0. Skeleton | `src` layout, `pyproject.toml`, public API (`vcq.run`, `vcq.compare`), result dataclasses, JSON schema v1, CI workflow |
| 1. Scan and counters | Single reader, additive counters, per-contig parallel scan, pedigree parsing, sex inference |
| 2. First estimators | `hemizygous`, `allele_fraction`, `titv`, `rarefaction`, `transmission`, `controls`; later `spectrum` (carrier-spectrum error fit against a bundle) and `sharing` (rare-variant sharing between relatives found by the relatedness check or listed in the pedigree) |
| 3. Minimal report | Self-contained HTML with eleven tabs (including Ancestry, Relatedness, Spectrum, Sharing), linked sample selection, deep links (`#genome:label`) |
| 4. Bundle (partial) | Bundle format, builder, and empirical provider, exercised on a simulated panel; gnomAD projection provider (`expectations/gnomad.py`, `reader.gnomad_sites`) and carrier-spectrum fit statistics (`stats/sfs_fit.py`), validated on msprime simulations only |
| 6. Scoring (partial) | Random-effects pooling, overall score, evidence grade, estimator-agreement statistics, merged-input bounds, paired bootstrap comparison (samples and genomic blocks) with unpaired fallback |
| Exome support | `--assay exome --targets BED`: per-target-Mb rates, off-target counting, controls outside targets, bundles matched by BED fingerprint, simulated exomes (decision 0016); strata are still open |
| Tooling | Simulator with known truth, 81 tests in four layers, two benchmarks |

## Next, in order

1. **Run on real data.** One pedigree callset (CEPH 1463) in each DeepVariant
   mode. Fix what breaks: multi-allelic handling (split or model them),
   indels as their own stratum, sites without AD, contigs to exclude.
2. **Relatedness and pedigree check.** Implemented:
   `scan/sketch.py:relatedness_check` computes KING-robust relatedness at
   the reference sites on GRCh37/GRCh38 (vcq's own, no longer peddy's;
   docs/decisions/0014), the sex check uses the scan's X counts, trios whose
   child-parent relatedness contradicts the pedigree are excluded before the
   scan, and the checks are recorded in `RunResult.pedigree_check` (JSON
   schema 2). Relatedness
   now also runs without a pedigree, and ancestry is projected on every
   human run (docs/decisions/0011), and
   samples that look contaminated are no longer judged (on one real
   2,924-sample cohort six of them had made 16,075 false "relative" pairs;
   0014). Still to do: validate against peddy or PLINK 2 on a cohort with
   known relationships; show the check
   in the report. Close relatives among founders now leave the carrier
   spectrum (and so the spectrum fit and `rarefaction`) but stay in the
   frequency classes (docs/decisions/0012).
3. **Strata.** Variant class (SNV, insertion, deletion), allele-frequency bin,
   and region context from BED files. Counters gain a stratum axis; estimators
   return one estimate per stratum. This is the largest structural change
   left, so do it before adding more estimators.
4. **Human bundle.** A gnomAD bundle can now be weighted by the cohort's
   inferred ancestry labels and the carrier spectrum is stratified by label
   (docs/expectations/gnomad.md). `vcq bundle gnomad` builds a bundle from
   gnomAD sites VCFs; one has been built from real gnomAD sites VCFs
   for chr22 exomes and run on a 2,924-sample exome cohort. Still to do:
   build and ship whole-genome and whole-exome bundles (who builds what,
   genomes versus exomes: decision 0017, proposed), supervised
   ancestry proportions so AMR and admixed samples enter the fit
   (docs/design/popgen-expectations.md, "Ancestry: proportions next"), and
   common-variant recall, frequency concordance, mutation spectrum and
   constraint estimators.
5. **A sensitivity estimator that needs no extra input,** so a VCF-only run
   can produce a score. `sharing` now gives one whenever the cohort holds
   close relatives that the relatedness check finds, with no pedigree; a cohort of
   unrelated people still needs a bundle, controls, or trios.
6. **IBD segments from IBS** and the estimators that depend on them (IBD
   discordance, private variants versus IBD coverage).
7. **Scoring completion.** Done: estimator-agreement statistics (Q, I^2,
   tau^2, leave-one-out influence, agreement index;
   docs/decisions/0008-estimator-agreement.md), not yet feeding the grade;
   merged-input detection and bounds
   (docs/decisions/0009-merged-input-bounds.md); the paired bootstrap for
   comparisons (docs/decisions/0010-paired-bootstrap.md). Still to do:
   population goodness-of-fit statistics and the fit index (needs reference
   callsets), per-stratum pooling, a block bootstrap interval on a single
   callset's score, per-sample/per-stratum differences and ranking reversals
   in comparisons; check the merged detection thresholds on real joint and
   merged callsets, simulate partially merged input (DeepVariant `RefCall`
   `0/0`s), and show the score range and `missing_as` readings in the report.
8. **Report completion.** Stratum filters, exports, MultiQC module, headless
   browser tests (tabs are smoke-tested in Node with the DOM stubbed, not
   looked at in a browser). Population-genetic panels: Spectrum and Sharing
   tabs exist; per-sample novelty (observed variants absent from gnomAD)
   is computed with a version-4 gnomAD bundle (`novel_per_mb`,
   `meta.novelty`, `novel_sites.tsv`).
9. **Performance.** Compute modes exist (`--mode sketch|quick|full`): sampled
   modes scan a seeded subset of genomic windows and lower the evidence grade
   (see docs/superpowers/specs/2026-11-23-compute-modes-design.md). Sketch
   mode's ancestry and relatedness panels await items 2 and 4. Profiled on a
   2,924-sample exome BCF: reading was about three quarters of scan time,
   and AD was decoded twice (fixed). Still to do: per-window scan jobs
   instead of per-contig, one reused worker pool; move hot paths to numba
   with a pure-Python twin; consider a compiled reader; make the
   per-chromosome QC table divide by scanned (not whole-contig) length in
   sampled modes.
10. **Validation and release.** GIAB and pedigree truth against hap.py;
    documentation site; PyPI and Bioconda.

## Known gaps and biases in the prototype

- Validated on simulated data only.
- Singleton-based false-positive estimators (`allele_fraction`, `titv`,
  `rarefaction`, `transmission`) do not see errors that recur at the same
  site in several samples. In simulation they read about 10% low when a
  tenth of errors are recurrent; `hemizygous` does see them.
- `transmission` overestimates sensitivity by a few points: it cannot see
  dropout shared by parent and child, and a missed het in the "hom-ref"
  parent inflates the common transmission rate.
- `rarefaction` intervals are wide and depend on the panel matching the
  cohort.
- `spectrum` reads sensitivity 0.05 to 0.07 high with concentrated
  dropout (docs/validation.md), so it is reported but not pooled
  (decision 0013). A per-window miss rate could let it back in.
- No sensitivity estimator runs on a bare VCF, so no score is produced
  without a pedigree, controls, or a bundle.
- Without a pedigree every sample is a founder. Detected relatives are
  pruned from the carrier spectrum only; they stay in the singleton classes
  that `titv`, `allele_fraction` and `transmission` use. Third-degree and
  more distant relatives are not detected.
- The missing-singletons flag (decision 0018) uses thresholds guessed from
  one cohort (`s1 / s2 < 1` at 50 or more people; observed below a quarter
  of the bundle's expected singletons). It detects gross loss only. It has
  not been checked on a real callset that keeps singletons.
- Multi-allelic records are skipped and counted.
- Merged-input bounds cover only `transmission`; with a plain `./.` merge its
  "unknown" reading has no data, so the score range is one-sided there. The
  report does not yet draw the range.
- Paired comparison intervals resample samples and blocks together, which
  is conservative, and they do not model estimator bias that differs
  between callsets (precision differences are biased slightly low in
  simulation). Unpaired comparisons still use the independent formula.
- Throughput is a few million genotypes per second per core; a
  1,000-sample whole genome would take CPU-hours until the hot loop is
  optimized.
