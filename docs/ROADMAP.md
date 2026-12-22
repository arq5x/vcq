# Roadmap

Status of each phase from the implementation plan. "Done" means implemented,
tested, and documented in this repository.

## Done in the prototype

| Phase | What exists |
| --- | --- |
| 0. Skeleton | `src` layout, `pyproject.toml`, public API (`vcq.run`; `vcq.compare` was removed, decision 0020), result dataclasses, JSON schema v1, CI workflow |
| 1. Scan and counters | Single reader, additive counters, per-contig parallel scan, pedigree parsing, sex inference |
| 2. First estimators | `hemizygous`, `allele_fraction`, `titv`, `rarefaction`, `transmission`, `controls`; later `spectrum` (carrier-spectrum error fit against a bundle) and `sharing` (rare-variant sharing between relatives found by the relatedness check or listed in the pedigree) |
| 3. Minimal report | Self-contained HTML with eleven tabs (including Ancestry, Relatedness, Spectrum, Sharing), linked sample selection, deep links (`#genome:label`) |
| 4. Bundle (partial) | Bundle format, builder, and empirical provider, exercised on a simulated panel; gnomAD projection provider (`expectations/gnomad.py`, `reader.gnomad_sites`) and carrier-spectrum fit statistics (`stats/sfs_fit.py`), validated on msprime simulations only |
| 6. Agreement (partial) | Estimator-agreement statistics, merged-input bounds; the summary score was removed (decision 0021) |
| Exome support | `--assay exome --targets BED`: per-target-Mb rates, off-target counting, controls outside targets, bundles matched by BED fingerprint, simulated exomes (decision 0016); strata are still open |
| Difficult regions | Segdups, false dups, centromeres, telomeres, PAR and six named loci set aside from every main estimate on GRCh37/GRCh38 and reported as their own slice (table, intervals, bins, per-sample ratios); bundles split the same way (gnomAD 8, empirical 3); measured on a 2,921-sample exome callset (decision 0026) |
| Answer first, phases 1 and 2 | gnomAD-absent sites classified by likely cause (decision 0027); control misses with a call nearby counted; `titv` calibrated against gnomAD's expected singleton Ti/Tv (0028); gnomAD bundle 9 (occupancy bins, transition densities); the headline: false calls per sample, recall with a fallback order, spectrum, not measured, cohort, red flags, in the terminal summary and a Summary report tab (0029, JSON schema 17). Spec: docs/superpowers/specs/2026-12-19-answer-first-design.md |
| Groups | `--groups FILE`: per-sample metric medians, allele balance, Ti/Tv, transmission (by het parent) and its error by class of change, and variant spectra of all calls and singletons, for the cohort and every group of every grouping column; a Groups report tab (decision 0034, schema 20) |
| Tooling | Simulator with known truth, 810 tests in four layers (699 in the fast suite, 111 slow), two benchmarks |

## Next, in order

1. **Answer first, phase 3, and follow-ups from phases 1 and 2.** Phase 3
   of the plan in "Making vcq simpler to read" (out of scope of the
   answer-first spec): five report tabs, metric renames, CLI flag changes,
   merging `rarefaction` into `spectrum`, prebuilt bundles. Follow-ups
   (the version 9 rerun of the exome callset is done, docs/validation.md):
   whether `titv`'s one-third transition fraction for errors fits real
   callers, since calibrated it reads below the other estimates; a heatmap title stating "no
   chromosome-wide loss" when none is found, which needs a per-chromosome
   flag in the JSON (there is none yet, so the title was not added);
   shipped annotation tracks (gnomAD calling intervals, GIAB
   low-complexity) for more authoritative absent-site labels.
2. **Run on real data.** One pedigree callset (CEPH 1463) in each DeepVariant
   mode. Fix what breaks: multi-allelic handling (split or model them),
   indels as their own stratum, sites without AD, contigs to exclude.
3. **Relatedness and pedigree check.** Implemented:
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
4. **Strata.** Variant class (SNV, insertion, deletion), allele-frequency bin,
   and region context from BED files. Counters gain a stratum axis; estimators
   return one estimate per stratum. This is the largest structural change
   left, so do it before adding more estimators.
   The difficult-region split (decision 0026) already scans a second full
   `Counters` for the difficult slice; running the estimators on it is the
   first two-stratum case. Open from 0026: whether the `spectrum` fit, the
   singleton check, `rarefaction` and the per-sample het and hom-alt
   residuals need carrier counts split by gnomAD status (PASS, filtered,
   absent); on the exome callset the main slice still reads `scale_ratio`
   1.068 and singletons 1.091 of gnomAD with 2.9% of its calls at
   filtered or absent variants. Also from 0026: look at the real GRCh38
   report's difficult-region bin tracks in a browser (only smoke-tested
   with a stubbed DOM). The split costs about 5% CPU time on the exome
   callset (426.65 against 407.92 s user).
5. **Human bundle.** A gnomAD bundle can now be weighted by the cohort's
   inferred ancestry labels and the carrier spectrum is stratified by label
   (docs/expectations/gnomad.md). `vcq bundle gnomad` builds a bundle from
   gnomAD sites VCFs; one has been built from real gnomAD sites VCFs
   for chr22 exomes and run on a 2,924-sample exome cohort. Bundles are
   now compact folders (version 10, decision 0031, proposed: 73 MB for the
   V8 exome against 281 MB) built in parallel, and
   `scripts/gnomad_bundle/` builds whole releases; a gnomAD genomes chr22
   bundle is 18 MB. Still to do: build the whole-genome bundle on a
   cluster, a `vcq bundle fetch` that downloads and checks a named bundle,
   and hosting. Then ship whole-genome and whole-exome bundles (who builds what,
   genomes versus exomes: decision 0017, proposed), supervised
   ancestry proportions so AMR and admixed samples enter the fit
   (docs/design/popgen-expectations.md, "Ancestry: proportions next"), and
   common-variant recall, frequency concordance, mutation spectrum and
   constraint estimators.
6. **A sensitivity estimator that needs no extra input,** so a VCF-only run
   reports sensitivity. `sharing` now gives one whenever the cohort holds
   close relatives that the relatedness check finds, with no pedigree; a cohort of
   unrelated people still needs a bundle, controls, or trios.
7. **IBD segments from IBS** and the estimators that depend on them (IBD
   discordance, private variants versus IBD coverage).
8. **Agreement completion.** Done: estimator-agreement statistics (Q, I^2,
   tau^2, leave-one-out influence, agreement index;
   docs/decisions/0008-estimator-agreement.md); the summary score, pooling
   and grade were removed (docs/decisions/0021-no-summary-score.md);
   merged-input detection and bounds
   (docs/decisions/0009-merged-input-bounds.md). The paired bootstrap for
   comparisons was built and then removed with `vcq compare`
   (docs/decisions/0020-remove-compare.md). Still to do:
   population goodness-of-fit statistics and the fit index (needs reference
   callsets); check the merged detection thresholds on real joint and
   merged callsets, simulate partially merged input (DeepVariant `RefCall`
   `0/0`s), and show the `missing_as` readings in the report.
9. **Report completion.** Stratum filters, exports, MultiQC module, headless
   browser tests (tabs are smoke-tested in Node with the DOM stubbed, not
   looked at in a browser). Population-genetic panels: Spectrum and Sharing
   tabs exist; per-sample novelty (observed variants absent from gnomAD)
   is computed with a version-4 gnomAD bundle (`novel_per_mb`,
   `meta.novelty`, `novel_sites.tsv`).
10. **Performance.** Compute modes exist (`--mode sketch|quick|full`): sampled
   modes scan a seeded subset of genomic windows and lower the evidence grade
   (see docs/superpowers/specs/2026-11-23-compute-modes-design.md). Sketch
   mode's ancestry and relatedness panels await items 3 and 5. Profiled on a
   2,924-sample exome BCF: reading was about three quarters of scan time,
   and AD was decoded twice (fixed). Still to do: per-window scan jobs
   instead of per-contig, one reused worker pool; move hot paths to numba
   with a pure-Python twin; consider a compiled reader; make the
   per-chromosome QC table divide by scanned (not whole-contig) length in
   sampled modes. On the 2,921-sample exome BCF with `--threads 4`, real
   time is close to user time (415.89 s real, 426.65 s user; decision
   0026), so the run is mostly serial or I/O-bound: find where.
11. **Validation and release.** GIAB and pedigree truth against hap.py;
    documentation site; PyPI and Bioconda.

## Known gaps and biases in the prototype

- Accuracy validated on simulated data only; two real callsets run without a truth set.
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
  dropout (docs/validation.md). A per-window miss rate could fix that.
- No sensitivity estimator runs on a bare VCF without a pedigree,
  controls, a bundle, or close relatives in the cohort; the headline then
  says what to add (decision 0029).
- The absent-site classes (decision 0027) rest on thresholds set from one
  real exome callset and checked only on its rerun, and a `gnomAD blind spot` may be a region gnomAD called
  with no carriers: the bundle does not see AC=0 or multiallelic records.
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
  "unknown" reading has no data, so the range is one-sided there.
- Throughput is a few million genotypes per second per core; a
  1,000-sample whole genome would take CPU-hours until the hot loop is
  optimized.
- Difficult regions (decision 0026) leave the main estimates; no estimator
  runs on them, so a callset's behaviour there is described, not
  estimated. On an exome this leaves clinically important targets (PMS2,
  CYP2D6, RHD/RHCE, SMN1/2, HLA) out of the main recall and rates.
