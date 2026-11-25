# Architecture

vcq is four layers. Each depends only on the ones below it.

```
cli.py            parse arguments, call the API, print a summary
   |
api.py            run(), compare(): orchestrate one assessment
   |
   +-- scan/          read the VCF once -> Counters
   +-- estimators/    Counters -> Estimate (one file per estimator)
   +-- expectations/  what a real population should look like
   +-- scoring/       pool Estimates -> Score
   +-- stats/         pure statistics shared by estimators (spectrum fit)
   |
results.py        RunResult: plain data, serializes to JSON
   |
report/           JSON -> one self-contained HTML file
```

## The flow of one run

1. `scan.reader` yields one `Site` per biallelic record. It is the only
   module that imports cyvcf2.
2. `scan.counters.Accumulator` folds each site into a `Counters` object.
   Every field is a sum, so contigs are scanned in separate processes and
   merged by addition.
   Before the scan, `scan.input_type` decides whether the input is
   joint-genotyped or merged from single-sample calls, using header hints
   and the first records. Merged input changes how the scan reads `./.`.
3. `scan.sketch` supplies the cohort structure: founders, trios, and sex
   (from the pedigree, or inferred from X heterozygosity). On human builds a
   supplied pedigree is first checked against KING-robust relatedness
   (`scan.kinship`, decision 0014), and trios the genotypes
   contradict are dropped before the scan. Relatedness is checked even
   without a pedigree, and `scan.ancestry` projects every sample onto the
   1000 Genomes panel; ancestry groups set the reference for per-sample
   outlier flags (docs/decisions/0011). `sketch.spectrum_set` then prunes
   duplicates and first- and second-degree relatives from the founders to
   give the spectrum set, the only samples `carrier_hist` counts
   (docs/decisions/0012). `carrier_hist` is keyed by `(contig, window,
   stratum)`: `"all"` is the spectrum set, each ancestry label is a
   stratum, and with a gnomAD bundle `"covered"` holds the samples whose
   label maps to one of its groups. The bundle is re-weighted by those
   labels' counts, and `Context.spectrum_stratum` tells estimators which
   stratum the expectation describes. `sketch.relative_pairs` lists close
   relatives (from relatedness and the pedigree) for `Pedigree.relatives`;
   the scan counts their rare-variant sharing per pair, and
   `Context.relatives` names the pairs for the `sharing` estimator.
4. `api.run` builds a `Context` (counters, pedigree, genome sizes, optional
   expectations and controls) and hands it to every registered estimator.
5. Each estimator returns `Estimate` objects in one of two shared units, or
   a `Skipped` with a reason.
6. `scoring.score` pools the estimates and computes the overall score,
   skipping estimates marked `pooled=False` (`spectrum`, decision 0013);
   `scoring.fit.assess` measures how well all the estimators agree.
   For `vcq.compare`, the scan also keeps one `Counters` per genomic block,
   and `scoring.compare` bootstraps score differences from them (paired
   when the callsets share samples).
7. `RunResult` holds everything. `report.build_html` embeds its JSON in the
   template.

`scan.territory` builds the run's `Territory` (genome contigs or padded capture
targets) before the scan. The planner, the reader (off-target records are
counted, not scanned), every per-Mb denominator and bundle matching all take
their lengths from it (decision 0016).

## The ideas that hold it together

**Founders define frequency.** Relatives share rare variants, so frequency
classes (singleton, rare, common) are computed on founders only: samples
with no parent in the cohort. The carrier spectrum goes one step further and
also leaves out close relatives found among the founders.

**A trusted class and a test class.** Most estimators compare a class of
calls that is almost certainly real (common variants, variants seen in
relatives, or rare variants also seen outside a family) with a class under
suspicion (singletons, or variants private to a family). The error rate is the
mixture fraction that explains the difference.

**Two units.** Every estimator reports false-positive calls per sample per
megabase, or sensitivity. That makes pooling a few lines of code and makes
estimators directly comparable in the report.

**Expectations are a plug-in.** Estimators that need to know what a real
population looks like ask an `ExpectationProvider`. Two providers exist:
`expectations.empirical` derives everything from a reference panel's
carrier histogram by hypergeometric subsampling, and `expectations.gnomad`
projects gnomAD's per-group AC, AN and nhomalt to the cohort's size and
ancestry mix (docs/expectations/gnomad.md). `expectations.base.load_provider`
opens either kind of bundle. `stats.sfs_fit` holds the shape, scale and
error fits of a carrier spectrum against an expectation, as pure functions.

## Where to change things

| To do this | Change this |
| --- | --- |
| Read VCFs faster or differently | `scan/reader.py` only |
| Collect a new statistic | `scan/counters.py` (field, `add`, `merge`) and the property tests |
| Add an estimator | New file in `estimators/`; see how-to-add-an-estimator.md |
| Change how estimates combine | `scoring/__init__.py`; bump `SCORE_VERSION` |
| Change how estimator agreement is measured | `scoring/fit.py`; it shares the standard errors and fit with `pool` |
| Change how callsets are compared | `scoring/compare.py` and `Comparison` in `results.py` |
| Add a plot or tab | `report/template.html`; data comes from `RunResult.to_dict()` |
| Read another reference sites VCF | `scan/reader.py:gnomad_sites` (INFO key spelling is a parameter) |
| Support another build | Add a `GenomeConfig` to `config.BUILDS` |
| Add a command | `api.py` first, then `cli.py` |
