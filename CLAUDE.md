# vcq: notes for Claude Code

vcq estimates the precision and sensitivity of a multi-sample VCF without a
truth set. This file is the working brief. Read it first, then
`docs/ROADMAP.md` for what to build next.

## Where things are

- `docs/design/`: the design document and implementation plan (the source of
  truth for scope and decisions). If it is empty, ask the user to export both
  tabs of the design document to Markdown and put them there.
- `docs/architecture.md`: how the code is laid out and why.
- `docs/ROADMAP.md`: what the prototype does, what is stubbed, what is next.
- `docs/decisions/`: short records of decisions already made. Do not
  relitigate them silently; add a new record if one needs to change.

## Commands

```bash
pip install -e ".[dev]"            # setup
pytest                             # fast suite (unit, property, integration), ~10 s
pytest -m slow                     # statistical recovery tests, ~40 s
python benchmarks/validate_simulation.py   # estimates vs simulated truth
python benchmarks/performance.py           # scan throughput
vcq simulate --out example/        # example data with known error rates
vcq run x.bcf --assay exome --targets capture.bed   # exome: rates per target Mb
ruff check src tests && ruff format --check src tests
```

## Rules of the codebase

1. **Only `src/vcq/scan/reader.py` imports cyvcf2.** Estimators receive
   `Counters` and never see a VCF.
2. **Counters are sums.** Every field in `Counters` must merge by addition, so
   the parallel scan equals the serial scan. `tests/property/test_counters.py`
   enforces this; extend it when you add a field.
3. **One estimator, one file, one docs page, tests.** See
   `docs/how-to-add-an-estimator.md`. `tests/test_registry.py` fails if the
   docs page or recovery test is missing.
4. **Two shared units.** Estimators return `FP_PER_MB` (false-positive
   non-reference genotype calls per sample per Mb) or `SENSITIVITY`. Convert
   inside the estimator so estimators stay directly comparable.
5. **Skipping is a value.** Return `Skipped(name, reason)`; never raise for
   missing inputs.
6. **Public API is what `src/vcq/__init__.py` exports.** Changing it, the CLI
   flags, or the JSON schema is a versioned change (bump
   `results.SCHEMA_VERSION` for the JSON).
7. **The report reads JSON only.** `report/` does no statistics.
8. **Plain code.** Pure functions on numpy arrays, frozen dataclasses,
   NumPy-style docstrings with units and shapes, type hints. Comments explain
   why, not what.
9. **Never state a validation result you have not run.** Numbers in
   `docs/validation.md` and the README come from `benchmarks/`; regenerate
   them when behaviour changes.

## Decisions already made by the project owner

- Name: `vcq`. Python on cyvcf2. Interactive HTML report.
- Humans (GRCh38) first; non-human species are deferred.
- `--assay genome|exome` (default genome). Exome needs `--targets BED`
  (padding 50 bp); rates are per target Mb; sampled modes are genome-only
  (decision 0016).
- Only autosomes 1-22 and X are analysed, named with or without `chr`
  (`GenomeConfig.analyzed`, decision 0015).
- Pedigree is optional. On GRCh37/GRCh38, every run (every mode, with or
  without a pedigree) checks relatedness (vcq's own KING-robust check,
  `scan/sketch.py:relatedness_check`, decision 0014) and projects ancestry
  onto the 1000 Genomes panel peddy ships (`scan/ancestry.py`; decision
  0011). Both read the same ~24,000 reference sites in one pass. A
  supplied pedigree is checked as a file (decision 0030: issues are red
  flags; parent links, not family IDs, define families) and against the
  genotypes, and contradicted trios are dropped, as are trios with a
  parent-child pair too thin to judge (under 5,000 usable sites, a failed
  sample; decision 0032);
  cryptic relatives are reported but stay founders. Frequency classes,
  singleton counts and the spectrum are all over one unrelated set
  (founders minus close relatives), and transmission counts a singleton
  only in its carrier parent (decision 0033). `--no-peddy` turns both checks off. peddy is a core dependency
  for its reference panel only. Samples that look contaminated (excess
  heterozygosity and relatedness to most of their ancestry group) are
  not judged for relatedness (0014).
- Per-sample outlier flags compare a sample with its predicted ancestry
  group (at least 10 samples), else the whole cohort, because
  heterozygosity differs by ancestry.
- IBD segments are to be inferred internally from IBS on unphased genotypes
  (IBIS / KING style), from common high-confidence SNVs only.
- gVCF reference-confidence blocks are deferred.
- Both joint-genotyped and merged single-sample VCFs must be supported;
  merged input is detected and gets bounded estimates (decision 0009;
  thresholds untested on real data).
- No summary score (decision 0021, superseding 0013): each estimator's
  estimate is reported with its interval, beside estimator-agreement
  statistics (decision 0008, `vcq.agreement`). Goodness-of-fit statistics
  are required; the population fit index, which needs reference callsets,
  does not exist yet.
  `vcq compare` was removed (decision 0020, superseding 0010): callsets are
  assessed one at a time with `vcq run`.
- Positive controls measure recall directly (implemented).
- Per-chromosome variant distribution view (implemented). Each autosome has
  its own expectation: gnomAD's density on that chromosome for the
  sample's group (bundle version 5), else the same chromosome's ancestry-
  group median (decision 0022). With a version 6 bundle the table also
  splits each chromosome's calls into gnomAD PASS, filtered and absent
  variants, and the heatmap shows each sample's ratio at PASS variants by
  default (decision 0025). Accessible-base denominators and a GC residual diagnostic are
  deferred.
- Difficult regions (segdups, false dups, centromeres, telomeres, PAR, six
  named loci; `src/vcq/data/difficult/`) are set aside from every main
  estimate by default on GRCh37/GRCh38 and shown as their own slice
  (`difficult` table); no estimator runs on them yet. Bundles split the
  same way (gnomAD version 8, empirical 3); an older bundle turns the
  split off with a warning, a mismatched one is an error (decision 0026).
  `--no-difficult` turns it off; `--difficult BED` adds regions.
- The headline leads (decision 0029, `src/vcq/headline.py`, JSON
  `headline`, schema 17): false calls per sample per estimate with plain
  labels and status tags, the spread of the usable estimates and an
  agreement sentence (from `fit.autosomal`, hemizygous excluded), one
  recall reading by a fixed fallback order (controls with at least 10
  scored, transmission, sharing, spectrum; last resort any reading that
  ran), spectrum, not measured, cohort, red flags. The terminal summary
  and the report's Summary tab render it; 0021 and 0008 stand.
- gnomAD-absent sites get one likely cause each (decision 0027,
  `src/vcq/novel.py`): `artifact-shaped`, `other representation`,
  `gnomAD blind spot`, `unexplained`; thresholds provisional (one real
  callset, checked on its version 9 rerun). They change no estimate.
- `titv` is calibrated against gnomAD's expected singleton transition
  fraction when the bundle has it (decision 0028), else uses the cohort's
  common variants (tagged `biased high on exomes` on exomes).
- gnomAD bundle version 9 adds 10 bp occupancy bins (territory widened by
  200 bp) and transition densities; a version 8 bundle runs with one
  warning (titv uncalibrated, no gnomAD-neighbour evidence). Empirical
  bundles stay version 3.
- gnomAD bundle version 10 (decision 0031) is a folder:
  `bundle.json`, `core.npz`, and `sites/<contig>.sites`, every variant by
  position with a 16-bit allele-and-status word, zstd in 1 Mb blocks
  (`expectations/variant_index.py`), about 1.4 bytes a variant against 8.5
  (30-bit allele hash for non-SNVs).
  Occupancy comes from those positions. Builds run in parallel
  (`BundleAccumulator`, `--threads`); `scripts/gnomad_bundle/` builds
  whole releases. Versions 2 to 9 still load; vcq writes only 10. Bundles
  are to be hosted on Zenodo (one DOI per version; gnomAD data are CC0),
  so their size matters.

- `--groups FILE` (decision 0034, schema 20): a TSV with a `sample`
  column and one column per grouping; the JSON `groups` section and the
  report's Groups tab give each group's per-sample metric medians, allele
  balance and Ti/Tv (unrelated members), transmission (by het parent),
  transmission error by class, and the variant spectrum (six
  substitutions, ins, del, other) of all calls and singletons beside the
  cohort's. Spectrum, rarefaction, sharing and controls are not split.
  Each grouping is tested (decision 0035, schema 21): Kruskal-Wallis and
  Mann-Whitney U on per-sample values, bootstrap Wald and z tests on
  error fractions, Benjamini-Hochberg within the grouping.

- Every report records what was run (decision 0036, schema 22,
  `src/vcq/provenance.py`): version and commit, command, inputs, settings,
  at the top of the Summary tab. Every plot, table and answer in the report
  opens in plain words and works an example with numbers, for readers from
  first-year graduate students to experts; `tests/report_docs.js` enforces
  it.

- `sharing` (decision 0038, schema 23) subtracts chance sharing with the
  partner's ancestry group's allele frequency and measures recall at
  variants 5 to 20% of the people outside the family carry. `sharing`,
  `transmission` and `--groups` compare the calls they test with variants of
  their own type (decision 0039, schema 24). False-call
  rates depend on cohort size, so `transmission` details also give the rate
  at 500 unrelated samples (`fixed_size`) and transmission by the parent's
  allele fraction (`by_fraction`; decision 0038, schema 25).

- On a run of some chromosomes, a gnomAD bundle's expected number of sites is
  scaled to their own density (`GnomadProvider.with_scanned`, decision 0040,
  schema 26), and `spectrum` and `rarefaction` intervals include that
  factor's error; `rarefaction`'s false calls then stay out of the headline.
  Whole-genome runs are unchanged. Expected het and hom-alt per sample and
  novelty are still genome-wide.

- Male X calls (decision 0041, schema 27): use `Pedigree.males`, not
  `sex == MALE`, wherever male X hets count as errors. It leaves out samples
  whose X genotypes contradict their recorded sex. `hemizygous` is skipped
  when no male has a het X call. A cohort of one sex (20 or more) gets a
  note, not a red flag.

## What the prototype has not seen

Much real data. Accuracy is validated on `vcq.simulate` output only. Two
real runs so far, neither with a truth set (`docs/validation.md`): 1000
Genomes chr22, a smoke test too small for ancestry or relatedness, and a
2,921-sample DeepVariant exome callset, before and after the
difficult-region split (decision 0026) and again with the answer-first
code and a version 9 bundle (calibrated `titv` reads below the other
estimates). Expect
surprises from multi-allelic sites, indels, missing AD, depth variation,
ancestry structure, and scale. `--chroms` restricts a run to named contigs.
