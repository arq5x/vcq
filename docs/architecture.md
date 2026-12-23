# Architecture

vcq is four layers. Each depends only on the ones below it.

```
cli.py            parse arguments, call the API, print a summary
   |
api.py            run(): orchestrates one assessment
   |
   +-- scan/          read the VCF once -> Counters
   +-- estimators/    Counters -> Estimate (one file per estimator)
   +-- expectations/  what a real population should look like
   +-- agreement.py   how well the estimators of each quantity agree
   +-- novel.py       why each gnomAD-absent site is absent (classes)
   +-- stats/         pure statistics shared by estimators (spectrum fit)
   |
headline.py       the run's answer in plain words, from the run's JSON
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
   With `--reference`, the reference around each control is read before the
   scan (`scan/fasta.py`, into `ControlSet.sequence`); the scan keeps each
   control's sample's calls nearby (`Counters.control_nearby`), and the
   `controls` estimator matches them as haplotypes (`haplotype.py`,
   decision 0024).
5. Each estimator returns `Estimate` objects in one of two shared units, or
   a `Skipped` with a reason.
6. `agreement.assess` measures how well the estimators of each quantity
   agree, over every estimate and over the autosomal ones
   (`fit["autosomal"]`, hemizygous left out). Estimates are not combined
   into a score (decision 0021).
7. With a bundle that holds variant positions, `novel.classify` gives each
   gnomAD-absent site (`Counters.novel_sites`: genotype counts and het
   depths) one likely cause, using the gnomAD bundle's occupancy bins
   (`GnomadProvider.gnomad_within`, version 9) and, on exomes, the
   distance to a target edge; `novel.summarize` counts the classes for
   `RunResult.novel` (decision 0027). The classes change no estimate.
8. `RunResult` holds everything. `headline.build` reads its JSON
   (`to_dict()`) and writes `RunResult.headline`: false calls per sample,
   recall, spectrum, not measured, cohort, red flags (decision 0029).
   `RunResult.summary` and the report's Summary tab render the headline;
   `report.build_html` embeds the JSON in the template.
9. `groups.group_table` splits what can be split by sample for the cohort
   and for each group of a `--groups` file (`groups.read_groups`): median
   per-sample metrics, allele balance and Ti/Tv over the group's unrelated
   members, transmission by het parent (`Counters.tx_parent`), and the
   variant spectra (`Counters.spectrum_calls`, `spectrum_single`) into
   `RunResult.groups` (decision 0034), with tests of differences between
   groups from `stats/group_tests.py` (decision 0035).
10. `provenance.record` notes what was run as the run starts (version,
   commit, inputs, settings); the CLI adds the command. It is
   `RunResult.provenance` and opens the report's Summary tab (decision
   0036).

`scan.territory` builds the run's `Territory` (genome contigs or padded capture
targets) before the scan. The planner, the reader (off-target records are
counted, not scanned), every per-Mb denominator and bundle matching all take
their lengths from it (decision 0016).

## Difficult regions

`scan.difficult` loads the run's `DifficultRegions` (the shipped BED for
GRCh37/GRCh38 under `data/difficult/`, plus `--difficult` BEDs and the
PAR): one `Region` per category or named locus, each a `Territory`, so
subtracting and intersecting reuse the territory's interval code. Before
the scan, `api.run` checks the bundle's split with
`expectations.base.check_difficult` (same fingerprint, or an old bundle
that turns the shipped split off; with `--difficult` BEDs an old bundle is
an error) and puts the regions in `RunConfig.difficult`.
The accumulator then sends each site to one of two `Counters`: the main
slice, or `difficult` when the site is in any region. Sites in the
difficult slice are also added to `scan.tallies.RegionTallies`: per
region, per-sample calls and cohort totals per interval and per 10-kb or
100-kb bin, autosomes and PAR only. All are sums, so `ScanResult` merges
them like the counters. Estimators, the chromosome table, windows and
per-sample metrics read the main `Counters` and divide by the territory
less the regions (`meta.territory`'s `main_` sizes).
`difficult_table.difficult_table` turns the difficult counters, the
tallies and the bundle's per-region expectations
(`GnomadProvider.nonref_by_region`) into `RunResult.difficult`: rows,
intervals ranked by excess, bins, and per-sample ratios. It runs no
estimator. Bundles apply the same regions when built
(`build_provider(..., difficult=)`, `build_bundle`), so observed and
expected cover the same bases (decision 0026).

## The ideas that hold it together

**One unrelated set defines frequency.** Relatives share rare variants, so
frequency classes (singleton, rare, common), the singleton counts that
scale error fractions to false calls per Mb, and the carrier spectrum are
all computed over one set: samples with no parent in the cohort, minus
close relatives found by genotype (decisions 0012, 0033). Without a
pedigree that is everyone but cryptic relatives. A singleton is judged in
its carrier: transmission counts it only when the het parent is that
carrier.

**A trusted class and a test class.** Most estimators compare a class of
calls that is almost certainly real (common variants, variants seen in
relatives, or rare variants also seen outside a family) with a class under
suspicion (singletons, or variants private to a family). The error rate is the
mixture fraction that explains the difference.

**Two units.** Every estimator reports false-positive calls per sample per
megabase, or sensitivity. That makes estimators directly comparable in the
report and in the agreement statistics.

**Expectations are a plug-in.** Estimators that need to know what a real
population looks like ask an `ExpectationProvider`. Two providers exist:
`expectations.empirical` derives everything from a reference panel's
carrier histogram by hypergeometric subsampling, and `expectations.gnomad`
projects gnomAD's per-group AC, AN and nhomalt to the cohort's size and
ancestry mix (docs/expectations/gnomad.md). `expectations.base.load_provider`
opens either kind of bundle. A gnomAD bundle's variants live in
`expectations.variant_index` (by position, one zstd block decoded at a
time, docs/decisions/0031); the scan asks it, through
`RunConfig.known`, whether each variant is in gnomAD and whether gnomAD
filtered it. `stats.sfs_fit` holds the shape, scale and
error fits of a carrier spectrum against an expectation, as pure functions.

## Where to change things

| To do this | Change this |
| --- | --- |
| Read VCFs faster or differently | `scan/reader.py` only |
| Collect a new statistic | `scan/counters.py` (field, `add`, `merge`) and the property tests |
| Add an estimator | New file in `estimators/`; see how-to-add-an-estimator.md |
| Change how estimator agreement is measured | `agreement.py` |
| Add a plot or tab | `report/template.html`; data comes from `RunResult.to_dict()` |
| Change what the summary leads with | `headline.py` (pure functions over the run's JSON), then `results.py` (terminal) and the Summary tab |
| Change the absent-site classes or thresholds | `novel.py` (named constants); record it in decision 0027 |
| Read another reference sites VCF | `scan/reader.py:gnomad_sites` (INFO key spelling is a parameter) |
| Support another build | Add a `GenomeConfig` to `config.BUILDS` |
| Add a command | `api.py` first, then `cli.py` |
| Change the shipped difficult regions | `scripts/build_difficult_regions.py`, then `scripts/difficult_regions_doc.py` for docs/difficult-regions.md; rebuild bundles (new fingerprint) |
