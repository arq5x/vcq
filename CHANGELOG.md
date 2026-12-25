# Changelog

## Unreleased

- **A few women read as male no longer spoil two estimates (decision 0041,
  JSON schema 27).** Someone recorded as female with few X heterozygotes is
  read as male, and their real X calls counted as errors in `hemizygous` and
  taught `allele_fraction` the wrong error shape. Samples whose X genotypes
  contradict the pedigree are now left out of both.
- **`hemizygous` is skipped when no male has a heterozygous X call.** It read
  0 false calls for callers that never write one.
- **An `allele_fraction` estimate worth less than half a call is 0**, not a
  number such as 1e-35, so it no longer sets the headline's range.
- **A note when 20 or more people are all of one sex.** It is not a red flag.
- **Runs of some chromosomes are compared with those chromosomes (decision
  0040, JSON schema 26).** With a gnomAD bundle, `spectrum` and `rarefaction`
  expected the genome-wide number of sites per Mb everywhere. gnomAD's chr22
  has only 80 to 83% of it, which read as missed calls and hid false ones.
  The expected number now follows the chromosomes scanned, and the interval
  includes the error of that correction. `rarefaction`'s false calls are kept
  out of the headline on such runs. The main slice's expected calls in the
  difficult-region table follow too. Whole-genome runs do not change.
- **Lost regions show as a block in the window plot.** Each dropout window
  is shaded up to 1. A window with no calls had a bar of no height and
  looked like an assembly gap.
- **A warning when `--window` rules out gnomAD's expectation.** gnomAD's
  per-window sums come in 100 kb bins; another size, such as 250 kb,
  compares windows with the median window and cannot see a region that is
  gone. vcq used to switch without saying so.
- **False-call rates at one cohort size (decision 0038, JSON schema 25).**
  A smaller cohort has more singletons, so the same calls give a higher
  rate. `transmission` now also reports the rate for 500 unrelated people,
  and the report says that rates depend on cohort size. A new table splits
  transmission by the parent's reads, which tells false calls from
  genotypes missed in children.
- **False calls are judged against variants of the same type (decision 0039,
  JSON schema 24).** `transmission`, `sharing` and `--groups` compare SNVs,
  indels and variants sharing a position each with their own kind. One
  pooled recall was too low for singletons, which are mostly SNVs, and hid
  false calls. The report adds recall by type from relatives.
- **`sharing` no longer reads 100% recall in mixed cohorts (decision 0038,
  JSON schema 23).** Chance sharing is subtracted with the allele's
  frequency in the relative's own ancestry group, not the whole cohort, and
  recall is measured at variants carried by 5 to 20% of the people outside
  the family, not 1 carrier to 20%. Estimates from relatives change in every
  cohort.
- **A region removed completely is now flagged (decision 0037).** With a
  gnomAD bundle, windows with no record where gnomAD expects calls are
  listed as dropout. They used to vanish from the table, the report and
  `regions.bed`.
- **The report records what was run (decision 0036, JSON schema 22).**
  `provenance` holds the vcq version and git commit, library versions,
  start time, directory, the command as typed, every input with its size,
  date and SHA-256 (files up to 50 MB) and every setting. The Summary tab
  opens with it. Paths and the command appear in the report: check them
  before sharing it.
- **Explanations for every reader.** Every plot and table opens in plain
  words and works an example with numbers; every tab has a list of key
  terms. The Error Profiles tab uses the methods' plain names, and each
  card shows how its number was calculated, with the report's own figures.
- **The Summary tab explains its answers.** The cohort line, false calls
  per sample, missed calls, frequency spectrum, not measured and red flags
  each have an "About this answer" panel: the calculation step by step, a
  worked example, how to read it and its limits. False calls and missed
  calls explain every method and show the report's own arithmetic.
- **Fixed: samples missing from the chromosome heatmap.** Sample IDs that
  are all digits were placed by their numeric value, which hid most rows
  of a large cohort and misplaced the selection box. Every sample now has
  its own row, and the plot grows with the cohort.
- **Tests of differences between groups (decision 0035, JSON schema 21).**
  For each grouping, per-sample metrics and per-sample spectrum shares are
  compared with Kruskal-Wallis and Mann-Whitney U, and allele balance,
  Ti/Tv and transmission error fractions (overall and by class) with
  bootstrap Wald and z tests; q-values are Benjamini-Hochberg within each
  grouping. The Groups tab now leads with a box plot of a chosen per-sample
  metric, adds a table of tests, and draws every spectrum as bars: the
  cohort beside a chosen group or every group, with bootstrap intervals and
  a * on classes that differ. `group_tests.tsv` is written beside the
  report.
- **Results by group, and variant spectra (decision 0034, JSON schema
  20).** `--groups FILE` takes a TSV with a `sample` column and one column
  per way of grouping the samples (sequencing centre, generation, sex,
  ...). For every group the run reports median per-sample metrics, allele
  balance and Ti/Tv over its unrelated members, transmission by the het
  parent's group, transmission error by class of change, and the variant
  spectrum (six substitutions, insertions, deletions, other) of all calls
  and of singletons, beside the cohort's. New counters
  `spectrum_calls`, `spectrum_single` (per sample) and `tx_parent` (per
  trio, het parent and class). The report gains a Groups tab, shown with
  the cohort alone when no file is given; `groups.tsv` is written beside
  the report. See docs/groups.md.
- **Frequencies over one unrelated set (decision 0033, JSON schema 19).**
  Singleton, rare and common are defined over the spectrum set (founders
  minus close relatives found by genotype), as the carrier spectrum
  already was, so `singletons_per_mb`, allele balance, Ti/Tv and the
  per-sample `singletons` describe the same variants the spectrum counts.
  Transmission counts a singleton only when the het parent is its
  carrier; singletons a non-founder parent inherited are counted apart
  (`n_inherited`, `t_inherited`, `error_fraction_vs_inherited` in the
  details). Trio cohorts with unrelated parents do not change. On the
  980-sample WGS pedigree callset transmission rose from 0.086 to 0.127
  false calls per Mb (228 to 337 per sample): two thirds of the
  singleton events it had counted were inherited, already transmitted
  once. Allele balance moved from 0.0114 to 0.0122.
- **Trios that cannot be checked are left out of transmission (decision
  0032).** A trio whose child-parent pair has too few usable relatedness
  sites to judge (under 5,000, as for a failed library) is now excluded,
  as contradicted trios already were, with the reason in
  `excluded_trios`. Unjudged pairs say why (`not judged: 609 usable
  sites, 5,000 needed`). Nothing changes when relatedness is not checked.
  On the 980-sample WGS pedigree callset two failed founders were parents
  in ten trios that transmitted common variants at about 0.65.
- **Transmission by class of site** (JSON schema 18). The transmission
  estimate's details gain `by_class`: both rates and the error fraction
  for biallelic SNVs, biallelic indels, and alleles that share their
  position with another record (split multi-allelic records, often
  repeats). The reader marks such sites (`Site.shares_position`) and the
  counters split the trio counts (`Counters.tx_by_class`); the report
  shows a table under the trio plot. The pooled estimate is unchanged. On
  normalised chr22 of a 980-sample WGS pedigree callset the error
  fraction was 0.03 for SNVs, 0.07 for indels and 0.22 for shared
  positions, mostly repeat-length disagreements at real sites
  (docs/validation.md).
- **gnomAD bundles are folders of compact files (bundle version 10,
  decision 0031, proposed).** `vcq bundle gnomad --out` now names a folder:
  `bundle.json` (metadata, and every other file with its size and SHA-256),
  `core.npz` (the frequency grid as integer counts and `float32` mean
  frequencies, and the large sums) and `sites/<contig>.sites` (every
  gnomAD variant by position, with a 16-bit allele-and-status word,
  compressed with zstd in 1 Mb blocks; variants other than SNVs carry a
  second 16-bit word, so their alleles are told apart by a 30-bit hash).
  Occupancy is read from those positions, so the `.occupancy.npz` file is
  gone. On the Agilent V8 exome bundle, with a first 14-bit draft: 73 MB
  against 281 MB. On gnomAD v4.1 genomes chr22 with 30-bit codes: 18 MB
  for 9.77 million variants (sites 1.44 bytes a variant), which scales to
  about 0.9 GB for a whole genome (about 7 GB in version 9). A run with the version 10 exome bundle gave the same report as
  version 9 on the 2,921-sample exome callset, except one absent indel
  whose allele code matched a gnomAD indel at the same position (88,030
  novel sites against 88,031) and estimates moved in about the 8th digit;
  the allele code was then widened from 14 to 30 bits, after which the
  chr22 genome bundle merged none of its 9,769,004 variants (14 bits
  merged 341).
  Versions 2 to 9 still load; vcq writes only version 10. A `--out` ending
  in `.json` is refused. New dependency `zstandard`, on Python below 3.14
  only.
- **`vcq bundle gnomad --threads N`** reads the sites in parts of about
  20 Mb in parallel and merges them (`BundleAccumulator`; the merge equals
  one pass). The exome bundle took 299 s with 8 workers, against 1,343 s
  in one process. `RunConfig.known` is now any lookup with `status()`
  (a version 10 `VariantIndex`, or `KeyLookup` over version 4-9 keys);
  `RunConfig.known_filtered` is gone (internal API).
- **`scripts/gnomad_bundle/`** builds bundles from the public gnomAD
  release: `extract.sh` streams and slims each chromosome in parallel
  chunks (chr22 of v4.1 genomes: 2 min 37 s, 377 MB), `build.sh` runs
  every step, and `slurm.sh` submits it to a cluster.

- **The PED file is checked, and parent links join families** (decision
  0030). Problems in the file itself (a parent under another family ID, a
  parent whose sex contradicts their role, a duplicated ID, a loop, a parent
  without a row, VCF samples not in the PED) are red flags, a table in the
  report's Relatedness tab, and `pedigree_check.ped_issues` in the JSON.
  Expected relatedness now follows parent links across family IDs; before,
  a parent filed under another family ID made a whole branch "contradict"
  the pedigree and dropped its trios from transmission.
- **Faster rare-variant sharing in large pedigrees.** The per-site sharing
  count looped in Python over every relative pair of every carrier; it is
  now vectorized, with identical counts. On a 980-sample genome in
  multi-generational pedigrees (9,110 relative pairs) the scan fell from an
  estimated 14.2 to 3.6 CPU-hours (1.0 without relatives).
- **`vcq run` shows its progress on stderr.** Each step (load bundle,
  relatedness and ancestry, input check, scan, estimates, write report) is
  named when it starts and timed when it ends, and the scan has a bar by
  genome position with the time left, fed from every worker. On a terminal
  the bar redraws in place; in a log it prints a line every 5%. `--quiet`
  turns it off (new CLI flag). `vcq.run` gains a `progress` argument,
  silent by default.
- **Fixed: a `--chroms` run that leaves out X said "no X chromosome in the
  VCF".** The hemizygous skip reason, and the summary's recurrent-errors line
  that quotes it, now say "no X chromosome in this run".
- **Fixed: `--chroms` runs counted positive controls on other contigs as
  missed.** A run restricted to chr22 reported "0 of 54 positive controls
  found" for BRCA controls on chr13 and chr17. A control on a contig the
  run did not scan (outside `--chroms`, or one vcq never analyses, such as
  Y) is now labelled `contig not scanned` and set aside from recall, like a
  control outside the exome targets (`details.n_not_scanned`). Counts
  below one false call per sample now print with two significant digits
  (`0.043`, not `0.0`); the agreement sentence says how many of the
  agreeing estimates are uninformative; with no sample's sex inferred the
  sex line says so and why (`headline.cohort.sex_note`).
- **The answer first** (decisions 0027 to 0029, JSON schema 17, additive).
  A run's JSON gains
  `headline` (`vcq.headline.build`): false calls per sample per estimator
  with status tags and the spread of the estimates (`precision`), one
  recall estimate chosen in the order positive controls (at least 10
  scored), transmission, sharing, spectrum (`recall`, or a message saying
  what to add when none ran), the frequency-spectrum fit (`spectrum`),
  what the estimates leave out (`not_measured`), the cohort's sexes and
  ancestry (`cohort`) and `red_flags` (each `{"key", "text"}`, like
  `not_measured`'s items). `recall.min_controls` carries the controls
  threshold. `spectrum` gives `singleton_ratio` on its own and
  `bin_ratio_range` over bins of two or more carriers with at least 30
  observed sites, since the bins are shares at equal totals and excess
  singletons push every other bin below 1. Also new in schema 17: `novel`,
  gnomAD-absent sites and calls per sample by likely cause (with
  `neighbourhood_checked` and `unchecked`, so a bundle without occupancy
  is not read as "no blind spots"), with
  `novel_sites.tsv`'s evidence columns (`het`, `hom_alt`, `hom_ref`,
  `het_ab`, `inbreeding_f`, `gnomad_within_10bp`, `gnomad_within_200bp`,
  `target_edge_distance`) and `class`; each estimate's `label`;
  `meta.singletons_per_mb`; `fit.autosomal` (the fit without
  hemizygous); the controls estimate's `n_missed_nearby` and
  `recall_setting_aside_nearby`; titv's `reference` and
  `ti_fraction_expected`. Each estimate in the headline carries status
  tags (`uninformative`, `lower bound only`, `outlier`, `biased high on
  exomes`, `panel-dependent`, `unreliable: no singletons`, `unknown as
  <reading>`); the agreement sentence reads `fit.autosomal`. When no
  reading is informative, recall falls back to any sensitivity reading
  that ran (controls with fewer than 10 scored say so); the message
  naming what to add appears only when none ran.
- **Absent-site classes** (decision 0027). Each gnomAD-absent site gets
  one likely cause, first match wins: `artifact-shaped` (pooled het
  allele balance outside 0.35 to 0.65 with 20 het reads, or |F| above 0.3
  with 5 hom-alt expected; sites with 10 carriers or more),
  `other representation` (a gnomAD record within 10 bp, or another
  absent site within 10 bp with the same carriers, both with 10 or more),
  `gnomAD blind spot` (no gnomAD record within 200 bp) or `unexplained`.
  Recurrent means at least 1% of samples and at least 5. Thresholds are
  provisional. The classes change no estimate. A contig the bundle did
  not read gives no blind spots.
- **titv calibrated from gnomAD** (decision 0028). With a version 9
  gnomAD bundle `titv` compares singletons with gnomAD's expected
  transition fraction for singletons in a cohort of this size and
  ancestry instead of the cohort's common variants; otherwise it runs as
  before, tagged `biased high on exomes` on an exome. Exome `titv`
  estimates are expected to read lower when rerun with a version 9
  bundle (not yet measured on a real callset).
  `benchmarks/simulate_panel.py`'s `simulate` takes an optional
  `ti_fraction` for the new slow recovery test.
- **Controls: misses with a call nearby.** The controls estimate's details
  count missed controls whose sample has a call within 5 bp
  (`n_missed_nearby`) and give recall with those set aside
  (`recall_setting_aside_nearby`); its value is unchanged. The headline
  raises a red flag when there are any.
- **Terminal summary and report lead with the headline** (decision 0029).
  `RunResult.summary()` now opens with the cohort, calls per sample, false
  calls per sample with the agreement sentence, recall and its
  alternatives, the frequency spectrum, what was not measured, then per
  method tables in false calls per sample and recall with plain labels
  and tags; the agreement index, Q and I² leave it (they stay in the JSON
  and the report). The report gains a Summary tab, first and default,
  rendering the headline with the spectrum counts plot and both method
  plots; reports without a headline say they predate it. Across the
  report, plain words replace "main slice", "territory", "KL bits" and
  "jackknife SE", colour scales label their ends, plot titles state the
  conclusion where the JSON gives one, and panels with no input are
  hidden.
- **gnomAD bundle version 9** (decisions 0027, 0028): 10 bp occupancy
  bins (where gnomAD has a biallelic record with carriers, PASS or
  filtered) over the territory widened by 200 bp, saved as
  `<bundle>.occupancy.npz`, and transition densities per spectrum cell,
  which calibrate titv against gnomAD's expected singleton Ti/Tv and let absent sites be compared with gnomAD's
  neighbourhood. A version 8 bundle still runs, with a warning: titv is
  uncalibrated and no absent site is called a gnomAD blind spot. Rebuild
  with `vcq bundle gnomad` for both; an exome bundle's regions file must
  now reach 250 bp past the targets (README, step 1). Empirical bundles
  stay version 3.
- **Difficult regions set aside** (decision 0026, JSON schema 16). On
  GRCh37 and GRCh38 every run now sets segmental duplications, false and
  collapsed duplications, centromeres, telomeres, the PAR and six named
  loci (17q21.31, 5q13, 7p22, 22q13, 1p36, 6p21.3) aside from every main
  estimate, the chromosome table, the windows, novelty and the per-sample
  residuals, and divides by the territory less those regions. **Main
  estimates therefore shift when a callset is rerun.** The regions are
  shipped with their sources (`src/vcq/data/difficult/`) and documented in
  docs/difficult-regions.md. They are reported as their own slice: a
  "Difficult regions" panel in the Genome summary tab (one row per
  category and locus, intervals ranked by excess, bins along each region,
  per-sample ratios), JSON `difficult`, and the exports
  `difficult_regions.tsv`, `difficult_intervals.tsv` and
  `difficult_samples.tsv`. Positive controls inside a region have status
  `difficult region` and leave the main recall; the controls estimate's
  details gain `n_difficult` and `difficult_recall` (recall of those
  controls, `null` without any). The run summary lists the Mb set aside
  per region.
- **Main-slice counts.** With the split on, `meta.n_sites` counts the
  main slice only, and genome window rows gain `main_bp` (main bases in
  the window); windows with fewer than 5,000 main bases are dropped, as
  exome windows with fewer target bases are. `meta.off_target_fraction`
  (exome) counts records in both slices. `meta.novelty` describes the
  main slice and gains `n_novel_sites_difficult`; `novel_sites.tsv` lists
  the difficult regions' novel variants too, after the main slice's, with
  a new `slice` column (`main` or `difficult`).
- **Python API.** `vcq.run`'s `difficult=[BED, ...]` and `split=True` mirror
  `--difficult` and `--no-difficult`; `RunResult.difficult` holds the
  table; `Context.difficult` gives estimators the regions set aside
  (`None` with the split off).
- **New options.** `--difficult BED` (repeatable; a fourth column names the
  category) and `--no-difficult` on `vcq run`, `vcq bundle gnomad` and
  `vcq bundle build`. `vcq regions [--build] [--difficult BED] [--targets
  BED --padding N]` lists the regions and their Mb (in the targets, with
  `--targets`). `vcq bundle build --chroms` builds a panel bundle from
  some contigs.
- **Bundle versions: gnomAD 8, empirical 3.** Bundles set the same regions
  aside, store the main slice's sums, and (gnomAD) expected calls per
  region, interval and bin. A run accepts a bundle with the same regions'
  fingerprint (with `--chroms`, the unrestricted one); an older bundle
  turns the shipped split off with a warning, but is an error with
  `--difficult` BEDs; a mismatched one is an error. gnomAD bundle meta
  records `n_difficult_sites`.
  Rebuild bundles to use the split.
- **New metadata.** `meta.difficult` (status, fingerprint,
  `bundle_fingerprint`, sources, each region's Mb and `territory_mb`);
  `meta.territory` gains `main_autosome_mb`, `difficult_autosome_mb`,
  `main_x_mb` and `difficult_x_mb` (its `fingerprint` is now the main
  territory's); `meta.bundle_unseen_contigs` (contigs the run covers that
  an empirical bundle's panel lacks, with a warning); empirical bundles
  record `meta.contigs`.
- **Chromosomes and windows at gnomAD PASS variants** (decision 0025, JSON
  schema 15). gnomAD's expectations count its PASS variants only, so with
  a version 6 or later gnomAD bundle the chromosome table gains
  `ratio_pass` (each sample's ratio with calls at variants gnomAD filtered
  or lacks left out) and window rows compared with gnomAD gain
  `ratio_pass` and `flag_pass`. The heatmap and window plot show the PASS
  count by default, with one switch to all calls (`ratio` and `flag`,
  unchanged). `regions.bed` uses the PASS flags when present.
- **Frequency spectrum as shares of variants.** A second plot under "Does
  the frequency spectrum have the expected shape and size?" shows each bin
  of the number of individuals as its share of all variants, with the
  bin's number of variants on hover and the total in the title. Expected,
  fitted and neutral curves are scaled to their own totals (shape only).
  JSON schema 14: the spectrum estimate's `details.curve` gains `sites`
  and `total_sites`.
- **Positive controls matched as haplotypes** (decision 0024, JSON schema
  13). `vcq run --reference FASTA` (uncompressed, with a `.fai` index):
  a control not found at its own site is matched against its sample's
  calls within 100 bases by comparing haplotypes on the reference, so a
  variant shifted within a repeat or split into several records counts as
  `detected, different representation` (`matched_as` names the calls). A
  control whose REF disagrees with the reference is `reference differs`
  and left out of recall. Every missed control lists its sample's nearby
  calls (`nearby`), with or without a reference.
- **Windows against gnomAD** (decision 0023, JSON schema 12, bundle version
  7). With a version 7 gnomAD bundle, each window in "Where is the genome
  incomplete?" is its calls per person over gnomAD's expected non-reference
  genotypes per person in the same window and target bases, for the run's
  ancestry mix, instead of over the median window; `meta.window_reference`
  names the reference. Window rows give the share of calls at
  gnomAD-filtered and absent variants (version 6+ bundles), shown in the
  hover and as a line in the zoomed-in view. Exome windows need 5,000 target
  bases (was 1,000). Rebuild bundles to get per-window expectations.
- **Interactive genome windows.** "Where is the genome incomplete?" shows
  the whole genome with chromosomes in karyotype order (1 to 22, X),
  labelled once each; clicking a label or a window shows that chromosome's
  windows by position, p arm to q arm, with buttons to step between
  chromosomes. The y axis stops at 3.5 times the median window (clipped
  windows are counted; hover gives values).
- **"Individuals", not "carriers".** The report and the missing-singletons
  red flag say "individuals" (sites in one individual, the number of
  individuals with the variant) and "frequency spectrum". Code names, JSON
  keys and the `novel_sites.tsv` column are unchanged.

- **Smooth carrier spectrum plot.** "Sites per Mb by number of carriers" is
  full width, on log axes, as sites per Mb per carrier count in log-spaced
  bins whose number grows with the log of the cohort size
  (`vcq.stats.sfs_fit.log_bins`, `per_carrier`). The fit's classes are
  unchanged. JSON schema 11: the spectrum estimate's `details.curve`.

- **Calls by gnomAD status per chromosome.** Under the chromosome heatmap,
  the share of each chromosome's calls at variants gnomAD filtered and at
  variants gnomAD lacks. gnomAD's expectation counts PASS variants only, so
  these shares explain hot columns: on a real exome callset chr7, chr15
  and chr21 matched gnomAD at PASS variants. gnomAD `BUNDLE_VERSION` 6
  stores the filtered variants' keys (`<bundle>.filtered.npy`); older
  bundles still load without the breakdown. JSON schema 10: the chromosome
  table's `gnomad_status`.

- **Spectrum fit about 15 times faster.** The miss-rate grid thins one
  expected spectrum (`vcq.stats.binomial.thin`) instead of recomputing the
  provider's spectrum at each of 101 miss rates, and gnomAD spectra use a
  log-gamma binomial (`vcq.stats.binomial.binom_pmf`) instead of
  `scipy.stats.binom.pmf`. Both are exact to rounding: estimates on two
  real exome callsets were unchanged. A 2,924-sample exome run fell from
  about 34 minutes to about 2.

- **Per-chromosome expectations** (decision 0022). The chromosome heatmap
  compares each autosome with its own expectation: gnomAD's density on that
  chromosome for the sample's gnomAD group (bundle version 5,
  `GnomadProvider.nonref_per_mb_by_contig`), else the median of the same
  chromosome in the sample's ancestry group. Columns are now comparable.
  gnomAD `BUNDLE_VERSION` 5; versions 2 to 4 still load and fall back.
- **Neutral reference on the spectrum and discovery plots.** The carrier
  spectrum, SFS, discovery curve and private-variant plots draw the
  neutral constant-size expectation (`vcq.stats.neutral`), with Watterson's
  theta from sites with two or more carriers. Reference only; no estimate
  uses it.
- **Sample sizes marked.** The discovery and private-variant plots mark the
  VCF's sample count, the unrelated set, the people the fit counts and any
  bundle limit; the carrier-spectrum axes state them.
- JSON schema 9: `neutral_per_mb`/`neutral_ratio` (spectrum),
  `neutral`/`private_neutral`/`people` and `sfs[].neutral` (rarefaction);
  the chromosome table's `expected_per_mb` and `expected_by_group` are per
  chromosome.

- **No summary score** (decision 0021, superseding 0013). The overall
  score, pooled precision and sensitivity, the evidence grade, pooling,
  `vcq.Score`, `vcq.scoring` and score versions are removed, with
  `docs/score.md`. Each estimator's false positives per Mb and sensitivity
  are reported with their intervals; the terminal groups them by quantity
  and marks estimates fitted to a callset without singletons
  `[unreliable: no singletons]`. Estimator agreement stays, as
  `vcq.agreement` (was `vcq.scoring.fit`; docs/agreement.md). JSON schema
  8 drops `score`, `pooled`, `meta.score_version` and each estimate's
  `pooled`; the simulated truth drops `score` and `precision`.
  `Context.point_only`, used only by the removed comparison bootstrap, is
  gone.
- **`vcq compare` removed** (decision 0020, superseding 0010). The
  command, `vcq.compare`, `vcq.Comparison`, `comparison.json`, the paired
  bootstrap (`vcq.scoring.compare`), per-block scanning and counter
  resampling are gone, with their tests and
  `benchmarks/validate_comparison.py`. Assess each callset with `vcq run`
  and the same arguments. A single run's output is unchanged.
- **Simpler report.** Five tabs instead of eleven: Genome summary
  (chromosome heatmap, window density; the default), Sample Summary
  (per-sample metrics, ancestry, het/hom-alt residuals against gnomAD),
  Popgen Summary (carrier spectrum, rarefaction, private variants, SFS,
  Ti/Tv, allele fraction), Relatedness (relatedness check, rare-variant
  sharing) and Error Profiles (context numbers, one card per estimator
  with its false positives per sample per Mb and sensitivity, estimator
  agreement plots, every estimate, positive controls, transmission).
  Deep links use the new slugs (`#popgen-summary`); the old tab names
  still open the tab that now holds their views. The report shows no
  summary score, grade, pooled estimate or pooled band, and reads none of
  those fields; the Compare tab and the callset picker are gone. The
  missing-singletons red flag sits above the tabs on every tab. New look:
  a white page, Jost and IBM Plex Sans (with Futura and system fallbacks
  offline), and a Wes Anderson palette (Darjeeling, Grand Budapest,
  Fantastic Mr. Fox) whose five series colours are distinguishable for
  every pair under protan and deutan simulation; the obs/exp heatmap is
  a blue-grey-red diverging scale with a neutral midpoint. Works down to
  phone width.
- **The report documents itself.** Every plot and table
  has an "About this plot" control: hover or focus shows, and a click
  pins, how it is made, how to read it, the theory behind it, its limits,
  and the docs page it comes from. The text restates
  `docs/estimators/*.md` and `docs/score.md`; `tests/report_docs.js`
  fails if a plot or table has no entry.
- **Report exports.** Every plot has buttons to download its data as CSV
  (one row per point: trace, x, y, error-bar bounds, hover text; heatmaps
  one row per cell) and the image as PNG or SVG; the plot toolbar is now
  always visible. Every table has a "Download CSV" bar with all fields of
  its rows, not only the columns shown. The header has "Download report
  JSON". Plotly's Chart Studio buttons ("Share chart"), which sent the
  data to an outside site, are removed.
- **Missing-singletons flag** (decision 0018). Every run checks the carrier
  spectrum of the spectrum set. It flags the callset when singleton sites
  are fewer than two-carrier sites (at least 50 people) or, with a bundle,
  below a quarter of the expected singletons per Mb. The flag is a red
  line under the score, a banner at the top of the report, and
  `meta.singletons` in the JSON (schema 7). When the flag is raised,
  `spectrum`, `rarefaction` and `titv` still run but are reported with a
  caveat and not pooled (score version 0.5, decision 0019). The terminal
  marks every unpooled estimate `[not pooled]`.
  A GLnexus `DeepVariantWES` cohort whose allele qualities never reached
  `min_AQ1` (35) had 0.15 singletons per doubleton and scored 84.4 on a
  sensitivity pinned at 0.500. The thresholds are guesses from that one
  cohort.
- gnomAD bundles keep sites on X outside the PAR out of the spectrum
  (known only, `meta.n_hemizygous_x`), as the scan does. gnomAD counts an
  XY person once in `AN` there, so `AN / 2` undercounted people; on the
  full v4.1 exome bundle 250 frequency cells had a carrier frequency above
  one and `carrier_spectrum` failed with a NaN. Rebuild gnomAD bundles.

- **`vcq bundle gnomad`** builds a gnomAD bundle from sites VCFs (local or
  over HTTPS), with `--assay exome --targets --padding` like `bundle build`.
  Per-chromosome files can be passed together; each file's contigs come
  from its index. Contigs no file covers are left out (the denominator is
  the covered territory, the fingerprint the whole BED's), so a chr22-only
  bundle matches `--chroms chr22`. `vcq bundle` now has two actions,
  `build` and `gnomad`; `vcq bundle build` is unchanged. The README has
  the pre-processing steps and a chr22 example. `--weights` sets the
  fallback ancestry mix for runs that cannot infer ancestry.
- gnomAD bundles built by `vcq bundle gnomad` record non-PASS variants with
  carriers as known (`gnomad_sites(filtered=True)`, `meta.n_filtered`);
  only PASS sites enter the spectrum. A PASS-only bundle called common
  `AS_VQSR`-filtered variants novel in nearly every sample.
- `GnomadProvider.carrier_spectrum` stops each group's binomial far in its
  tail (mean + 12 SD + 12) instead of summing to `n`; results match the
  full sum to machine precision. With the cached hypergeometric table
  (`empirical.subsample_pmf`), a chr22 exome run with a real gnomAD
  bundle (56,149 frequency cells, 2,924 samples) took 110 s, where the
  old code ran past 10 minutes before it was stopped.
- The spectrum diagnostics write `null` for an observed/expected ratio
  where the expectation is zero (it was `Infinity`, which is not JSON).

- **Novelty against gnomAD.** gnomAD bundles (version 4) record which
  variants gnomAD holds (`<bundle>.variants.npy`, 64-bit keys of
  chrom:pos:ref:alt). A run with such a bundle reports each sample's
  `novel_per_mb`, a `meta.novelty` summary against the bundle's expected
  novel calls, and `novel_sites.tsv` (docs/expectations/gnomad.md). JSON
  schema 6. A diagnostic; the score is unchanged.
- `reader.gnomad_sites` reads the all-of-gnomAD totals in the format's own
  spelling (`AC_joint` for the v4 joint release; before, it looked for `AC`
  and skipped every joint site), errors when a file lacks them, and yields
  each site's `(chrom, pos, ref, alt)`. A record that overlaps two
  neighbouring regions is read once.
- Parallel scans make one job per contig that holds records
  (`reader.contigs_with_records`, one index lookup per contig) instead of
  one per contig in the header. A GRCh38 header declaring 3,367 contigs,
  24 with records, had made `--threads 8` spend minutes opening the file
  for empty alt and decoy contigs.
- Faster reading: `reader.iter_sites` decodes FORMAT AD once per record
  (`gt_ref_depths` and `gt_alt_depths` each decoded it again) and gives
  htslib two decompression threads (`reader.DECODE_THREADS`). Counters are
  unchanged. On a 2,924-sample exome BCF (chr1-22 and X, 441,881 sites)
  the scan took 75 s instead of 134 s in one process and 18 s instead of
  25 s with `--threads 8` (Apple M1 Max; a one-off measurement, not a
  benchmark in `benchmarks/`).
- **Score version 0.4:** `spectrum` is reported but not pooled
  (docs/decisions/0013). New `Estimate.pooled` (default true; in the JSON
  estimates); `scoring.score` and the comparison bootstrap skip unpooled
  estimates, the agreement statistics keep them. On the validation
  simulation this brings the score back within 0.9 points of the truth.
  The report draws unpooled estimates hollow and labels them "not pooled".
- Report: new **Spectrum** tab (samples pruned from the carrier spectrum
  and why, gnomAD weights and samples not covered, observed over expected
  by carrier bin with shape and scale, the fit by ancestry label, and
  per-sample het and hom-alt residuals by label) and **Sharing** tab
  (sharing of rare and of family-private variants by relationship against
  nominal r, and by pair). The Overview lists pruned and not-covered
  samples. Per-sample rows gain `expectation_group`, `het_per_mb`,
  `expected_het_per_mb`, `het_residual_z` and hom-alt equivalents (gnomAD
  bundle and inferred ancestry only), standardized by a delete-one-contig
  jackknife (new additive counters `chrom_het`, `chrom_homalt`). The
  novelty panel in the design is not built: it needs a gnomAD site lookup
  during the scan.
- New estimator `sharing`: rare-variant sharing between close relatives
  (duplicates, parent-child, siblings, second-degree; nominal r of 1, 0.5,
  0.5, 0.25), from peddy's judged pairs and the pedigree's trios. Sites
  private to a pair's family give the false share of calls; rare sites a
  heterozygous carrier shares with a few people outside the family give
  sensitivity, after subtracting sharing not by descent from the IBD
  probabilities. Bootstrap over families. New per-pair counters
  (`Counters.private_inf` and kin, `Pedigree.relatives`,
  `Context.relatives`). It needs no bundle, so a VCF of related people now
  has a sensitivity estimate without a pedigree.
- New estimator `spectrum`: fits a miss rate and singleton false positives
  to the carrier spectrum against the bundle's expectation
  (`stats.sfs_fit.fit_errors`), with a window block bootstrap; reports
  shape (KL bits per site) and scale (observed over expected sites), and
  with a gnomAD bundle the same fit per ancestry label. Works with either
  bundle kind: `EmpiricalProvider.carrier_spectrum` and the
  `ExpectationProvider` protocol now take `miss`. It overestimates
  sensitivity under concentrated dropout (docs/validation.md), so it is
  not pooled (see above).
- Ancestry sets a gnomAD bundle's weights: labels map to gnomAD groups
  (AFR afr, EAS eas, SAS sas, EUR nfe; `expectations.gnomad.LABEL_TO_GROUP`),
  each weighted by its share of the spectrum set; AMR, UNKNOWN and groups
  the bundle lacks are left out and counted (`spectrum.covered`,
  `spectrum.not_covered`). gnomAD bundles are now version 2: per-group
  sums, so `GnomadProvider.with_weights` gives exact expectations for any
  mix, and zero-weight groups stay in the bundle. `carrier_hist` is keyed
  by `(contig, window, stratum)`: `"all"`, one stratum per ancestry label,
  and `"covered"` with a gnomAD bundle (`Counters.strata`,
  `Counters.carrier_windows`, `Context.spectrum_stratum`).
- The carrier spectrum (`Counters.carrier_hist`, and so `rarefaction`) is
  counted over a spectrum set: founders with duplicates and first- and
  second-degree relatives pruned (`scan.sketch.spectrum_set`; most pairs
  first, ties by missing genotypes at the ancestry sites). New
  `Counters.n_spectrum`, `Pedigree.spectrum`, `meta.n_spectrum`, and a
  top-level `spectrum` record (status, samples pruned and why). **JSON
  schema 3.** Nothing changes when relatedness does not run (simulated
  builds, single chromosomes, `--no-peddy`).
- gnomAD expectations merged from the prototype: `vcq.expectations.gnomad`
  (`GnomadProvider`, `build_provider`) projects per-group AC, AN and nhomalt
  to the cohort; `vcq.scan.reader.gnomad_sites` reads a sites VCF;
  `vcq.stats.sfs_fit` has shape, scale and error fits, a window block
  bootstrap and a two-callset comparison. `--bundle` now accepts either
  bundle kind (`expectations.base.load_provider`); `rarefaction` runs on a
  gnomAD bundle unchanged. Docs: docs/expectations/gnomad.md. Benchmark:
  `benchmarks/validate_gnomad_projection.py` (simulated only; no real
  gnomAD file has been read yet).
- Report: new **Ancestry** tab (PC1-PC4 of the 1000 Genomes projection by
  label, low-confidence samples outlined, table with each sample's outlier
  reference group) and **Relatedness** tab (related, duplicate, and
  pedigree-contradicting pairs on relatedness against IBS0, a pairs table,
  and the trios excluded); the trio plot moves to a **Transmission** tab.
  A check that did not run shows its reason, and the Overview lists
  duplicates, unexpected relatives, pedigree contradictions, and ancestry
  counts.
- Pair relationships are classified by vcq (`relationship`: duplicate,
  parent-child, siblings, second-degree, unrelated). peddy's own
  parent-child call labelled a sibling pair with 0.6% IBS0 as parent and
  child; vcq calls parent-child only below 0.3% IBS0.
- `vcq.simulate.simulate_reference_cohort`: real 1000 Genomes genotypes
  from peddy's panel at its GRCh37 sites, under their real sample IDs
  (`vcq/data/1kg_phase3_samples.txt`; peddy ships none, and its rows follow
  the phase 3 release order, checked against the chr22 VCF), with a planted trio and sibling,
  a duplicate, a false pedigree trio, and an undeclared child.
  `tests/integration/test_reference_cohort.py` runs ancestry and peddy
  relatedness on it for real and renders every report tab in Node
  (`tests/report_smoke.js`; skipped without Node).
- Ancestry and relatedness run by default on GRCh37/GRCh38, in every mode,
  with or without a pedigree (docs/decisions/0011). Each sample is
  projected onto peddy's 1000 Genomes panel (`ancestry` top-level field;
  `ancestry`, `ancestry_probability` per sample). Per-sample outlier flags
  and the chromosome view's expected density now compare a sample with its
  ancestry group (at least 10 samples) or else the whole cohort
  (`outlier_reference`; `chromosomes.expected_by_group`). Without a
  pedigree, peddy's relatedness check reports unexpected relatives and
  duplicates and excludes nothing. Skipped with a reason on other builds,
  on single chromosomes (too few reference sites), or with `--no-peddy`,
  which now turns off both checks. **peddy and scikit-learn are now core
  dependencies**; the `pedigree` extra is kept empty for compatibility.
- The reader no longer prints cyvcf2's "no intervals found" warning for
  every empty region query (contigs declared but absent, sampled windows in
  gaps).
- Pedigree validation with peddy (optional extra `pedigree`): on GRCh37/GRCh38
  a supplied PED is checked for relatedness and sex; trios whose child-parent
  relatedness contradicts it are excluded from the transmission estimator,
  and contradicted pedigree sexes are re-inferred. Recorded in the new
  top-level `pedigree_check` field and `meta.n_trios_listed`; **JSON schema
  version 1 -> 2**. Skipped with a reason (never an error) without peddy, on
  other builds, or when peddy fails. See
  docs/decisions/0007-peddy-reads-the-vcf.md.
- New `--no-peddy` flag (`vcq.run(..., peddy=False)`, `RunConfig.check_pedigree`)
  turns the pedigree check off; `pedigree_check` is then recorded as skipped
  with reason "disabled by user". On by default. CLI and API addition; the
  JSON shape is unchanged from schema version 2.
- Estimator agreement: Cochran's Q, I^2, tau^2, and leave-one-out influence
  per pooled quantity, plus an agreement index, in `RunResult.fit`, the new
  top-level `fit` key of `report.json` (schema version 2), and the terminal
  summary. Reported beside the score; the score, pooling, and grade are
  unchanged (score version stays 0.2). See
  docs/decisions/0008-estimator-agreement.md.
- Merged input (VCFs merged from single-sample calls, for example with
  `bcftools merge`) is detected from the share of non-variant genotypes that
  are `./.` or `0/0` without depth, plus `bcftools merge` header lines. The
  detection and its evidence are recorded in `RunResult.input`, and
  `--input-type auto|joint|merged` (`vcq.run(input_type=...)`) overrides it.
  For merged input, `transmission` reports bounds (unknown genotypes read as
  hom-ref, or kept unknown). The score is pooled per reading, its interval
  spans both, and the grade is lowered one letter. Score version 0.3.
  JSON schema version 2: top-level `input`, `missing_as` on estimates (and in
  `estimates.tsv`), and `input_type`/`views` on the score. New `Counters`
  fields: `homref`, `homref_nodepth`, and four `*_u` transmission counts.
  `vcq simulate --merged missing|ref` also writes each callset as a merge.
  See docs/decisions/0009-merged-input-bounds.md.
  Estimator agreement (`fit`) uses the hom-ref reading, so each estimator
  counts once.
- Paired bootstrap for `vcq compare`: when two callsets hold the same
  samples, score, precision, and sensitivity differences get intervals from
  resampling samples and genomic blocks jointly across both callsets
  (`method: "paired_bootstrap"`); otherwise the old independent formula is
  used and `reason` says why (`method: "unpaired"`). See
  docs/decisions/0010-paired-bootstrap.md.
  With merged input, replicates use the hom-ref reading.
  - API: `vcq.compare(..., replicates=200, units="both")`; `Comparison` gains
    `replicates`, `seed`, `units`, `differences()`, and `to_dict()`;
    `difference()` adds `method`, `reason`, and, when paired, `precision`,
    `sensitivity`, `replicates`, `failed`, `seed`, `units`, `block_size`.
    Comparing a callset with itself now gives a zero-width interval.
  - API: `Context.point_only` (default `False`); built-in estimators skip
    their own interval work when it is set.
  - CLI: `vcq compare --replicates N`; `--seed` also seeds the bootstrap.
  - Output: `vcq compare` writes `comparison.json` (schema version 1) and
    prints the differences. The paired bootstrap adds nothing to per-callset
    `report.json` and does not change `SCORE_VERSION`.
- Compute modes (`--mode sketch|quick|full`): `sketch` triages a small seeded
  window sample, `quick` estimates from a seeded sample with a lowered
  evidence grade, `full` is unchanged and the default. Sampled runs carry a
  `sampled` flag and bump the score version to 0.2.
- Per-Mb rates now divide by the length actually scanned, not every contig the
  header declares, and fall back to the build's reference length when a header
  omits it (no more `inf` densities on headerless VCFs). See
  docs/decisions/0005-per-mb-denominator.md.
- `GRCh37` and `b37` builds added; `check_build` warns when the header's
  contig lengths or names disagree with `--build`.
- Variant class (SNV/insertion/deletion/MNV) counted per site
  (`meta.class_sites`); see docs/decisions/0006-variant-class-axis.md.
- Per-sample outlier flags are suppressed below a minimum cohort size.
- `--chroms` (comma-separated) and `chroms=` on `vcq.run`/`vcq.compare`
  restrict a run to named contigs. The scan, the sampled-window plan, the
  window total, and every per-Mb denominator cover only those contigs;
  recorded as `meta.chroms` (`null` when unrestricted). Unknown or excluded
  contig names are an error.
- Fix: windowed scans (sketch/quick, and region queries) counted a record
  twice when it spanned a window edge; a window now keeps only records whose
  POS lies inside it.
- `--build` help lists every build (GRCh38, GRCh37, b37, sim).

## 0.0.1 (prototype)

- Single-pass scan with additive, mergeable counters; per-contig parallelism.
- Estimators: hemizygous, allele_fraction, titv, rarefaction, transmission,
  controls.
- Empirical expectations bundle built from a reference panel.
- Random-effects pooling, overall score (score version 0.1), evidence grade.
- Self-contained interactive HTML report; TSV, BED, and JSON outputs.
- Simulator with known truth; unit, property, integration, and statistical
  tests; validation and performance benchmarks.
- Validated on simulated data only.
