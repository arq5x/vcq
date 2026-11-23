# Design document: a truth-free quality assessment tool for joint-called VCFs

Nov 23, 2026 · @Aaron

## Summary

This document proposes a Python tool (`vcq`) that estimates the precision and completeness of a joint-called VCF without a truth set. It reads one or more VCFs, applies a panel of population-genetic and data-driven estimators, and writes a single interactive HTML report plus machine-readable tables.

The motivating problem is that the same samples called in different modes (DeepVariant exome, WGS, or unfiltered) yield very different variant counts per sample, with no direct way to tell which callset is closest to the truth.

The core principle is that real germline variation obeys rules that errors do not. Real variants are inherited, shared between relatives, sit on haplotypes, follow a known mutation spectrum, and accumulate sublinearly with sample size. Each estimator measures departure from one of those rules and converts it into an approximate false-positive or false-negative rate.

Most estimators share one structure: a trusted reference class (common known variants, or relatives) and a test class (private or mode-specific variants), with the error rate estimated as a mixture fraction. The estimators rest on nearly independent assumptions, so their agreement is itself evidence, and the report shows them side by side.

## Scope

Version 1 targets human germline SNVs and short indels in multi-sample, diploid VCFs, whether joint-genotyped or merged from single-sample calls. The design keeps species and demography in configuration so that other organisms can be added later without changing estimator code. Non-human support is not built or tested in version 1.

### Goals

- Estimate false-positive and false-negative rates per callset, per sample, and per stratum (variant class, allele-frequency bin, genomic context), each with an interval.
- Compare two or more callsets of the same samples and say whether the variants unique to one are real.
- Flag outlier samples, sites, and regions, in the manner of peddy and somalier.
- Run from a VCF alone. A pedigree, positive controls, and extra callsets improve the estimates but are optional.
- Produce one self-contained interactive HTML report and plain-text tables for pipelines.

### Non-goals for version 1

- Structural variants, copy-number variants, and tandem repeats.
- Somatic or mosaic callsets, where allele-fraction expectations differ.
- Filtering or recalibrating the VCF. The tool reports; it recommends thresholds but does not rewrite calls.
- Read-level evidence. BAM or CRAM files are not required or read. gVCF reference-confidence blocks are also deferred to a later version.
- Replacing truth-set benchmarking (hap.py, rtg vcfeval) where a truth set exists.

### Inputs

| Input | Required | Used for |
| --- | --- | --- |
| Multi-sample VCF or BCF, indexed, with GT and ideally AD, DP, GQ; joint-genotyped or merged from single-sample calls | Yes | All estimators |
| Species and build configuration | Yes (human GRCh38 ships as default) | Sex chromosomes, pseudoautosomal regions, strata, expectations |
| Reference bundle | Yes for demography-dependent estimators | Expected curves, known common sites, constraint and mutability tracks |
| Pedigree (PED) | No | Transmission and Mendelian estimators. When present, peddy computes relatedness and checks the pedigree and reported sex; when absent, relatedness is inferred internally |
| Additional callsets of the same samples | No | Marginal-set analysis and capture-recapture |
| Sample metadata (batch, platform, sex, ancestry) | No | Stratification and batch-effect plots; sex and ancestry are inferred if absent |
| Positive-control variants (sample, locus, alleles, expected genotype) | No | Direct recall measurement; calibration check on the truth-free completeness estimators |

### Joint-genotyped and merged inputs

Both input types are accepted. In a merged VCF, a sample with no call at a site may be homozygous reference or uncalled, and without gVCF blocks the tool cannot tell which. The input type is detected from the missingness pattern and can be set with `--input-type joint|merged`.

- **Unaffected estimators.** Per-sample measures that use only called variants run as normal: hemizygous hets, allele-fraction mixture, Ti/Tv, mutation spectrum, common-variant recall, and positive-control recall.
- **Bounded estimators.** Measures that depend on other samples being confidently reference (private variants, the frequency spectrum, rarefaction, transmission, IBD discordance) are computed twice, once treating missing genotypes as reference and once as unknown, and reported as a range.
- **Score and grade.** The overall score uses the range in its interval, and merged input lowers the evidence grade for the affected components.
- **Comparison.** A joint-genotyped and a merged callset of the same samples can be compared directly, which shows what joint genotyping adds.

### Users

Analysts choosing among calling modes or filters, cores releasing cohort callsets, and method developers who want a truth-free readout across many samples.

## Estimators

Each estimator returns a false-positive rate, a false-negative rate, or both, with an interval, for every stratum where it has enough data. The last column says how much each depends on a demographic model, which decides how it generalizes beyond humans.

### Precision: are the calls real?

| Estimator | What it measures | Needs | Demography dependence |
| --- | --- | --- | --- |
| Impossible heterozygotes | Het calls on hemizygous sequence (male non-PAR chrX) and inside long runs of homozygosity; nearly all are errors | Sex, GT | None |
| Singleton transmission | A real parental het singleton transmits about half the time, a false one almost never; precision is about 2 × transmission rate | Pedigree or inferred parent-child pairs | None |
| IBD discordance | Genotypes must match in IBD2 segments and cannot be opposite homozygotes in IBD1 | Relative pairs | None |
| Private variants versus relatedness | Private count regressed on the fraction of the genome not IBD-shared with anyone in the cohort; the intercept estimates false positives per sample | Relatedness, IBD coverage | Low |
| Allele-fraction mixture | Het allele fraction of private or test variants deconvolved against the same sample's common known hets | AD | None |
| Ti/Tv mixture | Transition fraction of a variant class against its expected value and the 1/3 expected of random error | Expected spectrum per stratum | Low (species spectrum) |
| Mutation spectrum | Trinucleotide spectrum of singletons against the germline expectation; excess classes point to artifacts | Reference genome, expected spectrum | Low |
| Four-gamete violations | Site pairs close enough that recombination is negligible should not show all four haplotypes | GT; recombination rate sets the distance | Low |
| Constraint depletion | Real variants are depleted in highly constrained coding regions and pLoF-intolerant genes; errors are not | Constraint tracks, annotation | Low (needs a constraint model) |
| Heterozygote excess | Site-level excess heterozygosity conditional on ancestry, marking paralogs and mismapping | Ancestry groups | Medium |
| Rarefaction slope | Excess linear growth of segregating sites and a floor in private variants per sample as n increases | Expected curve | High |
| Frequency spectrum | Singleton and doubleton excess against the expected spectrum for the sample size | Expected SFS | High |

### Completeness: what is missing?

| Estimator | What it measures | Needs | Demography dependence |
| --- | --- | --- | --- |
| Common-variant recall | Observed non-reference genotypes at known common sites against the count expected per sample | Reference panel frequencies | Medium |
| Frequency concordance | Cohort allele frequency against reference frequency; systematic deflation shows het undercalling | Reference panel frequencies | Medium |
| Observed versus expected density | Synonymous or neutral variant count per exon or window against a mutability model; flags dropout regions | Mutability track | Medium |
| Rarefaction deficit | Proportional shortfall of the observed curve at small n, where errors contribute little | Expected curve | High |
| Heterozygosity versus n | Per-sample heterozygosity should not change with cohort size; drift exposes joint-genotyping artifacts | GT only | None |
| IBD-implied misses | A variant present in one relative and absent in another within a shared segment | Relative pairs | None |
| Positive-control recall | Fraction of user-supplied variants known to be present in specific individuals that the callset detects with the expected genotype | Positive-control file | None |

### Positive controls

When the user knows that particular variants are present in particular individuals, the tool measures recall on them directly. This is the one completeness estimator that needs no model, so it also serves as a check on the others.

- **Input.** A TSV or VCF listing sample, chromosome, position, reference and alternate alleles, and optionally the expected genotype and a free-text source (for example clinically confirmed variants, Sanger validation, array genotypes, or long-read calls).
- **Matching.** Alleles are normalized (left-aligned, trimmed, multi-allelic sites split) before comparison, so representation differences are not counted as misses.
- **Result.** Recall with an exact binomial interval, overall and per stratum where counts allow, plus genotype concordance among detected controls.
- **Miss classification.** Each undetected control is labelled as site absent, called homozygous reference, no-call, filtered, or wrong genotype, with its depth, GQ, and allele fraction when present. The miss type points to the cause: coverage, calling, or filtering.
- **Comparison mode.** Recall is reported per callset, with a per-control table showing which modes recover which variants.
- **Report.** A recall panel on the Overview tab, a per-control table with miss labels, the positive-control estimate on the estimator-agreement plot beside the truth-free completeness estimates, and a `controls.tsv` output file.

Two limits are stated in the report. Controls are ascertained, often from coding or clinically relevant loci, so their recall may not represent the whole genome. And they measure recall only; they say nothing about precision.

### Comparing callsets

- **Marginal-set analysis.** Every estimator above is run on the variants unique to each callset. The extra variants are judged on their own Ti/Tv, known-site fraction, transmission, and allele balance.
- **Capture-recapture.** With three or more callsets, a latent-class model estimates the total number of true variants and each callset's sensitivity and false-positive rate.
- **Threshold curves.** Sweeping GQ or QUAL traces estimated precision against estimated sensitivity, so users can choose an operating point.

### Strata

All estimators are computed per variant class (SNV, insertion, deletion), allele-frequency bin, and genomic context: easy and difficult regions, low mappability, segmental duplications, homopolymers, GC bins, and on or off target for exomes. Strata are BED files named in the species configuration.

### Rarefaction without resampling

The rarefaction curve is computed exactly from per-site carrier counts. For a site with c carriers among N individuals, the probability it is variable in a random subsample of n is:

```latex
P(\text{variable}) = 1 - \binom{N-c}{n} \Big/ \binom{N}{n}
```

Summing over sites gives the expected curve at every n in one pass, and the analogous hypergeometric term gives private variants per sample. Related individuals are pruned or modelled first, because relatives share private variants.

### Combining estimators

Version 1 reports an overall score for each dataset, built from the individual estimators and always shown with its components. It also reports goodness-of-fit statistics and a formal comparison between datasets.

### Overall score

The score is an estimated F-score on a 0 to 100 scale, the harmonic mean of pooled estimated precision P and pooled estimated sensitivity S. This puts it in the same units as truth-based benchmarking, so it can be checked against hap.py results during validation.

```latex
\text{score} = 100 \times \frac{2PS}{P + S}
```

- **Pooling within a stratum.** Estimators of the same quantity are combined on the logit scale with inverse-variance weights and a between-estimator variance term, as in a random-effects meta-analysis. Disagreement between estimators widens the interval instead of being averaged away.
- **Pooling across strata.** Stratum estimates are weighted by the expected number of true variants in each stratum, so the score reflects the whole callset and not just the easy regions.
- **Reported separately by class.** SNVs and indels each get a score, along with the two components, because a single number can hide a trade between precision and sensitivity.
- **Interval.** A block bootstrap over genomic windows and samples gives the interval on the score and on each component.
- **Evidence grade.** Each score carries a grade based on how many independent estimators contributed, whether any were demography-free, and how well they agreed. A VCF-only run with no relatives or controls earns a lower grade than one with pedigrees and positive controls, even at the same score.
- **Stability.** Weights, strata definitions, and the bundle version are frozen per release and written to `report.json` with a score version, so scores are comparable across runs and sites.

### Goodness of fit

Separately from error rates, the report measures how closely the dataset matches the expectation for a real population of its size and ancestry. These statistics need no error model, so they remain meaningful when the estimators are uncertain.

| Statistic | Compares | Measure |
| --- | --- | --- |
| Frequency spectrum fit | Observed and expected site frequency spectrum | Jensen-Shannon divergence, plus per-bin residuals |
| Rarefaction fit | Observed and expected discovery curve | Root-mean-square log ratio across n |
| Spectrum fit | Observed and expected trinucleotide spectrum of rare variants | Cosine distance |
| Transition fraction | Observed and expected Ti/Tv by stratum | Standardized difference |
| Chromosome fit | Observed and expected counts per chromosome | Dispersion of observed over expected ratios |
| Allele-balance fit | Het allele fraction against a binomial with the sample's overdispersion | Kolmogorov-Smirnov distance |
| Frequency concordance | Cohort and reference allele frequencies at known sites | Slope and residual variance |

Each statistic is also shown as a standardized distance relative to its spread across validated reference callsets, and the standardized distances are summarized as one fit index. The fit index is reported beside the overall score, not folded into it, because a callset can fit expectations well while missing variants uniformly.

### Comparing two datasets

The comparison depends on whether the datasets contain the same samples.

- **Paired: the same samples called two ways.** Differences in score, precision, sensitivity, and each fit statistic are computed per sample and per genomic block, then bootstrapped jointly, so the interval on the difference is much tighter than the two separate intervals. The report states which dataset is better overall and lists the strata where the ranking reverses. Marginal-set analysis says whether the variants unique to each are real, and with positive controls a McNemar test compares recall on the same control variants.
- **Unpaired: different cohorts.** Both datasets are first rarefied to a common number of unrelated samples and scored against ancestry-matched expectations, so differences in cohort size and composition are not mistaken for quality. Differences are reported with intervals from independent bootstraps, and the report flags when depth, platform, or ancestry differ enough to make the comparison unreliable.

In both cases the output is a difference with an interval and a plain-language verdict, never two bare scores side by side. Validation must show that score differences track differences in truth-based F-score before the comparison is presented as decisive.

## Demographic models

Estimators never hard-code an expectation. Each one asks an expectation provider for the quantity it needs (an expected rarefaction curve, a site frequency spectrum, a transition fraction, a per-sample count at known sites), and the provider is chosen in configuration. Humans use the empirical provider by default; other species swap in another.

### Three expectation providers

| Provider | How expectations are produced | Best for | Limits |
| --- | --- | --- | --- |
| Empirical panel | Precomputed by running the tool's own procedures on a high-quality reference panel, per ancestry group | Humans; any species with a trusted panel | Inherits the panel's own errors and ancestry coverage |
| Parametric model | Simulated or computed from a named demographic model (for example msprime with a stdpopsim model, or an analytic SFS) with the species' mutation and recombination rates | Species with a published demographic model | Only as good as the model; selection and structure are usually ignored |
| Self-calibrated | Fit from the callset's own high-confidence subset (common variants in easy regions), then projected to rare and difficult classes | Any species, including those with no reference resources | Circular if the high-confidence subset is itself biased; reports wider intervals |

### Human defaults

- **Reference bundle.** Per-ancestry expected curves, spectra, and common-site frequencies built from public high-coverage panels (gnomAD, HGDP and 1000 Genomes), plus GIAB stratification BEDs, a mutability track, and constraint tracks.
- **Ancestry.** Inferred from the VCF by projection onto reference principal components, as in peddy and somalier. Expectations for admixed samples are mixtures weighted by ancestry fraction.
- **Sex.** Inferred from chrX heterozygosity and chrY call rate, then used for the hemizygous estimator.

### What a species configuration declares

- Ploidy, sex-determination system, hemizygous regions, and pseudoautosomal boundaries.
- Mutation rate, recombination rate or map, and generation time, if a parametric provider is used.
- Expected mutation spectrum and transition fraction, or an instruction to learn them from the high-confidence subset.
- Strata BED files and which expectation provider to use for each estimator.

### Graceful degradation

The demography-free estimators (hemizygous hets, transmission, IBD discordance, allele-fraction mixture, capture-recapture) run for any diploid species with no bundle. Demography-dependent estimators are skipped, and labelled as skipped in the report, when no provider is configured.

Some estimators are invalid under particular mating systems. Heterozygote excess assumes random mating, and the run-of-homozygosity estimator is uninformative in outbred species and dominant in selfing or inbred lines. The configuration carries a mating-system field so the tool can disable or reinterpret them.

## Architecture and implementation

The tool is a Python package that reads VCFs with cyvcf2, scans each file once, and passes mergeable summary counters to a set of plugin estimators.

&#91;embedded content: data flow · 4 stages\]

Estimators see only merged counters and expectations, never the VCF, which is what keeps them cheap to add and easy to test.

### Language and dependencies

- **Python 3.10 or later**, distributed through PyPI and Bioconda.
- **cyvcf2** for parsing. Its numpy genotype arrays (`gt_types`, `gt_alt_freqs`, `gt_depths`, `gt_quals`) make per-site work vectorized across samples. peddy, also built on cyvcf2, is a dependency used whenever a pedigree is supplied.
- **numpy and scipy** for statistics, with **numba** (or a small Cython module) for the few per-site loops that numpy cannot vectorize.
- **A columnar table library** (polars or pandas) for per-sample and per-stratum tables.
- **msprime and stdpopsim** as optional extras, needed only for the parametric expectation provider.
- **jinja2** for the report template. Plotting happens in the browser, so no Python plotting library is required.

### Processing model

1. **Sketch pass.** Read a fixed set of informative sites (as somalier does) to infer sex, ancestry, and pairwise relatedness. When a pedigree is supplied, peddy is called as a library to compute relatedness and to validate the pedigree, reported sex, and ancestry; pairs whose observed relatedness contradicts the pedigree are flagged and excluded from the pedigree-based estimators. This takes seconds and decides which samples are unrelated, which pairs are relatives, and which expectations apply.
2. **Main pass.** Split the genome into regions, scan each in a worker process, and update counters per sample, per site class, and per stratum. Counters are additive, so workers merge trivially and memory stays independent of the number of sites.
3. **Segment pass (optional).** For relative pairs, infer IBD1 and IBD2 segments internally from identity-by-state on unphased genotypes, following the approach of IBIS and KING's segment inference: a hidden Markov model or run-based scan over opposite-homozygote (IBS0) and fully matching (IBS2) sites, with segment lengths measured on a genetic map. Segments are called only from common, high-confidence SNVs in easy regions and with an explicit genotype-error allowance, so the variants being evaluated never define the segments that judge them. The tool then tallies discordance and private-variant sharing for all other variants inside the segments. No phasing is required, which suits joint-called VCFs and avoids phasing errors caused by the same miscalls under study. Segments from an external phased method such as hap-IBD can be imported instead, which helps for distant relatives with short segments.
4. **Estimation.** Each estimator reads the merged counters and the expectation provider, and returns rates with intervals. No estimator touches the VCF directly.
5. **Reporting.** Results are written as tables and JSON, and the JSON is embedded in the HTML report.

### Estimator plugin interface

An estimator declares which counters it needs, which inputs are optional, and which strata it supports. It implements two methods: one that names its required accumulators, and one that turns merged counters plus expectations into a result table. New estimators, including species-specific ones, register through Python entry points without changes to the core.

### Command-line interface

```
vcq run cohort.vcf.gz --species human --build GRCh38 \
    --ped families.ped --controls controls.tsv --threads 16 --out report/

vcq compare wgs_mode.vcf.gz exome_mode.vcf.gz unfiltered.vcf.gz \
    --labels wgs,exome,unfiltered --out compare/

vcq bundle build --build GRCh38 --panel panel.vcf.gz
```

### Performance

The main pass is bounded by VCF decompression and genotype decoding, both of which scale across regions. A concrete throughput target (for example, a 1,000-sample WGS callset within a few hours on 16 cores) should be set after profiling a prototype. If decoding dominates, the fallback is a compiled reader for the hot path with the Python interface unchanged.

Exome and other targeted callsets restrict the scan to target regions, and a `--sites` option limits the scan to a subset for a fast approximate report.

## Outputs and visualization

The primary output is one self-contained HTML file that opens offline, with all data embedded as JSON and all plots drawn in the browser. Tables and JSON are written alongside it for pipelines.

### Report layout

| Tab | Answers | Main contents |
| --- | --- | --- |
| Overview | How good is this callset? | Overall score with interval and evidence grade, fit index, scorecard of estimated precision and sensitivity by variant class with intervals; estimator-agreement plot; list of skipped estimators and why |
| Samples | Which samples are outliers? | Linked scatter plots of per-sample metrics, sortable table, ancestry and sex inference |
| Frequency | Does the cohort look like a real population? | Rarefaction curves, site frequency spectrum, cohort versus reference allele frequency |
| Genome | Where are calls missing or unreliable? | Variant distribution by chromosome, completeness track along the genome, strata heatmap, flagged regions |
| Relatedness | Do relatives agree? | Private variants versus IBD coverage, transmission rates, IBD discordance by pair |
| Comparison | Which callset is better, and where? | Score and fit differences with intervals, strata where the ranking reverses, marginal-set panels, capture-recapture estimates, threshold curves (shown only with two or more callsets) |

### Visualization techniques

| Question | Plot | Reading |
| --- | --- | --- |
| Do the estimators agree? | Dot-and-interval plot, one row per estimator, one panel per stratum | Overlapping intervals mean a trustworthy estimate; a lone outlier marks a violated assumption |
| Are errors accumulating with n? | Rarefaction curve, observed against expected, plus private variants per sample on a log axis | Excess slope and a floor indicate false positives; a proportional deficit indicates misses |
| Is the frequency spectrum plausible? | Observed over expected ratio per allele-count bin | A spike at singletons indicates errors; a dip indicates rare-variant undercalling |
| Are hets real? | Allele-fraction density, test class overlaid on the sample's common-het reference | Mass away from the reference shape is the false-positive fraction |
| What kind of errors? | Trinucleotide spectrum bars with residuals against expectation; Ti/Tv by frequency bin | Excess classes identify artifact types |
| Which samples are off? | Scatter matrix with linked brushing; residuals after regressing out ancestry and depth | Selecting a sample highlights it in every panel |
| Where does each mode gain or lose? | Heatmap of estimated error and miss rates, strata by callset | Dark cells show the contexts driving differences between modes |
| Are the extra variants real? | Small multiples comparing shared and unique sets on each metric | Unique sets that match the shared set are real; those near the error expectation are noise |
| Which threshold should I use? | Estimated precision against estimated sensitivity along a GQ or QUAL sweep | The knee of the curve is the recommended operating point |
| Do relatives share what they should? | Private count against IBD-uncovered genome fraction, with fitted line | The intercept is false positives per sample |
| Where is the genome incomplete? | Observed over expected variant density in windows along each chromosome | Troughs are dropout regions; exportable as BED |
| Are variants distributed across chromosomes as expected? | Sample-by-chromosome heatmap of observed over expected variant count and het/hom ratio, normalized by callable length; cohort-level bars per chromosome; ideogram of variant density in windows | A cold column is a chromosome or shard lost in joint calling; a cold or hot cell is a sample-level event such as aneuploidy, uniparental disomy, or a sex-chromosome mismatch |

The per-chromosome view is the cheapest check in the report and catches gross failures before any modelling. Expected counts come from the same expectation provider, scaled by each chromosome's callable length and the sample's ancestry, with chrX, chrY, and the mitochondrial genome judged against the sample's inferred sex. The same counts are split by variant class and by callset in comparison mode, so a chromosome that differs between modes stands out.

### Interaction

- **Linked selection.** A sample selected in any plot or table is highlighted across all panels, as in the peddy report.
- **Stratum and group filters.** One control switches every panel between variant classes, frequency bins, contexts, ancestry groups, and batches.
- **Hover detail and export.** Each point shows its identifiers and values; every plot exports as SVG and every table as TSV.
- **Plain-language verdicts.** Each panel carries one generated sentence stating the estimate and its main caveat.

### Rendering

Plots use a browser charting library bundled into the file (Plotly.js is the conservative choice; Vega-Lite or Observable Plot are lighter alternatives), with WebGL scatter for cohorts above a few thousand samples. Site-level data is binned before embedding, so report size grows with samples and strata, not with variants.

### Machine-readable files

- `samples.tsv`: one row per sample with every per-sample metric and outlier flag.
- `estimates.tsv`: one row per estimator, stratum, and callset, with rate, interval, and the count of informative sites.
- `regions.bed`: windows flagged for dropout or excess error.
- `report.json`: everything in the HTML, including the configuration and bundle version, for reproducibility.
- A MultiQC module so the headline numbers appear in existing pipeline reports.

## Validation plan

The tool is credible only if its truth-free estimates track real error rates, so validation compares every estimator against callsets where the truth is known or controlled.

1. **Simulation.** Simulate cohorts under several demographic models (constant size, human-like growth, bottleneck, structured), then add errors at known rates: independent false positives, recurrent site-specific artifacts, and dropped genotypes. Check that each estimator recovers the injected rates and document where it fails.
2. **Spike-in on real data.** Take a high-quality public callset, inject and remove variants at known rates, and confirm recovery in the presence of real demography, relatedness, and context effects.
3. **Pedigree truth.** Call the CEPH 1463 pedigree samples in each DeepVariant mode (exome, WGS, unfiltered) and compare estimated precision and sensitivity against the pedigree-validated truth set, per stratum.
4. **GIAB samples.** Repeat with Genome in a Bottle samples embedded in a larger joint callset, scoring those samples with hap.py as the reference answer.
5. **The motivating cohorts.** Run the tool on the lab's existing exome and genome callsets across modes and check that its ranking of modes agrees with the pedigree and GIAB results.

### Success criteria (proposed, to be agreed)

- Estimators rank callsets in the same order as truth-based benchmarking in every stratum with enough data.
- Point estimates of false-positive and false-negative rates fall within a stated factor of truth (a factor of two is a reasonable first target), and intervals cover the truth at close to their nominal rate.
- Each estimator's failure conditions are documented and detected at run time, so the report warns when an assumption is violated.

## Milestones, risks, and open questions

### Milestones

1. **Prototype.** Counters, the sketch pass, and five estimators that need no bundle and no IBD segments: hemizygous hets, allele-fraction mixture, Ti/Tv mixture, rarefaction, and singleton transmission. Static HTML with the estimator-agreement plot. Run on the pedigree callsets in each DeepVariant mode.
2. **Human bundle.** Build per-ancestry expectations from public panels; add common-variant recall, frequency concordance, spectrum, and constraint estimators.
3. **Relatedness.** IBD segment detection, IBD discordance, and the private-variants regression.
4. **Comparison mode.** Marginal-set analysis, capture-recapture, and threshold curves.
5. **Full interactive report.** Linked selection, filters, exports, and the MultiQC module.
6. **Generalization.** Deferred until after version 1: non-human species configuration, the parametric and self-calibrated providers, and their validation.
7. **Release.** Validation write-up, documentation, PyPI and Bioconda packages.

### Risks

| Risk | Consequence | Mitigation |
| --- | --- | --- |
| Expectations are wrong for the cohort's ancestry or ascertainment | Biased demography-dependent estimates | Report demography-free and demography-dependent estimators separately; flag disagreement |
| Systematic artifacts recur across samples and mimic real variants | Rarefaction and spectrum estimators miss them | Site-level estimators (heterozygote excess, allele balance, known-site fraction) target this case |
| Reference panels contain their own errors | Recall estimates are capped by panel quality | Restrict to high-confidence panel sites; state the ceiling in the report |
| Callers already filter on allele balance and quality | Truncated distributions weaken the mixture estimators | Detect truncation; prefer unfiltered input and model the filter where known |
| False negatives in relatives inflate private counts | False-positive and false-negative rates are confounded | Report a combined bound in version 1; gVCF reference-confidence blocks could separate the two in a later version |
| Python throughput on very large cohorts | Runs too slow at biobank scale | Region parallelism, site subsampling, and a compiled reader as fallback |
| Estimates read as exact | Over-interpretation | Intervals everywhere, plain-language caveats, and published validation ranges |

### Open questions

- [ ] What minimum segment length and genotype-error tolerance should the internal IBD detector use by default?
- [ ] Which public panels have licenses that allow redistributing derived expectations in the bundle?
- [ ] Which validated reference callsets define the spread used to standardize the fit statistics, and should the overall score weight precision and sensitivity equally?
