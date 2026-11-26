# vcq design: population-genetic expectations and goodness of fit

Nov 24, 2026 · @Aaron

## Purpose and scope

This section gives vcq an ancestry-aware expectation for heterozygote counts, homozygote counts and the site-frequency spectrum, and a goodness-of-fit score against it. The expectation comes from gnomAD allele and genotype counts projected to the cohort's size and ancestry mix, so no demographic model is assumed. vcq ships that expectation as prebuilt bundles; a user supplies only the VCF.

It answers four questions about a call set:

- Does each sample carry the number of heterozygous and homozygous genotypes its ancestry predicts?
- Does the cohort's carrier spectrum have the right shape (accuracy) and the right total (completeness)?
- How much of any misfit is explained by false positives and how much by missed genotypes?
- Of two call sets on the same samples, which fits better, and is the difference larger than block-to-block noise?

Ancestry and relatedness are inferred by vcq before this step and are inputs to it. Out of scope here: non-human species and gVCF reference blocks.

## Theory

Equilibrium theory fixes the structure of the expectations; human demography sets the numbers. The formulas below are the null shapes, and the next section says where the human numbers come from.

### Heterozygosity per sample

Expected heterozygous sites in one genome are nucleotide diversity times callable length L.

```latex
E[\mathrm{het}] = \pi L, \qquad \pi = 4 N_e \mu
```

Diversity is approximately 1.0 to 1.1 per kb in African-ancestry genomes and 0.7 to 0.8 per kb elsewhere (approximate, from memory). It declines roughly linearly with distance from East Africa under the serial founder model ([Ramachandran et al. 2005](https://pmc.ncbi.nlm.nih.gov/articles/1276087)).

For an admixed sample with ancestry proportions q, expected heterozygosity is a quadratic form. The diagonal terms are within-group diversity and the off-diagonal terms are between-group divergence.

```latex
E[H_i] = \sum_k \sum_l q_{ik}\, q_{il}\, H_{kl}
```

### Het to hom-alt ratio

Under neutrality, constant size and random mating, take one diploid plus a reference haplotype from the same population. The three-chromosome spectrum gives a 2:1 ratio (derivation is ours; singletons contribute 2θ/3 + θ/3 hets and doubletons the rest).

```latex
E[\mathrm{het}] = \theta L, \qquad E[\mathrm{hom\text{-}alt}] = \tfrac{1}{2}\theta L
```

Bottlenecks, runs of homozygosity and a reference of different ancestry lower the ratio. Contamination and paralogous mis-mapping raise it.

### Site-frequency spectrum

Under the same null, the count of sites with i derived copies among n chromosomes, and the total number of segregating sites, are:

```latex
E[\xi_i] = \frac{\theta L}{i}, \qquad E[S] = \theta L \sum_{i=1}^{n-1} \frac{1}{i}
```

Human data carry many more rare variants than this predicts because of recent growth ([Rogers and Wooding 2021](https://arxiv.org/abs/2103.00335); [Poisson sampling model, 2023](https://pmc.ncbi.nlm.nih.gov/articles/PMC10324944)). A singleton excess is therefore expected, and vcq tests whether it exceeds what a real reference panel shows.

vcq counts carriers among people, not derived alleles among chromosomes. That avoids ancestral-allele polarization and matches the existing `carrier_hist` counter.

### Genotype proportions

The inbreeding coefficient compares observed with expected heterozygosity. Pooling groups with different allele frequencies lowers heterozygosity by twice the between-group variance in frequency (the Wahlund effect).

```latex
F = 1 - \frac{H_{obs}}{H_{exp}}, \qquad 2\bar p(1-\bar p) - \sum_g w_g\, 2 p_g (1-p_g) = 2\,\mathrm{Var}_w(p_g)
```

A positive F therefore has three readings: consanguinity, pooled ancestries, or allelic dropout. vcq reports the Wahlund term separately so structure is not mistaken for error.

### How errors move each statistic

| Statistic | False positives | Missed genotypes | Contamination | Structure or relatedness |
| --- | --- | --- | --- | --- |
| Het count per sample | Up | Down | Up | Down |
| Het to hom-alt ratio | Up | Down | Up | Down |
| Singleton sites | Up | Down | Up | Down |
| Singleton Ti/Tv | Down, toward 0.5 | Unchanged | Unchanged | Unchanged |
| Per-site F | Negative at paralogs | Positive | Negative | Positive |

## Reference expectations

The primary reference is gnomAD per-group counts projected to the cohort; gold-standard cohorts calibrate how much misfit is normal. A fitted demographic model is the fallback for populations gnomAD covers poorly.

| Reference | Strength | Weakness |
| --- | --- | --- |
| gnomAD AC, AN and nhomalt per group, projected to the cohort | Real demography and selection; works for exomes; no model | Inherits gnomAD's errors and filters; coarse groups |
| Gold-standard cohorts through the same metrics | Shows the misfit a clean call set still has | Few ancestries, small n |
| Fitted demographic model (stdpopsim, msprime, moments) | Any n, any population with a model | Model misspecification looks like data error |

### The gnomAD projection

A new sample of n people has the same distribution as n people subsampled from a panel drawn from the same population. The panel is therefore the model, and the projection is the binomial limit of that subsampling.

For each site and group g, the carrier frequency is the share of genotyped people with at least one alternate allele.

```latex
q_g = \frac{AC_g - \mathrm{nhomalt}_g}{AN_g / 2}
```

For a cohort with n\_g people from each group and a per-genotype miss rate m, the carrier count at a site is a sum of independent binomials. The expected spectrum is the sum over sites of that distribution, per callable Mb.

```latex
K_s = \sum_g \mathrm{Binomial}\big(n_g,\; q_{sg}(1-m)\big), \qquad E[\Phi_k] = \frac{1}{L}\sum_s P(K_s = k)
```

Expected genotypes per sample come straight from gnomAD genotype counts, so they include each group's real level of homozygosity.

```latex
E[\mathrm{het}] = \frac{1}{L}\sum_s \sum_g w_g \frac{AC_{sg} - 2\,\mathrm{nhomalt}_{sg}}{AN_{sg}/2}, \qquad E[\mathrm{hom}] = \frac{1}{L}\sum_s \sum_g w_g \frac{\mathrm{nhomalt}_{sg}}{AN_{sg}/2}
```

The expected number of a person's variants that gnomAD has never seen follows from a leave-one-out (Good-Turing) argument: it equals the number of variants private to one panel member of the same group.

```latex
E[\mathrm{novel}_g] = \frac{1}{L}\cdot\frac{\#\{\text{gnomAD singletons carried by group } g\}}{N_g}
```

### Limits

- The binomial limit has relative error of about n\_g / N\_g, so the provider caps cohort size at 2% of the panel per group. Larger cohorts are subsampled down with the exact hypergeometric functions vcq already has.
- Mixed cohorts must be handled per site. Averaging frequencies across groups first gave a 13% error in the 11 to 20 carrier bin in simulation; the per-site sum removed it.
- The two heterozygosity models differ by the Wahlund term. A cohort of people who each belong to one group uses gnomAD genotype counts; a cohort of admixed people uses random mating at the mixed allele frequency.

### Shipped bundles

Decided 2026-11-25: vcq ships prebuilt bundles, so a run needs no gnomAD files. The expectation is computed from the number of samples, their ancestries, the assay and the callable length; the bundle supplies the constants.

| Input to the expectation | Where it comes from at run time |
| --- | --- |
| Number of samples | The spectrum set after pruning |
| Ancestry of each sample | vcq's ancestry step |
| Assay | A flag, `genome` or `exome`, which selects the bundle |
| Callable length | The bundle's own region set, intersected with the user's regions when given |
| Per-group frequencies and genotype counts | The shipped bundle |

**Why a panel is behind the constants.** Theory gives the form of the expectation but not its numbers.

- Heterozygosity is 4Nₑμ, and neither term is known to better than about 10%. That error would pass straight into the expected count and hide a 5% miss rate.
- The spectrum depends on each population's history, and fitted demographic models are least reliable for rare variants, where calling errors concentrate.
- Exomes are under purifying selection, which no neutral model predicts.

gnomAD is chosen for its size. Predicting singletons in a cohort of n people needs a panel much larger than n.

**What a bundle holds.** One bundle per assay and genome build. It covers every mapped group at once: the joint carrier-frequency cells, het and hom-alt per Mb per group, novelty per group, panel sizes, the region set as a BED file, and provenance (gnomAD release, build, bundle version). Cohort weights are applied when the bundle is loaded, so one bundle serves any ancestry mix.

**How bundles are built.** Maintainers build them once per gnomAD release with the bundle command. The genome bundle uses sampled 1 Mb windows in high-confidence regions. The exome bundle uses gnomAD exomes over a fixed set of coding intervals. The fit is evaluated only inside the bundle's regions, so the bundle and the cohort share one denominator.

**Not yet done.** No bundle has been built from real gnomAD files. Field names, group sizes and file size are unverified.

**Beyond the shipped bundles.**

- Cohorts above 2% of a group's panel size are subsampled down before the fit.
- A custom capture kit or an uncovered population needs a user-built bundle, made with the same command.
- The 1000 Genomes `EmpiricalProvider` stays as an independent check for cohorts up to about 50 people per group.

## Ancestry and relatedness as inputs

vcq runs ancestry and relatedness on every human-build VCF before any estimator (decision 0011), and the goodness-of-fit measure takes both as inputs. Ancestry labels choose each sample's expectation and the cohort mix. Relatedness prunes close relatives from the spectrum fit and supplies a check that needs no reference panel.

### What the code provides today

| Input | Source | Content |
| --- | --- | --- |
| Ancestry label | `scan/ancestry.py` | AFR, AMR, EAS, EUR or SAS; `UNKNOWN` when the top class probability is below 0.65 |
| Ancestry coordinates | `scan/ancestry.py` | Four principal components on the 1000 Genomes panel, and the top class probability |
| Pairwise relatedness | peddy `ped_check`, judged in `scan/sketch.py` | `rel` (about twice the kinship coefficient), IBS0, IBS2 and site count; each pair named duplicate, parent-child, siblings, second-degree or unrelated |

Ancestry proportions and an inbreeding estimate from runs of homozygosity are not available. Both steps need at least 5,000 of peddy's roughly 24,000 sites. When they are skipped, the fit falls back to user-supplied weights with no pruning, and the report says so.

### Ancestry: labels now

**Group mapping.** Labels map to gnomAD groups as below. Samples in groups that are not covered are left out of the fit and counted in the report.

| vcq label | gnomAD group | Note |
| --- | --- | --- |
| AFR | afr |  |
| EAS | eas |  |
| SAS | sas |  |
| EUR | nfe | The EUR label includes Finnish samples, which gnomAD keeps in a separate group |
| AMR | Not covered | Admixed; a single group frequency does not describe these samples |
| UNKNOWN | Not covered |  |

**Cohort weights.** The ancestry mix is no longer typed in by the user. It is the share of each covered label among the samples that enter the spectrum.

```latex
w_g = \frac{n_g}{n}
```

**Strata.** Each covered label is a stratum. The cohort spectrum is the per-site sum of binomials over strata that the provider already computes.

**Per-sample expectation.** Each sample is compared with its group's expected het and hom-alt counts from gnomAD genotype counts, and the residual is reported with its spread from a block jackknife. There is no inbreeding term. A sample with long runs of homozygosity shows low het, high hom-alt and a normal singleton count, and is reported as consistent with inbreeding, not as an error.

**Stratified fit.** Shape, scale and the error fit are reported per label as well as pooled. A misfit confined to one label points to a panel mismatch; a misfit in every label points to the call set.

**Label confidence is not admixture.** The classifier probability says how sure the label is. It is not used as a weight.

### Ancestry: proportions next

Proportions extend the fit to admixed samples. Each sample's proportions are the maximum-likelihood mix of group allele frequencies given its genotypes g at peddy's sites.

```latex
\hat a_i = \arg\max_{a \ge 0,\ \sum_g a_g = 1}\ \sum_s \log \mathrm{Binomial}\Big(g_{is};\ 2,\ \sum_g a_g\, p_{sg}\Big)
```

The first version takes group frequencies from the 1000 Genomes genotypes peddy ships, so it needs no new data. A later version takes them from the bundle's own groups, which removes the mapping table. An admixed stratum then gets its carrier probability from random mating at its mixed allele frequency, and a poor maximum likelihood becomes the panel-coverage score.

```latex
\bar p_{sc} = \sum_g a_{cg}\, p_{sg}, \qquad q_{sc} = 1 - (1 - \bar p_{sc})^2
```

### Relatedness: pruning for the spectrum fit

Decided 2026-11-24: the spectrum fit excludes close relatives, because they turn singletons into doubletons.

- **Rule.** Remove samples until no pair is named duplicate, parent-child, siblings or second-degree (`rel` above 0.17). Remove the sample in the most flagged pairs first; break ties by more missing genotypes.
- **With a pedigree.** The spectrum set is the pruned set intersected with the founders.
- **Scope.** Only `carrier_hist` and the sample count of the fit use the spectrum set. That covers the spectrum fit and `rarefaction`, which reads the same histogram. Outlier flags, per-sample tables and the relatedness report are unchanged, so decision 0011 stands everywhere else. This needs a new decision record.
- **Order.** Relatedness reads only peddy's sites through the index, so it finishes before the scan pass that fills `carrier_hist`.
- **Limit.** Third-degree and more distant relatives are not resolved at peddy's sites. Cohorts with many cousins keep some singleton depletion. The report gives the number of samples pruned.

### Relatedness: rare-variant sharing

A rare allele in person i is carried by relative j with probability equal to their coefficient of relationship r: 1 for duplicates, 0.5 for first-degree and 0.25 for second-degree pairs. False positives in i and missed genotypes in j both lower the observed sharing.

```latex
P(j \text{ carries} \mid i \text{ carries}) = r_{ij}, \qquad s_{ij}^{obs} = r_{ij}\,(1 - f_i)(1 - m_j)
```

The estimator uses the nominal r of the named relationship, because the observed `rel` at 24,000 sites is too noisy to use directly. It generalizes the trio transmission estimator to any related pair and depends on no demographic expectation, so it cross-checks the gnomAD-based fit. It runs on exactly the pairs that pruning sets aside, so no data are wasted. Duplicates are the strongest case: every discordant rare genotype is an error in one of the two.

**Expected private variants.** A sample's expected private count is its expected singleton count times the chance that no relative in the cohort carries the allele. With one relative that is 1 - r. With several, the product over relatives is an approximation; a child with both parents present has an expected private count near zero, so the pedigree is used when available.

### Cautions

- **Circularity.** Ancestry and relatedness are estimated from the calls being judged. They use common, high-confidence SNVs, and the fit is driven by rare variants, so the coupling is weak. Contamination is the exception: it inflates heterozygosity and distorts relatedness, so the allele-fraction check should gate these inputs.
- **Validation.** The ancestry projection has been checked only on the reference panel itself (decision 0011), not on a real mixed-ancestry call set.

### Changes to the build

| Module | Change | Status |
| --- | --- | --- |
| `scan/sketch.py` | Pure function that turns judged pairs and missingness into the spectrum-set mask | Proposed |
| `scan/counters.py` | `carrier_hist` counted over the spectrum set and keyed by ancestry label as well as window | Proposed |
| `Context` | Exposes ancestry labels, judged pairs, the spectrum set and the pruned count to estimators | Proposed |
| `expectations/gnomad.py` | One bundle holds all groups; weights from label counts are applied at load through the mapping table | Provider takes weights at build today; load-time weights and mapping proposed |
| `scan/ancestry.py` | Supervised ancestry proportions | Proposed, second step |
| `estimators/sharing.py` | Rare-variant sharing between related pairs; returns `FP_PER_MB` and `SENSITIVITY`; demography dependence none | Proposed |
| `docs/decisions/` | Record pruning for the spectrum fit as a narrowing of 0011 | To write |
| Report | Per-sample het residual by label; fit by label; sharing by relationship; samples pruned and not covered | Proposed |

## Goodness-of-fit statistics

vcq reports shape and scale separately, converts the misfit into false positives per Mb and sensitivity, and takes every interval from a block bootstrap. Chi-square p-values are not reported because sites are linked and every deviation is significant at genome scale.

1. **Per-sample residuals.** Compare each sample's het, hom-alt, het:hom-alt, singleton and novel counts with the expectation for its ancestry label, and report standardized residuals. gnomAD's own sample QC regresses these metrics on ancestry PCs ([gnomAD v3 QC](https://gnomad.broadinstitute.org/news/2019-10-gnomad-v3-0)). Not yet built.
2. **Shape.** Bin the carrier spectrum (1, 2, 3 to 5, 6 to 10, ...), scale the expectation to the observed total, and report the Kullback-Leibler divergence in bits per site. It does not grow with data size, so it compares across cohorts.
3. **Scale.** Report observed over expected variable sites at fixed callable length. Below one points to missed variants; above one to false positives.
4. **Error fit.** Fit a miss rate m and a false-positive rate e by Poisson composite likelihood. The outputs are in vcq's two shared units.
5. **Uncertainty.** Resample 1 Mb windows. The Godambe adjustment is a cheaper alternative for composite likelihoods ([Coffman et al. 2016](https://pmc.ncbi.nlm.nih.gov/articles/PMC5854098)).
6. **Calibration.** Report each statistic next to its value in gold-standard cohorts run through the same pipeline.

```latex
D_{KL} = \sum_b \hat p_b \log_2 \frac{\hat p_b}{p_b}, \qquad D = 2\sum_b \Big[ O_b \ln\frac{O_b}{E_b} - (O_b - E_b) \Big]
```

```latex
E_k(m, e) = L\,\Phi_k(m) + e\, n\, L\,[k = 1]
```

### Validation on simulated data

Measured in this prototype on msprime simulations: a bottleneck with recent growth, a 2,000-person panel per group, a 40-person independent cohort, 24 Mb. The two-group case uses 20 people from each of two diverged groups.

| Check | One group | Two groups |
| --- | --- | --- |
| Scale, observed / expected (95% interval) | 1.000 (0.968 to 1.032) | 1.001 (0.976 to 1.030) |
| Shape, KL in bits per site | 0.0006 | 0.0002 |
| Het per sample per Mb, observed vs expected | 355.6 vs 350.7 | 303.0 vs 305.4 |
| Novel per sample per Mb, observed vs expected | 1.40 vs 1.42 | 1.21 vs 1.18 |
| Injected 5 FP/Mb, 5% missed: fitted | 4.99, 5.5% | 4.93, 5.5% |
| Injected 20 FP/Mb, 10% missed: fitted | 19.98, 10.5% | 19.92, 10.0% |
| Shape KL at 5 FP/Mb | 0.040 | 0.027 |

The error-free fit returns a miss rate of 1%, so treat fitted miss rates below about 2% as zero. Simulated errors are singleton false positives and independent dropouts; real errors that recur at a site are not modelled.

## Comparing two call sets

For two call sets on the same samples and windows, vcq reports the difference in Poisson deviance per Mb with a paired block bootstrap. Resampling windows in pairs cancels shared biology and shared panel mismatch, so only the difference between the call sets remains.

```latex
\Delta = \frac{D_B - D_A}{L}
```

A positive value means call set A fits better. vcq also reports the fraction of resamples in which A wins. In simulation, a call set with 5 FP/Mb and 5% missed beat one with 20 FP/Mb and 10% missed in every resample (difference 1,168 per Mb, 95% interval 1,145 to 1,191).

This answers the exome-mode versus WGS-mode question only when both call sets are scanned over the same callable regions.

## Fit with the vcq architecture

The projection is a new `ExpectationProvider`, so estimators do not change. The prototype was written against the interfaces in the existing code but has not yet been run inside the repository.

| Module | Change | Status |
| --- | --- | --- |
| `expectations/gnomad.py` | `GnomadProvider` and `build_provider`; implements `max_n`, `sites_per_mb`, `carrier_spectrum`, `nonref_per_mb`; adds `genotypes` and `novel_per_mb` | Built, tested |
| `scan/reader.py` | `gnomad_sites`: yields AC, AN, nhomalt per group from a sites VCF | Built in `reader_gnomad.py`; move into `reader.py` to keep the one-importer rule |
| `stats/sfs_fit.py` | `shape_fit`, `scale_fit`, `fit_errors`, `block_bootstrap`, `compare` | Built, tested |
| `estimators/rarefaction.py` | None expected; it only calls the provider protocol | To confirm in the repo |
| `estimators/spectrum.py` | New estimator wrapping `fit_errors`; returns `FP_PER_MB` and `SENSITIVITY` | Proposed |
| `scan/counters.py` | Per-sample novel-variant count (needs a gnomAD site lookup during the scan) | Proposed |
| CLI | `vcq bundle build-gnomad --groups --weights --regions` | Proposed |
| Report | Observed over expected by carrier bin; per-sample het and hom residuals; novelty | Proposed |

Shape KL and the scale ratio are diagnostics shown in the report. They are not pooled into the score, because the score pools only the two shared units.

## Caveats, open decisions and validation plan

The projection has been validated only on simulations; it has not yet read a real gnomAD file.

### Caveats

- **gnomAD is not truth.** Its filters shape the singleton class, so a cleaner call set than gnomAD can look like it has missed variants.
- **Coarse groups.** A Utah cohort is not a random draw from the non-Finnish European group; fine-scale structure shifts rare-variant counts.
- **Relatedness.** Relatives deplete singletons. The spectrum fit prunes duplicates and first- and second-degree relatives; more distant relatives are not detected.
- **Callable length.** Scale and novelty need one denominator, so the fit is restricted to the regions shipped with the bundle.
- **Exomes.** Build exome bundles from gnomAD exomes over the same capture intervals; selection and capture both change the spectrum.
- **Recurrent errors.** The error model places every false positive in one person. Systematic errors shared across samples are invisible to it.
- **Panel noise.** Bootstrap intervals cover sampling of the genome, not sampling noise in gnomAD.

### Open decisions

- [ ] Add supervised ancestry proportions (recommended), so AMR and other admixed samples enter the fit?
- [ ] Which gnomAD release, and genomes, exomes or joint? INFO key spelling differs by release and is configurable in the reader.
- [ ] Which regions define the genome and exome bundles? (Shipping prebuilt bundles was decided 2026-11-25.)
- [ ] Should a `spectrum` estimator enter the pooled score, given its dependence on the panel?
  - [ ] Add an inbreeding estimate from runs of homozygosity, or keep reporting inbreeding as a pattern?

### Validation plan

1. Run the reader on one gnomAD chromosome and confirm field names and group sizes.
2. Project to the 1000 Genomes high-coverage and HGDP call sets by group. These samples are, as far as we recall, part of gnomAD v3 and later, so use a gnomAD subset without them or expect an optimistic fit.
3. Run the three DeepVariant modes of one cohort through `compare`.
4. Add a slow test that builds a bundle from a simulated sites VCF end to end.

### Sources

- [Ramachandran et al. 2005, serial founder effect](https://pmc.ncbi.nlm.nih.gov/articles/1276087)
- [1000 Genomes Project 2015, a global reference for human genetic variation](https://www.nature.com/articles/nature15393)
- [Rogers and Wooding 2021, expectation of the site frequency spectrum](https://arxiv.org/abs/2103.00335)
- [Site-frequency spectra under growth, Poisson sampling model](https://pmc.ncbi.nlm.nih.gov/articles/PMC10324944)
- [Coffman et al. 2016, composite likelihood statistics for demographic inference](https://pmc.ncbi.nlm.nih.gov/articles/PMC5854098)
- [gnomAD v3.0 sample QC](https://gnomad.broadinstitute.org/news/2019-10-gnomad-v3-0)
- [gnomAD 2017 QC description](https://gnomad.broadinstitute.org/news/2017-02-the-genome-aggregation-database/)
