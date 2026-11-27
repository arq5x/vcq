# 0010: Paired bootstrap for comparisons

Date: 2026-11-23. Status: superseded by 0020 (the command was removed).

## Decision

`Comparison.difference(a, b)` reports a paired bootstrap interval when both
callsets hold the same samples (by name, in any order) and were assessed by
`vcq.compare`. Otherwise it falls back to the earlier unpaired formula and
says why (`method: "unpaired"`, `reason`).

- **Per-block counters.** `vcq.compare` scans every callset with the same
  genomic blocks (about 100 per genome, a whole number of windows; roughly
  30 Mb on GRCh38) and keeps one `Counters` per block. A replicate's counters
  are a weighted sum of blocks, which is exact because counters are sums
  (0002). No new `Counters` field was needed. `vcq.run` keeps no blocks.
- **Joint draws.** Each replicate draws one resample and applies it to both
  callsets, so shared noise cancels in the difference.
- **Units: samples and blocks together (default).** The design asks for
  both. Samples are drawn stratified by founder status (founder count
  fixed); trios follow their child; positive controls follow their sample
  and their block. Site-level counts (frequency-class Ti/Tv, carrier
  histograms) vary with blocks only, because the sites are not kept.
  `units="blocks"` and `units="samples"` are available from Python.
- **Fixed pooling weights.** Each replicate pools its point estimates with
  the full run's random-effects weights. At the full data this reproduces
  the reported score exactly (tested), and estimators can skip their own
  interval work (`Context.point_only`).
- **Percentile interval** from the replicate differences. Default 200
  replicates; the seed is the run's `--seed`.

## Why both axes, knowing it is conservative

Resampling samples and blocks together counts independent per-genotype
noise along both axes, so its variance is overstated (the "pigeonhole"
bootstrap is known to be conservative). On simulated pairs of callsets,
blocks-only intervals were markedly narrower, but in an exploratory run on
smaller cohorts (50 unrelated people and 12 families) they missed the true
difference in half of six cohorts, far more often than a 95% interval
should, because the estimators carry small biases that differ between
callsets
(singleton-based false-positive estimators read low in proportion to the
error rate; `transmission` overstates sensitivity). The joint interval
covered the truth in every simulated cohort tried, was narrower than an
independent bootstrap over the same units (the slow test checks this), and
was narrower than the old formula on average, though only modestly. The
calibration table is in docs/validation.md, from
`benchmarks/validate_comparison.py`; at its cohort size blocks-only
intervals also covered every cohort, so the default is a judgement the
project owner may revisit.

## Consequences

- Paired intervals are conservative for noise and do not model estimator
  bias; they are honest only so long as that bias stays small next to the
  sampling noise. Revisit once real-data validation exists.
- With few blocks (small genomes, exomes, sampled modes with a small window
  budget) the block axis is coarse. The non-PAR X has only a handful of
  blocks on GRCh38, so `hemizygous` varies little between replicates.
- Memory for a comparison grows with blocks times samples (each block holds
  per-sample arrays and allele-fraction histograms).
