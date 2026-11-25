# 0005: Per-Mb rates are normalized by the length actually scanned

Date: 2026-11-23. Status: accepted; extended by 0016 (the denominator is the run's territory, which for an exome is the capture targets).

## Decision

The denominator for every per-Mb quantity (`FP_PER_MB`, per-sample
`nonref_per_mb`, `calls_per_mb`, and the empirical bundle's densities) is the
summed length of the contigs that actually produced sites, not every contig
the VCF header declares. Each contig's length is taken from the VCF header
when present, and from the build's reference lengths when the header omits it.
The run's `Territory` (`vcq.scan.territory`, which sums its spans with
`vcq.scan.plan.scanned_mb`) is the single source of this computation; in
genome mode `vcq.api._whole_contigs` builds it from the scanned contigs.

A build also carries reference contig lengths, and `vcq.api.check_build` warns
at run time when the header disagrees with the chosen `--build` (a length
mismatch, or no contig name in common).

## Why

The first real inputs broke the old denominator, which summed every header
contig:

- A chr22-only GATK callset was divided by the whole genome (~2.9 Gb for 37
  sites on one chromosome), so densities were off by ~60x. Any exome, panel,
  or `--region` run had the same silent error.
- A FreeBayes callset whose header declares `##contig=<ID=chr22>` with no
  `length=` produced `autosome_mb = 0`, so every density became `inf` and was
  written into `report.json` as non-standard JSON, with only numpy warnings on
  stderr.
- An hg19 callset was accepted under `--build GRCh38`, mixing hg19 contig
  lengths with GRCh38 pseudoautosomal coordinates, with no warning.

Normalizing by scanned length makes the shared units meaningful for subset
inputs; the reference-length fallback keeps headerless VCFs finite; the build
check surfaces the wrong-build case instead of hiding it.

## Consequences

- For a whole-genome callset where every autosome carries sites, the scanned
  denominator equals the old whole-header denominator, so scores on such
  callsets (and all simulated recovery tests) are unchanged.
- Scores from a subset callset are not comparable to a whole-genome callset
  unless the subset is the intended target; the denominator reflects what was
  scanned, not a fixed genome. Targeted/exome inputs still overstate coverage
  by the difference between a contig's length and its callable bases; a BED of
  callable regions (the design's "callable length") is the planned refinement.
- A contig with no length in the header and none in the build is dropped from
  per-Mb rates and named in a warning, rather than dividing by zero.
- `GRCh37` (UCSC `chr`-prefixed) and `b37` (Ensembl names) are now selectable
  builds. The build check flags a length mismatch, and flags when no header
  contig matches the build's naming; it does not yet auto-detect or normalize
  contig names (`X` vs `chrX`).
