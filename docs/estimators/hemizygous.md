# hemizygous: impossible heterozygotes

## What it estimates

False-positive calls per sample per Mb (`fp_per_mb`; X Mb of the run's territory, so target Mb on an exome).

## Assumption

Males carry one X chromosome, so outside the pseudoautosomal regions a
heterozygous call cannot be real. The estimator assumes the false-positive
rate on male X matches the autosomes.

## Formula

For each male, heterozygous calls on non-PAR X divided by the non-PAR X
length in Mb. The estimate is the mean across males, with a normal interval
on the mean.

## When it fails

- Fewer than three males, or no X chromosome in this run (none in the VCF or the targets, or left out by `--chroms`): skipped.
- Male X has half the autosomal depth, so callers may behave differently
  there. Expect this to matter on real data.
- Callers run in a ploidy-aware mode never emit male X hets; the estimate is
  then zero and uninformative.
- Sex-chromosome aneuploidy (for example XXY) produces real hets; such
  samples should be excluded once sex-check is integrated.

## Why it matters

It is the only false-positive estimator here that also counts errors
recurring at the same site in several samples.
