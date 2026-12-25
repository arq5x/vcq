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
on the mean. Males are the samples recorded as male, or read as male from X
when no sex is recorded. A sample whose recorded sex its X genotypes
contradict is left out (decision 0041).

## When it fails

- Fewer than three males, or no X chromosome in this run (none in the VCF or the targets, or left out by `--chroms`): skipped.
- Male X has half the autosomal depth, so callers may behave differently
  there. Expect this to matter on real data.
- No male has a heterozygous X call: skipped. Callers run in a ploidy-aware
  mode never emit one, whether they write males as `1` or `1/1`, so a zero
  would look like a perfect callset. A callset truly free of such errors is
  skipped too; the two cannot be told apart.
- No recorded sex: a woman with few X hets (a long homozygous stretch, or X
  loss in a cell line) is read as male, and her real hets count as errors.
  Supply a pedigree with sexes.
- Sex-chromosome aneuploidy (for example XXY) produces real hets. A recorded
  male with enough of them to read as female is left out.

## Why it matters

It is the only false-positive estimator here that also counts errors
recurring at the same site in several samples.
