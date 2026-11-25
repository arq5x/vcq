# controls: positive-control recall

## What it estimates

Sensitivity, measured directly on variants known to be present in specific
samples.

## Assumption

The controls are correct, and the variants are represented in the VCF the
same way as in the controls file (same position, reference, and alternate
allele).

## Formula

Recall is detected controls over controls whose sample is in the VCF, with
a Wilson interval. Each control is labelled:

| Label | Meaning |
| --- | --- |
| `detected` | Non-reference genotype called |
| `detected, genotype differs` | Called, but not the expected zygosity |
| `called reference` | Site present, sample called homozygous reference |
| `no-call` | Site present, genotype missing |
| `site absent` | No matching record in the VCF |
| `sample absent` | The sample is not in the VCF (excluded from recall) |
| `outside targets` | Exome runs only: the site is not in the capture targets, so it was never scanned (excluded from recall) |

On an exome run, controls outside the targets are counted separately instead
of as misses, because the scan drops those sites before the caller's
output is read. `details.n_outside_targets` is their number, and
`details.recall_including_outside` is detected controls over all controls
whose sample is in the VCF, with outside controls counted as missed. It
shows how much of a control set the exome cannot reach. If every control is
outside the targets, the estimator is skipped. Genome runs never use this
label.

## Input format

Tab-separated with a header. Required columns: `sample`, `chrom`, `pos`,
`ref`, `alt`. Optional: `genotype` (`0/1` or `1/1`) and `source`.

## When it fails

- No controls file: skipped.
- Controls are ascertained, often from coding or clinically relevant loci,
  so recall on them may not represent the whole genome.
- Alleles are matched exactly. Normalization (left-alignment, splitting
  multi-allelic records) is not yet done by vcq; normalize both files first.
- Measures sensitivity only; it says nothing about precision.
