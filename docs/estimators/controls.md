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
