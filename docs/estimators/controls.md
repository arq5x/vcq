# controls: positive-control recall

## What it estimates

Sensitivity, measured directly on variants known to be present in specific
samples.

## Assumption

The controls are correct. Without `--reference`, the variants must also be
represented in the VCF the same way as in the controls file (same position,
reference, and alternate allele). With `--reference`, any representation
that gives the same haplotype counts.

## Formula

Recall is detected controls over controls whose sample is in the VCF, with
a Wilson interval. Each control is labelled:

| Label | Meaning |
| --- | --- |
| `detected` | Non-reference genotype called |
| `detected, genotype differs` | Called, but not the expected zygosity |
| `detected, different representation` | With `--reference`: the sample's calls near the control give the control's haplotype (`matched_as` lists them) |
| `called reference` | Site present, sample called homozygous reference |
| `no-call` | Site present, genotype missing |
| `site absent` | No matching record in the VCF |
| `sample absent` | The sample is not in the VCF (excluded from recall) |
| `contig not scanned` | The control's contig was not read: outside `--chroms`, or a contig vcq never analyses (Y, mitochondrion, alt contigs). `details.n_not_scanned` counts them (excluded from recall) |
| `outside targets` | Exome runs only: the site is not in the capture targets (as padded, before difficult regions are removed), so it was never scanned (excluded from recall) |
| `reference differs` | With `--reference`: the control's REF is not the reference sequence at its position, so the control itself is wrong (excluded from recall) |
| `difficult region` | The control's position is in a difficult region (segmental duplication, centromere, named locus and so on), which the main estimates set aside (excluded from recall; see below) |

On an exome run, controls outside the targets are counted separately instead
of as misses, because the scan drops those sites before the caller's
output is read. `details.n_outside_targets` is their number, and
`details.recall_including_outside` is detected controls over all controls
whose sample is in the VCF, with outside controls counted as missed. It
shows how much of a control set the exome cannot reach. If every control is
outside the targets, the estimator is skipped. Genome runs never use this
label.

`details.n_missed_nearby` is the number of missed controls whose sample has
a call within 5 bp of the control, often the same variant written
differently or a wrong control. `details.recall_setting_aside_nearby` is
detected over usable controls minus those misses (`null` when none remain).
The estimate's value and interval do not change.

Controls inside difficult regions are left out of the main recall in the
same way, because every other estimate covers the territory minus those
regions. They get their own recall instead: `details.n_difficult` is their
number and `details.difficult_recall` is the share of them detected (by
the same rules, including haplotype matching), or `null` when there are
none. On an exome run, a control inside a difficult region and inside the
capture targets is labelled `difficult region`, not `outside targets`; one
outside the targets keeps `outside targets` whether or not it is also in a
difficult region, and so does a control whose REF disagrees with the
reference keep `reference differs`. With the split off (`split=False`)
no control gets this label.

## Matching on the reference

One variant has many spellings: an indel can sit anywhere in a repeat
(VCFs left-align, HGVS right-aligns), and a complex allele can be one
record or several. With `--reference FASTA` (uncompressed, with a `.fai`
index), the scan keeps every non-reference call of a control's sample
within 100 bases of the control (`Counters.control_nearby`). A control
that is not detected at its own site is then matched as a haplotype: the
control is applied to the reference around it, and so is each subset of
the sample's nearby calls (the ten nearest, smallest subsets first, since
genotypes are unphased). If any subset gives the same sequence, the
control is `detected, different representation`, and `matched_as` names
the calls. A missed control's row lists the sample's nearby calls in
`nearby`, with genotype and allele depths, with or without a reference:
a call one base away, or with a different alternate allele, usually means
a mistake in the control.

## Input format

Tab-separated with a header. Required columns: `sample`, `chrom`, `pos`,
`ref`, `alt`. Optional: `genotype` (`0/1` or `1/1`) and `source`.

## When it fails

- No controls file: skipped.
- Controls are ascertained, often from coding or clinically relevant loci,
  so recall on them may not represent the whole genome.
- Without `--reference`, alleles are matched exactly; normalize both files
  first (left-align, split multi-allelic records).
- With `--reference`, a representation that spreads a variant over more
  than 100 bases, or over more than ten nearby calls, is not matched.
  Multi-allelic records are still skipped by the scan; split them first.
- Measures sensitivity only; it says nothing about precision.
