# 0032: Trios that cannot be checked are left out of transmission

Date: 2026-12-21. Status: accepted (project owner).

## Context

vcq drops a trio from transmission when the genotypes contradict the
child's relationship to a listed parent (decision 0014). A pair is judged
only on at least 5,000 usable reference sites (`MIN_RELATEDNESS_SITES`);
below that it is "not judged", neither contradicting the pedigree nor
confirming it, and its trios were kept.

On the 980-sample WGS pedigree callset (docs/validation.md), two founders
(400050, 150070) were failed libraries: about 15% of the cohort's
non-reference calls per Mb, three times the median missing genotypes, a
mean het allele fraction of 0.84. Genome-wide their pairs had 609 to 758
usable sites against about 22,900 for other pairs, so they were never
judged, and ten trios with one of them as a parent stayed in. Such a
parent is wrongly hom-ref at many of its real variants, so its child's
het reads as inherited from the other parent: those trios transmitted
common variants at about 0.65 instead of 0.5. They about doubled the
pooled transmission estimate (0.161 false calls per Mb against about
0.086 without them).

More of the genome does not help: the check already reads every
reference site the panel has; the sample has few confident genotypes
anywhere.

## Decision

A trio is also excluded when the child's pair with either parent was not
judged for want of usable sites (`PedigreeCheck.unchecked_parent_pairs`).
It is listed with the other excluded trios, with the reason
`not judged: <n> usable sites, 5,000 needed`. The pair rows carry the
same reason. Pairs left unjudged for excess heterozygosity (possible
contamination, 0014) are not affected.

When relatedness is not checked at all (too few reference sites in the
run, for example one chromosome, or `--no-peddy`), nothing changes: no
trio is excluded.

## Consequences

- Transmission no longer pools trios whose parentage vcq could not check
  and whose genotypes are mostly missing.
- The failed sample itself still counts everywhere else: its singletons,
  its spectrum contribution, its per-sample rows (where it is flagged as
  an outlier). Whether to set such samples aside from every estimate is
  open.
- A cohort sequenced so thinly that most pairs fall under the bar loses
  most of its trios, and transmission may be skipped. That is the
  intended reading: its parentage cannot be checked.
- The JSON schema does not change; `excluded_trios` and pair `reason`
  carry the new text.
