# 0033: Frequencies are defined over one unrelated set

Date: 2026-12-21. Status: accepted (project owner). Supersedes the "What
stays as 0011 decided" part of 0012.

## Context

0012 counted the carrier spectrum over a *spectrum set*: founders minus
close relatives found by genotype. Everything else kept the founder mask:
the frequency classes (singleton, rare, common), the per-sample singleton
counts, `singletons_per_mb` that converts error fractions to false calls
per Mb, and transmission.

Two problems followed.

- A cryptic relative pair among the founders (or, without a pedigree,
  among all samples) turns each other's singletons into doubletons, while
  the spectrum, projected to the spectrum set, counts them as singletons.
  Estimates scaled by `singletons_per_mb` and the spectrum then describe
  different variants.
- Transmission counted an informative singleton in any parent. In a
  multi-generation pedigree most trios have a non-founder parent, whose
  het at a founder-singleton site was inherited from a founder
  grandparent: it has already been transmitted once and is almost always
  real. On the 980-sample WGS pedigree callset the error fraction was
  0.019 in the 90 trios with two founder parents and 0.0065 in the 358
  with none (docs/validation.md), so the pooled estimate diluted the
  founder error rate it is scaled to.

## Decision

1. **One unrelated set, U**: the samples without sequenced parents,
   minus close relatives (0012's pruning). Without a pedigree, every
   sample lacks sequenced parents; without a relatedness check, nothing
   is pruned. It is `Pedigree.spectrum_mask`, as before.
2. **Frequency classes are computed over U.** A singleton is a variant
   exactly one member of U carries; rare and common use the allele
   frequency in U. The per-sample singleton counts (`single`,
   `single_ti`, `single_tv`, `single_ab`) count U singletons in their U
   carrier; samples outside U have none.
3. **`singletons_per_mb`** is U singletons per member of U per Mb. Allele
   balance reads the het singletons of U's members.
4. **Transmission counts a singleton only in its carrier.** An informative
   singleton needs the het parent to be the U member who carries it.
   Common variants still count in every trio. Singletons a parent outside
   U carries (inherited, or a relative's) are counted apart as
   `inherited`: they should transmit like real variants, and their rate
   is reported, with the error fraction it gives, beside the estimate.
   The estimate itself still compares with common variants.

## Consequences

- Allele balance, Ti/Tv and transmission move in cohorts with cryptic
  relatives or with trios whose parents are not founders. Trio cohorts of
  unrelated parents and unrelated cohorts without cryptic relatives do
  not change.
- In a multi-generation pedigree transmission uses fewer singleton
  events (those of the founder parents), and they are the ones its scale
  counts.
- The per-sample `singletons` column is zero outside U.
- When relatedness is not checked (one chromosome, `--no-peddy`), U is
  the founders and nothing changes from before 0012 except transmission's
  carrier rule.
- JSON schema 19: `meta.singletons_per_mb` and the per-sample
  `singletons` change meaning; transmission details gain the inherited
  rates.
