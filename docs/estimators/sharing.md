# sharing: rare-variant sharing between relatives

## What it estimates

Both false-positive calls per sample per Mb (`fp_per_mb`; Mb of the run's territory, so target Mb on an exome) and sensitivity,
from close relatives: duplicates, parent-child pairs, siblings and
second-degree pairs.

## Assumption

A rare allele carried by person `i` is carried by a relative `j` with
probability `r`, the coefficient of relationship: 1 for duplicates, 0.5 for
first-degree pairs, 0.25 for second-degree pairs. vcq uses the nominal `r`
of the named relationship, because relatedness measured at the ~24,000 reference
sites is too noisy. False positives are not shared, and missed genotypes
in `j` are missed independently of `i`'s call.

Pairs come from the relatedness check (the same pairs pruned from the
carrier spectrum, docs/decisions/0012) and from the pedigree (parent-child
pairs of each kept trio, and children sharing both parents).

## Formula

For each pair, the pair's *family* is the pair plus every sample related to
either member. For `i` carrying an autosomal variant with `j` called, sites
fall into two classes by how many samples outside the family carry it:

- **Family-private** (none): holds every singleton false positive of `i`.
  The share `j` carries is `r (1 - miss)(1 - phi)`, where `phi` is the false
  share of these calls.
- **Rare** (`i` heterozygous, and 1 to 20% of the samples outside the
  family carrying it): almost surely real. The share `j` carries is
  `r (1 - miss)` plus the chance the allele reaches `j` on a chromosome not
  shared by descent, `k0 (2p - p^2) + (k1 / 2) p`, where `(k0, k1, k2)` are
  the relationship's IBD probabilities and `p = a / 2N` is the allele
  frequency from the `a` alternate alleles among the `N` samples outside
  the family. Outside alleles are thinned by missed calls as `j`'s are, so
  this background is subtracted as observed and needs no estimate of
  `miss`.

Summing over pairs and both directions,

    sensitivity = (shared_rare - sum(background)) / sum(r * rare)
    phi = 1 - shared_private / (sensitivity * sum(r * private))
    fp_per_mb = phi * private calls per carrier per Mb

Intervals are a bootstrap over families (connected groups of relatives),
because pairs in one family share calls. Details give the sharing rates by
relationship and by pair.

## When it fails

- No close relatives (none found and no pedigree trios): skipped.
- It counts singleton errors only. Errors both relatives share (recurrent
  artifacts, or a duplicate made in the lab from the same library) look
  real and are missed.
- A misnamed relationship biases it directly: a pair called siblings that
  is really parent-child has the same `r`, but a second-degree pair that is
  really first-degree doubles the apparent sensitivity. Relationships are
  only as good as vcq's relatedness and IBS0 rule. Samples that look
  contaminated are left out of relationship calls (decision 0014);
  lighter contamination can still inflate a pair's relatedness.
- Dropout shared by both relatives (a region missing in everyone) is
  invisible, as for `transmission`.
- The background correction treats `j` as exchangeable with the samples
  outside the family; in a cohort with ancestry structure it is
  approximate, which is why only rare sites are used.
- With few families it is noisy: on simulated cohorts with 8 families,
  sensitivity ranged from 0.88 to 1.00 across seeds (truth 0.96).
- Merged input: unknown genotypes are read as hom-ref, which counts a
  relative's `./.` as not sharing (one end of a range; the other end is not
  computed).
