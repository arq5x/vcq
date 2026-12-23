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
- **Shared outside** (`i` heterozygous, and 5 to 20% of the samples outside
  the family carrying it): almost surely real. The share `j` carries is
  `r (1 - miss)` plus the chance the allele reaches `j` on a chromosome not
  shared by descent, `k0 (2p - p^2) + (k1 / 2) p`, where `(k0, k1, k2)` are
  the relationship's IBD probabilities and `p = a / 2N` is the allele
  frequency from the `a` alternate alleles among the `N` samples of `j`'s
  own predicted ancestry group outside the family. With no label, or fewer
  than 10 such samples, `N` is everyone outside the family, and the note
  says so. Outside alleles are thinned by missed calls as `j`'s are, so
  this background is subtracted as observed and needs no estimate of
  `miss`.

Example: a parent is heterozygous at 10,000 such variants, with an average
frequency of 8% in the child's ancestry group. The child also gets the
allele from the other parent at about 8% / 2 = 4% of them, 400. If the child
carries 5,300, then 4,900 came from this parent, and recall is
4,900 / (10,000 x 0.5) = 98%. Had the frequency been taken from a mixed
cohort, where the same alleles average 3%, only 150 would be subtracted and
recall would read 103% (docs/decisions/0038).

Alleles fewer than 5% carry are left out because they hold more missed and
false genotypes: on 1000 Genomes chr22, recall read as low as 88% at alleles
of 1 to 5 carriers, which hides false calls.

Summing over pairs and both directions,

    sensitivity = (shared_rare - sum(background)) / sum(r * rare)
    phi = 1 - shared_private / sum over types (sensitivity_type * sum(r * private))
    fp_per_mb = phi * private calls per carrier per Mb

`sensitivity` is reported over every type of variant. `phi` compares each
type (`snv`, `indel`, `shared_position`) with its own sensitivity, because
recall differs by type and family-private calls are mostly SNVs (decision
0039); a type with fewer than 500 `rare` calls uses the pooled one. The
details list them in `by_type`.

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
- The background correction treats `j` as exchangeable with the samples of
  their ancestry group. Structure inside a group (admixed Americans, say) is
  not seen. A mixed cohort run without ancestry (`--no-peddy`, one
  chromosome, other builds) overstates recall and false calls.
- With few families it is noisy: on simulated cohorts with 8 families,
  sensitivity ranged from 0.88 to 1.00 across seeds (truth 0.96).
- Merged input: unknown genotypes are read as hom-ref, which counts a
  relative's `./.` as not sharing (one end of a range; the other end is not
  computed).
