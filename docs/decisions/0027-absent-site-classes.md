# 0027: gnomAD-absent sites are classified by likely cause

Date: 2026-12-19. Status: accepted (project owner); thresholds
provisional. Design:
docs/superpowers/specs/2026-12-19-answer-first-design.md (phase 1a).

## Context

On the 2,921-sample DeepVariant exome callset (`deepvariant-unfiltered`,
Agilent SureSelect v8; decisions 0025 and 0026), about 100 calls per
sample sat at gnomAD-absent sites carried by more than 100 samples, and no
estimate accounts for them: the singleton-based estimators do not see
recurrent calls. A look at the 366 such sites showed that most are not
errors:

- 277 have no gnomAD exome record of any kind within 200 bp (regions the
  kit captures but gnomAD v4 exomes did not call), with Hardy-Weinberg
  genotypes and carrier allele balance near 0.5;
- some are one variant written as several records (chr1:32672759-63,
  three records in the same 289 people, where gnomAD has one TTTC>T);
- about 25 look like artifacts (low allele balance, or far too few or too
  many hom-alt calls).

These figures come from an investigation made before this code existed,
with ad hoc queries; they have not been regenerated with vcq's classes.

## Decision

1. **Evidence.** For each gnomAD-absent site the scan records called
   hom-ref, het and hom-alt counts and, over its het carriers, the summed
   alternate and total allele depths (pooled allele balance; additive, so
   counters stay sums). Records without AD keep the depths at zero and
   skip the allele-balance test. A version 9 gnomAD bundle records which
   10 bp bins (`OCCUPANCY_BIN`) hold a gnomAD record, over the territory
   widened by 200 bp each side (`OCCUPANCY_MARGIN`; the margin is for
   occupancy only and enters no sum, spectrum or variant set). On exomes
   each site also gets its distance to the nearest unpadded target edge
   (negative in the padding), reported as evidence, not used as a class.
2. **Classes** (`vcq.novel`), exactly one per site, first match wins:
   1. `artifact-shaped`: at a site with at least 10 carriers
      (`MIN_CARRIERS_SHAPE`), pooled het allele balance below 0.35
      (`AB_LOW`) or above 0.65 (`AB_HIGH`) with at least 20 het reads in
      total (`AB_MIN_READS`), or a genotype inbreeding coefficient
      F = 1 - observed het / expected het (Hardy-Weinberg, from the called
      genotypes) beyond plus or minus 0.3 (`F_LIMIT`) with at least 5
      hom-alt genotypes expected (`F_MIN_EXPECTED_HOMALT`);
   2. `other representation`: gnomAD has a record within 10 bp
      (`NEAR_BP`), or another absent site on the same contig within 10 bp
      has the same carrier count, both sites having at least 10 carriers
      (a complex variant split differently; counters hold counts, not
      carrier identities, so two singletons would match by chance);
   3. `gnomAD blind spot`: gnomAD has no record within 200 bp (`BLIND_BP`);
   4. `unexplained`: none of the above.
3. **Recurrent** sites are those carried by at least 1% of the analysed
   samples (`RECURRENT_FRACTION`) and at least 5 of them
   (`RECURRENT_MIN`).
4. **Outputs.** `novel_sites.tsv` gains `het`, `hom_alt`, `hom_ref`,
   `het_ab`, `inbreeding_f`, `gnomad_within_10bp`, `gnomad_within_200bp`,
   `target_edge_distance` (exome only) and `class`. JSON schema 17 gains
   `novel`: sites and calls per sample by class over the main slice, for
   all absent sites and for recurrent ones, and the recurrence threshold
   used; `neighbourhood_checked` (whether the bundle has occupancy) and
   `unchecked` (sites and calls per sample, all and recurrent, of the
   `unexplained` sites whose neighbourhood was not checked);
   `{"status": "off", "reason": ...}` without a bundle that holds
   variant positions. The headline's `not_measured` reports recurrent
   unexplained and artifact-shaped calls per sample, and blind-spot calls
   as "not comparable" to gnomAD (decision 0029). Where the neighbourhood
   was not checked it says so instead of counting blind spots it could
   not see: "gnomAD's neighbourhood not checked (bundle before version 9:
   rebuild)" without occupancy, and how many of the calls were not
   checked when some sit on contigs the bundle did not read.
5. **The classes change no estimate**, nor the chromosome, window or
   difficult-region tables. They describe what the estimates leave out.

## What occupancy sees

The bundle's occupancy comes from the gnomAD records the sites reader
keeps: biallelic records with carriers, PASS or filtered. Records with no
carriers (AC=0) are not seen (the README's extraction drops them too), nor
are multiallelic ones. So a `gnomAD blind spot` may be a region gnomAD
called and found no carriers in, not one it failed to call. A contig the
bundle did not read (`--chroms` builds) gives no answer: its sites are
never called blind spots, nor matched to a gnomAD neighbour.

With a version 8 bundle there is no occupancy: the gnomAD half of rule 2
and rule 3 never fire, so those sites fall to `unexplained`, and the run
warns once (with titv's calibration, decision 0028) and names the rebuild
command. `novel.neighbourhood_checked` is then false, and the headline
does not claim that no calls lie where gnomAD has no data.

## Provisional

Every threshold was set from the one real exome run above and has not been
tested beyond it. They are named constants in `src/vcq/novel.py` so they
can be changed in one place; a change is recorded here. Shipped annotation
tracks (gnomAD calling intervals, GIAB low-complexity and homopolymer
regions) would give more authoritative labels and were deferred: the
project owner chose evidence vcq already has.

## Consequences

- gnomAD `BUNDLE_VERSION` 9 (with decision 0028); the bundle gains
  `<bundle>.occupancy.npz`. An exome bundle's regions file must reach
  250 bp past the targets (50 bp padding plus the 200 bp margin; README,
  step 1).
- `Counters.novel_sites` entries grow from carriers only to genotype
  counts and het depths; `tests/property/test_counters.py` covers them.
- The figures in Context predate the code. The rerun of the same exome
  callset with a version 9 bundle is recorded below.

## Rerun with the code (2026-12-21)

On the same callset with a version 9 bundle (docs/validation.md), the 366
sites with more than 100 carriers split into 172 `gnomAD blind spot`, 126
`artifact-shaped`, 38 `unexplained` and 30 `other representation`. The
hand count's 277 blind spots included most of the 126: 90 of them have no
gnomAD record within 200 bp, but fail the allele-balance or inbreeding
test (excess hom-alt in 98), and the class order tests shape first. The
ones inspected look like errors. The thresholds stay as they are; they
remain provisional, since they have been checked on this one callset
only.
