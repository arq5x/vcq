# Difficult regions: set aside from the main estimates, shown as their own slice

Date: 2026-12-18. Status: draft for the project owner's approval.

## Intent

Segmental duplications, paralogous loci, the pseudoautosomal regions (PAR),
centromeres and telomeres produce calls whose meaning vcq's models do not
capture: reads from several copies collapse onto one, references are
falsely duplicated or collapsed, and structural haplotypes (the 17q21.31
MAPT inversion) differ between people and ancestries. On the 2,921-sample
DeepVariant exome callset (`out/dv-unfiltered`), these regions are where
the calls at variants gnomAD filtered concentrate (69-95% of calls in the
windows at chr15 21 Mb, chr4 190 Mb, chr5 70 Mb (SMN1/SMN2), chr9 61 and
67 Mb), and the chr17 46-47 Mb window beside MAPT reads 1.35 of gnomAD
counting all calls and 0.80 at PASS variants, with 39% of its calls at
gnomAD-filtered variants.

The project owner wants these regions out of the main estimates, the
chromosome heatmap and the window flags, but **not discarded**: the
report shows them as their own slice, so a user sees how the caller
behaves there. The owner picked the approach that gives a diagnostic panel
now and builds the region split into the counters, so the panel can later
grow into full strata (roadmap item 3) without redoing the scan.

## Goals

1. Every main estimate, the chromosome table and the windows are computed
   over the territory minus the difficult regions, with per-Mb
   denominators over the same reduced territory.
2. The difficult regions are reported as a diagnostic panel: per category
   and per named locus, descriptive numbers beside the main slice's.
3. gnomAD expectations use exactly the same split as the run, so observed
   and expected are always over the same bases.
4. After it is built, measure on the real exome callset how much of the
   excess at gnomAD-filtered variants remains in the main slice. That
   number decides, in a later decision, whether the `spectrum` fit, the
   singleton check, `rarefaction` and the per-sample het and hom-alt
   residuals need PASS-split counts (see decision 0025).

## Non-goals

- Running every estimator on the difficult slice (full strata). The
  counters are built for it; the estimators are not run on it yet.
- Other strata from the design document (variant class, frequency bin,
  homopolymers, GC, low mappability beyond what the shipped lists cover).
- Non-human builds and the simulated build's shipped lists (the simulated
  build takes a user BED only).
- Changing the PASS-only comparisons of decision 0025.
- Changing the ancestry and relatedness reference sites (peddy's panel is
  already curated; those checks are untouched).

## Anti-goals (a failure even if it works)

- A run and its bundle split differently, silently. Observed and expected
  must never be over different bases.
- Difficult regions vanish from view. Everything set aside is counted and
  reported, with its size in Mb.
- An exome run quietly loses a large share of its targets. The report and
  `vcq run` output state how much of the territory was set aside, per
  category.
- Hand-typed coordinates. Every shipped interval comes from a cited source
  file, frozen with its provenance.

## Constraints (from the codebase rules)

- Only `scan/reader.py` imports cyvcf2; estimators see `Counters` only.
- Every `Counters` field merges by addition; the property tests compare the
  parallel and serial scans and must be extended for every new field.
- The report reads JSON only. JSON changes bump `results.SCHEMA_VERSION`
  (to 16). CLI flags and `vcq.__init__` exports are versioned changes.
- A decision record (0026) for the split, the region sources, and the
  bundle compatibility rule. `docs/validation.md` and README numbers come
  from `benchmarks/` and are regenerated.

## Approaches considered

1. **Full parallel estimates.** Every estimator runs on both slices, each
   against gnomAD's expectation for that slice. Most informative; is the
   strata redesign with two strata, and changes every estimator.
2. **Diagnostic panel only.** A handful of new counters for the difficult
   slice; estimators and bundle structure untouched apart from per-slice
   sums. Cheapest, but the later move to strata would redo the counters.
3. **Diagnostic panel on a split scan (chosen by the owner).** The scan
   produces one full `Counters` per slice (`main`, `difficult`) plus small
   per-category and per-locus tallies. Estimators run on `main` only; the
   panel reads the `difficult` counters and the tallies. Option 1 later is
   running the estimators on the second `Counters`.

## The difficult regions

Categories, each a set of intervals per core contig name:

| Category | Source (frozen into the package, with provenance) |
| --- | --- |
| `segdup` | GIAB genome stratifications, segmental duplications |
| `false_dup` | GIAB stratifications, false and collapsed duplications of the reference (covers the chr21 artefact seen in decision 0022) |
| `centromere` | GIAB stratifications or UCSC centromere track (alpha-satellite models in GRCh38) |
| `telomere` | GIAB gaps or UCSC gap table, telomere entries with their flanks |
| `par` | `GenomeConfig.par`, already in vcq |
| `locus` | A short curated list of named loci (below) |

Named loci, the list the owner approved (2026-12-18); coordinates are taken
from a cited source, never typed from memory. Each locus spans its whole
structural extent, not just the gene: the published extent of the
duplicated or inverted region, including the flanking segmental
duplications (for 17q21.31, the H1/H2 inversion region and its flanking
duplications, about 1-1.5 Mb, not the KANSL1-MAPT gene span). The
document's citation for each extent goes into the shipped README. On an
exome these loci remove clinically important targets (PMS2, CYP2D6,
RHD/RHCE, SMN1/2) from the main recall and rates; that is intended, and
they stay visible as rows of the panel.

- 17q21.31 (MAPT, KANSL1, LRRC37A): the H1/H2 inversion region.
- 5q13 (SMN1, SMN2, NAIP, SERF1).
- 7p22 (PMS2; its pseudogene PMS2CL, also on 7p22, is included).
- 22q13 (CYP2D6, CYP2D7).
- 1p36 (RHD, RHCE).
- 6p21.3 (the MHC, including the HLA genes), added by the owner. Its
  variation is real and gnomAD expects it, but mapping there is hard;
  its extent is the GRC's MHC region (the span of the GRCh38 MHC
  alternate loci), cited from the GRC.

Shipped as one BED per build (`src/vcq/data/difficult/GRCh38.bed.gz`,
`GRCh37.bed.gz`): `chrom start end category [name]`, with a `README`
naming each source file, its version and its download URL. A site in
several categories counts once in the `difficult` slice; the per-category
and per-locus tallies may overlap and are labelled as such.

## Documenting every region

Every region treated separately is documented, generated from the shipped
BEDs so the page and the data cannot drift apart:

- `docs/difficult-regions.md`: for each build, every category and named
  locus with what it is, why vcq sets it aside, its source file and
  version (or the publication for a named locus's extent), its intervals
  (named loci in full; categories as a count, total Mb and per-chromosome
  Mb, since segmental duplications run to thousands of intervals). How
  much of an exome each removes depends on the kit, so that is reported
  per run, not on this page.
- `vcq regions [--build GRCh38] [--targets BED]` prints the same table, and
  with targets, how much of that territory each category and locus takes.
- The report's panel links each row to its entry on that page, and
  `meta.difficult` lists every category and locus with its Mb in the run's
  territory.

## Inspecting one region on its own

Beyond the summary rows, each category and each named locus can be
inspected alone, in the report and from the JSON:

- **Detail view** (click a row in the panel): the region's own numbers
  against the main slice's; its calls per person along its span in bins
  of 10 kb for a named locus (100 kb for a whole category, laid out by
  chromosome), against gnomAD's expectation per bin when the bundle
  allows, with the share of calls at gnomAD-filtered and absent variants
  as a line, as the zoomed window plot does; and the per-sample
  distribution of its calls against expectation, ranked, so samples that
  stand out (an H2 carrier at MAPT, an SMN copy-number difference, an
  unusual HLA haplotype) can be selected and followed in the other tabs.
- **Intervals ranked by excess** for a category: each interval's calls
  per person against expectation and its gnomAD-filtered share, so the
  worst segmental duplications are listed by name and position.
- **Exports**: `difficult_regions.tsv` (one row per category and locus),
  `difficult_intervals.tsv` (one row per interval, cohort totals), and
  `difficult_samples.tsv` (samples by category and locus, calls per Mb and
  the ratio to expectation).

To keep memory bounded, per-sample tallies are kept per category and per
named locus (a few dozen columns per sample), and per-interval and per-bin
tallies are cohort totals only (no per-sample axis); all are sums, so the
parallel scan still equals the serial one. Bundles store gnomAD's
expectation at the same resolution: per category, per locus, per interval
and per bin.

## Behaviour

**Territory.** `Territory` gains `subtract` and `intersect` (interval
arithmetic on its merged arrays). For a run: `main = territory - difficult`
and `difficult = territory ∩ difficult`. Genome: territory is whole
contigs as now. Exome: targets as now, then split. `meta.territory`
reports both sizes and the Mb per category.

**Scan.** Each site is classified once (main or difficult; and which
categories and loci it falls in) by an interval lookup like the one the
territory already does. All existing counting goes into the slice's
`Counters`. New additive tallies per category and per named locus:
per-sample non-reference calls, het and hom-alt calls, calls at
gnomAD-filtered and absent variants, Ti and Tv, and the allele-fraction
histogram of hets. Property tests cover every new field.

**Estimators, chromosome table, windows, novelty.** Use the `main`
counters and the `main` territory. A window's target bases and gnomAD
expectation are its `main` bases. Positive controls inside difficult
regions are reported with status `difficult region` and their own recall
in the panel, and are left out of the main recall (as `outside targets`
is).

**Bundles.** `vcq bundle gnomad` applies the same split (the same shipped
BED, or the same `--difficult` BEDs) and stores the main slice's sums
where today's sums are, plus per-category and per-locus expected
non-reference genotypes per person, for the panel. Bundle version 8.
`meta` records the difficult-set fingerprint. At run time:

- Matching fingerprint: as today.
- Different fingerprint: an error naming both sets, with the advice to
  rebuild the bundle or pass the matching `--difficult` options (as
  exome target fingerprints already work).
- A bundle older than version 8 (no split): the run turns the split off,
  says so in the output and the report, and otherwise runs as today. The
  owner's existing bundles keep working until rebuilt.

**Empirical-panel bundles** (`vcq bundle build`, `EmpiricalProvider`):
the same split, the same fingerprint rule, a new empirical bundle
version; existing ones turn the split off with the same notice as an old
gnomAD bundle (builder's call recorded here: otherwise an unsplit panel
would be compared with a split callset, the anti-goal).

**CLI.** On by default for GRCh37 and GRCh38. `--difficult BED`
(repeatable) adds regions; a fourth column names the category, else
`user`. `--no-difficult` turns the split off. The simulated build has no
shipped list and takes `--difficult` for tests and the simulator.

**Report.** In the Genome summary tab, a "Difficult regions" section: one
row for the main slice, then one per category and per named locus, with
Mb in the territory, calls per person per Mb, gnomAD's expectation and the
ratio (all calls and at PASS variants, when the bundle allows), the share
of calls at gnomAD-filtered and absent variants, Ti/Tv, het/hom and the
median allele fraction of hets. Clicking a row shows the per-sample
distribution of its calls against expectation, so samples that stand out
(an H2 carrier at MAPT, a SMN copy-number difference) can be selected.
JSON: a top-level `difficult` section and `meta.difficult` (source,
fingerprint, Mb per category). Schema 16.

## Validation

- Unit and property tests for interval arithmetic, classification and the
  new tallies (parallel equals serial).
- A simulation with a difficult region seeded with extra false calls: the
  main estimates recover the truth as if the region were absent, and the
  panel shows the excess in that region.
- Part of this work's definition of done, run by the builder: rebuild the
  SureSelect v8 exome gnomAD bundle as bundle version 8 (as
  `out/v8-v7/run.sh` builds version 7 today from the gnomAD v4.1 exome
  sites in `out/exome-v8/`, about 16 minutes), rerun `out/dv-unfiltered`
  with it, and record in decision 0026 and `docs/validation.md`: Mb set
  aside per category, main-slice share of calls at gnomAD-filtered
  variants, the spectrum's `scale_ratio`, het and hom-alt residuals, and
  what the MAPT and SMN rows show. This feeds the follow-up decision on
  PASS-split counts.

## Left to the builder

- Which exact GIAB release and files, and how to merge them per category.
- Data structures for the interval lookup, provided it stays fast enough
  for the scan (`benchmarks/performance.py`).
- How the bundle stores per-category and per-locus sums.
- Telomere flank size; how sampled modes remove difficult bases from
  their denominators; whether input-type detection and the per-sample
  outlier flags read the main slice (expected: yes).
- Layout and wording of the report panel and detail view, within the
  content above.
- Bin sizes, if 10 kb and 100 kb prove too fine or too coarse on real
  data.
