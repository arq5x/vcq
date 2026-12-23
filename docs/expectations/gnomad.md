# gnomAD projection (`GnomadProvider`)

## What it gives

What an error-free cohort of `n` unrelated people with a given ancestry mix
should look like, derived from gnomAD's per-group `AC`, `AN` and `nhomalt`:

- `carrier_spectrum(n, miss=0)`: sites per Mb with exactly `k` carriers.
- `sites_per_mb(n, miss=0)`: variable sites per Mb (the discovery curve).
- `nonref_per_mb()`: non-reference genotypes per sample per Mb.
- `genotypes`: `het`, `homalt` (from gnomAD genotype counts), `het_admixed`,
  `homalt_admixed` (random mating at the mixed allele frequency), `wahlund`,
  all under the current weights; `genotypes_by_group()` per group.
- `novel_per_mb`: variants per sample per Mb that gnomAD does not contain.

It implements `ExpectationProvider`, so estimators need no change.

## How it works

A new sample of `n` people has the same distribution as `n` people subsampled
from a panel of the same population. Per site and group, the carrier frequency
is `q = (AC - nhomalt) / (AN / 2)`. The cohort's carrier count at a site is a
sum of `Binomial(n_g, q_g * (1 - miss))` over groups. Sites are stored by joint
carrier frequency on a log grid (30 bins per decade), so the bundle is small.

The bundle (version 2) keeps per-group sums of het, hom-alt, allele
frequency and products of allele frequencies, so every genotype expectation,
including the random-mating and Wahlund terms, is exact for any weights.

Novelty uses a leave-one-out (Good-Turing) argument: a new person carries as
many variants absent from the panel as one panel member carries privately.

## Expectations per chromosome

A version 5 bundle also keeps, for each contig and group, the summed
carrier frequency of its sites divided by the territory's Mb on that contig
(`sums["by_contig"]`, contigs in `meta["by_contig_names"]`):
`GnomadProvider.nonref_per_mb_by_contig(group)` gives the expected
non-reference genotypes per sample per Mb on each chromosome. The
chromosome table compares each sample with its own group's value
(docs/decisions/0022). Older bundles load but have no per-contig sums; the
table then falls back to the cohort's median per chromosome. Rebuild the
bundle to get them.

gnomAD's expectation counts PASS sites only, so calls the cohort makes at
variants gnomAD filtered, or does not hold, read as excess. A version 6
bundle also records which of its variants gnomAD filtered (version 6 to 9: `<bundle>.filtered.npy`; version 10: a status in `sites/`;
`GnomadProvider.variant_lookup()`), and the chromosome table then reports, per
chromosome, the share of the cohort's non-reference calls at gnomAD PASS,
filtered and absent variants (`gnomad_status`). On a real 2,924-sample
exome callset, the hot chromosomes (chr7, chr15, chr21) were 0.96 to 1.01
of gnomAD at PASS variants alone; their excess was calls at variants gnomAD
filtered (segmental duplications, paralogs) and, on chr21, a region GRCh38
falsely duplicates. The table therefore also gives each sample's ratio at
PASS variants alone (`ratio_pass`), which the report's heatmap shows by
default (docs/decisions/0025).

## Expectations per window

A version 7 bundle also keeps, for each 100-kb bin of its territory and each
group, the summed carrier frequency of its PASS sites (`sums["by_window"]`,
bins in `meta["by_window_keys"]`, bin width `meta["window_bin"]`).
`GnomadProvider.nonref_by_window(window)` adds the bins up into the run's
windows (any multiple of 100 kb) under the current weights: the expected
non-reference genotypes per person in each window. "Where is the genome
incomplete?" divides each window's calls per person by it, and with a
version 6+ bundle gives each window's share of calls at variants gnomAD
filtered or lacks (docs/decisions/0023), and its ratio and flag at PASS
variants alone (`ratio_pass`, `flag_pass`; docs/decisions/0025), which the
report shows by default and `regions.bed` uses. Without per-window sums, in
sampled modes, or with another window size, windows fall back to the median
window.

## Difficult regions

A version 8 bundle sets the difficult regions aside as a run does
(docs/decisions/0026): the shipped regions for the build, plus any
`--difficult` BEDs, unless `--no-difficult`. Its main sums (spectrum,
het, hom-alt, allele frequency, novelty, `by_contig`, `by_window`) leave
out every site in a region and divide by the territory less the regions,
so they describe the run's main slice. Sites in the regions still go into
the known and filtered variant keys. The carrier frequencies of their
PASS sites go to region sums instead: `by_region` (per category and named locus),
`by_region_interval` and `by_region_bin` (per interval and per 10-kb or
100-kb bin, keyed by `meta`), which
`GnomadProvider.nonref_by_region()` turns into expected non-reference
genotypes per person for the difficult table. Region sums cover the
autosomes and the PAR, as the run's region tallies do. `meta.difficult`
records the regions and their fingerprint; a run accepts the bundle only
with the same fingerprint (the unrestricted one under `--chroms`), and
runs with its split off, with a warning, on a bundle older than version 8.

## Occupancy and transition densities (version 9)

A version 9 bundle records where gnomAD has a biallelic record with
carriers, PASS or filtered, in 10 bp bins (`OCCUPANCY_BIN`), over the territory widened by 200 bp on
each side (`OCCUPANCY_MARGIN`; `vcq bundle gnomad` reads the sites files
that far past each span). The widening is for occupancy only: a site in the
margin enters no sum, spectrum cell or variant key. The occupied bins are
saved next to the JSON as `<bundle>.occupancy.npz` (version 9; version 10 reads occupancy from the positions in `sites/`, with the same bins) (one sorted `uint32`
array of bin indexes per contig, bin `(pos - 1) // 10`); keep it with the
other files. `GnomadProvider.gnomad_within(chrom, pos, d)` says whether an
occupied bin overlaps `[pos - d, pos + d]`, so a site near a target's edge
can still be compared with gnomAD's neighbourhood. Records with no
carriers (AC=0) and multiallelic records are not seen (the sites reader
skips them, and the README's extraction drops AC=0), so a "blind spot" may
be a region gnomAD called with no carriers. An exome build's
regions file must reach that far (README, step 1).

Each spectrum cell also counts its transition (A<->G, C<->T) and
transversion SNVs (`cells_ti_per_mb`, `cells_tv_per_mb`; the same
main-slice PASS sites as the spectrum, indels in neither).
`GnomadProvider.singleton_ti_fraction(n)` projects both through the
carrier spectrum and gives the transition fraction expected among
singletons in `n` people. A run on an older bundle warns once that titv
is uncalibrated and absent sites are not compared with gnomAD's
neighbourhood.

## Marking a cohort's variants as in gnomAD or novel

A version 4 bundle also records which variants gnomAD holds in its territory:
every biallelic site read, as a 64-bit key of `chrom:pos:ref:alt`
(`chr` ignored), in a sorted array saved next to the JSON as
`<bundle>.variants.npy` (version 4 to 9; version 10 stores positions in `sites/`, see "Files"). Keep the two files together; loading a bundle whose
key file is missing is an error. About 8 bytes per variant.

`vcq bundle gnomad` (and `gnomad_sites(..., filtered=True)`) also records
variants that failed gnomAD's filters but have carriers (`AC > 0`): gnomAD
saw them, so a cohort call there is not novel. Common variants in
repetitive regions often fail `AS_VQSR`, and left out they look novel in
almost every sample. Only PASS sites enter the expected spectrum.

With such a bundle, `vcq run` looks up every scanned variant and reports:

- `novel_per_mb` per sample in `samples.tsv`: autosomal non-reference calls
  per Mb at variants absent from gnomAD, flagged `novel` when far from the
  sample's ancestry group.
- `meta.novelty` in `report.json`: the bundle's expected novel calls per Mb
  (`expected_per_mb`, for the ancestry-weighted mix), the median observed
  over the samples that mix covers, their difference (`excess_per_mb`),
  medians by ancestry label, and counts.
- `novel_sites.tsv`: every novel variant with its carrier count (autosomes
  and X) and its `slice`: `main`, or `difficult` for a variant inside a
  difficult region (docs/difficult-regions.md), listed after the main
  slice's. `meta.novelty` covers the main slice; its
  `n_novel_sites_difficult` counts the rest.

False positives are mostly novel, so observed above expected points at
them; so does ancestry that gnomAD does not represent. It is a diagnostic,
not an estimator.

Variants match only when written the same way. Split multi-allelic records
and left-align indels (`bcftools norm -m- -f ref.fa`) as gnomAD's VCFs are;
a cohort variant written differently from gnomAD's counts as novel.
Bundles of versions 2 and 3 hold no variants and mark nothing.

## Ancestry sets the weights

A bundle stores per-group sums, not a weighted total, so its ancestry mix is
chosen at run time. On GRCh37/GRCh38 vcq infers each sample's ancestry
label (docs/decisions/0011) and maps it to a gnomAD group:

| vcq label | gnomAD group |
| --- | --- |
| AFR | afr |
| EAS | eas |
| SAS | sas |
| EUR | nfe (the EUR label includes Finnish samples, which gnomAD keeps apart) |
| AMR, UNKNOWN | not covered |

Each group's weight is its label's share of the covered samples in the
spectrum set, `w_g = n_g / n` (`ancestry_mix`). Samples that are not
covered (AMR, UNKNOWN, or a group the bundle lacks) are left out of the fit
and counted in the run's `spectrum` record. The carrier spectrum the
expectation is compared with is the `"covered"` stratum of `carrier_hist`:
carriers among those samples only. Each label is also a stratum of its own.

When ancestry is not inferred (other builds, a single chromosome,
`--no-peddy`), the bundle keeps the weights it was built with and the whole
spectrum set is compared.

`GnomadProvider.with_weights` re-weights a bundle by hand;
`genotypes_by_group()` gives each group's expected het and hom-alt counts.

## Build a bundle

From the command line (the README's "Build a gnomAD exome bundle" has the
pre-processing steps):

```bash
vcq bundle gnomad --sites gnomad.exomes.v4.1.targets.chr*.vcf.bgz \
    --assay exome --targets capture.bed --padding 50 --threads 8 --out gnomad.exome.bundle/
```

It reads each file's contigs from its index, keeps the analysed contigs
(1-22, X) that some file covers, and reads PASS sites inside the territory
only, in parts of about 20 Mb, one per worker (`--threads`), merged in
genomic order. `vcq.api.gnomad_bundle` does the same from Python, and
`scripts/gnomad_bundle/` fetches, slims and builds a whole release. The
building blocks, for other layouts:

```python
from vcq.config import BUILDS
from vcq.scan.reader import gnomad_sites
from vcq.scan.territory import Territory
from vcq.expectations.gnomad import build_provider

# The territory is the denominator and the regions the sites are read from;
# it must be the one the cohort is scanned over.
territory = Territory.from_regions([("chr20", 1, 64_444_167)], BUILDS["GRCh38"])
sites = gnomad_sites("gnomad.sites.chr20.vcf.bgz", ["afr", "eas", "nfe", "sas"],
                     regions=["chr20:1-64444167"])
# Name every group that ancestry may ask for; the weights here are only the
# fallback for runs without ancestry.
exp = build_provider(sites, weights={"afr": 1, "eas": 1, "nfe": 1, "sas": 1}, territory=territory)
exp.save("chr20.gnomad.bundle")  # a folder
```

For the v4 joint release pass `field_format="{stat}_joint_{group}"`; the
all-of-gnomAD totals are then read from `AC_joint`, `AN_joint` and
`nhomalt_joint`. `gnomad_sites` stops with an error if a file lacks the
total fields it expects (pass `with_total=False` to build without novelty).
`exp.save(path)` writes the folder `path` (see "Files" below). For
occupancy past the territory, read sites over its spans widened by
`OCCUPANCY_MARGIN` and pass `margin=OCCUPANCY_MARGIN` to `build_provider`,
as `vcq bundle gnomad` does; with the default `margin=0` occupancy covers
the territory only. To build from parts in parallel, fill one
`BundleAccumulator` per part, `merge` them in genomic order and `finish`;
every field is a sum, so the result equals one pass. The current bundle
version is 10 (`BUNDLE_VERSION`).

## Files (version 10)

A bundle is a folder (docs/decisions/0031):

| File | Holds |
| --- | --- |
| `bundle.json` | metadata, groups, the small per-group sums, and `meta.files`: every other file with its size and SHA-256 |
| `core.npz` | the grid (integer site, transition and transversion counts per cell; `float32` mean carrier frequencies) and the per-window, per-interval and per-bin sums |
| `sites/<contig>.sites` | every variant gnomAD holds on the contig, by position (`vcq.expectations.variant_index`) |

Each variant in a `.sites` file is the gap from the previous position and
a 16-bit word: SNVs between A, C, G and T are coded exactly, other
variants by a 30-bit hash of their alleles (14 bits in the word, 16 in a
second word stored for non-SNVs only; two at one position share a code
about once in a billion pairs), and two bits give the status (PASS,
filtered, or read in the margin for occupancy only). The file is split
into 1 Mb blocks compressed with zstd separately, so a lookup decodes one
block. On gnomAD v4.1 genome records this takes about 1.4 bytes a
variant, against 8.5 for the version 4 to 9 hashed keys; occupancy needs
no file of its own.

`--bundle` takes the folder or its `bundle.json`. A run checks each file's
size and stops on a truncated one. Bundles of versions 2 to 9 (a JSON
file, with `.npy` and `.npz` files beside it from version 4) still load;
the sections above say which version added what.

## Exomes

Build an exome bundle from gnomAD **exomes** (or the v4 joint file), not
from genomes: the exome release has the depth and the calling that exome
callsets resemble. Read sites over the padded capture BED and pass the same
territory to `build_provider`, so the denominator and the sites agree:

```python
territory = Territory.from_bed("capture.bed", padding=50, genome=BUILDS["GRCh38"])
contigs = [f"chr{c}" for c in [*range(1, 23), "X"]]
sites = gnomad_sites("gnomad.exomes.vcf.bgz", ["afr", "eas", "nfe", "sas"],
                     regions=[f"{c}:{s}-{e}" for c, s, e in territory.spans(contigs)])
exp = build_provider(sites, weights={"afr": 1, "eas": 1, "nfe": 1, "sas": 1}, territory=territory)
```

`vcq run --assay exome --targets capture.bed --padding 50` then accepts the
bundle only if the BED and padding give the same fingerprint, even when
`--chroms` restricts the run to some contigs.

## Assumptions and limits

- The cohort is a random draw from the named gnomAD groups. Fine-scale
  structure within a group shifts rare-variant counts.
- `n` per group is at most 2% of the group's panel size (`max_n`); the binomial
  limit has relative error of about `n / panel`. Subsample larger cohorts.
- `territory` must describe the same regions the cohort is scanned on. The bundle records its assay and fingerprint, and `run` refuses an exome bundle on a genome run (or the reverse), or one built over other targets.
- gnomAD's own errors and filters are part of the expectation.
- Multiallelic records are skipped; split them first.

## Validation

`python benchmarks/validate_gnomad_projection.py` simulates a panel and an
independent cohort with msprime and prints observed against expected. Numbers
quoted anywhere must come from that script.
