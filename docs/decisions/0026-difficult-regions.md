# 0026: Difficult regions are set aside from the main estimates and shown as their own slice

Date: 2026-12-18. Status: accepted (project owner). Design:
docs/superpowers/specs/2026-12-18-difficult-regions-design.md.

## Context

Segmental duplications, falsely duplicated or collapsed reference
sequence, centromeres, telomeres, the pseudoautosomal regions and a few
paralogous or structurally variable loci produce calls vcq's models do not
describe: reads from several copies collapse onto one, and haplotypes such
as the 17q21.31 inversion differ between people. On the 2,921-sample
DeepVariant exome callset (`deepvariant-unfiltered`, decision 0025) these
regions held most of the calls at variants gnomAD filtered, and windows
such as chr9 61 Mb (49.4 times gnomAD counting all calls), chr15 21 Mb and
chr5 70 Mb (SMN1/SMN2) dominated the window flags.

## Decision

1. **The split.** On GRCh37 and GRCh38 every run (both assays, every
   mode) sets the difficult regions aside by default. The scan classifies
   each site once: outside every region it is counted into the main
   `Counters`, inside any region into a second, `difficult` `Counters`,
   and into additive per-region tallies (per category and named locus:
   per-sample calls, het and hom-alt, calls at gnomAD-filtered and absent
   variants, Ti and Tv, the het allele-fraction histogram; per interval
   and per bin, cohort totals). Every estimator, the chromosome table, the
   windows, novelty, the per-sample residuals and every per-Mb denominator
   use the main slice and the territory less the regions. No estimator
   runs on the difficult slice; it is reported as a diagnostic table
   (Genome summary tab, JSON `difficult`, `difficult_regions.tsv`,
   `difficult_intervals.tsv`, `difficult_samples.tsv`); `novel_sites.tsv`
   lists the slice's novel variants after the main slice's, with `slice`
   `difficult`. A positive control
   inside a region has status `difficult region` and is left out of the
   main recall. JSON schema 16.
2. **The regions.** Categories `segdup`, `false_dup`, `centromere`,
   `telomere`, `par`, and six named loci, each over its whole structural
   extent: 17q21.31 (MAPT, KANSL1, LRRC37A), 5q13 (SMN1, SMN2, NAIP,
   SERF1), 7p22 (PMS2, PMS2CL), 22q13 (CYP2D6, CYP2D7), 1p36 (RHD, RHCE)
   and 6p21.3 (the MHC). `--difficult BED` (repeatable) adds regions (a
   fourth column names the category, else `user`); `--no-difficult` turns
   the split off. `vcq regions [--build] [--targets]` lists them. Every
   region is documented in docs/difficult-regions.md, generated from the
   shipped BEDs.
3. **Sources** (`src/vcq/data/difficult/README.md`, which lists every
   file's URL and SHA-256; built by `scripts/build_difficult_regions.py`):
   GIAB genome stratifications v3.6 (segmental duplications; false and
   collapsed duplications; CMRG v1.00 falsely duplicated genes), the GRC
   region reports for GRCh38 and GRCh37.p13 (GRCh38 centromeres; the
   extents of 17q21.31, 5q13, 22q13 and 6p21.3), the UCSC hg38 and hg19
   gap tables (telomeres; GRCh37 centromeres) and GENCODE release 50 (the
   gene spans of 7p22 and 1p36). Centromeres and telomeres are extended by
   100 kb on each side. Caveats:
   - GRCh37's `false_dup` is tiny (0.13 Mb against 10.24 Mb on GRCh38):
     GIAB v3.6 ships only the CMRG falsely duplicated genes for GRCh37.
   - GRCh37 centromeres are the hg19 gap table's `centromere` rows, which
     are N gaps, not modelled alpha-satellite as on GRCh38.
   - The GRC's region web pages returned HTTP 500 when the files were
     built, so locus coordinates come from the downloaded region report
     files; the page URLs are cited for reference only.
   - The UCSC gap tables are not versioned; the build script pins them by
     checksum and stops if they change.
   - 7p22 has no GRC region. Its extent is the span from PMS2 to PMS2CL
     extended to the overlapping segmental duplications (0.98 Mb), so it
     also holds the genes that lie between them.
4. **Bundles split the same way.** `vcq bundle gnomad` (gnomAD bundle
   version 8) and `vcq bundle build` (empirical version 3) take the same
   `--difficult`/`--no-difficult` options, store the main slice's sums
   where the old sums were (dividing by main Mb), store expected
   non-reference genotypes per person per region, interval and bin
   (gnomAD), and record the regions' fingerprint in `meta.difficult`. At
   run time:
   - same fingerprint: the run proceeds;
   - an older bundle (gnomAD before 8, empirical before 3): with the
     shipped regions only, the run turns the split off, warns, and says so
     in the report (`meta.difficult.status` `off: bundle predates the
     split`), so an unsplit expectation is never compared with a split
     callset; with `--difficult` BEDs, which the user asked for, it is an
     error;
   - a split bundle with the run's split off, or the reverse with a
     version 8/3 bundle, or a different fingerprint: an error naming both
     sets, with the advice to rebuild or pass the matching `--difficult`
     options;
   - `--chroms` compares the unrestricted fingerprint, so a run on some
     contigs accepts a bundle built over all of them.
   `vcq bundle build --chroms` builds a panel bundle from some contigs;
   empirical bundles record their `meta.contigs` and a run over contigs
   the bundle lacks warns (`meta.bundle_unseen_contigs`).
5. **Region tallies cover the autosomes and the PAR only**, as the bundle's
   region sums and the main slice's autosomal denominators do. Difficult
   bases on non-PAR X are still set aside and counted in
   `meta.territory.difficult_x_mb`, and the run summary's set-aside total
   and each region's `territory_mb` include them; a region's `mb` in the
   table does not.
6. `meta.territory` gains `main_autosome_mb`, `difficult_autosome_mb`,
   `main_x_mb` and `difficult_x_mb`; its `fingerprint` is now the main
   territory's, while exome bundles are still matched on the targets'
   `full_fingerprint`.

## Measurements on the exome callset

`out/dv-unfiltered`, SureSelect v8 targets (39.94 Mb autosomal, 1.53 Mb
X), gnomAD v4.1 exomes over the same targets. Before: the decision 0025
run (schema 15, gnomAD bundle version 7, no split). After: the same
callset with a version 8 bundle (built in 970 s). Every number is from
the two `report.json` files.

Set aside: 3.891 Mb autosomal and 0.256 Mb X, 10.0% of the territory.
Per region, Mb of the targets (`territory_mb`; X included): segdup 3.714,
false_dup 0.124, centromere 0.004, telomere 0.075, par 0.031, 17q21.31
0.046, 5q13 0.047, 7p22 0.046, 22q13 0.011, 1p36 0.005, 6p21.3 (MHC)
0.320. Main autosomal territory 36.047 Mb.

| Measure | Before | After |
| --- | --- | --- |
| Calls per sample per Mb | 798.7 | 736.4 |
| Sites scanned | 1,183,923 | 1,031,042 |
| Autosomal calls at gnomAD-filtered variants | 8.28% | 2.39% |
| Autosomal calls at variants gnomAD lacks | 0.74% | 0.53% |
| Main slice against gnomAD, all calls / PASS | n/a | 1.018 / 0.988 |
| `spectrum` scale_ratio | 1.118 | 1.068 |
| Singleton check, observed / expected | 1.136 | 1.091 |
| Median het per Mb, observed / expected | 1.047 | 1.000 |
| Median hom-alt per Mb, observed / expected | 1.133 | 1.046 |
| Novel calls per sample per Mb (median; expected 0.36 / 0.38) | 5.81 | 3.75 |
| Windows compared | 1,868 | 1,779 |
| Window flags, all calls (excess / dropout) | 54 / 3 | 3 / 3 |
| Window flags at PASS (excess / dropout) | 2 / 6 | 1 / 3 |
| Positive controls in difficult regions | n/a | 0 of 58 |

| Estimate | Before | After |
| --- | --- | --- |
| allele_fraction fp_per_mb | 0.051 (0.037 to 0.065) | 0.119 (0.102 to 0.138) |
| rarefaction fp_per_mb | 1.532 (0.000 to 4.086) | 0.698 (0.000 to 2.483) |
| sharing fp_per_mb | 0.084 (0.000 to 0.160) | 0.115 (0.026 to 0.184) |
| spectrum fp_per_mb | 0.717 (0.169 to 1.529) | 0.490 (0.225 to 1.388) |
| titv fp_per_mb | 0.307 (0.249 to 0.364) | 0.402 (0.342 to 0.462) |
| controls sensitivity | 0.833 (0.713 to 0.910) | 0.833 (0.713 to 0.910) |
| rarefaction sensitivity | 1.000 (1.000 to 1.000) | 1.000 (0.878 to 1.000) |
| sharing sensitivity | 0.955 (0.931 to 0.974) | 0.982 (0.957 to 1.000) |
| spectrum sensitivity | 1.000 (0.940 to 1.000) | 1.000 (0.850 to 1.000) |

Agreement (decision 0008): index 7.8 both times (Q 89.6 then 90.2 on 7
df); false-positive heterogeneity Q 77.4 then 81.0 on 4 df (I² 0.95);
sensitivity Q 12.1 (p 0.007) then 9.1 (p 0.028) on 3 df. `titv` is the
leave-one-out outlier both times.

**Why `allele_fraction` and `titv` rose.** Both use calls at common sites
as their picture of real variation (docs/estimators/allele_fraction.md,
titv.md). In segmental duplications the common calls are partly paralog
artifacts: the segdup row's median het allele fraction is 0.425 against
the main slice's 0.475 (each the midpoint of a 0.05-wide bin, so one bin
lower; the low-tail shares below carry the argument), and its Ti/Tv is
2.11 against 2.89. Before the
split those calls pulled the "real" reference toward the error shape, so
errors among singletons looked real. After it, the common het
allele-fraction histogram lost most of its low tail (its share below 0.2
fell from 0.0125 to 0.0040, the singletons' from 0.0205 to 0.0142),
`allele_fraction`'s error fraction rose from 0.0086 to 0.0205,
`titv_common` rose from 2.71 to 2.90 and `titv_singleton` only from 2.45
to 2.52. The earlier estimates were therefore probably biased low on this
callset; no truth set confirms it.

**Windows.** Windows that lay mostly in difficult regions are gone (chr9
61 and 67 Mb, chr15 21 Mb, chr4 190 Mb, chr5 70 Mb, chr21 5 Mb, the MHC's
chr6 32 Mb). Two windows newly cross the dropout threshold at PASS
variants: chr3 180 Mb (0.626 to 0.577) and chr7 152 Mb (0.650 to 0.548),
because their difficult bases had calls nearer expectation than the rest.
chr18 35 Mb (dropout, 0.583) and chr22 27 Mb (excess, 1.630) are
unchanged.

**The difficult table** (calls per person per Mb against gnomAD, ratio
all calls / PASS, share at filtered variants):

| Region | Mb | Calls | Expected | Ratio | PASS | Filtered |
| --- | --- | --- | --- | --- | --- | --- |
| Main slice | 36.047 | 736.4 | 723.3 | 1.018 | 0.988 | 2.4% |
| par | 0.031 | 1965.0 | 1685.0 | 1.166 | 0.941 | 19.1% |
| segdup | 3.489 | 1324.0 | 834.6 | 1.586 | 0.937 | 38.9% |
| false_dup | 0.124 | 3029.0 | 633.4 | 4.782 | 0.798 | 76.0% |
| centromere | 0.004 | 980.2 | 775.9 | 1.263 | 0.802 | 36.4% |
| telomere | 0.075 | 958.4 | 516.3 | 1.856 | 0.873 | 52.6% |
| 17q21.31 | 0.046 | 774.9 | 630.3 | 1.229 | 0.866 | 28.3% |
| 5q13 | 0.047 | 472.1 | 492.5 | 0.959 | 0.865 | 9.7% |
| 7p22 | 0.046 | 944.0 | 898.1 | 1.051 | 0.937 | 10.7% |
| 22q13 | 0.011 | 2309.0 | 1459.0 | 1.583 | 1.032 | 34.8% |
| 1p36 | 0.005 | 407.7 | 409.7 | 0.995 | 0.912 | 6.3% |
| 6p21.3 (MHC) | 0.320 | 1770.0 | 1347.0 | 1.315 | 1.023 | 21.7% |

- **17q21.31** reads 1.229 with all calls and 0.866 at PASS variants, with
  28.3% of its calls at filtered variants. Its 46-47 Mb part reads 1.450
  (the old window, which also held bases outside the locus, read 1.354).
  Per sample the ratio is skewed: median 0.693, 5th percentile 0.495,
  95th 2.408, so a minority of samples carries much of the excess. That
  pattern fits a haplotype carried by some people (such as the H2
  inversion); vcq does not type it.
- **5q13** reads 0.959 overall, but its 70-71 Mb part (SMN1, SMN2) reads
  0.232, as the old dropout window did, while the rest of the locus reads
  0.98 (21.86 against 22.33 calls per person). The row averages a
  dropout over the SMN copies with ordinary sequence; the bins show it.
- **6p21.3 (MHC)** reads 1.315 with all calls but 1.023 at PASS variants:
  its excess is calls at variants gnomAD filtered (21.7%), and at PASS
  variants it matches gnomAD. Per sample: median 1.384, 5th percentile
  0.794, 95th 1.668.

Timing, same callset and code, `--threads 4`, run one after the other on
2026-12-18 on a machine also running Microsoft Defender and Spotlight
indexing: with the split and the version 8 bundle, real 415.89 s, user
426.65 s, sys 27.77 s (load average 4.9 at start, 14.7 at end); with
`--no-difficult` and the version 7 bundle, real 807.36 s, user 407.92 s,
sys 30.39 s (load average 16.3 at start, 29.3 at end). Wall time is not
comparable across these runs; CPU time is, and the split costs about 5%
(426.65 against 407.92 s user). The first run with the split (941 s)
overlapped the slow test suite, and the 181 s of the decision 0025 run is
not comparable either (other load, no CPU time recorded). In both runs
real time is close to user time with 4 threads, so the run is mostly
serial or I/O-bound whatever the split (ROADMAP item 10).
`report.json` grew from 3.3 to 4.7 MB and `vcq.html` from 8.0 to 9.4 MB.

## Open question: PASS-split counts for the spectrum and residuals

Decision 0025 left the `spectrum` fit, the singleton check, `rarefaction`
and the per-sample het and hom-alt residuals counting every call against
gnomAD's PASS-only sums. The split removed most of the excess they saw:
calls at filtered variants fell from 8.3% of all autosomal calls (before
the split) to 2.4% of the main slice's,
and the main slice reads 1.018 of gnomAD with all calls and 0.988 at PASS
variants.

- **Per-sample het residual.** The median het ratio, observed over
  expected, is now 0.9997. A PASS-only correction could move it by at
  most the 2.9% of main-slice calls at filtered or absent variants, and
  would push it slightly below 1. It does not obviously need PASS-split
  counts.
- **Per-sample hom-alt residual.** The median hom-alt ratio is 1.046, an
  excess of 4.6%: larger than the whole 2.9% of main-slice calls at
  filtered or absent variants, so a PASS-only correction cannot explain
  it even if every such call were hom-alt. It stays open, with the
  spectrum.
- **Spectrum scale and singleton check.** `scale_ratio` 1.068 and the
  singleton ratio 1.091 still exceed what 2.9% of calls could explain if
  those calls were spread evenly over frequency. Calls at absent variants
  are mostly rare, so they could be concentrated in the low bins, but the
  counters do not record carrier counts by gnomAD status, so this run
  cannot say how much. Deciding needs PASS-split carrier counts (or at
  least each spectrum bin's share at filtered and absent variants).

Left open for a later decision.

## Consequences

- Every estimate on GRCh37/GRCh38 now describes the territory outside the
  difficult regions; estimates move when a callset is rerun (on this
  callset, `allele_fraction` and `titv` rose, `rarefaction` and
  `spectrum` fell). On an exome the main recall and rates leave out
  clinically important targets (PMS2, CYP2D6, RHD/RHCE, SMN1/2, HLA);
  their rows are in the difficult table.
- Existing bundles keep working with the split off, with a warning; rebuild
  them (gnomAD 8, empirical 3) to compare split runs.
- The difficult counters already hold full `Counters`, so running the
  estimators on the difficult slice (strata, roadmap item 3) needs no new
  scan.
