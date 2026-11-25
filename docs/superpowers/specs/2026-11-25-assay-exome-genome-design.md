# Exome and genome assays (`--assay`)

Date: 2026-11-25. Status: draft for the owner's review.

## Intent

vcq's estimates are only correct for whole-genome VCFs. Every rate is
divided by whole-chromosome length, every window and bootstrap block tiles
whole chromosomes, and bundles have no notion of the territory they cover.
An exome VCF therefore gets rates diluted about 50-fold: the 2,924-sample
exome cohort (decision 0014) divided by 2,875 Mb of autosome. Population
expectations would also be compared against the wrong territory.

The owner wants these to give correct results whether the input VCF comes
from an exome assay or a genome assay:

- the bundles;
- the estimators;
- `vcq run`;
- `vcq simulate`.

The owner has the capture BED for every exome cohort that matters.

## Goals

- `--assay genome|exome` on `run`, `compare`, `bundle` and `simulate`, with
  the same keyword on the Python API (`vcq.run(..., assay=, targets=,
  padding=)`).
- For an exome, analysis is restricted to the capture targets (padded) on
  autosomes 1-22 and X (decision 0015). Every per-Mb quantity is per target
  Mb, including the X denominator for `hemizygous`.
- Bundles record the territory they were built over, and `run` refuses a
  bundle whose territory does not match the run's.
- Positive controls outside the targets are counted and reported as their
  own category, not hidden as misses.
- `simulate --assay exome` produces an exome dataset with known truth per
  target Mb, so exome behaviour is validated the same way genome behaviour
  is.

## Non-goals

- Comparing an exome callset with a genome callset. The owner does not
  want this. `compare` between callsets of the same assay must still work;
  for exomes, all callsets must use the same targets.
- A default or inferred exome territory (GENCODE, coverage-based). The owner
  supplies capture BEDs; `--targets` is required with `--assay exome`.
- An on-target/off-target stratum kept through the counters. That belongs
  to the strata work (ROADMAP item 3). Off-target records are dropped here,
  and only their number is kept.
- A `vcq bundle build-gnomad` CLI (separate roadmap item). The Python gnomAD
  builder gains the territory argument so it can be used for exomes now.
- Genome callable-region masks (for example GIAB high-confidence BEDs).
  The design must not block this: `--targets` with `--assay genome` is
  rejected for now, but the territory object below would support it later.

## Anti-goals

These would make the work a failure even if it ran:

- An exome run that silently uses genome-length denominators, or a bundle
  silently applied to a territory it was not built for.
- The genome path changing its results. On genome input every number must
  stay identical to before. The existing suite and
  `benchmarks/validate_simulation.py` are the check.
- A second VCF reader or temporary filtered VCF copies (rule 1, single
  reader).
- Per-interval index queries: about 200,000 region queries per exome run.

## Decided by the owner

- The flag is `--assay` (`--mode` already means sketch/quick/full).
- Territory comes from a user-supplied capture BED (option A). There is no
  shipped default and no inference.
- Implementation approach 1 below: a single territory object.
- Controls outside the targets are tracked: how many controls were not
  assessed because they fall outside the exome targets.
- Sampled modes are rejected on exomes. `--mode sketch` and `--mode quick`
  with `--assay exome` are a usage error naming `--mode full`. Sampling
  1 Mb windows would leave about 0.6 Mb or 6 Mb of target, too little for
  most estimators, and a full exome scan is already fast (59 s for 2,924
  samples). Sampling by target Mb can come later if an exome ever needs it.

## Approaches considered

1. **A territory object (chosen).** One immutable set of sorted, merged
   intervals per contig, with its length in Mb, replaces whole-contig
   lengths everywhere: planner, scan filter, denominators, compare blocks,
   bundle builders. A genome is the special case of whole contigs, so there
   is one code path. It is the smallest change that fixes every
   denominator, and it leaves room for strata.
2. **Tag every site on or off target in the counters.** This is more
   general, and is the first step of strata, but it needs a stratum axis
   through every counter and estimator, the largest change left on the
   roadmap. Rejected as much bigger than needed.
3. **Pre-filter the VCF with `bcftools view -R`.** Quick to build, but it
   adds a second reader to the pipeline and copies large files. Rejected.

## Design

### Inputs and flags

- `--assay genome` (default) or `--assay exome`.
- `--targets BED` is required with `exome` and rejected with `genome`. The
  BED is 0-based half-open, as BED is.
- `--padding N` adds N bp on each side of every target. The default is 50.
  Padding is applied before merging.
- Contig names in the BED match the VCF's with or without `chr`
  (`GenomeConfig.analyzed` / `core_name`, decision 0015). Intervals on
  contigs that are not analysed (Y, M, alt, decoy) are dropped, and their
  count is recorded.
- Errors (raised, not skipped), because they are user mistakes:
  - an empty BED after filtering;
  - a BED that shares no contig with the VCF;
  - an interval that runs past the contig end, unless the builder chooses
    to clip it with a note instead (see "Left to the builder").

### The territory object

`vcq.scan.territory.Territory`, a frozen dataclass:

- `assay`: `"genome"` or `"exome"`.
- `intervals`: per contig, sorted, merged, 1-based inclusive
  `(start, end)` numpy arrays.
- `autosome_mb` and `x_mb`. Non-PAR X only, as today: X intervals have
  their overlap with the PAR removed for `x_mb`.
- `source`: BED path, an md5 of the normalised intervals, the padding, the
  number of intervals and contigs, and the dropped counts.

Constructors:

- `Territory.genome(contig_lengths, genome)`: whole analysed contigs. This
  reproduces today's `_scanned_mb` / `_contig_spans` exactly.
- `Territory.from_bed(path, padding, contig_lengths, genome)`.

Operations everything else needs:

- `contains(chrom, positions)`: a vectorised `np.searchsorted` membership
  test.
- `clip(regions)`: territory bases within windows or blocks, for the
  compare blocks (sampled modes are genome-only).
- `fingerprint()`: the md5 used to match bundles.

The normalised fingerprint uses core names (no `chr`), so the same BED
under either naming convention matches.

### What uses it

| Place today | Change |
|---|---|
| `api._scanned_mb`, `_contig_spans` | Replaced by `territory.autosome_mb`, `x_mb`, `spans()`. In genome mode the "contigs that produced a site" rule is kept: a genome territory is restricted to contigs with records, exactly as now. |
| `scan.plan.plan_windows` | Sampled windows exist only in genome mode, so the planner keeps whole-genome windows there. `block_mb` (compare blocks) counts only territory bases inside each block. |
| `scan/__init__.py` jobs | Still one job per contig with records (or per sampled window, genome only). Each job filters sites with `territory.contains` in the counters' site loop, not with region queries. |
| `scan.counters.Accumulator.add` | Sites outside the territory are skipped and counted in a new additive field, `n_off_target` (rule 2: extend `tests/property/test_counters.py`). |
| `ControlSet` / `controls` estimator | Controls outside the territory get the status `"outside targets"`. They are excluded from the recall denominator, like `"sample absent"`. Their count goes in `details["n_outside_targets"]`, and recall over all controls (counting them as missed) goes in `details["recall_including_outside"]`. The report's controls table shows the new status. |
| `compare` | Every callset is run on the same territory. `compare` takes one `--assay/--targets` for all inputs, and blocks are weighted by territory Mb (`block_mb`). |
| Estimators | No change in code: they already divide by `ctx.autosome_mb` / `ctx.x_mb`, which now hold territory Mb. The builder checks each estimator's minimum-count thresholds against the exome simulation (below). Those minimums count sites or genotypes, not Mb, so they should hold, but `hemizygous` on about 2-4 Mb of X target is the one to watch. |
| Chromosome view and per-sample tables | Densities are per territory Mb per contig. |
| Input-type detection, relatedness, ancestry | Unchanged: the reference sites are read wherever they are, ignoring the territory (see the closing note). |

### Bundles

- Both builders take a territory:
  - `vcq bundle build --panel VCF --assay exome --targets BED`
    (`EmpiricalProvider`, scanned through the same path as `run`);
  - `build_provider(..., territory=)` for gnomAD, in place of
    `callable_mb`, which becomes `territory.autosome_mb`. The territory's
    intervals also become the `regions` the gnomAD sites are read from.
- The bundle meta records `assay`, `territory_fingerprint`,
  `territory_autosome_mb`, `padding` and the BED name. This is
  `BUNDLE_VERSION` + 1 for both providers. Old bundles load as `genome`
  with no fingerprint.
- At run time:
  - a genome bundle with a genome run is accepted as now;
  - an exome run requires an exome bundle whose fingerprint equals the
    run's. Otherwise `run` raises an error naming both territories and the
    command to rebuild;
  - an exome bundle on a genome run is also an error.
- For exomes, build gnomAD bundles from gnomAD **exomes** (or the v4 joint
  file), read over the padded targets. Documented in
  `docs/expectations/gnomad.md`.

### Which territory a run covers, and which one a bundle must match

My call (to be checked by the owner):

- **Matching uses the full BED.** The fingerprint is computed over the
  whole padded BED, restricted to analysed contigs. A bundle matches a run
  when this full fingerprint is equal, so `--chroms` runs, per-chromosome
  VCFs, and VCFs with no X records still pass the bundle check.
- **The denominator uses what the run covers.** It is the part of the BED
  on contigs the run actually covers (contigs with records, intersected
  with `--chroms`), the same rule genome mode uses for whole contigs.
- **`Territory` carries two things:** `fingerprint` (the full BED) and
  `covered` (the part analysed). `meta.territory` reports both Mb values.

### On-target fraction check (exome)

My call: with `--assay exome`, vcq warns (it does not fail) when the share
of records outside the territory is large. That points to the wrong kit's
BED, a genome VCF, or padding tighter than the calling used. The threshold
is set from the simulation and the 2,924-sample exome, and the warning
names the off-target share. This matches the genome-side sanity check:
warn, never switch or stop.

### Per-window tables

The window dropout/excess table compares counts with the median window. In
exome mode each window's counts are divided by its territory bases first,
so windows holding different amounts of target are comparable. Windows
with less than 1 kb of target are left out of that table.

### Assay sanity check

With `--assay genome`, after the scan, vcq warns when the records look
like an exome. The first rule proposed here (90% of records in the 5% of
100-kb bins with the most records) fails on the real exome: on chr1 and
chr17 of the 2,924-sample cohort, the top 5% of 100-kb bins hold only 32%
of records, because exons are spread over most of the genome at that
scale. At 1 kb the exome is unmistakable: its records occupy 6.8% of the
1-kb bins on those chromosomes, where a joint-called genome occupies most
of them.

The rule, then: the fraction of 1-kb bins (over the genome territory) that
hold at least one record. Below 0.25, vcq warns and recommends
`--assay exome --targets`. The scan counts occupied bins as one additive
integer, so no per-bin table is kept. No auto-switching.

### Simulation

- `vcq simulate --assay exome [--target-fraction 0.02]` writes:
  - `targets.bed`: exon-like intervals, lengths about 100-300 bp in
    clusters, covering about 2% of each simulated chromosome, X included;
  - the VCF, with true variants called on target, a small number of
    off-target records (real variants and errors) that must be dropped,
    and errors planted only on target.
- The manifest's truth is per target Mb.
- `simulate --assay genome` is today's behaviour, byte-identical for a
  given seed.
- The simulated chromosomes must be long enough (or numerous enough) for
  the exome to hold enough variants for every estimator to run. The
  builder sizes this, for example `chrom_length` 30 Mb for exome
  simulations.

### Output

- JSON schema 5:
  - `meta.assay`;
  - `meta.territory` (the source record above, with `autosome_mb` and
    `x_mb`);
  - `meta.n_off_target`;
  - the controls fields above.
- The run summary prints the assay and target Mb. The report header shows
  them, and the controls tab shows the "outside targets" count.
- `estimates.tsv` is unchanged.
- No `SCORE_VERSION` change: pooling and weights are unchanged.
- Decision record 0016 (assay and territory). `docs/architecture.md`,
  `ROADMAP.md`, `CLAUDE.md` (the commands and rules sections) and the
  estimator docs that mention per-Mb denominators get one line each.

## Validation

- **Unit:**
  - territory construction (padding, merging, either naming, PAR removal
    from `x_mb`, clipping);
  - membership against a brute-force loop (property test);
  - `n_off_target` additivity;
  - controls status;
  - the bundle mismatch errors.
- **Genome regression:** the full existing suite, plus
  `benchmarks/validate_simulation.py` output unchanged.
- **Exome recovery:** a slow test that simulates an exome and checks each
  estimator recovers the true false-positive rate and sensitivity as the
  genome recovery tests do, with the same tolerances where possible.
  Estimators that cannot meet them on exome-sized data are reported to the
  owner, not loosened silently.
- **Real data:** rerun the 2,924-sample exome with its capture BED. The kit
  is Agilent SureSelect Human All Exon V7: of eight Agilent GRCh38 probe
  sets checked against the cohort's records on chr1 and chr17, V7 has the
  smallest territory and the highest share of records inside it (91.0%
  inside the probes, 98.0% within 50 bp, 98.6% within 100 bp; the next best,
  V6+COSMIC, holds 90.9% / 96.2% in 35% more sequence). The BED is the
  "Covered by Probes" set from UCSC's `exomeProbesets` track
  (`Agilent_Human_Exon_V7_Covered`), 49.5 Mb on chr1-22 and X, saved
  locally as `agilent_v7_covered_hg38.bed` (git-ignored). The calling
  padding is unknown; the record shares above say 50 bp keeps all but
  about 0.6% of what 100 bp keeps, so the default stays 50. Expected
  results:
  - `calls_per_mb` rises to roughly a 50x larger value (2,875 Mb / target
    Mb);
  - relatedness and ancestry are unchanged;
  - `sharing` sensitivity is unchanged, since it is a ratio;
  - `sharing` false positives per Mb rise by the same factor.

  Report the numbers. Do not put them in docs until they are run (rule 9).

## Left to the builder

- Module layout inside `vcq.scan`, and the BED parser (plain Python; no new
  dependency).
- Whether intervals running past a contig end are clipped with a note or
  rejected.
- Exact thresholds of the assay sanity check.
- Simulated target layout and chromosome sizing.
- How `n_off_target` is shown in the report.

## Open concern (not in scope)

Relatedness and ancestry read peddy's reference sites (23,770 on GRCh38).
The 2,924-sample exome had 19,838 of them, so most fall where exome kits
capture. These checks read the sites wherever they are and ignore the
territory, so the exome restriction does not change them. A kit that holds
fewer than 5,000 skips both checks with a reason, as today.
