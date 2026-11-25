# 0015: Only autosomes and X are analysed

Date: 2026-11-24. Status: accepted (the owner's decision, 2026-11-24).

## Decision

On human builds (GRCh38, GRCh37, b37), vcq analyses chromosomes 1 to 22
and X and nothing else. The rule is an allowlist,
`GenomeConfig.primary` / `GenomeConfig.analyzed`. Before, it was a
blocklist of Y and the mitochondrion.

- **Left out everywhere:** Y, the mitochondrion, unplaced and unlocalized
  scaffolds (`chrUn_*`, `*_random`), alt haplotypes, decoys (`hs37d5`),
  HLA contigs and EBV. This covers the window plan, the parallel jobs, the
  per-site counters, the per-Mb denominators and the comparison blocks.
  `--chroms` naming any of them is an error.
- **Naming:** contigs match with or without `chr`, so `chr7` and `7` are
  the same contig whichever build is chosen. X (and its PAR) is recognised
  under either name. Reference lengths are looked up under either name.
- **The simulated build** keeps its old rule: every contig except the
  listed exclusions.

## Why

Records on decoys and alt contigs come from mismapped reads. They are
dominated by artifacts, have no population expectation, and would add
their length to the per-Mb denominators. The earlier blocklist let every
contig through that it did not name.

Matching on the name without `chr` also fixes a quiet failure. A
GRCh38-aligned VCF with `1`..`22`, `X` names under `--build GRCh38` had X
treated as an autosome: there was no hemizygous estimate or sex inference,
and X length went into the autosomal denominator.

## Consequences

- A VCF that holds records only on 1 to 22 and X (such as the 2,924-sample
  exome cohort in 0014, whose autosomal denominator was exactly chr1 to
  chr22) gives the same results as before.
- `check_build` matches names without `chr` first. A b37-named file under
  GRCh38 is now caught by its contig lengths rather than by its names.
