# 0017: Who builds expectations bundles

Date: 2026-11-26. Status: proposed. Builds on 0016.

## Context

`vcq bundle build` turns a reference panel into an expectations bundle,
and the spectrum and rarefaction estimators need one. Nothing says who is
meant to run it. The design (docs/design/design.md, "Human bundle") has
the maintainer building per-ancestry human expectations from public
panels and freezing the bundle version per release, so that scores are
comparable across sites. That only works if everyone uses the same
bundle. The same design also lists the empirical panel for "any species
with a trusted panel", which is a user-built bundle.

0016 made this harder for exomes. An exome bundle is tied to the exact
targets BED and padding it was built with, and a run refuses any other.
A shipped exome bundle would fit one capture kit at most. A genome bundle
does not fit an exome either: coding sequence has fewer variable sites
per Mb than the genome average, so the expected spectrum is different.
Today a gnomAD bundle stores sites by carrier frequency only, with no
positions (docs/expectations/gnomad.md), so it cannot be restricted to a
territory after it is built.

## Decision

Both, split by case:

- **Human genomes: the maintainer ships the bundle.** One gnomAD genome
  bundle per supported build (GRCh38 first), versioned with vcq releases,
  is used by default when no `--bundle` is given. Its version goes in
  `report.json` as today.
- **Human exomes: the maintainer ships position-indexed gnomAD data, and
  each run builds its own expectation.** `vcq run --assay exome` restricts
  that data to the run's padded targets and builds the territory-specific
  expectation at run time. Every capture kit, including custom panels, is
  covered by the same shipped data, and the expectation always matches
  the run's territory. Shipped data needs no fingerprint check: it has no
  fixed territory.
- **Users run `vcq bundle build` for other cases:** non-human species, or
  an in-house panel that matches the cohort better than gnomAD. Fingerprint
  matching (0016) still applies to these bundles.
- **`--bundle` overrides the shipped default** for both assays.

## Left to the builder

- **Storage format of the position-indexed data.** Either per site
  (position, plus per-group AC, AN and nhomalt) or the existing
  carrier-frequency grid summed over small genomic bins (for example 1 kb,
  or per exon), so that a run adds up the bins its targets overlap. Per
  site is exact but large: gnomAD exome sites run to hundreds of millions
  of rows. Bins are small, but a target that only partly covers a bin
  needs a rule (pro-rate by bases, or count whole bins). Measure both on
  one real kit before choosing.
- **Restricting it to coding regions plus flanks,** for example GENCODE
  exons plus 500 bp. That covers every common kit and keeps the file
  small. A run whose targets fall outside the shipped regions would then
  need a warning.
- **How the files are distributed:** inside the wheel, or downloaded on
  first use into a cache with a checksum.

## Open

- **Licences.** Which public panels allow redistributing derived
  expectations (already an open question in design.md). Check gnomAD's
  terms, and HGDP and 1000 Genomes if they are used, before shipping
  anything.
- **Exome versus genome gnomAD.** Whether to build the exome data from
  gnomAD exomes (more samples, capture artefacts) or gnomAD genomes
  restricted to the same regions (fewer samples, uniform coverage).

## Consequences

- A human run gets the spectrum and rarefaction estimators with no extra
  input, as long as its build has shipped data. This advances roadmap
  item 5, which asks for a score from a VCF alone.
- `vcq bundle build` becomes an advanced command. Its help should say
  most human users do not need it once shipped bundles exist.
- Scores from runs that use the shipped default are comparable across
  sites at the same bundle version. Runs with their own `--bundle` are
  comparable only with each other.
- vcq's install or first run gets larger by the size of the shipped
  data.
- Nothing changes until the data is built. Until then, users who want
  these estimators build their own bundle, as now.
