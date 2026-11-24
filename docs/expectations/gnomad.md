# gnomAD projection (`GnomadProvider`)

## What it gives

What an error-free cohort of `n` unrelated people with a given ancestry mix
should look like, derived from gnomAD's per-group `AC`, `AN` and `nhomalt`:

- `carrier_spectrum(n, miss=0)`: sites per Mb with exactly `k` carriers.
- `sites_per_mb(n, miss=0)`: variable sites per Mb (the discovery curve).
- `nonref_per_mb()`: non-reference genotypes per sample per Mb.
- `genotypes`: `het`, `homalt` (from gnomAD genotype counts), `het_admixed`,
  `homalt_admixed` (random mating at the mixed allele frequency), `wahlund`.
- `novel_per_mb`: variants per sample per Mb that gnomAD does not contain.

It implements `ExpectationProvider`, so estimators need no change.

## How it works

A new sample of `n` people has the same distribution as `n` people subsampled
from a panel of the same population. Per site and group, the carrier frequency
is `q = (AC - nhomalt) / (AN / 2)`. The cohort's carrier count at a site is a
sum of `Binomial(n_g, q_g * (1 - miss))` over groups. Sites are stored by joint
carrier frequency on a log grid (30 bins per decade), so the bundle is small.

Novelty uses a leave-one-out (Good-Turing) argument: a new person carries as
many variants absent from the panel as one panel member carries privately.

## Build a bundle

```python
from vcq.scan.reader import gnomad_sites
from vcq.expectations.gnomad import build_provider

sites = gnomad_sites("gnomad.sites.chr20.vcf.bgz", ["nfe", "afr"],
                     regions=["chr20:1-64444167"])
exp = build_provider(sites, weights={"nfe": 0.8, "afr": 0.2}, callable_mb=59.0)
exp.save("nfe80_afr20.gnomad.json")
```

For the v4 joint release pass `field_format="{stat}_joint_{group}"`.

## Assumptions and limits

- The cohort is a random draw from the named gnomAD groups. Fine-scale
  structure within a group shifts rare-variant counts.
- `n` per group is at most 2% of the group's panel size (`max_n`); the binomial
  limit has relative error of about `n / panel`. Subsample larger cohorts.
- `callable_mb` must describe the same regions the cohort is scanned on.
- gnomAD's own errors and filters are part of the expectation.
- Multiallelic records are skipped; split them first.

## Validation

`python benchmarks/validate_gnomad_projection.py` simulates a panel and an
independent cohort with msprime and prints observed against expected. Numbers
quoted anywhere must come from that script.
