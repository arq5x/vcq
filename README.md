<p align="center">
  <img src="docs/img/vcq-logo.svg" width="220" alt="vcq">
</p>

<p align="center">
  <b>How good is your VCF? Find out without a truth set.</b>
</p>

---

`vcq` estimates the precision and completeness of a multi-sample VCF using
population genetics, relatedness, and the data itself. It gives you an
overall score, shows where calls are missing or unreliable, and tells you
which of two callsets is better. The result is an interactive HTML report.

> **Status: prototype (0.0.1).** The pipeline, six estimators, scoring, and
> the report work end to end and are validated on simulated data only.
> Nothing here has been run on real genomes yet. See
> [docs/ROADMAP.md](docs/ROADMAP.md) for what is done and what is next.

## Why

The same samples called in different modes can differ by a large fraction
of their variants, and without a truth set there is no direct way to tell
which callset is right. Real germline variants are inherited, shared
between relatives, and follow known patterns. Errors are not. `vcq`
measures the difference.

## Install

    git clone <this repository> && cd vcq
    pip install -e ".[dev]"

## Quick start

No data needed. Simulate a cohort called three ways, with known error rates:

    vcq simulate --out example/

Build expectations from the simulated reference panel, then compare the
three callsets:

    vcq bundle build --panel example/panel.vcf.gz --build sim --out example/bundle.json

    vcq compare example/strict.vcf.gz example/balanced.vcf.gz example/unfiltered.vcf.gz \
        --labels strict,balanced,unfiltered \
        --truths example/strict.truth.json,example/balanced.truth.json,example/unfiltered.truth.json \
        --build sim --ped example/cohort.ped --controls example/controls.tsv \
        --bundle example/bundle.json --window 250000 --out report/

Open `report/vcq.html`. Because the data is simulated, the report overlays
the true values so you can see how close each estimate is.

On your own data:

    vcq run cohort.vcf.gz --build GRCh38 --out report/

## What you get

| File            | Contents                                          |
|-----------------|---------------------------------------------------|
| `vcq.html`      | Interactive report; opens offline                 |
| `estimates.tsv` | Every estimator, with intervals                   |
| `samples.tsv`   | Per-sample metrics and outlier flags              |
| `regions.bed`   | Windows with likely dropout or excess calls       |
| `controls.tsv`  | Each positive control and how it was called       |
| `report.json`   | Everything above, plus configuration and versions |

The headline is a score from 0 to 100 with an interval and an evidence
grade. This is real output from the simulated "balanced" callset, whose
true score is 95.2:

    vcq  balanced
      score         95.7  (91.9 to 99.2)   grade A
      precision    0.9892 (0.9890 to 0.9895)
      sensitivity  0.9259 (0.8578 to 0.9939)

## Do more

**Analyse an exome.** Rates are per megabase of capture target, so give the
targets (a plain, uncompressed BED; decision 0016):

    vcq run cohort.vcf.gz --assay exome --targets capture.bed --out report/

**Add a pedigree** to unlock transmission-based estimates:

    vcq run cohort.vcf.gz --ped families.ped --out report/

**Add positive controls**, variants you know are present in specific
samples, to measure recall directly:

    vcq run cohort.vcf.gz --controls controls.tsv --out report/

**Add an expectations bundle** (an empirical panel or a gnomAD projection,
[docs/expectations/gnomad.md](docs/expectations/gnomad.md)) to unlock the
rarefaction and spectrum estimators:

    vcq run cohort.vcf.gz --bundle bundle.json --out report/

**Use it from Python:**

    import vcq
    result = vcq.run("cohort.vcf.gz", build="GRCh38")
    print(result.summary())
    result.estimates_table      # list of dicts, one per estimate
    result.to_html("report.html")

## How it works

`vcq` reads the VCF once and applies a panel of independent estimators.
Each rests on a different assumption, so their agreement is itself
evidence.

| Estimator         | Idea                                              | Tells you about | Needs         |
|-------------------|---------------------------------------------------|-----------------|---------------|
| `hemizygous`      | Het calls where none can exist (male X)           | False positives | Males, chrX   |
| `allele_fraction` | Are singleton hets shaped like real hets?         | False positives | AD field      |
| `titv`            | Do singletons have a real transition fraction?    | False positives | Nothing extra |
| `transmission`    | Do parental variants reach the children?          | Both            | Pedigree      |
| `sharing`         | Do relatives share rare variants as often as `r`? | Both            | Relatives     |
| `rarefaction`     | Does discovery grow like a real population?       | Both            | Bundle        |
| `spectrum`        | Is the carrier spectrum the right shape and size? | Both            | Bundle        |
| `controls`        | Are your positive controls found?                 | Missed variants | Controls file |

See [docs/estimators/](docs/estimators/) for the math and when each one
fails, and [docs/score.md](docs/score.md) for how they are pooled
(`spectrum` is reported but not pooled).

## Can I trust it?

`vcq` reports estimates, not ground truth. Every number comes with an
interval and a note on its main assumption. On simulated data the score
lands within about 1.5 points of the truth and ranks callsets correctly;
the results and the known biases are in
[docs/validation.md](docs/validation.md). Validation on real data is the
next milestone. If you have a truth set, use it; `vcq` is for the many
cases where you do not.

## Requirements and limits

- Python 3.10 or later; Linux or macOS
- Biallelic SNVs and short indels (split multi-allelic records first)
- Multi-sample VCF or BCF; an index enables parallel scanning
- Human GRCh38 or the built-in simulated build
- Not for somatic calls or structural variants
- Without a pedigree, controls, or a bundle there is no sensitivity
  estimator, so no overall score is given

## Documentation

[Architecture](docs/architecture.md) ·
[Estimators](docs/estimators/) ·
[Score definition](docs/score.md) ·
[Validation](docs/validation.md) ·
[Add an estimator](docs/how-to-add-an-estimator.md) ·
[Roadmap](docs/ROADMAP.md) ·
[Contributing](CONTRIBUTING.md)

## License

MIT
