# Moving vcq to Claude Code

The prototype was built in a cloud session. These steps move it into a git
repository on your machine or cluster, where Claude Code can run it on real
data.

## 1. Unpack and create the repository

```bash
unzip vcq-prototype.zip          # creates vcq/
cd vcq
git init -b main
git add -A
git commit -m "vcq prototype: scan, six estimators, scoring, report, tests"
```

To put it on GitHub (private until you are ready):

```bash
gh repo create quinlan-lab/vcq --private --source=. --push
```

Use whichever owner and name you prefer; nothing in the code depends on it.

## 2. Add the design document

`CLAUDE.md` tells Claude Code to read `docs/design/`. Export both tabs of the
design document (the design and the implementation plan) as Markdown and
save them as:

```
docs/design/design.md
docs/design/implementation-plan.md
```

Commit them. They carry the scope and decisions that the code does not.

## 3. Set up the environment

```bash
python -m venv .venv && source .venv/bin/activate    # or a conda env
pip install -e ".[dev]"
pytest                    # 55 fast tests, about 10 seconds
pytest -m slow            # 26 statistical tests, about 40 seconds
```

On the cluster, install into the environment that already has htslib.
cyvcf2 wheels bundle htslib, so no system packages are required.

## 4. Check that it works end to end

```bash
vcq simulate --out example/
vcq bundle build --panel example/panel.vcf.gz --build sim --out example/bundle.json
vcq compare example/strict.vcf.gz example/balanced.vcf.gz example/unfiltered.vcf.gz \
    --labels strict,balanced,unfiltered \
    --truths example/strict.truth.json,example/balanced.truth.json,example/unfiltered.truth.json \
    --build sim --ped example/cohort.ped --controls example/controls.tsv \
    --bundle example/bundle.json --window 250000 --out report/
open report/vcq.html      # xdg-open on Linux
```

## 5. Start Claude Code

```bash
cd vcq
claude
```

Claude Code reads `CLAUDE.md` automatically. A good first message:

> Read CLAUDE.md, docs/ROADMAP.md, docs/architecture.md, and docs/design/.
> Run the tests to confirm the baseline. Then start roadmap item 1: run vcq
> on `<path to a real joint-called VCF>` with `--build GRCh38`, report what
> breaks or looks wrong, and propose fixes before changing code.

Then work down `docs/ROADMAP.md` one item per session or branch. Suggested
prompts for the next items:

- **peddy:** "Implement `peddy_check` in `src/vcq/scan/sketch.py` following
  docs/decisions/0003-peddy.md. Add the checks to `RunResult.meta`, exclude
  contradicted pairs from the transmission estimator, and add tests."
- **Strata:** "Design the stratum axis for `Counters` (variant class,
  frequency bin, BED-defined region context). Write the plan as a decision
  record first; do not implement until I approve it."
- **Real validation:** "Using the pedigree truth set at `<path>`, write
  `benchmarks/validate_pedigree.py` that scores each DeepVariant mode with
  hap.py and compares to vcq's estimates per stratum."

## 6. Working agreements worth keeping

- One roadmap item per branch and pull request, with tests and docs in the
  same change.
- Ask Claude Code to write a decision record in `docs/decisions/` before any
  structural change.
- Regenerate `docs/validation.md` from `benchmarks/` whenever estimator
  behaviour changes; do not edit its numbers by hand.
- Turn on the CI workflow in `.github/workflows/ci.yml` when the repository
  is on GitHub.

## What to bring that this session could not reach

- A real joint-called VCF with AD and DP, ideally the same samples in more
  than one calling mode.
- A pedigree file for those samples.
- A truth set (pedigree-validated or GIAB) for validation.
- Public reference panels for the human bundle.
- A list of known positive-control variants, if you have one.
