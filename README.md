<p align="center">
  <img src="docs/img/vcq-logo.svg" width="220" alt="vcq">
</p>

<p align="center">
  <b>How good is your VCF? Find out without a truth set.</b>
</p>

---

`vcq` estimates the precision and completeness of a multi-sample VCF using
population genetics, relatedness, and the data itself. Several independent
estimators each report a false-positive rate and a sensitivity with an
interval, say whether they agree, and show where calls are missing or
unreliable. The result is an interactive HTML report.

> **Status: prototype (0.0.1).** The pipeline, eight estimators, and
> the report work end to end. Accuracy is validated on simulated data
> only; vcq has run on two real callsets, neither with a truth set
> ([docs/validation.md](docs/validation.md)). See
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

Build expectations from the simulated reference panel, then assess each
callset with the same arguments:

    vcq bundle build --panel example/panel.vcf.gz --build sim --out example/bundle.json

    for mode in strict balanced unfiltered; do
        vcq run example/$mode.vcf.gz --label $mode --truth example/$mode.truth.json \
            --build sim --ped example/cohort.ped --controls example/controls.tsv \
            --bundle example/bundle.json --window 250000 --out report/$mode/
    done

Open `report/balanced/vcq.html` (and the other two). Because the data is simulated, the report overlays
the true values so you can see how close each estimate is.

On your own data:

    vcq run cohort.vcf.gz --build GRCh38 --out report/

## What you get

| File            | Contents                                          |
|-----------------|---------------------------------------------------|
| `vcq.html`      | Interactive report; opens offline                 |
| `estimates.tsv` | Every estimator, with intervals                   |
| `samples.tsv`   | Per-sample metrics and outlier flags              |
| `groups.tsv`    | The cohort and each group of `--groups`: metrics, estimates, spectra |
| `regions.bed`   | Windows with likely dropout or excess calls       |
| `controls.tsv`  | Each positive control and how it was called       |
| `difficult_*.tsv` | Calls in each difficult region, interval and sample |
| `report.json`   | Everything above, plus configuration and versions |

The run summary, the report's first tab and `report.json`'s `headline`
lead with the answer: about how many false calls each sample carries, how
many real variants were missed, how the frequency spectrum compares with
the reference, what could not be measured, and anything to look at first
(decision 0029). Each estimator still reports its own estimate with a 95%
interval; vcq does not combine them into one number (decision 0021). This
is real output from the simulated "balanced" callset, whose true rates are
7.94 false positives per sample per Mb (about 71 per sample over its 9 Mb
of autosomes) and a sensitivity of 0.914:

    vcq  balanced   160 samples, genome
      set aside: none (off: no difficult regions for this build)

      calls per sample      ~6,175 non-reference genotypes (686 per Mb)
      FALSE calls/sample    65 to 67 (range of 6 methods)  The 6 estimates agree within their intervals.
      MISSED calls          177 of 200 positive controls found (88%, 83-92%)
                            also: transmission in trios 96%; concordance in duplicates and relatives 93%; gnomAD frequency-spectrum fit 96%; gnomAD discovery curve at least 70%
      frequency spectrum    24% more sites than expected; singletons 1.62x their expected share (where false calls collect); bins of two or more carriers within 32% of their expected share

      false calls per sample, by method                    estimate  95% interval
        allele balance of rare hets                            65.6  64.2 - 67.3
        gnomAD discovery curve                                 65.5  34.1 - 96.8  [panel-dependent]
        concordance in duplicates and relatives                65.5  63.3 - 67.5
        gnomAD frequency-spectrum fit                          65.1  63.1 - 67.2  [panel-dependent]
        Ti/Tv of singletons                                    67.2  63.1 - 71.4
        transmission in trios                                  67.5  64.6 - 70.3
        recurrent errors, from X in males: 8.18 false calls per male per Mb of X

      recall, by method                                    estimate  95% interval
        positive controls                                     88.5%  83.3% - 92.2%
        transmission in trios                                 95.7%  94.3% - 97.0%
        concordance in duplicates and relatives               92.7%  89.4% - 96.8%
        gnomAD frequency-spectrum fit                         96.0%  94.0% - 98.5%  [panel-dependent]
        gnomAD discovery curve                                89.5%  70.2% - 100.0%  [lower bound only, panel-dependent]

      red flags             1 sample is an outlier for their group: U005
      sex                   female 49% (78), male 51% (82)
      ancestry              not estimated: the reference sites cover human GRCh37/GRCh38 only, not build 'sim'
      pedigree              not checked: the reference sites cover human GRCh37/GRCh38 only, not build 'sim'

    report: report/balanced/vcq.html

The false-calls line is the spread of the estimates, followed by a
sentence on whether they agree within their intervals (docs/agreement.md).
Here they agree with each other but read a little low, because they cannot
see errors that recur across samples; the hemizygous X check can, and is
reported on its own line because it counts a different quantity. All six
sit below the simulated truth of about 71; this downward bias is recorded
in docs/validation.md. The spectrum line compares each frequency bin's
share of the sites with its expected share (shares at equal totals), so
the excess of singletons, where false calls collect, pushes every other
bin below 1; singletons are therefore given on their own. The
recall line is one estimate chosen in a fixed order (positive controls,
then trios, relatives, the spectrum fit), with the others listed after it.
Tags in brackets say how far to trust an estimate: `panel-dependent` leans
on the reference panel matching the cohort, `lower bound only` is an
interval too wide to say more.

## Do more

**Analyse an exome.** Rates are per megabase of capture target, so give the
targets (a plain, uncompressed BED; decision 0016):

    vcq run cohort.vcf.gz --assay exome --targets capture.bed --out report/

**Difficult regions are set aside.** On GRCh37 and GRCh38, segmental
duplications, false duplications, centromeres, telomeres, the PAR and six
named loci (MAPT, SMN1/2, PMS2, CYP2D6, RHD/RHCE, the MHC) are left out of
every estimate and shown as their own slice in the report, so you can see
how the caller behaves there (decision 0026,
[docs/difficult-regions.md](docs/difficult-regions.md)). The run summary
says how many Mb were set aside. `--difficult extra.bed` adds regions and
`--no-difficult` turns the split off. To see what an exome would lose
before you run:

    vcq regions --targets capture.bed

**Add a pedigree** to unlock transmission-based estimates:

    vcq run cohort.vcf.gz --ped families.ped --out report/

**Add positive controls**, variants you know are present in specific
samples, to measure recall directly:

    vcq run cohort.vcf.gz --controls controls.tsv --out report/

Add `--reference GRCh38.fa` (uncompressed, with a `.fai` index) so a
control written differently in the VCF, for example shifted within a
repeat or split into two records by `bcftools norm`, still counts as found,
and a control whose REF disagrees with the reference is set aside.

**Add an expectations bundle** to unlock the rarefaction and spectrum
estimators. Build one from gnomAD (next section) or from your own panel
of unrelated samples (`vcq bundle build -h`):

    vcq run cohort.vcf.gz --bundle bundle.json --out report/

**Use it from Python:**

    import vcq
    result = vcq.run("cohort.vcf.gz", build="GRCh38")
    print(result.summary())
    result.estimates_table      # list of dicts, one per estimate
    result.to_html("report.html")

## Build a gnomAD exome bundle

A gnomAD bundle tells vcq what an error-free cohort of your size and
ancestry mix should look like inside your capture targets. It switches on
the `spectrum` and `rarefaction` estimators. It also records every gnomAD
variant in the targets, so each run reports how many of each sample's calls
gnomAD has never seen (`novel_per_mb` in `samples.tsv`, the list in
`novel_sites.tsv`). Details are in
[docs/expectations/gnomad.md](docs/expectations/gnomad.md).

The bundle is tied to one capture BED and one padding. Build it once per
capture kit, then use the same `--targets` and `--padding` in every run.

### What you need

| Input | Notes |
|-------|-------|
| Capture BED | GRCh38, uncompressed, the kit's targets (not its probes). Contig names with `chr`, as gnomAD uses. |
| Reference FASTA | The GRCh38 FASTA your cohort was called against, indexed (`samtools faidx`). |
| Cohort VCF/BCF | Multi-sample, indexed. |
| gnomAD v4.1 exome sites VCFs | One per chromosome, read straight from Google Cloud: `https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/vcf/exomes/gnomad.exomes.v4.1.sites.chr{1..22,X}.vcf.bgz` (198 GB in all, each with a `.tbi`). |
| bcftools, tabix | Tested with bcftools 1.23. |

### Step 1: turn the targets into padded regions

vcq pads each target by `--padding` bp (default 50) itself. The regions
file below only limits what bcftools pulls out of gnomAD. Pad it by 250 bp:
the 50 bp padding plus 200 bp more, because the bundle also records where
gnomAD has a biallelic record with carriers (PASS or filtered) up to 200 bp
past the padded targets (it uses those records for nothing else). Records
with no carriers (AC=0) and multiallelic records are not seen, so a region
the bundle calls a gnomAD blind spot may be one gnomAD called with no
carriers:

```bash
BED=capture.bed
grep -vE '^(track|browser|#)' $BED \
  | awk -v OFS='\t' '{s = $2 - 250; if (s < 0) s = 0; print $1, s, $3 + 250}' \
  | sort -k1,1 -k2,2n \
  | awk -v OFS='\t' '$1 == c && $2 <= e {if ($3 > e) e = $3; next}
                     {if (c != "") print c, s, e; c = $1; s = $2; e = $3}
                     END {print c, s, e}' \
  > regions.bed
```

If your BED names contigs `1, 2, ...`, add `sed 's/^/chr/'` after the
`grep` so the names match gnomAD's.

### Step 2: extract the targets from gnomAD

Each gnomAD file has over 400 INFO fields. Keep the records in the padded
targets that someone in gnomAD carries (`AC > 0`), and only the counts vcq
reads: `AC`, `AN` and `nhomalt` in total and for each genetic ancestry
group. Keep the non-PASS records too: vcq builds the expected spectrum
from PASS sites only, but counts a variant gnomAD saw and filtered as
known, not novel. (On chr22, gnomAD carries common variants such as
chr22:22376266 T>C, 98% in NFE, that fail `AS_VQSR`; a PASS-only subset
reports them as novel in every sample.)

```bash
GNOMAD=https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/vcf/exomes
FIELDS=INFO/AC,INFO/AN,INFO/nhomalt
for g in afr amr asj eas fin mid nfe sas remaining; do
  FIELDS=$FIELDS,INFO/AC_$g,INFO/AN_$g,INFO/nhomalt_$g
done

subset() {
  c=chr$1
  awk -v c=$c '$1 == c' regions.bed > regions.$c.bed
  [ -s regions.$c.bed ] || return 0            # no targets on this chromosome
  bcftools view -i 'INFO/AC>0' -R regions.$c.bed --regions-overlap pos \
      $GNOMAD/gnomad.exomes.v4.1.sites.$c.vcf.bgz -Ou \
    | bcftools annotate -x "^$FIELDS" -Oz -o gnomad.exomes.v4.1.targets.$c.vcf.bgz
  tabix -f -p vcf gnomad.exomes.v4.1.targets.$c.vcf.bgz
}
export -f subset; export GNOMAD FIELDS
printf '%s\n' $(seq 1 22) X | xargs -P 8 -I{} bash -c 'subset {}'
```

`--regions-overlap pos` keeps a record only if its position is inside a
region, which is how vcq decides what is on target. bcftools reads the
remote files over HTTPS, fetching only the indexed blocks it needs, and
saves each remote `.tbi` in the current directory. This is quick on a
cloud VM or a cluster with a fast link. On a slow link the many small
requests add up: chr22 below took about 45 minutes on a 2 MB/s link.
There, download the 23 files first (`gcloud storage cp` or `curl -O`, with
their `.tbi`) and point `GNOMAD` at the local directory. The output is small: about
36 MB (1.0 million records) for chr22's targets, measured with 50 bp
regions before the 250 bp widening; the timing above was too.

### Step 3: build the bundle

```bash
vcq bundle gnomad --sites gnomad.exomes.v4.1.targets.chr*.vcf.bgz \
    --assay exome --targets $BED --padding 50 --threads 8 --out gnomad.exome.bundle/
```

This writes the folder `gnomad.exome.bundle/`: `bundle.json` (metadata,
and every other file with its size and checksum), `core.npz` (the
expected frequency spectrum and sums) and `sites/` (every gnomAD variant
in the territory, one file per chromosome). Keep them together and pass
the folder to `--bundle`. `--threads` reads the sites in parallel. The
bundle format is described in
[decision 0031](docs/decisions/0031-bundle-storage.md); bundles built by
earlier versions of vcq (a `.json` file with `.npy` files beside it) still
load. The bundle sets the same difficult regions
aside as a run does; pass the same `--difficult` or `--no-difficult`
options to both. A run refuses a bundle that split differently, and runs
with the split off (with a warning) on a bundle built before the split.
Pass the original BED, not `regions.bed`: the bundle records the BED's
fingerprint and a run accepts the bundle only with the same targets and
padding. The defaults keep gnomAD's `afr`, `eas`,
`nfe` and `sas` groups, the ones vcq's ancestry labels map to; each run
weights them by its own samples' inferred ancestry. For the v4.1 joint
(exomes + genomes) files, add `--field-format '{stat}_joint_{group}'`, and
in step 2 filter on `INFO/AC_joint>0` and keep the `_joint_` fields
(`AC_joint`, `AC_joint_nfe`, ...) instead.

### Step 4: normalise the cohort

vcq matches a cohort variant to gnomAD only when chromosome, position, REF
and ALT are written the same way. gnomAD's VCFs are split to one ALT per
record and left-aligned; do the same to the cohort:

```bash
bcftools norm -m- -f GRCh38.fa cohort.vcf.gz -Ob -o cohort.norm.bcf
bcftools index cohort.norm.bcf
```

Without this, multi-allelic records are skipped, and an indel written
differently from gnomAD's version counts as novel. `bcftools norm` stops
if the cohort's REF alleles disagree with the FASTA, which is a sign the
wrong reference was given.

### Step 5: run

```bash
vcq run cohort.norm.bcf --assay exome --targets $BED --padding 50 \
    --bundle gnomad.exome.bundle/ --threads 8 --out report/
```

### A complete example on chr22

The same steps, end to end on one chromosome. Here the cohort is a
2,924-sample GLnexus exome callset and the targets are Agilent SureSelect
V7 (`agilent_v7_covered_hg38.bed`).

```bash
BED=agilent_v7_covered_hg38.bed

# 1. padded regions (as in step 1), then chr22 only
grep -vE '^(track|browser|#)' $BED \
  | awk -v OFS='\t' '{s = $2 - 50; if (s < 0) s = 0; print $1, s, $3 + 50}' \
  | sort -k1,1 -k2,2n \
  | awk -v OFS='\t' '$1 == c && $2 <= e {if ($3 > e) e = $3; next}
                     {if (c != "") print c, s, e; c = $1; s = $2; e = $3}
                     END {print c, s, e}' \
  > regions.bed
awk '$1 == "chr22"' regions.bed > regions.chr22.bed      # 4,193 regions, 1.52 Mb

# 2. gnomAD chr22 targets, streamed from Google Cloud (about 45 min here)
GNOMAD=https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/vcf/exomes
FIELDS=INFO/AC,INFO/AN,INFO/nhomalt
for g in afr amr asj eas fin mid nfe sas remaining; do
  FIELDS=$FIELDS,INFO/AC_$g,INFO/AN_$g,INFO/nhomalt_$g
done
bcftools view -i 'INFO/AC>0' -R regions.chr22.bed --regions-overlap pos \
    $GNOMAD/gnomad.exomes.v4.1.sites.chr22.vcf.bgz -Ou \
  | bcftools annotate -x "^$FIELDS" -Oz -o gnomad.exomes.v4.1.targets.chr22.vcf.bgz
tabix -p vcf gnomad.exomes.v4.1.targets.chr22.vcf.bgz

# 3. the bundle (35 s). --weights: see below
vcq bundle gnomad --sites gnomad.exomes.v4.1.targets.chr22.vcf.bgz \
    --assay exome --targets $BED --padding 50 \
    --weights afr=130,eas=106,nfe=2492,sas=11 --out gnomad.exome.chr22.bundle/

# 4. the cohort's chr22, split and left-aligned (7 s; the chr22 FASTA is
#    hgdownload.soe.ucsc.edu/goldenPath/hg38/chromosomes/chr22.fa.gz, gunzipped
#    and indexed with samtools faidx)
bcftools norm -r chr22 -m- -f chr22.fa joint.bcf -Ob -o cohort.chr22.norm.bcf
bcftools index cohort.chr22.norm.bcf

# 5. the run (2 min, one process)
vcq run cohort.chr22.norm.bcf --assay exome --targets $BED --padding 50 \
    --chroms chr22 --bundle gnomad.exome.chr22.bundle/ --out report/
```

`vcq bundle gnomad` reports what it read:

    bundle written: gnomad.exome.chr22.bundle/
      930,168 PASS sites in the spectrum, 336 skipped (a group under --min-people)
      1,029,384 variants recorded as known, 98,880 of them non-PASS
      1.52 Mb of autosomal territory on chr22
      no sites for 1, 2, 3, ..., 21, X: use this bundle with --chroms chr22

`bcftools norm` split 177 multi-allelic records and left-aligned 129
indels out of 11,408, so step 4 matters even for DeepVariant and GLnexus
output.

Two things are specific to running on one chromosome:

- **`--chroms chr22`.** The bundle covers only chr22, so the run must be
  restricted to it. The bundle still carries the whole BED's fingerprint,
  so the full `$BED` is passed, not a chr22 subset.
- **`--weights`.** vcq infers ancestry from about 24,000 sites across the
  genome; chr22 alone has 612, too few. The run then uses the bundle's
  fallback mix, which defaults to equal shares of `afr`, `eas`, `nfe` and
  `sas`. Here the mix was taken from a whole-exome run of the same cohort
  (AFR 130, EAS 106, EUR 2,492, SAS 11 samples). A whole-exome run infers
  ancestry itself and needs neither option.

In `report/`, `novel_sites.tsv` lists the cohort's variants that gnomAD
has never seen, with their carrier counts. `samples.tsv` gives each
sample's `novel_per_mb`, and `report.json` (`meta.novelty`) compares the
median with what gnomAD predicts for a new person. Variants carried by
most of the cohort but absent from gnomAD are worth a look: here they sit
in regions gnomAD cannot call (chr22 near 10.7 Mb, where gnomAD has no
records). With a version 9 bundle each absent variant in `novel_sites.tsv`
also has its genotype evidence and a likely cause in `class`:
`artifact-shaped`, `other representation` (gnomAD has a record within
10 bp, or a split complex variant), `gnomAD blind spot` (no gnomAD record
within 200 bp) or `unexplained`; `report.json`'s `novel` counts them, and
the summary says how many recurrent absent calls per sample no estimate
counts (decision 0027; the thresholds are provisional).

## Build a gnomAD genome bundle

A genome bundle reads the whole gnomAD v4.1 genomes release (about 580
million records, estimated from chr22), which is a job for a cluster
node, not a laptop. `scripts/gnomad_bundle/` does every step:

```bash
scripts/gnomad_bundle/build.sh --release genomes --out work/ --threads 16
```

It streams each chromosome from Google Cloud, keeps only the counts vcq
reads (chr22 slims to 377 MB, and took under 3 minutes with 8 parallel
reads), then runs `vcq bundle gnomad --threads`. `slurm.sh` wraps it for a
SLURM cluster, and the same script builds an exome bundle with
`--release exomes --targets capture.bed`. See
[scripts/gnomad_bundle/README.md](scripts/gnomad_bundle/README.md).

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
fails, and [docs/agreement.md](docs/agreement.md) for how their agreement
is measured. vcq does not combine them into one score
(docs/decisions/0021-no-summary-score.md).

## Can I trust it?

`vcq` reports estimates, not ground truth. Every number comes with an
interval and a note on its main assumption. On simulated data the
estimators land near the truth, and where they miss, the miss is a known
bias; the results are in
[docs/validation.md](docs/validation.md). Validation on real data is the
next milestone. If you have a truth set, use it; `vcq` is for the many
cases where you do not.

## Requirements and limits

- Python 3.10 or later; Linux or macOS
- Biallelic SNVs and short indels (split multi-allelic records first)
- Multi-sample VCF or BCF; an index enables parallel scanning
- Human GRCh38 or the built-in simulated build
- Not for somatic calls or structural variants
- Without a pedigree, controls, a bundle, or close relatives in the cohort
  there is no sensitivity estimator

## Documentation

[Architecture](docs/architecture.md) ·
[Estimators](docs/estimators/) ·
[Estimator agreement](docs/agreement.md) ·
[Validation](docs/validation.md) ·
[Add an estimator](docs/how-to-add-an-estimator.md) ·
[Roadmap](docs/ROADMAP.md) ·
[Contributing](CONTRIBUTING.md)

## License

MIT
