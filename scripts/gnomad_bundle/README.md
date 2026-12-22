# Building gnomAD bundles

These scripts build the gnomAD bundles vcq ships: from the public gnomAD
release to a bundle folder ready to upload. Users who download a bundle
do not need them. The bundle format is in
[decision 0031](../../docs/decisions/0031-bundle-storage.md) and
[docs/expectations/gnomad.md](../../docs/expectations/gnomad.md).

| Script | Does |
| --- | --- |
| `build.sh` | everything: extract, build, list the files to upload |
| `extract.sh` | slims each chromosome's gnomAD sites VCF to the counts vcq reads |
| `slurm.sh` | runs `build.sh` as a SLURM job (fill in account and partition) |

Needs `bcftools` and `tabix` (tested with bcftools 1.23), vcq installed
(`pip install -e .` from this repository), and either a fast link to
Google Cloud or a local copy of the release (`--source DIR`).

## Genome bundle

```bash
scripts/gnomad_bundle/build.sh --release genomes --out /scratch/vcq-bundles --threads 16
# or on a cluster
sbatch scripts/gnomad_bundle/slurm.sh genomes /scratch/vcq-bundles
```

This writes `/scratch/vcq-bundles/gnomad.genomes.v4.1.genome.GRCh38/`
(the bundle), `slim/` (the extracted VCFs, kept for rebuilds unless
`--remove-slim`), and a log.

What to expect, from gnomAD v4.1 genomes:

| | Measured | Whole genome (scaled) |
| --- | --- | --- |
| Records | chr22: 9.77 million | about 580 million |
| Slim VCFs | chr22: 377 MB | about 22 GB |
| Extraction, 8 parallel reads | chr22: 2 min 37 s (on one home link) | link-bound; hours |
| Bundle | not yet built | about 0.9 GB, mostly `sites/` (projected from chr22: 18 MB) |

The extraction holds no full gnomAD file on disk: bcftools streams each
chunk over HTTPS. A full genome build needs room for the slim VCFs (about
22 GB) and the bundle.

## Exome bundle

```bash
scripts/gnomad_bundle/build.sh --release exomes --targets capture.bed --padding 50 \
    --out /scratch/vcq-bundles --threads 16
```

An exome bundle is tied to its BED and padding: runs must pass the same
`--targets` and `--padding`. The script reads gnomAD over the padded
targets plus 250 bp, for the occupancy margin.

## Options worth knowing

- `--release joint` reads the v4.1 joint (exomes plus genomes) files and
  builds with `--field-format '{stat}_joint_{group}'`.
- `--chroms "22"` builds one chromosome, for a test. Runs must then use
  `--chroms chr22`.
- `--source DIR` reads downloaded files
  (`gnomad.<release>.v4.1.sites.chr<N>.vcf.bgz` and `.tbi`) instead of
  streaming.
- Interrupted runs resume: finished chromosomes and chunks are skipped.

## Upload

Upload the bundle folder as it is, for example:

```bash
aws s3 sync /scratch/vcq-bundles/gnomad.genomes.v4.1.genome.GRCh38/ \
    s3://BUCKET/bundles/gnomad.genomes.v4.1.genome.GRCh38/
```

`bundle.json` lists every other file with its size and SHA-256, so a
download can be checked file by file. A run checks the sizes itself.
