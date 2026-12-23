# 0031: gnomAD bundles are folders of compact files (bundle version 10)

Date: 2026-12-21. Status: accepted (project owner, 2026-12-23). Settles "storage format" in 0017,
which left it to the builder.

## Context

Bundles are to be downloaded from a bucket (S3 or similar) once vcq is
public, and a genome bundle is the one that matters. Version 9 stored:

| Part | Format | Exome (Agilent V8) | Genome |
|---|---|---|---|
| Known and filtered variants | 64-bit hash of `chrom:pos:ref:alt` per variant, sorted `.npy` | 209 MB | about 5.7 GB |
| Occupancy | one `uint32` per occupied 10 bp bin, `.npz` | 13 MB | about 1.0 GB |
| Grid, sums, metadata | JSON text | 60 MB | 0.15 to 0.4 GB |

The genome column scales measurements on 2.31 million gnomAD v4.1 genome
records (2 Mb from each of chr1, chr6, chr11, chr17 and chr22) to about
670 million records; all of chr22 has 9.77 million, which gives about
580 million for the 3,031 Mb a genome run scans. Hashes are random, so
zstd shrinks the key files by 7%; 87% of 10 bp bins hold a genome
record, so the occupancy list is nearly one entry per 10 bp.

Measured on those records (bytes per variant, known and filtered
together):

| Encoding | Bytes | Exact |
|---|---|---|
| Hashed keys, `.npy` (version 9) | 8.46 | yes |
| The same, zstd | 7.88 | yes |
| Hashed keys, Elias-Fano | about 4.6 | yes |
| `chrom pos ref alt filter` text, bgzip | 3.42 | yes |
| Binary fuse filter, 1 in 65,536 false matches | 2.38 | no |
| Binary fuse filter, 1 in 256 false matches | 1.25 | no |
| Position gaps and a 16-bit allele and status word per contig, shuffled, zstd | about 1.1 to 1.25 (14-bit allele hash); 1.44 with a second word for non-SNVs (30-bit hash, adopted) | see below |
| Order-0 entropy of those two columns | 0.95 | |

The positional encoding is smaller than any probabilistic filter and
needs no separate occupancy file. For the grid, on the exome bundle
(457,472 cells): JSON 60.4 MB, `float32` 5.9 MB with zstd, and bin
indexes with integer counts 0.8 MB. Replacing each cell's mean carrier
frequency by its bin's centre moved the expected spectrum by at most
0.05% and the singleton transition fraction by under 1e-4 (n = 217 and
980); this decision keeps the means, as `float32`, which moves them by
about 1e-8.

Compressors on the same columns (bytes per variant; millions of variants
decoded per second): zlib-9 1.38, 150; xz-6 1.24, 13; zstd-3 1.37, 229;
zstd-19 1.24, 348.

## Decision

1. **A bundle is a folder**, written by `GnomadProvider.save` and read by
   `--bundle FOLDER` (or `FOLDER/bundle.json`):
   - `bundle.json`: metadata, groups, the small per-group sums, and
     `meta.files`, every other file with its size and SHA-256. A run checks
     the sizes (a truncated download is an error); a downloader can check
     the hashes.
   - `core.npz`: the grid as integer site, transition and transversion
     counts per cell (with `callable_mb`, so densities are exact) and
     `float32` mean carrier frequencies; the per-window, per-interval and
     per-bin sums as `float64`.
   - `sites/<contig>.sites`: every variant the panel holds on that contig
     (`vcq.expectations.variant_index`). Per variant, the gap from the
     previous position and a 16-bit word: an SNV between A, C, G and T is
     coded exactly (`4 * ref + alt`); any other variant by a 30-bit hash of
     its alleles, 14 bits in the word and 16 in a second word stored for
     non-SNVs only; two status bits say PASS, filtered, or read in an
     exome's 200 bp margin for occupancy only. Each 1 Mb block is byte-shuffled and
     compressed with zstd (level 19) separately, so a lookup decodes one
     block; a contig file starts with a JSON table of its blocks.
2. **Occupancy comes from the positions**, with the version 9 rule (10 bp
   bins), so absent-site classes do not change.
3. **zstd** comes from the standard library on Python 3.14 and from the
   `zstandard` package before it (a dependency only there).
4. **Builds run in parallel.** `vcq bundle gnomad --threads N` reads the
   sites in parts of about 20 Mb, each in a worker, and merges them in
   genomic order (`BundleAccumulator`, whose fields are all sums); the
   bundle equals a single pass up to the order of floating-point sums.
   `scripts/gnomad_bundle/` fetches, slims and builds whole releases.
5. **Older bundles still load.** Versions 2 to 9 load as before; version
   4 to 9 key files are wrapped (`KeyLookup`) to answer the same lookup.
   vcq writes only version 10, and cannot rewrite a version 4 to 9 bundle
   (its hashes cannot be turned back into positions): rebuild it.

## Consequences

- A whole-genome bundle should take about 0.9 GB to download instead of
  about 7 GB (projected; not yet built). An exome bundle shrinks by
  about the same factor.
- Two non-SNV variants at one position share a code about once in a
  billion pairs; a cohort indel absent from gnomAD is then counted as
  known. A first draft used 14 bits (one pair in 16,368): on the exome
  comparison 182 gnomAD indels merged with a neighbour and one absent
  cohort indel was read as known (docs/validation.md). Widening to 30 bits
  costs about 0.23 bytes a variant (1.42 against 1.19 on 2.31 million
  gnomAD v4.1 genome records), about 130 MB on a genome bundle.
- `--out` for `vcq bundle gnomad` names a folder; a name ending in `.json`
  is refused. The JSON report schema does not change.
- A run reads only the blocks its variants fall in, a few at a time per
  worker, instead of mapping every key; memory no longer grows with the
  bundle.
- Not yet done: a `vcq bundle fetch` that downloads a named release and
  checks its hashes, per-contig downloads for `--chroms` runs, and
  storing bin indexes instead of mean frequencies (another 5x on the
  grid). Hosting: Zenodo (project owner,
  2026-12-23), one DOI per bundle version. gnomAD's main data are CC0, so
  derived files may be redistributed; its terms ask for attribution and a
  link, that nobody tries to re-identify participants, and that tools do not
  carry "gnomAD" in their name
  (https://gnomad.broadinstitute.org/policies, read 2026-12-23).
