# 0001: Only one module reads VCFs

Date: 2026-11-23. Status: accepted.

## Decision

`src/vcq/scan/reader.py` is the only module that imports cyvcf2. It yields
plain `Site` records. Everything else works on `Site` or on `Counters`.

## Why

- Estimators can be read and tested without a VCF.
- cyvcf2 can be replaced or supplemented (a compiled reader, BCF-specific
  paths, a different library) by changing one file.
- It keeps I/O errors and statistical logic in separate places.

## Consequences

A new FORMAT or INFO field needed by an estimator is added to `Site` and
read in `iter_sites`, never fetched ad hoc elsewhere.
