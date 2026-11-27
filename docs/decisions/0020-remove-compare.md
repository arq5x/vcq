# 0020: Remove `vcq compare`

Date: 2026-11-27. Status: accepted (project owner). Supersedes 0010.

## Context

`vcq compare` assessed several callsets of the same samples and reported
each pairwise score difference with a paired bootstrap interval (decision
0010). On the first real use, two calls of 2,924 exomes, it took more than
an hour beyond the two single runs: each of 200 replicates reran every
estimator on each callset. The project owner judged the command
unnecessary: callsets are run one at a time with `vcq run` and their
reports read side by side, and the report is moving away from a single
summary score, which is what the bootstrap interval was about.

## Decision

Remove the command and everything that existed only for it:

- `vcq compare` (CLI), `vcq.compare` and `vcq.Comparison` (public API),
  `comparison.json` and its schema;
- `vcq.scoring.compare` (paired bootstrap, unpaired fallback);
- per-block scanning (`scan(block_size=...)`, `BlockAccumulator`,
  `merge_blocks`, `ScanResult.blocks`, `plan.block_mb`) and counter
  resampling (`Counters.weighted_sum`, `Counters.take`);
- `benchmarks/validate_comparison.py` and its section of
  `docs/validation.md`.

`vcq.stats.sfs_fit.compare`, a carrier-spectrum helper used by
`benchmarks/validate_gnomad_projection.py`, is unrelated and stays.

## Consequences

- Public API and CLI change: `vcq.compare`, `vcq.Comparison` and the
  `compare` subcommand are gone. `SCORE_VERSION` and the run JSON schema are
  unchanged; no single run's output changes.
- Comparing callsets means running each with `vcq run` and the same
  arguments. Without the bootstrap there is no interval on a difference;
  overlapping per-estimator intervals are the only guide, and they are
  conservative for callsets of the same samples.
- If paired intervals are wanted again, decision 0010 and the git history
  (before this decision) hold the design and code.
