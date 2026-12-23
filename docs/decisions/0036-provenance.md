# 0036: A report records what was run

Date: 2026-12-22. Status: accepted (project owner).

## Context

A report did not say when it was made, by which command, or from exactly
which files. The version was always `0.0.1`, whatever the code. Reports are
read later and by other people, so they must document themselves.

## Decision

- `RunResult.provenance` (JSON schema 22, additive) holds: the vcq
  version, the git commit when vcq runs from a checkout and whether its
  tracked package files were changed, Python and library versions, the
  platform, the start time with its UTC offset, the working directory, the
  command, the input files, and every setting with whether it differs from
  the default.
- Each input has its role, path as given, absolute path, size and
  modification time, and a SHA-256 for files up to 50 MB. Hashing a cohort
  VCF (90 GB in one real run) would cost a second read of it, so size and
  time identify it. A bundle folder is identified by the hash of its
  `bundle.json`, which lists the hashes of the other files.
- The CLI records the command as typed. A run started from Python has
  `command: null`.
- The Summary tab opens with the record. The headline still leads the
  answers (decision 0029).
- An older report shows what its `meta` holds and says what was not
  recorded.

## Consequences

- Paths and the command are visible to anyone the report is shared with,
  and paths can contain a user name. The user's and machine's names are not
  recorded as such.
- It changes no estimate.
