# Changelog

All notable changes to MaxTiC-Next are documented here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and the project uses
[Semantic Versioning](https://semver.org/spec/v2.0.0.html). Before 1.0, a minor
version may contain behaviour changes that require users to update scripts or
re-run analyses.

## [0.3.1] - 2026-12-20

Patch release: 14 confirmed defects in the core repository plus the follow-up
review items Q-01~Q-06. Formats and numerical results for valid inputs are
unchanged; the behaviour changes affect invalid inputs, overwrite protection and
run metadata only.

### Fixed

- Missing input path, a directory passed as a file, or an unwritable output
  prefix now exits with code 4 and a Chinese `错误：` message instead of a bare
  traceback (BUG-01).
- Newick trees prefixed with `[&R]` / `[&U]` are parsed correctly: the bracket
  comment is skipped instead of producing an empty "ghost root leaf" (BUG-02).
- Trees without internal nodes (`A;`, `();`) fail with an actionable message in
  both `--dry-run` and a real run instead of `错误：-1` (BUG-03).
- AleRax output archives (members under `run/reconciliations/summaries/`) can be
  used directly with `--from alerax` and `--from auto` (BUG-04).
- `--from alerax <dir> --dry-run` no longer reports a spurious
  `IsADirectoryError` (BUG-05).
- `-o/--constraints-out` honours `--force`: an existing file aborts with exit
  code 3 instead of being overwritten silently (BUG-06).
- `--min-transfer-distance` no longer succeeds silently when the input has no
  distance column; the run fails with a clear error instead of printing
  `ERROR:` on stdout and exiting 0 (BUG-07).
- `--random-trees` distribution files are part of the output transaction: a run
  aborted by the overwrite guard creates no artifacts (BUG-08).
- `--target-clade` pointing at a leaf is rejected instead of silently producing
  an empty constraint set (BUG-09).
- `--target-clade-ancestor-map` without `--target-clade` is rejected instead of
  being silently ineffective (BUG-10).
- Error messages no longer carry a redundant layer of quotes around `KeyError`
  text (BUG-11).
- The ALE file-level cache is stored as JSON and validated; malformed entries
  are treated as cache misses instead of crashing, and `pickle` is no longer
  used for cache files (BUG-12).
- `--from-ale` together with a conflicting `--from <tool>` is rejected instead
  of silently picking one (BUG-13).
- Tabs after `(` are treated as whitespace, so tab-indented Newick no longer
  fails to parse (BUG-14).

### Changed

- The overwrite guard runs before any computation, so reusing an existing `-p`
  prefix fails immediately instead of after the local search (Q-06); the bundled
  `--ls 30` scenario drops from ~5 s to ~0.1 s.
- Adapter mode now fails (exit code 4) when the upstream output yields zero
  constraints, matching `--dry-run`; previously the run exited 0 with an empty
  constraint set (D-1 / Q-01).
- In text-constraint mode, an archive whose members are recognisable upstream
  outputs (`*.uml_rec`, `*.recphyloxml`, `*_transfers.txt`,
  `*_meanTransfers.txt`) now fails with a hint to pass `--from <tool>`
  (D-2 / Q-02).
- `run_metadata["local_search_iterations"]` remains cumulative across checkpoint
  resumes; the new `local_search_iterations_this_run` reports what the current
  process executed, and the wall-clock NOTE prints both numbers (D-4 / Q-05).
- `--mcmc-temperature 0` continues to be rejected by the CLI, and the help text
  now states explicitly that `0` is not an alias for `auto`; the API sentinel
  `mcmc_temperature=0.0` still means `auto` (D-3 / Q-03).

### Tests

- `tests/test_defect_regressions.py` (42 cases) and `tests/test_pending_items.py`
  (24 cases) cover the items above.
- `tests/baselines/output_equivalence.json` was refreshed with
  `MAXTIC_UPDATE_OUTPUT_BASELINE=1` for the new metadata field only: the
  `metadata` digest changed for all 18 cases while the three output files,
  stdout, ranked Newick, best order, values, counts and warnings stayed
  byte-identical.
- Coverage floor: core 88.0% against the 85% floor.

## [0.3.0] - 2026-12-09

### Added

- `--local-search-stop {time_or_iterations,iterations,time}`. The `iterations`
  mode is a pure iteration-limited search that never consults the wall clock.
- `--allow-unrecognized-inputs` for `--from-auto`: skip files that cannot be
  identified and record every skipped path. Without this option an unrecognised
  input fails the run and is listed.
- `--allow-incompatible-merge`: permit merging constraint sets whose donor
  endpoint levels or weight conventions differ. Such merges are refused by
  default.
- `--reciprocal-subtraction` / `--no-reciprocal-subtraction`, overriding the
  per-tool default (ALE only).
- `n_declared_optimal_solutions`, `n_printed_reconciliation_blocks`,
  `n_independent_samples`, `n_event_occurrences`, `support_established` and
  `support_basis` in adapter diagnostics.
- `n_optimal_orders` and `optimal_orders_sha256` in exported summaries, together
  with the orderings that attain the exact objective floor.
- `local_search_stop_reason`, `local_search_stop_strategy`,
  `local_search_iterations_target` and `local_search_wall_clock_seconds` in run
  metadata.
- A `random_order_reference_note` that states the selection advantage of the
  delivered order.

### Changed

- **Breaking:** reconciliation adapters no longer divide an event count by the
  number of *declared* optimal solutions. When only a representative solution is
  printed, the weight is the event count inside that solution and support is
  reported as not established. Weights exported by RANGER-DTLx, ARTra and
  ecceTERA can therefore differ from 0.2.1.
- **Breaking:** `--from-auto` now conserves the input set; an unrecognised file
  is an error unless `--allow-unrecognized-inputs` is given.
- **Breaking:** merging sets with different donor endpoint levels or weight
  conventions is refused unless `--allow-incompatible-merge` is given.
- **Breaking:** reciprocal subtraction is enabled by default only on the ALE
  path; the other four adapters preserve the upstream counts or frequencies.
- **Breaking:** donor-leaf constraints form a separate, unscorable warning class
  and are no longer folded into the `uninformative` total. The four weight
  classes (informative, uninformative, reciprocal, donor-leaf) partition the
  total weight.
- **Breaking:** checkpoints are JSON documents with an identity fingerprint.
  Pickle checkpoints from earlier versions are rejected.
- Local-search determinism is decided by the recorded stop reason, not by the
  presence of an iteration cap.
- MCMC diagnostics receive the actual burn-in and thinning values; the sampler
  returns a structured empty result when cancelled before the first sample.
- The effective sample size uses Geyer's initial positive sequence.
- Coverage and architecture checks were renamed to `tools/coverage_check.py`
  and `tests/test_architecture_consistency.py`.

### Fixed

- Automatic format detection no longer drops unrecognised inputs silently.
- The three result tables are pre-checked and committed as one group.
- Constraint parsing rejects rows with too many columns instead of truncating
  them silently.
- Output overwrite protection is scoped to the current run, so a long-lived
  process cannot block its own later tasks.
- Nextflow processes declare their two input paths independently; the ranking
  process no longer receives a collected list.
- The bioconda recipe requires `setuptools >=77`, matching `pyproject.toml`.
- Report dependencies are constrained to `jinja2>=3.0,<4` and
  `plotly>=5,<7` in the container definitions.

### Packaging

- Version bumped to 0.3.0 in the package metadata, CLI, container definitions
  and citation metadata.
- `SOURCE_MANIFEST.json` records a SHA-256 for every source file and a single
  source-tree digest.
- The bioconda recipe now points to the v0.3.0 source archive.

## [0.2.1] - 2026-11-11

Released version described in the previous archive. See the Git history and
`SOURCE_MANIFEST.json` in the v0.2.1 source archive for details.

## [0.2.0] - 2026-10-24

See the Git history for details.

## [0.1.1] - 2026-10-16

See the Git history for details.
