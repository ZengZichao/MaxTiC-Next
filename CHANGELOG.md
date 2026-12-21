# Changelog

All notable changes to MaxTiC-Next are documented here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and the project uses
[Semantic Versioning](https://semver.org/spec/v2.0.0.html). Before 1.0, a minor
version may contain behaviour changes that require users to update scripts or
re-run analyses.

## [0.3.1] - 2026-12-20

Patch release focused on input validation, output safety, cache robustness, and
documentation consistency. Output formats and ranking results for valid inputs
are unchanged; behaviour changes concern invalid inputs, overwrite protection,
and run metadata.

### Fixed

- Missing input paths, directories passed as files, and unwritable output
  prefixes now fail with exit code 4 and an actionable message.
- Newick trees prefixed with `[&R]` / `[&U]` and tab-indented Newick are parsed
  correctly.
- Trees without internal nodes fail with an actionable message in both normal
  runs and `--dry-run`.
- AleRax archives with members under `run/reconciliations/summaries/` work
  directly with `--from alerax` and `--from auto`.
- `--from alerax <dir> --dry-run` no longer raises a spurious
  `IsADirectoryError`.
- `-o/--constraints-out` honours `--force`; existing files are not overwritten
  without it.
- `--min-transfer-distance` no longer succeeds silently when the input has no
  distance column: a normal run fails with exit code 4, and `--dry-run` reports
  an error and exits 1.
- `--random-trees` distribution files participate in the output transaction; an
  overwrite refusal leaves no partial artifacts.
- `--target-clade` rejects leaf labels, and `--target-clade-ancestor-map`
  without `--target-clade` is rejected.
- Conflicting `--from-ale` and `--from <tool>` options are rejected instead of
  silently selecting one.
- The ALE per-family cache is stored as validated JSON; malformed entries are
  treated as cache misses and pickle is no longer used.
- Error messages no longer include a redundant layer of quotes around
  `KeyError` text.

### Changed

- The overwrite guard runs before computation, so reusing an existing `-p`
  prefix fails immediately.
- Adapter mode exits with code 4 when upstream output yields zero constraints,
  matching `--dry-run`.
- In text-constraint mode, an archive whose members look like upstream tool
  outputs fails with a hint to pass `--from <tool>`.
- `run_metadata["local_search_iterations"]` remains cumulative across
  checkpoint resumes; `local_search_iterations_this_run` reports the iterations
  executed by the current process.
- CLI `--mcmc-temperature 0` continues to be rejected, with help text stating
  that `0` is not an alias for `auto`. The API sentinel
  `mcmc_temperature=0.0` still means `auto`.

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