# 10 · Compatibility, performance & limitations

This chapter summarizes how MaxTiC-Next relates to the original **MaxTiC**
implementation, which behavioural differences are intentional, and the
operational limits users should keep in mind when interpreting results.

## 10.1 Compatibility contract

The core ranking algorithm is a line-by-line Python 3 port of the original
implementation: the greedy, mixing, and local-search heuristics, the objective
value, and the input parsing conventions follow the original control flow.
Several original edge-case defects and statistical conventions were
deliberately corrected; the resulting differences are listed in §10.2.

**Reproducibility boundary**:

- With `--local-search 0` (the default), output is deterministic under a fixed
  `--seed`, the same parser, and the same Python version.
- With `--local-search > 0`, the default stop condition is wall-clock time, so
  the number of iterations depends on machine load. For cross-machine
  determinism use `--local-search-stop iterations --local-search-max-iters N`.
- The greedy heuristic can depend on dictionary insertion order when constraint
  weights tie, and Newick parsing order feeds into that order. Pin the
  environment or use the provided container definitions when strict
  reproducibility is required.
- The local-search stop reason, parameters, and runtime metadata are recorded
  in `run_metadata` and, where applicable, in the HTML report.

**Verification**: `tests/test_reference_equivalence.py` compares the package
field by field against an independent Python 3 reference implementation of the
original control flow and asserts the documented deviations explicitly.
`tests/test_original_py3_equivalence.py` additionally checks a Python 3
translation of the original scripts on bundled instances; a direct Python 2
comparison is run when `python2` and the original script are available and is
skipped otherwise. Baseline files under `tests/baselines/` are regression
snapshots for this implementation, not original MaxTiC output.

## 10.2 Intentional behavioural differences

| Area | Original MaxTiC | MaxTiC-Next |
|------|-----------------|-------------|
| `uninformative` percentage denominator | Sums `total_transfers + uninformative`, double-counting uninformative weight (`12%` on the bundled example) | Divides by `total_weight` (`13.9%` on the same example) |
| Partial-order sentinel threshold | Compares against hard-coded `100000` although `MAX_NUMBER` is `1e10`, wrongly dropping informative constraints with weight ≥ 1e5 | Compares against `MAX_NUMBER` |
| `--threshold-constraints` total weight | Computed before edge removal, so removed weight remains in the denominator | Computed after edge removal |
| Threshold-removable edges | Can remove `MAX_NUMBER` phylogenetic hard constraints | Sentinel edges are protected from removal |
| Random-tree reference p-values | Uses `k/n` and tests the pre-search order | Uses `(k+1)/(n+1)` and tests the final delivered order; samples legal topological orders |
| Self-loop constraint `X X w` | Greedy heuristic can loop forever | Guarded in greedy ranking and counted under `to_itself` |
| Self-loop distance metadata (adapters) | Not distinguished from ordinary distance-0 transfers | All five adapters write no distance value for self-loops, so the distance filter preserves them and `to itself` is not under-counted |
| Distance filtering without a distance column | Silently ineffective | Constraints without a distance column are kept; if all constraints lack one and `--d > 0`, a normal run fails with exit code `4` and `--dry-run` exits `1` |
| ALE constraint source | Referenced integration uses transfer events (`trf`) | Default remains `trf`; `--ale-source rec` is selectable but changes the entire constraint set |
| Input validation | Some malformed inputs produce bare `KeyError`/`IndexError` or are silently accepted | Contextual errors; non-binary trees, duplicate leaf/internal labels, illegal weights, and 3-column comma misuse are rejected |
| Newick input | Limited line/encoding handling | Whole-file parsing with UTF-8 BOM, inline comments, `[&R]`/`[&U]` prefixes, and tab whitespace |
| Output writing | Direct overwrite; partial files possible after interruption | Overwrite refused by default (exit code `3`); atomic temporary-file replacement; `--force` opts in (including for `-o`) |
| Compressed/archived input | Plain text only | Transparent `.gz` / gzip streams and single-member tar inputs; official multi-member upstream `.tgz` bundles expand automatically; a multi-member archive in a single-file position raises an actionable error |
| ALE file-level cache | No validated cache format | Per-family JSON cache keyed by a species-tree topology fingerprint and version; invalid cache entries are treated as misses |
| Adapter diagnostics | Ad hoc per tool | Endpoint conventions, weight conventions, endpoint hit rate, and per-reason drop counters printed to stderr and recorded in `run_metadata` |

## 10.3 Performance characteristics

- **Always on**: the incremental transitive-closure representation in
  `ranking/reachability.py` is used in every ranking; it provides constant-time
  reachability queries and is validated against the pure-Python implementation.
- **Incremental local-search scoring**: enabled by default via `--incremental`;
  each interval rotation avoids a full objective recomputation. Use
  `--no-incremental` for the original full-recompute path. Both paths produce
  the same objective and convention outputs, though tied optimal orders need not
  be identical.
- **Mixing DP**: prefix membership tests use incrementally maintained sets
  without changing summation order.
- **Optional resumption**: `--checkpoint` applies to the local-search stage;
  `--ale-cache-dir` caches per-family ALE parsing results as validated JSON.
- **No active tree-topology cache**: `PathCache` in `tree/cache.py` is exported
  for backward compatibility only and is not wired into the ranking hot path.
- Absolute timings depend on the host, Python version, tree size, and
  constraint density. Use `python -m maxtic_next.benchmarks.suite` to measure
  the current machine; do not treat a single benchmark number as a portable
  performance guarantee.

## 10.4 Known limitations

- **Local-search reproducibility**: a wall-clock budget is not portable across
  machines; use the iteration-based stop policy when exact reproducibility is
  needed.
- **Checkpoint scope**: `--checkpoint` covers only the local-search stage. The
  ALE parsing stage uses its own per-family cache (`--ale-cache-dir`).
- **Species-tree preconditions**: the species tree must be rooted, binary, and
  uniquely labelled (unique internal labels and leaf names). Multifurcating
  trees are rejected rather than silently approximated.
- **Adapter weight conventions are not interchangeable**: ALE reports support
  in `[0,1]`; RANGER-DTLx and ARTra may report integer counts when no sample
  count is declared; AleRax reports upstream-preaggregated posterior
  frequencies. `--ale-min-support` has accordingly different semantics across
  tools, and merging sets with incompatible conventions is refused unless
  `--allow-incompatible-merge` is given.
- **Preliminary MCMC**: the optional `--mcmc` sampler does not yet have
  validated convergence diagnostics. Its samples are not posterior samples and
  must not be reported as such.

## 10.5 Reporting terminology

- Local-search output is a **robustness/sensitivity summary over solutions
  visited by the local search**, not a confidence interval or posterior
  distribution.
- Its support set is a deduplicated subset of visited orders, capped by
  `--near-optimal-top-k` (default `50`). Report the effective K from
  `run_metadata["near_optimal_top_k"]` when quoting these frequencies.
- Random-tree p-values are empirical comparisons against `N` sampled legal
  topological orders; always report `N`, the `(k+1)/(n+1)` correction, and the
  fact that the test is not a proof of correctness.

> Prev: [09 · FAQ & troubleshooting](09_faq_troubleshooting.md) | Back: [Manual overview](../README.md)