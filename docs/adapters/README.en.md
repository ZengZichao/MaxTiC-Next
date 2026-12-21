# MaxTiC-Next Multi-Tool Compatibility Adapter Framework

> 🌐 中文版：[README.md](README.md)

> This directory contains the specification and API documentation of the **unified constraint
> adapter framework**. It converts the outputs of 5 upstream reconciliation / transfer-inference
> tools into MaxTiC-Next's internal constraint model `ConstraintSet`, and provides
> **plug-in style registration** and **auto-detection of output formats**. For the detailed
> adaptation specification of each tool, see the corresponding `<tool>.en.md` (Chinese
> version: `<tool>.md`; the file name follows the tool name, the only exception being
> `--from ranger`, whose specification is `ranger_dtlx.en.md`). For the **complete
> semantic annotations** (donor endpoint levels, weight conventions, observability), which
> prevail over this directory, see
> [README_semantics.en.md](../../src/maxtic_next/constraints/adapters/README_semantics.en.md).
>
> **Citation convention**: the backticked tokens `ARTra-代码`, `ARTra-程序`,
> `RANGER-DTLx-代码`, `AleRax-代码`, `ecceTERA-代码` and the like used throughout this
> directory are **short names for the evidence corpora** — the official source code /
> release package of each upstream tool, consulted line by line while this adapter was
> written (including the cited line numbers). They are short names, **not paths inside this
> repository**: they resolve under no clone layout, so do not try to open them. Anything
> verifiable inside this repository is always given as a real path (`tests/data/…`,
> `examples/adapters/…`, `src/maxtic_next/…`).

## 1. Why an Adapter Framework Is Needed

The MaxTiC core consumes only one abstraction: a set of **weighted directed temporal
constraints** `donor → receptor` ("donor is not later than receptor"). Upstream tools,
however, emit heterogeneous output formats — from NHX-style `.uml_rec` files and
human-readable reconciliation reports, to standard recPhyloXML, and on to pre-aggregated
transfer frequency tables. The adapter framework's job is to map these heterogeneous
outputs, **without losing semantics**, onto the single
`Constraint(donor, receptor, weight, metadata)` abstraction.

Key design principles:

- **Semantic mapping, not regex guesswork**: every adapter is implemented on the basis of
  **verified source code / sample inspection of the tool's real output format**, not on
  guessed formats.
- **Endpoint validity checking**: all donors / receptors must exist in the species tree
  label set (leaf names + internal bootstrap labels); non-matching endpoints are dropped,
  and **incorrect constraints are never silently produced** (ALE follows a different
  convention, see `ale.en.md` §2).
- **Drops must be visible**: every dropped transfer is **counted by reason**; after the
  conversion finishes, a one-line diagnostic summary is printed to **stderr**, and the same
  dictionary is attached to `ConstraintSet.diagnostics` (as
  `result.run_metadata["adapter_diagnostics"]` on the Python API side). An endpoint hit
  rate of **0** raises `LabelMismatchError` directly (except ALE, which has no such
  guard — see §3.4); below `min_endpoint_hit_rate` (default 0.5, not applicable to ALE) a
  warning is emitted. `--quiet-adapters` **only silences printing**;
  counting and error raising are unaffected.
- **Donor endpoint levels must not be mixed**: ALE takes `parent(donor)`
  (`donor_endpoint_convention = "parent_of_donor"`), while RANGER-DTLx / ARTra / ecceTERA /
  AleRax take the **donor itself** (`"donor_itself"`) — the two conventions **differ by one
  species level** for the same event. When `--from-auto` encounters mixed input, it resolves
  each group with its own adapter; if the two groups differ in convention the merge is
  **rejected by default** (`IncompatibleMergeError`), and only an explicit
  `--allow-incompatible-merge` continues and records the conflict in diagnostics.
- **Weight conventions are not commensurable**: `weight_semantics` is one of five values —
  `support_over_printed_solutions` (valid only when every optimal solution was printed and
  counted one by one), `support_over_replicate_blocks` (no declared value, all blocks share
  an identical leaf set, i.e. genuine repeated runs of one family; ALE falls back to the
  number of reconciliation trees parsed from the file when no sample count is declared,
  see `ale.en.md` §3), `event_count_in_printed_solution` (one representative solution printed
  while N optimal solutions are declared → the weight is the event count inside the printed
  solution), `integer_count` (denominator cannot be established), and
  `posterior_frequency` (AleRax pre-aggregates upstream). ALE's `N reconciled` is a true
  sample count and remains `support_over_declared_samples`.
  ⚠️ **Neither "number of reconciliation blocks" nor "declared state-space size" is a sample
  count**: RANGER-DTLx / ARTra print a block header per input **gene tree**, and ARTra even
  prints `Total number of optimal solutions: 24` while outputting only 1 solution. The other
  23 were never observed, so `count/24` is not a support; the adapter emits the **event
  count inside the printed solution** and `min_support` removes no event with count > 0.
- **Reciprocal subtraction is a per-tool choice**: only the ALE path inherits the original
  convention by default; RANGER-DTLx / ARTra / ecceTERA / AleRax keep the upstream
  counts/frequencies (`--reciprocal-subtraction` enables it explicitly,
  `--no-reciprocal-subtraction` disables it for ALE). Diagnostics record whether it ran, the
  number of cancelled edges and the removed weight, with a per-edge audit trail.
- **Unified metadata**: every constraint's `metadata` carries at least the four universal
  keys `family`, `support`, `distance` and `weight_semantics` — `distance` is the species
  tree topological distance used for `--min-transfer-distance` filtering, and
  `weight_semantics` records the weight convention of the constraint (values listed in
  [README_semantics.en.md](../../src/maxtic_next/constraints/adapters/README_semantics.en.md)
  §2). On top of these, RANGER-DTLx / ARTra / ecceTERA / ALE additionally attach
  `sample_denominator` (the sampling denominator; AleRax omits this key because its
  `posterior_frequency` convention has no denominator), and ALE additionally attaches
  `source` (`"rec"`/`"trf"`). **Self-loop exception**: events with
  `donor == receptor` are written with `distance = None` (no distance information) in
  **all five** adapters (RANGER-DTLx / ecceTERA / ARTra / AleRax / ALE), so they pass the
  "constraints without a distance column are always kept" rule and the `to itself`
  statistic is no longer swallowed by `--d`; the text-input path has always behaved this
  way. ALE was the last to be aligned; see the regression test
  `tests/test_ale_selfloop.py`, and [ale.en.md](ale.en.md) plus
  [§3.2.3](../manual/en/03_cli_reference.md) for symptoms and measurements.

## 2. Supported Tools at a Glance

| Tool | Input | Real format (verified source) | Transfer semantics |
|------|-------|-------------------------------|--------------------|
| **ale** | `*.uml_rec` | Sampled reconciliations, NHX `T@donor->receptor` / `D@` (`constraints_from_reconciliations.py`) | `T@` events donor→receptor |
| **ranger** | Reconciliation report text | `m# = LCA[..]: Transfer, Mapping --> D, ..., Recipient --> R` (`DTL-algorithm.h:1840`) | Mapping=donor, Recipient=receptor |
| **eccetera** | recPhyloXML | `branchingOut speciesLocation=D` + child `transferBack destinationSpecies=R` (`DTLGraph.cpp`) | Parent branchingOut=donor, child transferBack=receptor |
| **artra** | `output.txt` | Same shape as RANGER-DTLx, with a `Replacing/Additive Transfer` prefix (`ARTra-程序/output.txt`) | Mapping=donor, Recipient=receptor |
| **alerax** | `reconciliations/summaries/*_transfers.txt` or the output directory | `donor receptor frequency` (`extract_families_transfer.py`) | Each line donor→receptor, frequency as weight |

> RANGER-DTLx and ARTra outputs are **identical in shape** and share the parsing core
> `_recon_report`; therefore `--from ranger` and `--from artra` produce consistent results
> on the same report (ARTra additionally supports filtering by transfer class). **The block
> header is identical too**: upstream actually prints
> `------------ Reconciliation for Gene Tree 1 (rooted) -------------`
> (`DTL-algorithm.h:2170`), and parsing only matches the `Reconciliation for Gene Tree`
> prefix, so both the full upstream header and the abbreviated
> `Reconciliation for Gene Tree 1:` used by the RANGER-DTLx sample are recognized.

## 3. Unified API

### 3.1 Registry dispatch

```python
from maxtic_next.tree.tree import Tree
from maxtic_next.constraints.adapters import registry

species = Tree(); species.read_newick(open("species.tree").readline())

# Explicitly specify the tool
cset = registry.convert("ranger", species, ["FAM1.dtl"], min_family_size=0)

# Auto-detection (by content / extension)
cset = registry.convert_auto(species, ["out.recphyloxml"])

print(registry.REGISTRY.names())      # ['ale', 'alerax', 'artra', 'eccetera', 'ranger']
print(registry.detect_format("run/")) # 'alerax'
```

### 3.2 Convenience functions (per tool)

```python
from maxtic_next.constraints.adapters import (
    convert_from_ale, convert_from_ranger_dtl, convert_from_eccetera,
    convert_from_artra, convert_from_alerax,
)
cset = convert_from_eccetera(species, ["FAM1.recphyloxml"], min_family_size=5)
```

### 3.3 Top-level `api.rank` (end-to-end)

```python
from maxtic_next import api
# Rank directly from upstream tool output (one step)
api.rank("species.tree", ["FAM1.dtl"], from_tool="ranger")
# Two-stage: only generate the unified constraint file (for reuse by Snakemake/Nextflow), no ranking
api.rank("species.tree", ["run/"], from_tool="alerax", constraints_out="constraints.tsv")
```

### 3.4 Common parameters

| Parameter | Meaning | Default | Applies to |
|-----------|---------|---------|------------|
| `min_support` | Minimum support / frequency threshold within a single family; keeps `> min_support` | 0.05 | all |
| `min_family_size` | Minimum gene family size (leaf count); families with `<=` the threshold are skipped; for RANGER-DTLx / ARTra / ecceTERA the filter is **skipped with a warning when the family size cannot be probed** (instead of wiping out all transfers) | 5 | ale/ranger/eccetera/artra (not applicable to alerax) |
| `cache_dir` | File-level cache directory (resumable): validated JSON for ALE (malformed entries are cache misses); local pickle for ranger/eccetera/artra | None | ale/ranger/eccetera/artra |
| `parallel` | `"process"` (process pool, bypasses the GIL) / `"thread"` | `"process"` | all |
| `max_workers` | Number of parallel workers | auto | all |
| `output_path` | Write out unified constraints (`family,donor,receptor,weight,distance`) | None | all |
| `source` | ALE constraint source `"rec"`/`"trf"` | **`"trf"`** (`DEFAULT_SOURCE`; the convention of ALE's official MaxTiC integration.) | ale |
| `transfer_kind` | ARTra transfer class `"all"`/`"replacing"`/`"additive"` | `"all"` | artra |
| `min_endpoint_hit_rate` | Endpoint hit-rate warning threshold; a hit rate of 0 raises an error directly (`<= 0` disables warnings) | `0.5` | ranger/eccetera/artra/alerax (**not applicable to ale**: `convert_from_ale` has no such parameter and a 0 hit rate raises nothing, it only prints an error-level notice; passed through the registry / CLI it is dropped and recorded in `adapter_params_not_applicable`) |
| `quiet` | Do not print the stderr diagnostic summary (counting and error raising are unaffected) | `False` | all |

## 4. Command Line

```bash
# Explicit tool
maxtic-next species.tree FAM1.dtl        --from ranger
maxtic-next species.tree out.recphyloxml --from eccetera
maxtic-next species.tree out.txt         --from artra --artra-transfer-kind replacing
maxtic-next species.tree alerax_run/     --from alerax
maxtic-next species.tree rec1.uml_rec rec2.uml_rec --from ale   # equivalent to --from-ale

# Auto-detection
maxtic-next species.tree some_output      --from-auto

# Two-stage: only produce constraints (for pipelines)
maxtic-next species.tree FAM1.dtl --from ranger -o constraints.tsv
```

`--ale-min-support` / `--ale-min-family-size` / `--ale-cache-dir` / `--ale-parallel` apply
to all reconciliation adapters (the historical `--ale-` prefix is kept for backward
compatibility).

## 5. Auto-Detection Rules

`detect_format(path)` order (from most specific to most permissive):

1. **Directory**: contains `reconciliations/summaries` or `*_transfers.txt` /
   `*_meanTransfers.txt` → `alerax`;
2. **Extension** (compression suffixes are stripped first, so `x.uml_rec.gz` is still
   detected as ale): `.uml_rec` → ale;
   `_transfers.txt` / `_meanTransfers.txt` → alerax (both case-insensitive);
   `.recphyloxml` → eccetera;
3. **Content sniffing** (on **decompressed** text, scanned in chunks of 65,536
   **characters** up to 4,194,304 characters in total, keeping the last 64 characters of
   the previous chunk as overlap; these upstream outputs are ASCII, so character counts
   equal byte counts): contains `<recPhylo` / `<recGeneTree` / `recPhyloXML` → eccetera;
   contains `T@` and `reconciled`/`D@` → ale; contains `Recipient` and `-->` plus
   `Replacing/Additive Transfer` → artra; contains only `Recipient` and `-->` → ranger;
4. No match → `None` (treated as generic text constraints and parsed by the native path).

`detect_formats(paths)`: **the function itself** requires all paths to resolve to the
**same** tool, otherwise it raises `MixedFormatError` (a `ValueError` subclass carrying
`groups`) — i.e. when going through `detect_formats` or `registry.convert_auto` (default
`allow_mixed=False`), mixed input requires an explicit `--from <tool>`. `api.rank` /
`--from-auto`, in contrast, groups the paths by detected tool and resolves each group with
its own adapter. If the groups differ in donor endpoint level or weight convention, the merge
is **rejected by default** (`IncompatibleMergeError`); only an explicit
`--allow-incompatible-merge` continues and records the conflict in diagnostics.

## 6. Extension: Registering a Custom Adapter

```python
from maxtic_next.constraints.adapters.registry import REGISTRY, AdapterEntry

def convert_mytool(species_tree, inputs, **kwargs):
    ...  # returns a ConstraintSet
    return cset

REGISTRY.register(AdapterEntry(
    "mytool", convert_mytool, "我的调和工具", "*.myrec 文件"))
```

Note: the `description` / `input_desc` literals in the example are Chinese, exactly as in
the built-in registrations of `registry` (they are not translated; they read "my
reconciliation tool" and "*.myrec files"). The content-sniffing
rules for auto-detection are built into `detect_format`; if a custom tool needs
auto-detection, decide in the application layer first and then dispatch explicitly with
`registry.convert("mytool", ...)`.

## 7. Known Limitations (General)

- **Internal node label alignment**: constraint endpoints must match the species tree
  labels that the user passes into MaxTiC. ecceTERA labels internal species nodes with its
  own numeric IDs (see `docs/adapters/eccetera.en.md`): the adapter first **resolves**
  purely numeric IDs back to species-tree labels using ecceTERA's bottom-up, level-by-level
  numbering (counted in `numeric_id_resolutions`, with a warning), and only endpoints that
  still fail to resolve are filtered out by `valid_labels` — this is **conservatively
  correct** (no false constraints are produced), but may reduce recall.
- **Family size estimation**: the family size in reconciliation reports / recPhyloXML is
  estimated from leaf event counts, not the exact gene tree leaf count; when the probe
  fails (no leaf information at all) the `min_family_size` filter is **skipped** with a
  warning.
- **Cache trust**: the ALE file-level cache is structurally validated JSON and only reads
  local files created by the current run inside `cache_dir`; malformed or misshapen entries
  are treated as cache misses. The ranger/eccetera/artra caches remain local pickle files and
  should likewise point only at trusted directories.
