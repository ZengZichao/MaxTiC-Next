# AleRax Adapter Specification

> 🌐 中文版：[alerax.md](alerax.md)

- **Tool**: AleRax (Bayesian gene tree–species tree reconciliation and scoring), from
  `AleRax-代码`.
- **Adapter**: `maxtic_next.constraints.adapters.alerax` (`AleRaxAdapter` /
  `convert_from_alerax`).
- **Tool name (registry / CLI)**: `alerax` (`--from alerax`).

## 1. Real Output Format (verified against scripts)

Within its output directory, AleRax generates a transfer frequency file for each gene
family: older AleRax releases wrote `reconciliations/summaries/<family>_transfers.txt` (verified
via `AleRax-代码/scripts/extract_families_transfer.py`); in current versions, the
summaries-writing code in `AleOptimizer.cpp` generates `<family>_meanTransfers.txt`. Both
naming schemes are accepted by the adapter (case-insensitive). Each line is:

```
<donor_species> <receptor_species> <frequency>
```

Here `frequency` is the **expected frequency** of the transfer across posterior samples
(a float, typically 0–1 upstream, though it can also be an expected count). Unlike ALE /
RANGER-DTLx's `support = count / denominator` (denominator = the number of samples, i.e.
the tool's declared value), AleRax has already
**pre-aggregated within the family into frequencies**, so the adapter **uses the frequency
directly as the weight** (no longer dividing by a block count).
`weight_semantics = posterior_frequency`.
⚠️ The frequency is **not renormalized** (this package does not normalize it a second
time): summed across families, the same edge key can **exceed 1** (in this repository's
samples, `0.9` on line 1 of `FAM1_transfers.txt` plus `0.4` on line 2 of
`FAM2_transfers.txt` gives `1.3`), in which case the `min_support` threshold **has no
[0,1] support semantics** and is compared as a plain number.

The donor endpoint is taken from the donor column of the table itself
(`donor_endpoint_convention = donor_itself`), which is **one species level away** from
ALE's `parent_of_donor`; when `--from-auto` mixes ALE and AleRax inputs, the groups are
resolved separately and the registry **warns once about the endpoint level and once about
the weight convention** (two separate `registry` notices: differing donor endpoint level
conventions / inconsistent weight conventions), instead of **silently** adding endpoints
from the two species levels onto the same edge — it warns explicitly.

## 2. Input Forms and Automatic Expansion

`inputs` accepts three forms, all uniformly expanded into a list of transfer frequency
files by `expand_alerax_inputs`:

1. The AleRax output **root directory** (`reconciliations/summaries` is appended
   automatically, then globbed);
2. The `reconciliations/summaries` **directory** (globbed directly);
3. Transfer frequency **files** given directly.

Auto-detection (`detect_format`): a directory containing `reconciliations/summaries`, or a
directory that itself contains `*_transfers.txt` / `*_meanTransfers.txt` → `alerax`; a
single file is determined by its suffix, i.e. ending in `_transfers.txt` /
`_meanTransfers.txt` → `alerax` (**case-insensitive**, and compression suffixes such as
`.gz` are stripped first, so `FAM1_meanTransfers.txt.gz` is recognized as well).

## 3. Field Extraction and Semantic Mapping

- Each line `donor receptor frequency` → constraint `(donor, receptor)`, weight =
  frequency;
- Endpoints must be in the species tree label set, otherwise the transfer is dropped;
- Family name = file name minus the transfer-frequency file suffix;
- Across families, frequencies are **summed** per edge key; **no reciprocal subtraction
  by default** (the frequency is already an upstream posterior aggregate and subtracting
  would change the evidence; `reciprocal_subtraction=True` enables it within a family).

## 4. Support / Weight / Distance

- `weight = support = frequency` (no block-count denominator); only
  `frequency > min_support` is kept (default 0.05);
- `distance = distance_from(receptor, donor)`; **self-loop exception**: when
  `donor == receptor`, `distance = None` is written (no distance information) and the
  constraint is not removed by `--min-transfer-distance`.

## 5. Error Handling and Validation

| Situation | Handling |
|-----------|----------|
| Fewer than 3 fields on a line, or a non-numeric frequency | The line is skipped |
| donor / receptor not in the species tree | The transfer is dropped |
| Endpoint-drop observability | Every dropped transfer is **counted by reason** (`dropped_by_label_miss`; numeric-ID resolution runs only on the ecceTERA path, so `numeric_id_resolutions` is always 0 here), a diagnostic summary is printed to stderr when the conversion finishes and the same dictionary is attached to `ConstraintSet.diagnostics`; an endpoint hit rate of **0** raises `LabelMismatchError`, and one below `min_endpoint_hit_rate` (default `0.5`) triggers a warning (`--quiet-adapters` only silences printing; counting and error raising are unaffected) |
| Directory without summaries / no transfer frequency files | **Error** (never silently returns an empty constraint set) |

## 6. Known Limitations

- Transfer frequency files contain no gene tree leaf information, so **no
  `min_family_size` filtering is applied** (AleRax has already aggregated within
  families); the `min_family_size` parameter exists only as a placeholder for interface
  consistency.
- Transfer frequency files are structurally identical to MaxTiC's native
  whitespace-separated constraint format (`donor receptor weight`) — if not passed via
  `--from alerax` and lacking the conventional suffix, they will be parsed as generic
  text constraints (semantically equivalent).
- This section is a summary: the **complete semantics** of the endpoint levels, weight
  conventions and the diagnostics counters are governed by the normative semantic notes
  [README_semantics.md](../../src/maxtic_next/constraints/adapters/README_semantics.md) /
  [README_semantics.en.md](../../src/maxtic_next/constraints/adapters/README_semantics.en.md).

## 7. Usage

```bash
maxtic-next species.tree alerax_run/ --from alerax          # root directory
maxtic-next species.tree run/reconciliations/summaries/ --from alerax
maxtic-next species.tree famA_transfers.txt famB_transfers.txt --from alerax
```

```python
from maxtic_next.constraints.adapters import convert_from_alerax
cset = convert_from_alerax(species_tree, ["alerax_run/"], min_support=0.05)
```

## 8. Samples

`tests/data/alerax_example/run/reconciliations/summaries/FAM{1,2}_transfers.txt` +
`species.tree`. See the regression test `tests/test_alerax_adapter.py`.
