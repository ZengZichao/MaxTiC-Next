# Real ARTra reconciliation report (adapter validation)

- `output.txt`: the reconciliation report distributed with ARTra (Mondal et al.).
- `species.nwk`: the species tree, taken from the first line of ARTra's
  `input.newick` for the same run.

The report describes a 100-taxon (199-node) species tree and one gene tree with 13
transfers. It is used by `tests/test_adapter_registry.py` and
`tests/test_adapter_and_export_invariants.py` to validate the ARTra adapter on a
real report.

The report declares `Total number of optimal solutions: 24` but prints only one
reconciliation, so the other 23 optimal solutions were never observed. The adapter
therefore emits the **event count inside the printed solution** (1 per transfer,
`weight_semantics = event_count_in_printed_solution`), not `1/24`. No support can be
established from this file, and the default `min_support=0.05` removes no event: all
13 transfers are kept. The files are redistributed unchanged
for testing under the terms of the original ARTra distribution.
