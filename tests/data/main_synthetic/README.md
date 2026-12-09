# Main synthetic instance

`tree.nwk` and `constraints.tsv` are the main synthetic instance used by the
accompanying study: a random binary tree with 16 leaves (15 internal nodes,
labels 1000–1014) and 90 weighted constraints combining a hidden depth-based
chronology with noise.

The copy here is used by `tests/test_original_py3_equivalence.py` so the
cross-version comparison is self-contained and does not depend on an external
data archive.
