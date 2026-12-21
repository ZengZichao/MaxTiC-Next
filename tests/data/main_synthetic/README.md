# Main synthetic instance

`tree.nwk` and `constraints.tsv` are the main synthetic benchmark instance: a random
binary tree with 16 leaves (15 internal nodes, labels 1000–1014) and 90 weighted
constraints combining a hidden depth-based chronology with noise.

This copy is used by `tests/test_original_py3_equivalence.py` and related validation
analyses so cross-version comparisons are self-contained and do not depend on an external
data archive.