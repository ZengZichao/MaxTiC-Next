# MaxTiC-Next

[![concept DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.23053050.svg)](https://doi.org/10.5281/zenodo.23053050)
[![PyPI](https://img.shields.io/pypi/v/MaxTiC-Next)](https://pypi.org/project/MaxTiC-Next/)
[![License: CeCILL-2.1](https://img.shields.io/badge/License-CeCILL--2.1-blue.svg)](LICENSE)
[![Python](https://img.shields.io/badge/python-3.9%20%E2%80%93%203.14-3776AB?logo=python&logoColor=white)](https://pypi.org/project/MaxTiC-Next/)
[![CI](https://github.com/ZengZichao/MaxTiC-Next/actions/workflows/ci.yml/badge.svg)](https://github.com/ZengZichao/MaxTiC-Next/actions/workflows/ci.yml)

> **Languages:** [English](README.md) · [简体中文](README.zh.md)
>
> **Documentation:** [Documentation hub](docs/README.md) · [Full bilingual manual](docs/manual/README.md)

`MaxTiC-Next` is a Python 3 rewrite and engineering extension of **MaxTiC**
(Eric Tannier, Inria). Given a rooted binary species tree and weighted time
constraints inferred from horizontal gene transfers (HGT), it orders the
species tree's internal nodes to maximize the total weight of satisfied
constraints — equivalently, to minimize the weight of the Feedback Arc Set
(FAS).

The core ranking package has **zero runtime dependencies** (Python standard
library only). Optional extras enable the interactive HTML report or the
development toolchain.

## Key features

- **Faithful core port**: greedy, mixing, and local-search ranking heuristics
  derived from the original algorithm, with documented compatibility
  differences ([chapter 10](docs/manual/en/10_compatibility.md)).
- **Interfaces**: the `maxtic-next` command line and the `maxtic_next` Python
  API.
- **Upstream adapters**: ALE, RANGER-DTLx, ecceTERA, ARTra, and AleRax through
  a plugin registry, with explicit `--from <tool>` selection and `--from-auto`
  format detection.
- **Reporting**: optional interactive HTML report (`jinja2` + `plotly`), with
  a graceful text fallback when report dependencies are absent.
- **Robustness analysis**: local-search robustness/sensitivity summaries,
  random-tree reference distributions, optional preliminary MCMC sampling, and
  cooperative cancellation.
- **Workflow support**: compressed/archived inputs, dry-run preflight, clade
  pruning, checkpoint resumption, incremental scoring, overwrite protection,
  Docker/Singularity definitions, and Snakemake/Nextflow wrappers.

## Installation

Requirements: Python ≥ 3.9 (3.11 recommended). The core package needs no
third-party runtime libraries.

```bash
# From PyPI
pip install MaxTiC-Next
pip install "MaxTiC-Next[report]"   # adds jinja2 + plotly for the HTML report

# From a source checkout
git clone https://github.com/ZengZichao/MaxTiC-Next.git
cd MaxTiC-Next
pip install -e .
pip install -e ".[report]"          # optional HTML report dependencies
```

The console entry point is `maxtic-next` (lowercase). Verify an installation
with:

```bash
maxtic-next --version   # MaxTiC-Next 0.3.1
maxtic-next --help
```

Without installing, run from the repository root with `PYTHONPATH=src python3
-m maxtic_next ...`.

The current release is `0.3.1`; see [CHANGELOG.md](CHANGELOG.md) for release
notes. Archived releases are available through the Zenodo concept DOI
[`10.5281/zenodo.23053050`](https://doi.org/10.5281/zenodo.23053050).

## Quick start

Run the bundled cyanobacterial example:

```bash
maxtic-next examples/minitree.tree examples/Cyano_CUTConstraints.tsv --seed 42
```

Default short-name outputs are written next to the first constraint file:

```text
examples/Cyano_CUTConstraints.tsv.mt.informative.tsv
examples/Cyano_CUTConstraints.tsv.mt.conflicts.tsv
examples/Cyano_CUTConstraints.tsv.mt.partial_order.tsv
examples/Cyano_CUTConstraints.tsv.html                 # unless --no-html
```

Use `-p/--output-prefix` to choose another prefix. Existing output files are
not overwritten by default (exit code `3`); pass `-f/--force` to allow
overwriting. Use `--output-style legacy` to write the original long file names.

Python API example:

```python
from maxtic_next import rank

result = rank(
    "examples/minitree.tree",
    "examples/Cyano_CUTConstraints.tsv",
    seed=42,
)
print(result.best_source, result.similarity_to_input)
```

## Command-line overview

Common options (see the [CLI reference](docs/manual/en/03_cli_reference.md) for
the complete list):

| Option | Purpose | Default |
|--------|---------|---------|
| `--seed INT` | Seed for mixing tie-breaking and local search | `42` |
| `--local-search SECONDS` / `--ls` | Local-search wall-clock budget; `0` disables it | `0` |
| `--local-search-max-iters N` | Local-search iteration cap | `0` |
| `--temperature FLOAT` / `--t` | Metropolis temperature for local search | `0.001` |
| `--min-transfer-distance FLOAT` / `--d` | Keep constraints with `distance > threshold` when a distance column exists | `0` |
| `--threshold-constraints FLOAT` / `--ts` | Drop the lowest-weight constraints up to this cumulative weight fraction | `0.0` |
| `--random-trees N` / `--rd` | Random-order reference sample size for empirical p-values | `0` |
| `--near-optimal-top-k N` | Capacity of the robustness/sensitivity support set | `50` |
| `--from TOOL` | Parse upstream output from `ale`, `ranger`, `eccetera`, `artra`, or `alerax` | — |
| `--from-auto` | Detect the upstream output format automatically | off |
| `--dry-run` | Validate inputs without ranking | off |
| `--no-html` | Disable the interactive HTML report | off |
| `--lang {zh,en}` | Language of the HTML report | `zh` |
| `-o FILE` / `--constraints-out` | In adapter mode, write unified constraints and return without ranking | — |
| `-f` / `--force` | Allow overwriting existing outputs | off |

Notes:

- `--min-transfer-distance` filters only on the **phylogenetic distance**
  column. Constraints without a distance column are always kept; if **all**
  input constraints lack a distance column and `--d > 0`, the run fails with
  exit code `4` (a normal run) or `1` (`--dry-run`) instead of silently doing
  nothing.
- `--min-transfer-distance` never filters by constraint weight.
- For deterministic local search across machines, combine
  `--local-search-stop iterations` with `--local-search-max-iters N`.

Exit codes: `0` success; `1` `--dry-run` error-level findings; `2` invalid
command-line value; `3` output exists without `--force`; `4` runtime or input
precondition error.

## Upstream tool integration

| Tool | CLI value | Specification | Example input |
|------|-----------|---------------|---------------|
| ALE | `ale` | [ale.en.md](docs/adapters/ale.en.md) | `examples/adapters/ale/rec.uml_rec` |
| RANGER-DTLx | `ranger` | [ranger_dtlx.en.md](docs/adapters/ranger_dtlx.en.md) | `examples/adapters/ranger/FAM1.dtl` |
| ecceTERA | `eccetera` | [eccetera.en.md](docs/adapters/eccetera.en.md) | `examples/adapters/eccetera/FAM1.recphyloxml` |
| ARTra | `artra` | [artra.en.md](docs/adapters/artra.en.md) | `examples/adapters/artra/FAM1.txt` |
| AleRax | `alerax` | [alerax.en.md](docs/adapters/alerax.en.md) | `examples/adapters/alerax/run/` |

```bash
maxtic-next examples/minitree.tree examples/adapters/ranger/FAM1.dtl \
    --from ranger --ale-min-family-size 0
maxtic-next examples/minitree.tree examples/adapters/eccetera/FAM1.recphyloxml \
    --from-auto --ale-min-family-size 0
```

Every conversion writes a diagnostic summary to **stderr** and records it in
`result.run_metadata["adapter_diagnostics"]`. `--quiet-adapters` suppresses the
stderr line only. Adapter conventions and edge cases are documented in the
[adapter framework specification](docs/adapters/README.en.md); the
[upstream integration manual](docs/manual/en/06_upstream_integration.md) gives
end-to-end recipes for each tool.

## Documentation

Start at the **[Documentation hub](docs/README.md)**, or use the
**[bilingual manual](docs/manual/README.md)**:

| Topic | English | Chinese |
|-------|---------|---------|
| Overview and concepts | [00 · Overview](docs/manual/en/00_index.md) | [00 · 总览](docs/manual/zh/00_index.md) |
| Installation | [01 · Installation](docs/manual/en/01_installation.md) | [01 · 安装](docs/manual/zh/01_installation.md) |
| Quickstart | [02 · Quickstart](docs/manual/en/02_quickstart.md) | [02 · 快速开始](docs/manual/zh/02_quickstart.md) |
| CLI reference | [03 · CLI reference](docs/manual/en/03_cli_reference.md) | [03 · 命令行参考](docs/manual/zh/03_cli_reference.md) |
| Python API | [04 · Python API](docs/manual/en/04_python_api.md) | [04 · Python API](docs/manual/zh/04_python_api.md) |
| I/O formats | [05 · Input/output](docs/manual/en/05_io_formats.md) | [05 · 输入输出格式](docs/manual/zh/05_io_formats.md) |
| Upstream integration | [06 · Upstream integration](docs/manual/en/06_upstream_integration.md) | [06 · 上游软件配套方案](docs/manual/zh/06_upstream_integration.md) |
| Workflows & deployment | [07 · Workflows](docs/manual/en/07_workflows_deployment.md) | [07 · 流程封装与部署](docs/manual/zh/07_workflows_deployment.md) |
| Advanced features | [08 · Advanced features](docs/manual/en/08_advanced_features.md) | [08 · 进阶功能](docs/manual/zh/08_advanced_features.md) |
| FAQ & troubleshooting | [09 · FAQ](docs/manual/en/09_faq_troubleshooting.md) | [09 · 常见问题与排错](docs/manual/zh/09_faq_troubleshooting.md) |
| Compatibility & limits | [10 · Compatibility](docs/manual/en/10_compatibility.md) | [10 · 兼容性与限制](docs/manual/zh/10_compatibility.md) |

Adapter specifications: [English framework](docs/adapters/README.en.md) ·
[中文框架](docs/adapters/README.md) · per-tool pages under `docs/adapters/`.
Adapter sample data: [examples/adapters/README.en.md](examples/adapters/README.en.md).
Release history: [CHANGELOG.md](CHANGELOG.md).

## Verification and compatibility

MaxTiC-Next is validated against an independent reference implementation and
against a Python 3 translation of the original control flow. The default
ranking path (`--local-search 0`) is deterministic under a fixed seed, parser,
and Python version; local search with a wall-clock budget requires an iteration
cap for cross-machine reproducibility. Deliberate differences from the original
MaxTiC conventions, performance notes, and known limitations are documented in
[chapter 10](docs/manual/en/10_compatibility.md).

```bash
python -m pytest tests/ -q
```

## Graphical front end

The desktop application **MaxTiC-Next Studio** (PySide6, Chinese/English UI,
light/dark themes) is maintained in a separate repository:
[`ZengZichao/MaxTiC-Next-Studio`](https://github.com/ZengZichao/MaxTiC-Next-Studio).
It calls this package's `maxtic_next.api.rank` API; this repository contains no
GUI code or GUI dependencies. See the Studio repository for installation,
packaging, and usage documentation.

## Citation, license, and contributing

- **Citation**: use [CITATION.cff](CITATION.cff) or the Zenodo concept DOI
  [`10.5281/zenodo.23053050`](https://doi.org/10.5281/zenodo.23053050). Please
  also cite the original MaxTiC publication
  ([`10.1101/127548`](https://doi.org/10.1101/127548)).
- **License**: CeCILL 2.1, retaining the original author credit to Eric
  Tannier; see [LICENSE](LICENSE).
- **Contributing**: development setup, tests, style checks, and release
  conventions are described in [CONTRIBUTING.md](CONTRIBUTING.md).
- **Security**: vulnerability reporting and supported versions are described
  in [SECURITY.md](SECURITY.md).