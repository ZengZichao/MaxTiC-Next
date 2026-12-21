# MaxTiC-Next

[![concept DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.23053050.svg)](https://doi.org/10.5281/zenodo.23053050)
[![PyPI](https://img.shields.io/pypi/v/MaxTiC-Next)](https://pypi.org/project/MaxTiC-Next/)
[![License: CeCILL-2.1](https://img.shields.io/badge/License-CeCILL--2.1-blue.svg)](LICENSE)
[![Python](https://img.shields.io/badge/python-3.9%20%E2%80%93%203.14-3776AB?logo=python&logoColor=white)](https://pypi.org/project/MaxTiC-Next/)
[![CI](https://github.com/ZengZichao/MaxTiC-Next/actions/workflows/ci.yml/badge.svg)](https://github.com/ZengZichao/MaxTiC-Next/actions/workflows/ci.yml)

> **语言：** [English](README.md) · [简体中文](README.zh.md)
>
> **文档：** [文档中心](docs/README.md) · [完整中英双语手册](docs/manual/README.md)

`MaxTiC-Next` 是 **MaxTiC**（Eric Tannier, Inria）的 Python 3 重写与工程化扩展。
程序接收一棵有根二叉物种树与由水平基因转移（HGT）推断得到的加权时间约束，
对物种树内部节点进行排序，使满足的约束总权重最大——等价于最小化反馈弧集
（Feedback Arc Set, FAS）权重。

核心排序包**零第三方运行时依赖**（仅使用 Python 标准库）；交互式 HTML 报告和开发
工具链通过可选 extras 安装。

## 主要特性

- **忠实移植核心算法**：继承原版的贪婪、混合与局部搜索三种排序启发式，并明确记录
  与原版的口径差异（见[第 10 章](docs/manual/zh/10_compatibility.md)）。
- **两种接口**：`maxtic-next` 命令行与 `maxtic_next` Python API。
- **五个上游适配器**：通过插件注册表支持 ALE、RANGER-DTLx、ecceTERA、ARTra 与
  AleRax；可用 `--from <tool>` 显式指定，或用 `--from-auto` 自动识别格式。
- **报告**：可选交互式 HTML 报告（依赖 `jinja2` + `plotly`）；缺少报告依赖时自动降级
  为文本模板，不阻塞排序。
- **稳健性与采样**：局部搜索的稳健性/敏感性摘要、随机树参照分布、可选的初步 MCMC
  采样器，以及协作式取消。
- **流程支持**：压缩/归档输入、`--dry-run` 预检、目标类群剪裁、检查点续跑、增量
  打分、输出覆盖保护，以及 Docker/Singularity、Snakemake/Nextflow 封装。

## 安装

环境要求：Python ≥ 3.9（推荐 3.11）。核心包无需任何第三方运行时库。

```bash
# 从 PyPI 安装
pip install MaxTiC-Next
pip install "MaxTiC-Next[report]"   # 附加 jinja2 + plotly，启用 HTML 报告

# 从源码安装
git clone https://github.com/ZengZichao/MaxTiC-Next.git
cd MaxTiC-Next
pip install -e .
pip install -e ".[report]"          # 可选：HTML 报告依赖
```

命令行入口为小写的 `maxtic-next`。安装后可验证：

```bash
maxtic-next --version   # MaxTiC-Next 0.3.1
maxtic-next --help
```

不安装时，也可在仓库根目录通过 `PYTHONPATH=src python3 -m maxtic_next ...` 运行。

当前版本为 `0.3.1`；版本历史见 [CHANGELOG.md](CHANGELOG.md)。历史归档版本可通过
Zenodo concept DOI [`10.5281/zenodo.23053050`](https://doi.org/10.5281/zenodo.23053050)
获取。

## 快速开始

运行仓库自带的蓝细菌示例：

```bash
maxtic-next examples/minitree.tree examples/Cyano_CUTConstraints.tsv --seed 42
```

默认以第一个约束文件的路径为前缀，生成简短命名的输出文件：

```text
examples/Cyano_CUTConstraints.tsv.mt.informative.tsv
examples/Cyano_CUTConstraints.tsv.mt.conflicts.tsv
examples/Cyano_CUTConstraints.tsv.mt.partial_order.tsv
examples/Cyano_CUTConstraints.tsv.html                 # 除非指定 --no-html
```

可用 `-p/--output-prefix` 更换前缀。已有输出文件默认不被覆盖（退出码 `3`）；
如确实需要覆盖，请加 `-f/--force`。使用 `--output-style legacy` 可恢复原版长文件名。

Python API 示例：

```python
from maxtic_next import rank

result = rank(
    "examples/minitree.tree",
    "examples/Cyano_CUTConstraints.tsv",
    seed=42,
)
print(result.best_source, result.similarity_to_input)
```

## 命令行概览

常用参数如下（完整列表见[命令行参考](docs/manual/zh/03_cli_reference.md)）：

| 参数 | 作用 | 默认值 |
|------|------|--------|
| `--seed INT` | 混合平局与局部搜索的随机种子 | `42` |
| `--local-search SECONDS` / `--ls` | 局部搜索墙钟时长；`0` 关闭 | `0` |
| `--local-search-max-iters N` | 局部搜索迭代次数上限 | `0` |
| `--temperature FLOAT` / `--t` | 局部搜索的 Metropolis 温度 | `0.001` |
| `--min-transfer-distance FLOAT` / `--d` | 按 distance 列过滤，保留 `distance > 阈值` 的约束 | `0` |
| `--threshold-constraints FLOAT` / `--ts` | 按累计权重比例删除最低权重约束 | `0.0` |
| `--random-trees N` / `--rd` | 随机序参照分布的样本数（用于经验 p 值） | `0` |
| `--near-optimal-top-k N` | 稳健性/敏感性摘要支持集容量 | `50` |
| `--from TOOL` | 解析上游输出：`ale`、`ranger`、`eccetera`、`artra` 或 `alerax` | — |
| `--from-auto` | 自动识别上游输出格式 | 关 |
| `--dry-run` | 只校验输入，不执行排序 | 关 |
| `--no-html` | 不生成交互式 HTML 报告 | 关 |
| `--lang {zh,en}` | HTML 报告语言 | `zh` |
| `-o FILE` / `--constraints-out` | 适配器模式下写出统一约束文件后提前返回，不排序 | — |
| `-f` / `--force` | 允许覆盖已有输出文件 | 关 |

说明：

- `--min-transfer-distance` **只**按系统发育距离（phylogenetic distance）列过滤，
  绝不用于按约束权重过滤。没有距离列的约束一律保留；若**全部**输入约束都没有
  距离列且 `--d > 0`，正式运行会以退出码 `4` 报错中止（`--dry-run` 退出码 `1`），
  而不是静默忽略该选项。
- 需要跨机器可复现的局部搜索时，请同时指定
  `--local-search-stop iterations` 与 `--local-search-max-iters N`。

退出码：`0` 成功；`1` `--dry-run` 检出 error 级问题；`2` 命令行取值非法；
`3` 输出已存在且未加 `--force`；`4` 运行时或输入前置条件错误。

## 上游工具集成

| 工具 | CLI 取值 | 适配规格 | 示例输入 |
|------|----------|----------|----------|
| ALE | `ale` | [ale.md](docs/adapters/ale.md) | `examples/adapters/ale/rec.uml_rec` |
| RANGER-DTLx | `ranger` | [ranger_dtlx.md](docs/adapters/ranger_dtlx.md) | `examples/adapters/ranger/FAM1.dtl` |
| ecceTERA | `eccetera` | [eccetera.md](docs/adapters/eccetera.md) | `examples/adapters/eccetera/FAM1.recphyloxml` |
| ARTra | `artra` | [artra.md](docs/adapters/artra.md) | `examples/adapters/artra/FAM1.txt` |
| AleRax | `alerax` | [alerax.md](docs/adapters/alerax.md) | `examples/adapters/alerax/run/` |

```bash
maxtic-next examples/minitree.tree examples/adapters/ranger/FAM1.dtl \
    --from ranger --ale-min-family-size 0
maxtic-next examples/minitree.tree examples/adapters/eccetera/FAM1.recphyloxml \
    --from-auto --ale-min-family-size 0
```

每次转换都会向 **stderr** 打印一行诊断摘要，并写入
`result.run_metadata["adapter_diagnostics"]`；`--quiet-adapters` 仅关闭打印，
不影响统计与报错。适配器口径与边界情况见
[适配器框架规格](docs/adapters/README.md)；逐工具端到端配方见
[上游软件配套方案](docs/manual/zh/06_upstream_integration.md)。

## 文档

从 **[文档中心](docs/README.md)** 开始，或直接使用
**[中英双语手册](docs/manual/README.md)**：

| 主题 | 中文 | English |
|------|------|---------|
| 总览与概念 | [00 · 总览](docs/manual/zh/00_index.md) | [00 · Overview](docs/manual/en/00_index.md) |
| 安装 | [01 · 安装](docs/manual/zh/01_installation.md) | [01 · Installation](docs/manual/en/01_installation.md) |
| 快速开始 | [02 · 快速开始](docs/manual/zh/02_quickstart.md) | [02 · Quickstart](docs/manual/en/02_quickstart.md) |
| 命令行参考 | [03 · 命令行参考](docs/manual/zh/03_cli_reference.md) | [03 · CLI reference](docs/manual/en/03_cli_reference.md) |
| Python API | [04 · Python API](docs/manual/zh/04_python_api.md) | [04 · Python API](docs/manual/en/04_python_api.md) |
| 输入输出格式 | [05 · 输入输出格式](docs/manual/zh/05_io_formats.md) | [05 · Input/output](docs/manual/en/05_io_formats.md) |
| 上游工具集成 | [06 · 上游软件配套方案](docs/manual/zh/06_upstream_integration.md) | [06 · Upstream integration](docs/manual/en/06_upstream_integration.md) |
| 流程封装与部署 | [07 · 流程封装与部署](docs/manual/zh/07_workflows_deployment.md) | [07 · Workflows](docs/manual/en/07_workflows_deployment.md) |
| 进阶功能 | [08 · 进阶功能](docs/manual/zh/08_advanced_features.md) | [08 · Advanced features](docs/manual/en/08_advanced_features.md) |
| 常见问题与排错 | [09 · 常见问题与排错](docs/manual/zh/09_faq_troubleshooting.md) | [09 · FAQ](docs/manual/en/09_faq_troubleshooting.md) |
| 兼容性与限制 | [10 · 兼容性与限制](docs/manual/zh/10_compatibility.md) | [10 · Compatibility](docs/manual/en/10_compatibility.md) |

适配器文档：[中文框架](docs/adapters/README.md) ·
[English framework](docs/adapters/README.en.md) · 逐工具文档位于 `docs/adapters/`。
适配器样例说明见 [examples/adapters/README.md](examples/adapters/README.md)。
版本历史见 [CHANGELOG.md](CHANGELOG.md)。

## 验证与兼容性

MaxTiC-Next 通过与独立参考实现及原版控制流的 Python 3 翻译版本进行对照测试。
默认排序路径（`--local-search 0`）在固定种子、解析器和 Python 版本下是确定性的；
使用墙钟预算的局部搜索需配合迭代次数上限才能跨机器复现。与原版 MaxTiC 口径的
有意差异、性能说明与已知限制见[第 10 章](docs/manual/zh/10_compatibility.md)。

```bash
python -m pytest tests/ -q
```

## 图形前端

桌面应用 **MaxTiC-Next Studio**（PySide6，中英双语界面，支持明暗主题）维护在独立
仓库：[`ZengZichao/MaxTiC-Next-Studio`](https://github.com/ZengZichao/MaxTiC-Next-Studio)。
它调用本包的 `maxtic_next.api.rank` API；本仓库不包含 GUI 代码或 GUI 依赖。
Studio 的安装、打包与使用说明请见该仓库文档。

## 引用、许可与贡献

- **引用**：请使用 [CITATION.cff](CITATION.cff) 或 Zenodo concept DOI
  [`10.5281/zenodo.23053050`](https://doi.org/10.5281/zenodo.23053050)，并同时引用
  原始 MaxTiC 文献（[`10.1101/127548`](https://doi.org/10.1101/127548)）。
- **许可**：CeCILL 2.1，保留原作者 Eric Tannier 的署名；详见 [LICENSE](LICENSE)。
- **贡献**：开发环境、测试、代码风格检查与发版约定见 [CONTRIBUTING.md](CONTRIBUTING.md)。
- **安全**：漏洞报告方式与受支持版本见 [SECURITY.md](SECURITY.md)。