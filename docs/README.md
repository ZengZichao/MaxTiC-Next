# MaxTiC-Next Documentation / 文档中心

> **Languages / 语言**: [English](#english) · [简体中文](#简体中文)
>
> **Project / 项目主页**: [README.md](../README.md) · [README.zh.md](../README.zh.md)

This directory is the entry point for MaxTiC-Next's user documentation. The
documentation covers installation, command-line and Python usage, input/output
formats, upstream tool adapters, workflow deployment, troubleshooting, and
compatibility notes for the software.

本目录是 MaxTiC-Next 用户文档的总入口，涵盖安装、命令行与 Python 用法、输入输出
格式、上游工具适配、流程部署、故障排查以及软件兼容性说明。

---

## English

### Start here

- **Bilingual manual**: [manual/README.md](manual/README.md)
- **Quickstart**: [manual/en/02_quickstart.md](manual/en/02_quickstart.md)
- **CLI reference**: [manual/en/03_cli_reference.md](manual/en/03_cli_reference.md)
- **Python API**: [manual/en/04_python_api.md](manual/en/04_python_api.md)
- **Input/output formats**: [manual/en/05_io_formats.md](manual/en/05_io_formats.md)
- **Upstream integration**: [manual/en/06_upstream_integration.md](manual/en/06_upstream_integration.md)
- **Workflows & deployment**: [manual/en/07_workflows_deployment.md](manual/en/07_workflows_deployment.md)
- **Compatibility, performance & limitations**: [manual/en/10_compatibility.md](manual/en/10_compatibility.md)

### Reference and supporting material

- **Adapter framework specification**: [adapters/README.en.md](adapters/README.en.md)
- **Adapter samples**: [../examples/adapters/README.en.md](../examples/adapters/README.en.md)
- **Release history**: [../CHANGELOG.md](../CHANGELOG.md)
- **Contributing**: [../CONTRIBUTING.md](../CONTRIBUTING.md)
- **Security policy**: [../SECURITY.md](../SECURITY.md)
- **Citation metadata**: [../CITATION.cff](../CITATION.cff)

### Recommended reading paths

- **New user**: 01 Installation → 02 Quickstart → 03 CLI reference → 05 I/O formats
- **Python integration**: 04 Python API → 07 Workflows & deployment
- **Upstream tools**: 05 I/O formats → 06 Upstream integration → adapter pages
- **Uncertainty and advanced options**: 08 Advanced features → 09 FAQ
- **Compatibility and limits**: 10 Compatibility, performance & limitations

### Documentation conventions

- Commands assume the **repository root** as the current working directory.
- Placeholders are written as `<name>` (or `TOOL` in option tables).
- The current software version is `0.3.1`; see the package metadata and
  [../CHANGELOG.md](../CHANGELOG.md) for release-specific details.
- English and Chinese manual chapters are maintained in parallel under
  `manual/en/` and `manual/zh/`. When updating a page, update its counterpart
  and shared navigation links in the same change.

---

## 简体中文

### 从这里开始

- **中英双语手册**：[manual/README.md](manual/README.md)
- **快速开始**：[manual/zh/02_quickstart.md](manual/zh/02_quickstart.md)
- **命令行参考**：[manual/zh/03_cli_reference.md](manual/zh/03_cli_reference.md)
- **Python API**：[manual/zh/04_python_api.md](manual/zh/04_python_api.md)
- **输入输出格式**：[manual/zh/05_io_formats.md](manual/zh/05_io_formats.md)
- **上游软件配套方案**：[manual/zh/06_upstream_integration.md](manual/zh/06_upstream_integration.md)
- **流程封装与部署**：[manual/zh/07_workflows_deployment.md](manual/zh/07_workflows_deployment.md)
- **兼容性、性能与限制**：[manual/zh/10_compatibility.md](manual/zh/10_compatibility.md)

### 参考与补充材料

- **适配器框架规格**：[adapters/README.md](adapters/README.md)
- **适配器样例**：[../examples/adapters/README.md](../examples/adapters/README.md)
- **版本历史**：[../CHANGELOG.md](../CHANGELOG.md)
- **贡献指南**：[../CONTRIBUTING.md](../CONTRIBUTING.md)
- **安全策略**：[../SECURITY.md](../SECURITY.md)
- **引用元数据**：[../CITATION.cff](../CITATION.cff)

### 推荐阅读路径

- **新用户**：01 安装 → 02 快速开始 → 03 命令行参考 → 05 输入输出格式
- **Python 集成**：04 Python API → 07 流程封装与部署
- **上游工具**：05 输入输出格式 → 06 上游软件配套方案 → 各工具适配页
- **不确定性与进阶选项**：08 进阶功能 → 09 常见问题与排错
- **兼容性与限制**：10 兼容性、性能与限制

### 文档约定

- 所有命令均默认当前工作目录为**仓库根目录**。
- 占位符写作 `<名称>`（选项表中采用 `TOOL` 等写法）。
- 当前软件版本为 `0.3.1`；具体版本变更见
  [../CHANGELOG.md](../CHANGELOG.md)。
- 手册中英文章节分别维护在 `manual/en/` 与 `manual/zh/` 下；修改页面时请同步更新
  对应语言版本及共享导航链接。