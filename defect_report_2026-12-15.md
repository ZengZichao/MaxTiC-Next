# MaxTiC-Next 缺陷排查报告

- 仓库：`/workspace/MaxTiC-Next-zu35kj7z`（MaxTiC-Next v0.3.0，Python 3.13.5）
- 范围：核心仓（不含 MaxTiC-Next-Studio）
- 方式：现有测试 + 覆盖率地板 + 等价性对照 + 仓库外探索性脚本（`/tmp/probe/`），**未修改仓库任何文件、测试与对照数据**
- 报告日期：2026-12-15

## 0. 基线（排查前）

| 项目 | 结果 |
| --- | --- |
| `pytest`（纯净 venv，仅 pytest/coverage） | 517 passed, 7 skipped（6 个因缺 `jinja2`/`numpy`，1 个因无 `python2`） |
| `pytest`（装 `jinja2`+`numpy`+`plotly` 后） | 523 passed, 1 skipped |
| `tools/coverage_check.py` | OK core 86.6% / 地板 85%（5805 语句） |
| 与原版（`tests/data/original_maxitc/MaxTiC.py` 2to3 版）随机差分 20 例 | 三张输出表 + input/greedy/mixing 三个目标值 **全部逐字节一致**（原版自身在 10 组输入上 `ZeroDivisionError`，本仓已修） |
| `git status --porcelain` | 空（排查过程未改动仓库） |

**结论：现有测试与门禁全绿；下述缺陷全部来自用例覆盖之外的边界/异常/组合路径。**

---

## 1. 缺陷清单（均已实际运行复现）

| 编号 | 标题 | 严重程度 | 复现 |
| --- | --- | --- | --- |
| BUG-01 | 输入路径不存在/是目录、输出前缀不可写时抛裸 traceback，退出码 1（契约应为 4） | 高 | 100% |
| BUG-02 | Newick 以 `[&R]`/`[&U]` 开头时被静默误解析出"幽灵根叶"，dry-run 判通过、运行报 `错误：-1` | 高 | 100% |
| BUG-03 | 无内部节点的物种树（`A;` / `();`）报 `错误：-1`；dry-run 只给 warning 并 exit 0 | 中高 | 100% |
| BUG-04 | AleRax 输出归档（`.tar.gz` 内含 `run/reconciliations/summaries/`）无法作为输入 | 中高 | 100% |
| BUG-05 | `--from alerax <目录> --dry-run` 误报致命错误（`IsADirectoryError`），正式运行却正常 | 中 | 100% |
| BUG-06 | `-o/--constraints-out` 静默覆盖已存在文件，绕过 `--force`/退出码 3 | 中 | 100% |
| BUG-07 | 同一输入下 `--min-transfer-distance` 被忽略：dry-run exit 1，正式运行 exit 0 且 stdout 打 `ERROR:` | 中 | 100% |
| BUG-08 | `--random-trees` 分布文件在覆盖守卫前写出：退出码 3 的失败运行仍新建产物 | 低中 | 100% |
| BUG-09 | `--target-clade` 传入叶子标签时静默产出空约束集 | 低 | 100% |
| BUG-10 | `--target-clade-ancestor-map` 单独给出时静默无效 | 低 | 100% |
| BUG-11 | 错误信息出现多余引号（`错误："--target-clade …"`，`KeyError.__str__` 引入） | 低 | 100% |
| BUG-12 | ALE 文件级缓存用 `pickle.load`（`--ale-cache-dir`），与仓库"检查点禁用 pickle"的安全口径自相矛盾 | 低（安全） | 100%（静态+运行） |
| BUG-13 | `--from-ale` 与 `--from <其它工具>` 同时给出时静默由 `--from` 获胜 | 低 | 100% |
| BUG-14 | Newick 中紧跟在 `(` 后的 TAB 被当作叶名，报"右括号多于左括号" | 低 | 100% |

---

### BUG-01 输入路径异常未映射到退出码 4（裸 traceback）

- **严重程度**：高（违反 CLI 自述的退出码契约；用户看到的是 Python 栈而非可操作信息）
- **涉及文件/函数**
  - [cli.py](file:///workspace/MaxTiC-Next-zu35kj7z/src/maxtic_next/cli.py#L627-L632)：`main()` 只捕获 `FileExistsError` / `(ValueError, KeyError, RecursionError)`
  - [compression.py](file:///workspace/MaxTiC-Next-zu35kj7z/src/maxtic_next/io/compression.py#L319-L330)：`_reader()` 直接 `open()`
  - [output.py](file:///workspace/MaxTiC-Next-zu35kj7z/src/maxtic_next/io/output.py#L57-L67)：`_ensure_parent_dir()` 抛 `OSError`
- **复现步骤 / 最小输入**
  ```bash
  export PYTHONPATH=src
  python -m maxtic_next missing.tree cons.tsv --no-html -p out1     # 物种树不存在
  python -m maxtic_next tree.nwk /some/directory --no-html -p out2   # 约束是目录
  python -m maxtic_next tree.nwk cons.tsv --no-html -p /proc/nope/x  # 输出前缀不可写
  ```
- **期望结果**：`错误：<可操作说明>` 写入 stderr，退出码 **4**（`--help-en` 与 `main()` docstring 均声明 `4 = runtime error`）
- **实际结果**：未捕获异常 traceback，退出码 **1**
  ```
  Traceback (most recent call last):
    ...
  FileNotFoundError: [Errno 2] No such file or directory: 'missing.tree'
  exit=1
  ```
  ```
  IsADirectoryError: [Errno 21] Is a directory: '/tmp/cli-xxxx'
  exit=1
  ```
  ```
  OSError: 无法创建输出目录 '/proc/nope'（输出前缀 '/proc/nope/x.mt.informative.tsv'）…
  exit=1
  ```
- **是否确认可复现**：是（3/3 场景稳定复现）

---

### BUG-02 Newick `[&R]` / `[&U]` 前缀被静默误解析（幽灵根叶 + dry-run 假通过）

- **严重程度**：高（`[&R]`/`[&U]` 是常见 Newick 注释：BEAST/FigTree/RAxML 等工具会写；当前实现既不支持也不拒绝）
- **涉及文件/函数**
  - [tree.py](file:///workspace/MaxTiC-Next-zu35kj7z/src/maxtic_next/tree/tree.py#L90-L303)：`Tree.read_newick()` —— 顶层 `[` 落入"叶子名"分支，生成 `name=""`、无子节点、`parent=-1` 的节点（id=1），随后 `get_root()` 从最小 id 回溯即返回该幽灵节点
  - [dry_run.py](file:///workspace/MaxTiC-Next-zu35kj7z/src/maxtic_next/dry_run.py#L34-L65)：`_check_species_tree()` 未检测"根是叶子"
  - [ranker.py](file:///workspace/MaxTiC-Next-zu35kj7z/src/maxtic_next/ranking/ranker.py#L795-L810)：叶子分支 `tree.get_bootstrap(tree.get_parent(n))` → `get_bootstrap(-1)` → `KeyError: -1`
- **复现步骤 / 最小输入**
  ```bash
  printf '[&R] ((((A:1,B:1)1:1,C:1)2:1,D:1)3:1,E:1)4;\n' > t.tree
  printf '4 1 5\n3 2 4\n'                     > c.tsv
  python -m maxtic_next t.tree c.tsv --dry-run              # exit 0
  python -m maxtic_next t.tree c.tsv --no-html -p o         # exit 4
  ```
  解析结果实测：
  ```
  root id: 1  is_leaf(root): True  name: ''
  internal labels: ['4', '3', '2', '1']
  leaves: ['']            # A..E 全部不可见
  ```
- **期望结果**：把 `[&R]`/`[&U]`（以及任意顶层 `[...]` 注释）当作注释跳过，或给出明确错误"不支持顶层 Newick 注释"
- **实际结果**
  - `--dry-run`：`未发现任何问题。结论：通过 （error 0, warning 0）`，退出码 **0**（假通过）
  - 正式运行：`错误：-1`，退出码 4（`KeyError: -1` 无上下文泄漏到用户）
  - 若约束端点为叶子（如 `A B 1`）：`错误：约束端点不在物种树中…`——把解析缺陷误报成"约束标签写错"，误导方向
- **是否确认可复现**：是

---

### BUG-03 无内部节点的物种树 → `错误：-1`，且 dry-run 只给 warning

- **严重程度**：中高（错误信息不可诊断；两阶段预检与实际运行结论相反）
- **涉及文件/函数**
  - [ranker.py](file:///workspace/MaxTiC-Next-zu35kj7z/src/maxtic_next/ranking/ranker.py#L807-L810)（与 BUG-02 同一行：根为叶子时父节点为 -1）
  - [dry_run.py](file:///workspace/MaxTiC-Next-zu35kj7z/src/maxtic_next/dry_run.py#L50-L51)：`if not internal:` 记为 **warning**
- **复现步骤 / 最小输入**
  ```bash
  printf 'A;\n' > leaf.tree ; : > none.tsv
  python -m maxtic_next leaf.tree none.tsv --no-html -p sl1     # 错误：-1 , exit 4
  python -m maxtic_next leaf.tree none.tsv --dry-run            # exit 0
  printf '();\n' > ep.tree
  python -m maxtic_next ep.tree none.tsv --no-html -p ep1       # 错误：-1 , exit 4
  ```
- **期望结果**：明确报错（如"物种树不含内部节点，无法排序"）并退出码 4；dry-run 应判为 error
- **实际结果**：`错误：-1`；dry-run 输出 `[warning] 物种树没有内部节点，排序无意义。结论：通过（error 0, warning 1）`
- **是否确认可复现**：是

---

### BUG-04 AleRax 输出归档（含顶层目录）无法直接作为输入

- **严重程度**：中高（`api.py` 注释与手册都承诺"AleRax 输出树归档可直接喂入"；实际只有成员位于归档顶层时才成立）
- **涉及文件/函数**
  - [compression.py](file:///workspace/MaxTiC-Next-zu35kj7z/src/maxtic_next/io/compression.py#L364-L412)：`expand_archive_inputs()` —— 命中 `reconciliations/summaries` 时返回**解包根目录** `root`，而真实 summaries 位于 `root/<顶层目录>/reconciliations/summaries`
  - [alerax.py](file:///workspace/MaxTiC-Next-zu35kj7z/src/maxtic_next/constraints/adapters/alerax.py#L96-L135)：`expand_alerax_inputs()` 只在 `<dir>/reconciliations/summaries` 或 `<dir>` 自身 glob，不下钻
  - [registry.py](file:///workspace/MaxTiC-Next-zu35kj7z/src/maxtic_next/constraints/adapters/registry.py#L330-L341)：`detect_format()` 目录判定同样只看一层
- **复现步骤 / 最小输入**
  ```bash
  tar czf alerax.tar.gz -C tests/data/alerax_example run     # 成员：run/reconciliations/summaries/FAM1_transfers.txt
  python -m maxtic_next tests/data/alerax_example/species.tree alerax.tar.gz --from alerax --no-html -p ar4
  python -m maxtic_next tests/data/alerax_example/species.tree alerax.tar.gz --from auto  --no-html -p ar3
  ```
- **期望结果**：与手工解包后指向 `run/` 等价（exit 0，4 条约束）
- **实际结果**
  ```
  NOTE: 输入 alerax.tar.gz 是 tar 归档，已自动展开为 1 项输入（解包于 /tmp/maxtic-input-archive-xxxx/alerax）
  错误：未在输入中找到任何 AleRax 转移频率文件（*_transfers.txt / *_meanTransfers.txt）：['/tmp/maxtic-input-archive-xxxx/alerax']
  ```
  `--from auto`：`错误：以下输入无法识别为任何受支持的上游格式：[…/alerax]`
  对照：`--from alerax unpack/run` → exit 0；`tar czf flat.tar.gz -C run .`（成员在顶层）→ exit 0
- **是否确认可复现**：是

---

### BUG-05 `--from alerax <目录> --dry-run` 误判为致命错误

- **严重程度**：中（两阶段流程（Snakemake/Nextflow）第一阶段被挡死，而正式运行完全正常）
- **涉及文件/函数**
  - [dry_run.py](file:///workspace/MaxTiC-Next-zu35kj7z/src/maxtic_next/dry_run.py#L170-L189)：`_check_ale_files()` 对每个输入 `open_text()`，目录 → `IsADirectoryError`
  - [api.py](file:///workspace/MaxTiC-Next-zu35kj7z/src/maxtic_next/api.py#L300-L376)：`dry_run` 分支随后又真实调用注册表解析（这次成功）
- **复现步骤 / 最小输入**
  ```bash
  python -m maxtic_next tests/data/alerax_example/species.tree tests/data/alerax_example/run --from alerax --dry-run
  python -m maxtic_next tests/data/alerax_example/species.tree tests/data/alerax_example/run --from alerax --no-html -p ar1
  ```
- **期望结果**：dry-run 通过（exit 0），因为 AleRax 适配器**约定**可以接受目录
- **实际结果**
  ```
  [error] 上游输出文件（.uml_rec 等）…/run 读取失败：[Errno 21] Is a directory: '…/run'
  结论：存在致命问题，已中止 （error 1, warning 0）      exit=1
  ```
  同一命令去掉 `--dry-run`：exit 0，正常产出（stderr 摘要 `文件=2 块=2 转移=4 保留=4`）
- **是否确认可复现**：是

---

### BUG-06 `-o/--constraints-out` 静默覆盖既有文件

- **严重程度**：中（该仓把"不静默覆盖"当作硬契约：三件套与 HTML 都要求 `--force`，否则退出码 3）
- **涉及文件/函数**
  - [api.py](file:///workspace/MaxTiC-Next-zu35kj7z/src/maxtic_next/api.py#L421-L433)：`constraints_out` 分支只打印回执，未走覆盖守卫
  - 对比 [output.py](file:///workspace/MaxTiC-Next-zu35kj7z/src/maxtic_next/io/output.py#L70-L84)：`_ensure_not_overwritten()` 只被三件套/HTML/aux 使用
- **复现步骤 / 最小输入**
  ```bash
  printf 'MARKER\n' > keep.tsv
  python -m maxtic_next tests/data/ranger_dtl_example/species.tree \
      tests/data/ranger_dtl_example/FAM1.dtl --from ranger -o keep.tsv
  head -1 keep.tsv
  ```
- **期望结果**：拒绝覆盖并 exit 3，或至少要求 `--force`（与 `-p` 前缀产物一致）
- **实际结果**：`[约束生成] ranger 约束已写出至：keep.tsv`，exit 0，`MARKER` 被静默替换为 `#family,donor,receptor,weight,distance`
- **是否确认可复现**：是

---

### BUG-07 `--min-transfer-distance` 被忽略：两条路径结论相反，且 stdout 打 `ERROR:` 却 exit 0

- **严重程度**：中（同一判据在 dry-run 与正式运行间不一致；下游若解析 stdout 会看到 ERROR 但退出码为 0）
- **涉及文件/函数**
  - [ranker.py](file:///workspace/MaxTiC-Next-zu35kj7z/src/maxtic_next/ranking/ranker.py#L747-L761)：只把问题追加到 `warnings`（随摘要打印），不影响退出码
  - [dry_run.py](file:///workspace/MaxTiC-Next-zu35kj7z/src/maxtic_next/dry_run.py#L158-L167)：同一情形记为 **error**
  - [cli.py](file:///workspace/MaxTiC-Next-zu35kj7z/src/maxtic_next/cli.py#L634-L641)：退出码只取 `dry_run_ok`
- **复现步骤 / 最小输入**
  ```bash
  printf '4 1 5\n3 2 4\n' > c2.tsv                 # 无 distance 列
  printf '((((A:1,B:1)1:1,C:1)2:1,D:1)3:1,E:1)4;\n' > n2.tree
  python -m maxtic_next n2.tree c2.tsv --dry-run --d 3                  # exit 1
  python -m maxtic_next n2.tree c2.tsv --no-html -p dd1 --d 3           # exit 0
  ```
- **期望结果**：同一"error 级"判据在两条路径一致（要么都 exit 1，要么都降级为 warning 且不打 `ERROR:`）
- **实际结果**：dry-run exit 1；正式运行 exit 0，stdout 含
  `ERROR: --min-transfer-distance=3.0 被忽略（2/2 条约束不含 phylogenetic distance 列…）`
- **是否确认可复现**：是

---

### BUG-08 `--random-trees` 分布文件不在三件套事务内：失败运行仍留新产物

- **严重程度**：低中（违反"一次失败运行不产生任何产物"的一致性；用户看到 exit 3 却多了一个新文件）
- **涉及文件/函数**
  - [ranker.py](file:///workspace/MaxTiC-Next-zu35kj7z/src/maxtic_next/ranking/ranker.py#L1108-L1132)：第 16.6 步先 `write_aux_file(...)`
  - [ranker.py](file:///workspace/MaxTiC-Next-zu35kj7z/src/maxtic_next/ranking/ranker.py#L1312-L1320)：第 19 步才写三件套（事务）
- **复现步骤 / 最小输入**
  ```bash
  python -m maxtic_next n2.tree c2.tsv -p pf_2 --random-trees 3 --no-html   # 4 个产物
  rm pf_2.mt.random_dist.tsv                                               # 只删第 4 个
  python -m maxtic_next n2.tree c2.tsv -p pf_2 --random-trees 3 --no-html   # exit 3
  ls pf_2*
  ```
- **期望结果**：退出码 3 时不应写出任何新文件（覆盖预检应在计算/写出之前）
- **实际结果**：`输出文件已存在：pf_2.mt.informative.tsv`（exit 3），但 `pf_2.mt.random_dist.tsv` 已被重新生成；且整轮计算（局部搜索/随机树）白跑
- **是否确认可复现**：是

---

### BUG-09 `--target-clade` 接受叶子标签，静默空约束集

- **严重程度**：低（有泛化"约束集为空"警告，但没有指出根因）
- **涉及文件/函数**：[prune.py](file:///workspace/MaxTiC-Next-zu35kj7z/src/maxtic_next/prune.py#L29-L42)（`_label_to_id` 同时接受叶名）、[dry_run.py](file:///workspace/MaxTiC-Next-zu35kj7z/src/maxtic_next/dry_run.py#L88-L105)（只校验标签存在）
- **复现**：`python -m maxtic_next cy.tree Cyano_CUTConstraints.tsv --no-html -p p2 --target-clade CYAP8`
- **期望**：报错"目标类群根必须是内部节点（bootstrap 标签）"
- **实际**：exit 0，0 条约束，仅 `WARNING: 输入约束集为空…`
- **是否确认可复现**：是

---

### BUG-10 `--target-clade-ancestor-map` 单独使用被静默忽略

- **严重程度**：低（与本仓"选项被忽略必须明示"的既有口径冲突：`--d` 被忽略时会打 ERROR）
- **涉及文件/函数**：[cli.py](file:///workspace/MaxTiC-Next-zu35kj7z/src/maxtic_next/cli.py#L330-L335)、[api.py](file:///workspace/MaxTiC-Next-zu35kj7z/src/maxtic_next/api.py#L459-L463)（`if target_clade is not None` 才用该开关）
- **复现**：`python -m maxtic_next cy.tree Cyano_CUTConstraints.tsv --no-html -p p3 --target-clade-ancestor-map`
- **期望**：提示"该选项需配合 --target-clade"
- **实际**：exit 0，stdout/stderr 无任何相关提示
- **是否确认可复现**：是

---

### BUG-11 错误信息出现多余引号

- **严重程度**：低（可读性）
- **涉及文件/函数**：[prune.py](file:///workspace/MaxTiC-Next-zu35kj7z/src/maxtic_next/prune.py#L71-L73) `raise KeyError(f"...")` 经 `str(exc)` 后自带引号；[cli.py](file:///workspace/MaxTiC-Next-zu35kj7z/src/maxtic_next/cli.py#L630-L632) 用 `{exc}` 输出
- **复现**：`python -m maxtic_next cy.tree Cyano_CUTConstraints.tsv --no-html -p p4 --target-clade NOPE`
- **期望**：`错误：--target-clade 指定的节点 'NOPE' 不在物种树中`
- **实际**：`错误："--target-clade 指定的节点 'NOPE' 不在物种树中"`
- **是否确认可复现**：是

---

### BUG-12 ALE 缓存使用 `pickle.load`，与"检查点禁用 pickle"的安全口径矛盾

- **严重程度**：低（安全加固口径不一致；`--ale-cache-dir` 可能指向共享/可被他人写入的目录）
- **涉及文件/函数**
  - [ale.py](file:///workspace/MaxTiC-Next-zu35kj7z/src/maxtic_next/constraints/adapters/ale.py#L219-L245)：`cache_payload = pickle.load(fh)`（第 237 行）
  - [checkpoint.py](file:///workspace/MaxTiC-Next-zu35kj7z/src/maxtic_next/ranking/checkpoint.py#L1-L21)：明确写明"检查点使用 JSON，不再使用 pickle……`pickle.load` 会在反序列化时执行任意对象构造代码"
- **复现**：`python -m maxtic_next … --from ale --ale-cache-dir ./cache` 后检查 `./cache/*.pkl`；`grep -n "pickle.load" src/maxtic_next/constraints/adapters/ale.py`
- **期望**：与检查点一致（JSON/带校验的数据格式），或至少在加载前做来源校验
- **实际**：对用户可指定目录中的 `.pkl` 直接反序列化
- **是否确认可复现**：是（静态定位 + 缓存文件确实落地）

---

### BUG-13 `--from-ale` 与 `--from <其它工具>` 同时给出时静默择一

- **严重程度**：低（互斥语义参数无冲突检测）
- **涉及文件/函数**：[api.py](file:///workspace/MaxTiC-Next-zu35kj7z/src/maxtic_next/api.py#L267-L268)：`tool = from_tool if from_tool else ("ale" if from_ale else None)`
- **复现**：
  ```bash
  python -m maxtic_next tests/data/ale_example/species.tree \
      tests/data/ale_example/rec_real.uml_rec --from-ale --from ranger --no-html -p mix1
  ```
- **期望**：报错"`--from-ale` 与 `--from` 互斥"
- **实际**：exit 0；`--from ranger` 生效，ALE 文件被 ranger 适配器当作空报告解析 → 0 条约束（仅"约束集为空"警告）
- **是否确认可复现**：是

---

### BUG-14 Newick 中 `(` 后的 TAB 被当作叶名

- **严重程度**：低（制表符是 Newick 合法空白；同时暴露"名字里的 TAB 被 strip 救回、`(` 后的 TAB 不被救"的不一致）
- **涉及文件/函数**：[tree.py](file:///workspace/MaxTiC-Next-zu35kj7z/src/maxtic_next/tree/tree.py#L198-L202)：主循环只把 `" "` 当空白（`elif c == " "`），TAB 落入叶子名分支
- **复现**：
  ```bash
  printf '(\t(A:1,B:1)1:1,\t(C:1,D:1)2:1)3;\n' > tab.tree
  python -m maxtic_next tab.tree c2.tsv --no-html -p tab1
  ```
- **期望**：TAB 视为空白（与空格等价）
- **实际**：`物种树文件 tab.tree 解析失败：畸形 Newick：右括号多于左括号（位置 25），括号不匹配。`（exit 4）
- **是否确认可复现**：是

---

## 2. 待确认（疑似，未定性）

| 编号 | 现象 | 证据 | 为何列"待确认" |
| --- | --- | --- | --- |
| Q-01 | 适配器模式下"零事件"的垃圾输入返回 exit 0 + 空约束集，而 `--dry-run` 判为致命（exit 1） | `--from ale/ranger/artra` 喂 `junk.txt` / 空文件：exit 0，stderr 有"未看到任何转移事件"；`--dry-run` exit 1 | 代码注释明确把"零事件"当作字面结果并给警告（`ranger`：「空约束集是字面结果」），但与 api docstring「命中率为 0 时直接报错（不再产出静默的空约束集）」表述不一致，须作者确认口径 |
| Q-02 | 文本模式下多成员归档被展开后逐个按约束文件解析，报"约束权重无法解析为数值"而非文档承诺的 `tar -xzOf` 提示 | `tar czf aleset.tar.gz arch2/`（两个 `.uml_rec`）后不带 `--from` 运行 → `约束文件 …/f2.uml_rec 第 1 行的约束权重无法解析为数值：'G-s:'` | compression.py 模块文档称"含多个成员的归档若被当作一个文本输入读取，会给出含 tar 解包命令的提示"；实际因 api 层先展开而永远走不到该分支。属文档/实现口径不一致，也可能被视作"用户忘了 `--from`" |
| Q-03 | `--mcmc-temperature 0` 在 CLI 被拒（exit 2），而 `0.0` 在 API 里是 auto 哨兵 | `--mcmc-temperature 0` → `需为 'auto' 或正数`；`api.rank(mcmc_temperature=0.0)` 正常工作并打印 auto 温度 | 可能与"显式 auto"文案有关，属可用性取舍 |
| Q-04 | `logical_stem` 文档示例与实际不符 | 文档：`gene_1.modif.ale.uml_rec.gz` → `gene_1.modif.ale`；实测 `os.path.splitext` 得 `gene_1.modif.ale.uml`（压缩/非压缩一致，仅注释错） | 只影响注释，不影响行为 |
| Q-05 | 断点续跑后 `run_metadata["local_search_iterations"]` 含上一段迭代数，stderr NOTE 却称"本次局部搜索实际执行 N 次迭代" | 取消后续跑：ckpt `iteration=119290`，续跑元数据 `iterations=3699343`（含续接部分） | 语义可辩（累计 vs 本次），须作者确认口径 |
| Q-06 | 覆盖守卫在计算完成后才检查，`-p` 复用既有前缀时整轮计算白跑（`--ls 180` 场景可达数分钟） | `--random-trees`/`--ls` 运行到第 19 步才 `FileExistsError` | 属性能/体验问题，非错误结果 |

---

## 3. 已验证、未发现问题的项目（避免重复排查）

- **核心算法等价性**：随机生成 30 组（4–7 叶二叉物种树 + 4–17 条内部节点约束）与 `tests/data/original_maxitc/MaxTiC.py` 对照，20 组可比用例的三张输出表与 `input/greedy/mixing` 三个目标值**全部逐字节一致**（其余 10 组原版自身 `ZeroDivisionError`）。
- **权重分账不变量**：40 组随机约束（含自环、互反、叶供体）实测 `informative + uninformative + from_leaf == total_weight`（含浮点容差）0 例外。
- **增量 vs 全量**：3 组输入 × 4 个种子 × 300 迭代，`values`/三张 TSV 全部一致（0/12 不一致）。
- **幂等性 / 不污染调用方**：同一 `Ranker` 实例连续 `run()` 逐字节一致；运行后 `Tree` 枝长与 `ConstraintSet` 条数不变。
- **压缩输入**：`.gz`（含改名成 `.txt` 的 gzip、`.gz` 后缀但内容未压缩）、单成员 `.tar.gz`、gzip 魔数嗅探均与未压缩输入产物逐字节一致；`extract_archive` 对 `../`、绝对路径、符号链接、目录成员做了安全跳过（实测逃逸文件未落地）。
- **五个适配器**：ALE（进程/线程两种并行产物一致）、RANGER-DTLx、ecceTERA（标签版/数字版）、ARTra（`all/replacing/additive` 三档分别 13/6/7，加性成立）、AleRax（目录输入）均可用；`-o` 统一约束回读文本模式后 `total_weight` 与 `best_order` 与直连适配器一致（8/8）。
- **适配器模糊测试**：7 组样例 × 9 种变异（截断/删行/空/二进制/换行乱序/重复行/异常数值/超长行/Unicode）共 63 组，**无未捕获异常**；XML 与格式错误都转为带文件名的 `ValueError`（exit 4）。
- **CLI 取值域**：23 组非法参数（`--r 3`、`--ts 1.5`、`--ls -1`、`--t nan`、`--mcmc-iters 0`、`--near-optimal-top-k 0`、`--checkpoint-interval 0`…）全部 exit 2 且提示可操作；跨参数组合 `--local-search-stop iterations` 未给迭代上限时按语义 exit 4。
- **退出码 3 覆盖保护**：三件套、HTML、随机分布文件在既有文件存在时均拒绝覆盖（`--force` 后放行）。
- **报告生成**：中/英双语、空约束、单内部节点、注入性标签（`<img src=x>`）在 Jinja 与降级两条渲染路径下均正确转义；`--ls` / `--mcmc` 段落正常；MCMC 在 1 个内部节点、`thin>iters`、`burn-in>iters`、`--ts 1.0` 等退化组合下不崩。
- **固定种子**：同种子两次运行（`-ls` 纯迭代模式）产物逐字节一致；`RandomWrapper` 随机数确被局部搜索消费（100 次迭代实测 38 次 `random()`，其余被拓扑不可行解提前拒绝）。

---

## 4. 建议修复优先级

1. **BUG-01**（退出码契约）→ 在 `cli.main()` 增补 `OSError`（含 `IsADirectoryError`/`PermissionError`）映射为 exit 4，并统一 `错误：` 前缀。
2. **BUG-02 / BUG-03**（Newick 解析 + 根为叶子）→ `Tree.read_newick` 支持/拒绝顶层 `[...]` 注释；`_check_species_tree` 与主流程守卫加"根不能是叶子/必须有内部节点"，错误信息不得泄漏 `KeyError: -1`。
3. **BUG-04 / BUG-05**（AleRax 归档与 dry-run）→ `expand_archive_inputs` 返回真正含 `reconciliations/summaries` 的目录；`_check_ale_files` 对目录输入交给注册表判定而不是 `open_text`。
4. **BUG-06 / BUG-07 / BUG-08**（产物与退出码一致性）→ `-o` 接入 `_ensure_not_overwritten`；把"选项被忽略"的两个路径统一；把 aux 文件纳入三件套事务、或把覆盖预检提前。
5. **BUG-09 ~ BUG-14**（语义/文案/安全）→ 见各条期望结果。
