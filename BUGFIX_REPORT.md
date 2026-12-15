# MaxTiC-Next 核心仓缺陷修复报告（BUG-01 ~ BUG-14）

- 仓库：`MaxTiC-Next`（核心算法仓），基线提交 `8867606`（Merge PR #22）
- 环境：Python 3.13.5；隔离虚拟环境 `/tmp/venv`（未新建 conda 环境），
  `PYTHONPATH=src` 直接运行；运行期仍零第三方依赖
- 结论：**14 条缺陷全部复现并修复**（无"无法复现"、无"需决策未处理"项）
- 未提交、未推送、未改版本号；`tests/baselines/`、`tests/data/original_maxitc/`、
  `workflows/`、`bioconda/`、`Dockerfile`、`Singularity.def` 均未改动
- 补丁：`/workspace/MaxTiC-Next-wagvsvpy/defect-fixes-BUG01-14.patch`（11 个文件）

## 一、总体验证结果

| 项目 | 基线（修复前） | 修复后 |
| --- | --- | --- |
| `pytest tests -q` | 520 passed, 4 skipped | **562 passed, 4 skipped**（新增 42 条回归用例） |
| `tools/coverage_check.py` | （修复前未单独度量） | **87.5% / 地板 85% → 通过** |
| `ruff check src tests` | 通过 | 通过 |
| `mypy src/maxtic_next` | 通过 | 通过（48 个源文件） |

```
$ PYTHONPATH=src python -m pytest tests -q
562 passed, 4 skipped, 1 warning in 27.37s

$ python tools/coverage_check.py
  OK   core          87.5% / 地板 85%（5876 条语句）
覆盖率检查通过

$ ruff check src tests
All checks passed!

$ mypy src/maxtic_next
Success: no issues found in 48 source files
```

等价性约束：`src/maxtic_next/ranking/` 的改动只增加**入口守卫**（无内部节点、`--d`
被忽略时中止）与**产物覆盖预检**，既不改变任何打分/选优路径，也不触碰
`RandomWrapper(seed)` 的随机流。`tests/test_equivalence*.py`、
`tests/test_output_equivalence.py`、`tests/test_reproducibility.py` 全部通过。

## 二、逐条修复

### BUG-01（高）输入路径不存在/是目录、输出前缀不可写 → 裸 traceback + exit 1

- 复现：`maxtic_next /nope/tree.tree …` → `FileNotFoundError` traceback、exit 1；
  物种树传目录 → `IsADirectoryError` traceback、exit 1；`-p /proc/nope/out` →
  `OSError` traceback、exit 1。
- 根因：`cli.main` 只捕获 `FileExistsError` / `ValueError` / `KeyError` /
  `RecursionError`，`OSError` 家族（含前两者）无人处理；`io.parsing` 在打开前
  也没有做路径校验。
- 修改：
  - [cli.py](file:///workspace/MaxTiC-Next-wagvsvpy/src/maxtic_next/cli.py)：新增
    `except OSError` 分支 → `错误：<原因>` + 中文提示 + `sys.exit(4)`。
  - [parsing.py](file:///workspace/MaxTiC-Next-wagvsvpy/src/maxtic_next/io/parsing.py)：
    新增 `_require_input_file()`，把"不存在 / 是目录"转成带语境的中文
    `ValueError`（物种树、约束文件各自措辞），走既有 exit 4 通道。
- 验证：`maxtic_next /nope/tree.tree /nope/cons.tsv --no-html` → `错误：物种树文件不存在：…`，exit 4；
  目录 → `错误：物种树文件 /tmp 是一个目录…`，exit 4；`-p` 父目录是普通文件 → exit 4、无 traceback。

### BUG-02（高）Newick 以 `[&R]` / `[&U]` 开头 → 空名"幽灵根叶"、叶子全丢

- 复现：`[&R] ((((...)69;` 解析出 `leaves=['']`、`root=1`（叶子）；`--dry-run`
  报"未发现任何问题"、exit 0；正式运行 `错误：-1`、exit 4。
- 根因：[tree.py](file:///workspace/MaxTiC-Next-wagvsvpy/src/maxtic_next/tree/tree.py)
  顶层 `read_newick` 循环没有 `[` 分支，`[` 落进"叶子名"分支：叶名在 `[` 处立即结束
  成为空串，随后 `[&R]` 被当作 NHX 注释吃掉，真实子树挂在这片空名叶下面；
  正式运行在 `ranking/ranker.py` L807-L810 用 `tree.get_parent(root_leaf) == -1`
  查 bootstrap 时抛 `KeyError(-1)`。
- 修改：[tree.py](file:///workspace/MaxTiC-Next-wagvsvpy/src/maxtic_next/tree/tree.py)
  增加顶层 `[` 分支：整段方括号注释（含 `[&R]` / `[&U]` / `[&&NHX:…]`）跳过；
  未闭合 `[` 抛带位置的 `ValueError`。
- 验证：`[&R]` 版 minitree 解析出 14 叶 / 13 内部节点（与原树一致），预检 `ok=True`，
  正式运行 exit 0 且 `best_order` 完整；`[&U]` 同理。

### BUG-03（中高）无内部节点的树（`A;`、`();`）报 `错误：-1`，dry-run 仅 warning

- 复现：`A;` → 正式运行 exit 4、stderr 只有 `错误：-1`；`--dry-run` 仅
  `[warning] 物种树没有内部节点`，结论"通过"、exit 0。
- 根因：`dry_run._check_species_tree` 把"无内部节点"定为 warning；
  `Ranker._run_impl` 没有该前置守卫，直到"叶子的父节点当作内部标签"处
  `KeyError(-1)`。
- 修改：
  - [dry_run.py](file:///workspace/MaxTiC-Next-wagvsvpy/src/maxtic_next/dry_run.py)：
    升级为 **error** 级并给出可操作文案（与正式运行同口径）。
  - [ranker.py](file:///workspace/MaxTiC-Next-wagvsvpy/src/maxtic_next/ranking/ranker.py)：
    在内部节点标签守卫前新增 `if not internal_nodes: raise ValueError(...)`。
- 验证：`A;` / `();` 正式运行 → `错误：物种树没有内部节点…`、exit 4；
  `--dry-run` → `[error]`、结论"存在致命问题"、exit 1。

### BUG-04（中高）AleRax 输出归档直接喂入失败（`--from alerax` 与 `--from auto`）

- 复现：把 `tests/data/alerax_example/run` 打成 `alerax_out.tar.gz`（成员
  `run/reconciliations/summaries/*_transfers.txt`）：
  `--from alerax` → `错误：未在输入中找到任何 AleRax 转移频率文件`；
  `--from auto` → `错误：以下输入无法识别为任何受支持的上游格式`；
  手工 `tar -xzf` 后指向 `unpacked/run` 则正常。
- 根因：[compression.py](file:///workspace/MaxTiC-Next-wagvsvpy/src/maxtic_next/io/compression.py)
  的 `expand_archive_inputs` 把"解包目标根"当成 AleRax 输出根返回，而成员自带
  一层顶层目录（`run/`），于是适配器在 `<root>/reconciliations/summaries` 找不到
  任何转移文件；`auto` 的目录嗅探同样看不到 `reconciliations/summaries`。
- 修改：新增 `_alerax_archive_root()`，按成员路径中 `reconciliations/summaries/`
  之前的目录切出**真正的 AleRax 输出根**（无该结构时保持原"成员列表"行为）。
- 验证：归档 + `--from alerax` / `--from auto` 均 exit 0、`total_weight > 0`，
  `run_metadata["archives_expanded"]` 留痕；展开结果目录下确有
  `reconciliations/summaries`。

### BUG-05（中高）`--from alerax <目录> --dry-run` 误报 IsADirectoryError

- 复现：`--from alerax tests/data/alerax_example/run --dry-run` →
  `[error] 上游输出文件（.uml_rec 等）… 读取失败：[Errno 21] Is a directory`、exit 1；
  同输入正式运行 exit 0。
- 根因：`dry_run._check_ale_files` 对所有上游输入无条件 `open_text()`，而 AleRax 的
  输入本来就是目录；异常被包成 error 级条目。
- 修改：[dry_run.py](file:///workspace/MaxTiC-Next-wagvsvpy/src/maxtic_next/dry_run.py)
  对目录输入只做存在性检查（内容由 api 层真实转换校验）。
- 验证：同命令 → `未发现任何问题`、exit 0；`run_metadata["dry_run_ok"] is True`。

### BUG-06（中）`-o/--constraints-out` 静默覆盖既有文件，绕过 `--force`/exit 3

- 复现：`existing.csv` 写入 `PRESERVE_ME` 后运行
  `--from alerax … -o existing.csv` → exit 0，文件被改写为约束 CSV。
- 根因：覆盖守卫只存在于 `io.output`（三件套/报告），而
  `constraints_out` 由各适配器直接 `open(path, "w")` 写出。
- 修改：[api.py](file:///workspace/MaxTiC-Next-wagvsvpy/src/maxtic_next/api.py)
  在适配器转换前统一守卫：目标已存在且未 `force` → `FileExistsError`
  （与三件套同措辞），CLI 走既有 exit 3。
- 验证：同命令 → exit 3、`--force` 出现在 stderr、原文件内容不变；
  `force=True` 时正常改写。

### BUG-07（中）`--min-transfer-distance` 被忽略：dry-run exit 1，正式运行 exit 0 且 stdout 打 `ERROR:`

- 复现：`--d 3` + 无距离列的 `Cyano_CUTConstraints.tsv`：dry-run `[error]`、exit 1；
  正式运行 exit 0，stdout 第 14 行是 `ERROR: --min-transfer-distance=3.0 被忽略…`。
- 根因：`Ranker._run_impl` 把这条 error 级问题写进 `warnings`（随摘要打到 **stdout**），
  从未中止运行，与 dry-run 判据相反。
- 修改：[ranker.py](file:///workspace/MaxTiC-Next-wagvsvpy/src/maxtic_next/ranking/ranker.py)
  在"全部约束都没有距离列"（`without_distance_column == before`）时
  `raise ValueError(...)`；"部分有距离列但未删任何约束"仍保持 warning。
- 说明（决策）：正式运行退出码取 **4**（运行时错误），dry-run 仍为 **1**（预检错误），
  两者都"失败"，口径一致；不再有 exit 0 + stdout `ERROR:` 的自相矛盾。
  含距离列的输入、以及自环约束（`distance=None`）的既有行为不变
  （`tests/test_ale_selfloop.py`、`tests/test_cli_switches.py` 全绿）。
- 验证：`--d 3` 正式运行 → `错误：--min-transfer-distance=3.0 被忽略…`、exit 4，
  stdout 无 `ERROR:` 行。

### BUG-08（低中）`--random-trees` 分布文件不在事务内，exit 3 的失败运行仍新建产物

- 复现：预置 `<prefix>.mt.informative.tsv` 后运行 `--rd 5` → exit 3，但
  `<prefix>.mt.random_dist.tsv` 被新建。
- 根因：随机序分布在 step 16.6 先写（`write_aux_file`），三件套在 step 19 才做覆盖
  守卫，失败时分布文件已成落地产物。反向（只预置分布文件）也会留下三件套。
- 修改：
  - [output.py](file:///workspace/MaxTiC-Next-wagvsvpy/src/maxtic_next/io/output.py)：
    新增 `ensure_outputs_available(paths, force)`（复用既有 run-scoped 覆盖守卫）。
  - [ranker.py](file:///workspace/MaxTiC-Next-wagvsvpy/src/maxtic_next/ranking/ranker.py)：
    新增 `Ranker._ensure_output_targets()`，在写出**任何**文件前统一检查
    三件套 + （`--rd > 0` 时）分布文件。
  - HTML 报告仍保持"降级不失败"语义（`tests/test_delivery_guards.py` 看守），未纳入预检。
- 验证：预置任一件 → exit 3 且**零新建产物**（两个方向都验证）。

### BUG-09（低）`--target-clade` 传叶子标签静默得到空集

- 复现：`--target-clade CYAP8`（叶子）→ exit 0，stdout 带
  `WARNING: 输入约束集为空（0 条时间约束）`，预检"未发现任何问题"。
- 根因：`prune_constraints` 只校验标签存在；以叶子为类群根时"类群内"仅含它自己，
  所有约束被判为跨类群丢弃。
- 修改：
  - [prune.py](file:///workspace/MaxTiC-Next-wagvsvpy/src/maxtic_next/prune.py)：
    `tree.is_leaf(target_id)` → `ValueError`（叶子不是类群根）。
  - [dry_run.py](file:///workspace/MaxTiC-Next-wagvsvpy/src/maxtic_next/dry_run.py)：
    预检同步报 error（避免"预检通过、正式失败"）。
- 验证：正式运行 exit 4 且提示"是叶子"；`--dry-run` → `[error]`、exit 1。

### BUG-10（低）`--target-clade-ancestor-map` 单独使用时静默无效

- 复现：单独给出该开关 → exit 0，输出中无任何提示，剪裁规则实际未参与。
- 根因：`ancestor_map` 仅在 `target_clade is not None` 分支内使用，无参数组合校验。
- 修改：[api.py](file:///workspace/MaxTiC-Next-wagvsvpy/src/maxtic_next/api.py)
  在参数校验段拒绝"有 `ancestor_map` 无 `target_clade`"。
- 验证：CLI exit 4 + 中文说明；API 抛 `ValueError`。

### BUG-11（低）错误信息带多余引号

- 复现：`--target-clade NOPE` → `错误："--target-clade 指定的节点 'NOPE' 不在物种树中"`
  （整条消息被再套一层双引号）。
- 根因：`cli.main` 用 `f"{exc}"` 格式化 `KeyError`，而 `str(KeyError("…"))` 等价
  `repr(args[0])`，会加引号。
- 修改：[cli.py](file:///workspace/MaxTiC-Next-wagvsvpy/src/maxtic_next/cli.py)
  对"单参数 KeyError"直接取 `exc.args[0]`。
- 验证：`错误：--target-clade 指定的节点 'NOPE' 不在物种树中`（无外层引号），exit 4。

### BUG-12（低）ALE 缓存相关问题（`pickle.load`）

- 复现：正常跑一次 `--ale-cache-dir` 生成缓存后，把条目替换成"合法 pickle、
  形状不对"的载荷：`pickle.dump(("a","b"))` → **IndexError: tuple index out of range**；
  `pickle.dump({"x":1,…})` → **KeyError: 0**（`test_adapter_diagnostics` 里的
  恶意载荷用例只覆盖"键不命中"，未覆盖"键命中但形状错"）。
- 根因：`pickle.load` 之后只做了 `isinstance(tuple) and len < 6` 判断，最短 2 元组是
  合法 pickle 却在 `payload[2]` 处越界；非元组载荷一路传到调用方解包处才炸。
  另一面：`pickle.load` 会执行文件内任意代码，而缓存目录可被用户/上游写入。
- 修改：[ale.py](file:///workspace/MaxTiC-Next-wagvsvpy/src/maxtic_next/constraints/adapters/ale.py)
  - 缓存格式改为 **JSON**（`<key>.json`，临时文件 + `os.replace` 原子写），
    彻底移除 `pickle.load`；
  - 新增 `_load_cached_payload()` 严格校验六元组形状与元素类型，
    任何异常/形状不符一律**当作缓存未命中**（重新解析），绝不崩溃；
  - `ALEAdapter._load_cache/_save_cache` 复用同一对函数。
- 说明（决策）：旧 `<key>.pkl` 条目不再被读取（等价清空缓存、冷启动重新解析），
  不改变任何解析结果，只影响断点续传的一次性成本；`CACHE_KEY_VERSION` 未动。
- 验证：JSON 往返一致；四种坏载荷（短列表 / 字典 / 类型错误 / 非 JSON）全部
  "未命中并重新解析"，结果与首次运行逐边一致；目录里的旧 `.pkl` 不被反序列化。

### BUG-13（低）`--from-ale` 与 `--from` 同时给出时静默择一

- 复现：`--from-ale --from ranger` → exit 0（按 ranger 解析 ALE 文件，静默产出空约束集）。
- 根因：`api.rank` 用 `tool = from_tool or ("ale" if from_ale else None)`，
  两条来源冲突时后写优先、前一条无提示被丢弃。
- 修改：[api.py](file:///workspace/MaxTiC-Next-wagvsvpy/src/maxtic_next/api.py)
  `from_ale and from_tool and from_tool != "ale"` → `ValueError`；
  两者同指 ALE（`--from ale`）视为一致，不报错（向后兼容）。
- 验证：冲突组合 exit 4 + 说明；`from_ale=True, from_tool="ale"` 仍可两阶段写出约束。

### BUG-14（低）`(` 后跟 TAB 导致解析失败

- 复现：`(\t(A:1,B:1)1:1,C:1)2;` → `ValueError: 畸形 Newick：右括号多于左括号`；
  （`(A:1,\tB:1)1;` 这类 TAB 只出现在叶名前的情况恰好能过，故此前未被发现）。
- 根因：`read_newick` 顶层只把单个空格 `" "` 当作可忽略空白；`(` 后的 TAB 落进
  叶名分支，把紧随的 `(` 吞进叶名，括号计数错乱。
- 修改：[tree.py](file:///workspace/MaxTiC-Next-wagvsvpy/src/maxtic_next/tree/tree.py)
  顶层空白判定扩为 `" \t\r"`（TAB / CR 与空格同等待遇；叶名内部行为不变）。
- 验证：`(\t(A:1,B:1)1:1,C:1)2;` → `A,B,C` + 内部节点 `1,2`；
  minitree 首个 `(` 后插 TAB 后标签集与原树完全一致。

## 三、回归测试

新增 `tests/test_defect_regressions.py`（42 条用例），按 BUG 编号分组，
每条对应"用户可见契约"：

| BUG | 用例数 | 断言要点 |
| --- | --- | --- |
| 01 | 4 | exit 4 + `错误：` + 无 traceback（不存在/目录/约束缺失/前缀不可写） |
| 02 | 4 | `[&R]`/`[&U]` 叶子与内部标签不变；端到端可跑；未闭合 `[` 报错 |
| 03 | 5 | dry-run error、正式运行 ValueError、CLI exit 4、无 `错误：-1` |
| 04 | 3 | 归档（含 `run/` 顶层）在 alerax / auto 下均可用；展开根含 summaries |
| 05 | 1 | 目录 dry-run `dry_run_ok is True` |
| 06 | 3 | 无 `--force` 拒写（文件不被破坏）；`force` 可写；CLI exit 3 |
| 07 | 3 | 被忽略时报错且 stdout 无 `ERROR:`；部分距离列仍仅 warning |
| 08 | 2 | 失败运行零新建产物（两个方向） |
| 09 | 3 | prune/预检/正式运行均拒绝叶子类群根 |
| 10 | 1 | 单独使用 `ancestor-map` 被拒（API + CLI） |
| 11 | 1 | stderr 无 `错误："`、标签只出现一次 |
| 12 | 6 | 缓存为 JSON、往返一致、四类坏载荷只当未命中、旧 `.pkl` 不读 |
| 13 | 3 | 冲突报错；同为 ale 允许；CLI exit 4 |
| 14 | 3 | `(\t…`、逗号后 TAB、前导 TAB、minitree 插 TAB 均正确 |

未修改任何既有断言，也未放松阈值。

## 四、边界与影响面

- **算法层**（`src/maxtic_next/ranking/`）：改动均为入口守卫与产物事务，
  未改打分、选优、随机流；等价性 / 复现性 / 单元对拍用例全绿。
- **对照数据**：`tests/baselines/`、`tests/data/original_maxitc/` 未改动。
- **发布产物**：`workflows/`、`bioconda/`、`Dockerfile`、`Singularity.def` 未改动。
- **跨仓契约（需桌面端工程师知悉）**：以下三条改了 `maxtic_next.api.rank` 的
  "非法输入"行为（正常输入的结果/输出格式完全不变）：
  1. BUG-07：`min_transfer_distance > 0` 且输入完全没有距离列时，过去返回
     "成功 + stdout `ERROR:`"，现在抛 `ValueError`；Studio 应把该异常呈现为运行失败。
  2. BUG-06：`constraints_out` 指向既有文件且未 `force=True` 时抛
     `FileExistsError`（Studio 传 `force` 即可）。
  3. BUG-13 / BUG-09 / BUG-10：互斥或无效的参数组合改为抛 `ValueError`
     （`from_ale` + 非 ale 的 `from_tool`、叶子类群根、`ancestor_map` 无 `target_clade`）。
  另：BUG-12 的 ALE 缓存文件后缀由 `.pkl` 变 `.json`（属内部实现，不属公开 API）。

## 五、补丁与复现命令

- 补丁：`/workspace/MaxTiC-Next-wagvsvpy/defect-fixes-BUG01-14.patch`
  （`git diff` 生成，含新增测试文件；`git apply --check --reverse` 校验通过）
- 回归测试：`tests/test_defect_regressions.py`

```bash
# 环境（隔离虚拟环境，不新建 conda 环境）
python3 -m venv /tmp/venv
/tmp/venv/bin/pip install -e ".[dev]"

cd /workspace/MaxTiC-Next-wagvsvpy
PYTHONPATH=src /tmp/venv/bin/python -m pytest tests -q            # 562 passed, 4 skipped
PYTHONPATH=src /tmp/venv/bin/python -m pytest tests -q --cov=maxtic_next --cov-report=
/tmp/venv/bin/python tools/coverage_check.py                      # 87.5% / 地板 85% → 通过
/tmp/venv/bin/ruff check src tests                                # All checks passed!
/tmp/venv/bin/mypy src/maxtic_next                                # Success: 48 files
```

单条复现（修复后预期）：

```bash
export PYTHONPATH=/workspace/MaxTiC-Next-wagvsvpy/src
T=tests/data/minitree.tree; C=tests/data/Cyano_CUTConstraints.tsv
python -m maxtic_next /nope/tree.tree $C --no-html                  # exit 4，错误：物种树文件不存在
python -m maxtic_next /tmp $C --no-html                            # exit 4，是目录
python -m maxtic_next $T $C --d 3 --no-html                         # exit 4，--min-transfer-distance 被忽略
python -m maxtic_next $T $C --target-clade CYAP8 --no-html          # exit 4，是叶子
python -m maxtic_next $T $C --target-clade-ancestor-map --no-html   # exit 4，需配合 --target-clade
python -m maxtic_next tests/data/ale_example/species.tree \
       tests/data/ale_example/rec.uml_rec --from-ale --from ranger  # exit 4，口径冲突
```
