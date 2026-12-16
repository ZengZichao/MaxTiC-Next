# 修复核心仓 BUG-01 ~ BUG-14（缺陷修复，待审后合）

本 PR 只包含核心仓 **14 条已确认缺陷** 的最小修复与对应回归测试，
不包含与本任务无关的改动或环境自动快照。

## 缺陷清单（逐条一句话）

| 编号 | 修复内容 |
| --- | --- |
| BUG-01 | 输入路径不存在 / 是目录、输出前缀不可写时，由裸 traceback（exit 1）改为 exit 4 + 带 `错误：` 前缀的中文提示。 |
| BUG-02 | Newick 以 `[&R]` / `[&U]` 开头不再解析出空名"幽灵根叶"，方括号注释整段跳过，叶子与内部标签完整保留。 |
| BUG-03 | 无内部节点的树（`A;`、`();`）不再报 `错误：-1`，预检升级为 error 级、正式运行给出可操作的中文错误。 |
| BUG-04 | AleRax 输出归档（成员含 `run/reconciliations/summaries/`）可直接喂入，`--from alerax` 与 `--from auto` 均可用。 |
| BUG-05 | `--from alerax <目录> --dry-run` 不再误报 `IsADirectoryError`，与正式运行口径一致。 |
| BUG-06 | `-o/--constraints-out` 纳入覆盖守卫：既有文件在无 `--force` 时以 exit 3 中止，不再静默覆盖。 |
| BUG-07 | `--min-transfer-distance` 被忽略时正式运行不再"exit 0 + stdout 打 `ERROR:`"，改为抛错（exit 4），stdout 保持可机读。 |
| BUG-08 | `--random-trees` 分布文件纳入产物事务：写任何文件前统一预检，退出码 3 的失败运行零新建产物。 |
| BUG-09 | `--target-clade` 传叶子标签时显式拒绝（叶子不是类群根），不再静默得到空约束集。 |
| BUG-10 | `--target-clade-ancestor-map` 单独使用（缺少 `--target-clade`）时显式报错，不再静默无效。 |
| BUG-11 | 错误信息不再带多余引号（`KeyError` 消息被 `str()` 二次加引号）。 |
| BUG-12 | ALE 文件级缓存改 JSON 并严格校验形状：坏条目只当未命中（不再 `IndexError`/`KeyError` 崩溃），同时消除 `pickle` 反序列化执行任意代码的风险。 |
| BUG-13 | `--from-ale` 与 `--from <tool>` 同时给出时显式报口径冲突，不再静默择一（同为 `ale` 时允许）。 |
| BUG-14 | `(` 后跟 TAB 不再导致解析失败，顶层 TAB/CR 与空格同等对待。 |

## 验证结果（本地，Python 3.13.5，`PYTHONPATH=src`）

- `pytest tests -q` → **562 passed, 4 skipped**（新增 `tests/test_defect_regressions.py` 42 条用例）
- `python tools/coverage_check.py` → **core 87.5% / 地板 85% → 通过**
- `ruff check src tests` → **All checks passed**
- `mypy src/maxtic_next` → **Success: no issues found in 48 source files**
- 等价性 / 可复现性用例全绿：`ranking/` 的改动仅为入口守卫与产物覆盖预检，打分/选优路径与 `RandomWrapper(seed)` 随机流不变

## 范围与边界

- 只含核心仓 14 条已确认缺陷；**另有 9 条待确认项未包含**在本 PR 中。
- 未改动 `tests/baselines/`、`tests/data/original_maxitc/` 对照数据。
- 未改动 `workflows/`、`bioconda/`、`Dockerfile`、`Singularity.def` 等发布/部署产物。
- 未改版本号；`maxtic_next.api.rank` 的签名与正常输入的输出格式不变。

## 需下游知悉的行为变化（仅非法输入路径）

1. `min_transfer_distance > 0` 且输入完全没有距离列 → 现在抛 `ValueError`（原来返回成功）。
2. `constraints_out` 指向既有文件且未 `force=True` → 抛 `FileExistsError`。
3. `from_ale` 与非 `ale` 的 `from_tool` 同时给出、`--target-clade` 指到叶子、
   `--target-clade-ancestor-map` 无 `--target-clade` → 均抛 `ValueError`。
4. ALE 缓存文件后缀由 `.pkl` 变为 `.json`（内部实现，首次运行冷启动重新解析）。
