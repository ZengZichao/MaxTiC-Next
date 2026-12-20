"""输出层：三文件写入与 stdout 摘要。

三个输出文件名按 ``output_style`` 选择（默认 ``short``）：

* ``short``（默认，简洁）：``<prefix>.mt.informative.tsv`` /
  ``<prefix>.mt.conflicts.tsv`` / ``<prefix>.mt.partial_order.tsv``；
* ``legacy``（与原版逐字节等价的长名）：
  ``<prefix>_MT_output_filtered_list_of_weighted_informative_constraints`` 等。

两种风格下三文件的**内容逐字节一致**，仅文件名不同；stdout 摘要不含文件名，
逐行复刻原版 ``MaxTiC.py`` 的 print 顺序与措辞（不受命名风格影响）。

写入语义：

* **不静默覆盖**：目标文件已存在且不是本进程本次会话写出的路径时，抛
  ``FileExistsError``；调用方须显式传 ``force=True``（CLI 的 ``--force``）；
* **原子写入**：先写同目录 ``*.tmp.<rand>`` 临时文件，``flush + os.fsync`` 后
  ``os.replace`` 到目标路径，中途崩溃不会留下"半截"产物；
* **缺失父目录自动创建**；创建失败给出带路径的清晰错误。
"""

import os
import tempfile
from typing import Iterable, List, Tuple

from maxtic_next.config import DEFAULT_OUTPUT_STYLE, OUTPUT_SUFFIXES

# 本次运行已写出（因而可覆写）的产物路径集合。
#
# 语义是 **run-scoped**：每次 ``Ranker.run()`` 开始时清空，只有
# 同一次逻辑运行内（三件套 + 可选 HTML 报告 + 随机分布表）允许覆写自己刚写出的
# 文件。旧实现用"进程级"登记：长期驻留的 API 进程里，前一次任务写过的路径会被
# 后一次独立任务无 ``--force`` 覆盖。
#: 产物路径 -> 写出它的逻辑运行令牌。
#: 同一个逻辑任务（相同进程 + 相同输入 + 相同输出前缀）的重复运行共享令牌，
#: 因此仍可覆写自己写出的文件；换了输入或前缀的独立任务则是新令牌，必须显式
#: ``--force`` 才能覆盖旧结果。
_WRITTEN_BY_THIS_PROCESS: dict = {}
_CURRENT_RUN_TOKEN: object = object()


def begin_output_run(token: object = None) -> None:
    """开始一次新的逻辑运行（只切换令牌，不清空历史登记）。

    Args:
        token: 运行令牌；``None`` 表示生成一个一次性令牌（等价于"新任务"）。
    """
    global _CURRENT_RUN_TOKEN
    _CURRENT_RUN_TOKEN = object() if token is None else token


def reset_output_ownership_for_testing() -> None:
    """清空"本次运行已写出"登记（仅供测试使用）。"""
    _WRITTEN_BY_THIS_PROCESS.clear()


def _ensure_parent_dir(path: str) -> None:
    """确保 ``path`` 的父目录存在；失败时给出带路径的清晰错误。"""
    parent = os.path.dirname(os.path.abspath(path))
    if not parent or os.path.isdir(parent):
        return
    try:
        os.makedirs(parent, exist_ok=True)
    except OSError as exc:  # noqa: BLE001 - 转为面向用户的清晰信息
        raise OSError(
            f"无法创建输出目录 {parent!r}（输出前缀 {path!r}）：{exc}。请检查路径拼写与写权限。"
        ) from exc


def _ensure_not_overwritten(path: str, force: bool) -> None:
    """覆盖守卫：目标已存在、且不是本进程写出的，必须显式 ``--force`` 才允许覆盖。

    ``_WRITTEN_BY_THIS_PROCESS`` 存绝对路径，因此查表两侧都必须归一化为绝对路径——
    否则相对前缀在同一进程内重跑时会被误判为"别人的既有结果"。
    """
    key = os.path.abspath(path)
    owned = _WRITTEN_BY_THIS_PROCESS.get(key) == _CURRENT_RUN_TOKEN
    if os.path.exists(path) and not owned and not force:
        raise FileExistsError(
            f"输出文件已存在：{path}\n"
            "为避免静默覆盖既有结果，已中止。请改用 -p/--output-prefix 指定其它前缀，"
            "或加 --force 显式覆盖。"
        )


def _write_atomic(path: str, body: str) -> None:
    """把 ``body`` 原子写入 ``path``（临时文件 + fsync + ``os.replace``）。"""
    _ensure_parent_dir(path)
    parent = os.path.dirname(os.path.abspath(path))
    fd, tmp_path = tempfile.mkstemp(prefix=".maxtic-tmp-", dir=parent)
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as fh:
            fh.write(body)
            fh.flush()
            os.fsync(fh.fileno())
        os.replace(tmp_path, path)
    except BaseException:
        # 失败时清掉临时文件，绝不留半截产物
        try:
            os.unlink(tmp_path)
        except OSError:
            pass
        raise
    _WRITTEN_BY_THIS_PROCESS[os.path.abspath(path)] = _CURRENT_RUN_TOKEN


def _atomic_dump(path: str, lines: Iterable[str], force: bool = False) -> None:
    """把 ``lines`` 原子写入 ``path``（临时文件 + ``os.replace``）。

    Args:
        path: 目标路径。
        lines: 逐行内容（不含行尾换行）。
        force: 目标已存在且非本进程写出时是否覆盖。

    Raises:
        FileExistsError: 目标已存在、非本进程写出、且 ``force`` 为假。
        OSError: 目录创建或写入失败。
    """
    _ensure_not_overwritten(path, force)
    _write_atomic(path, "".join(line + "\n" for line in lines))


def write_text_file_atomic(path: str, text: str, force: bool = False) -> str:
    """原子写入一个**整块文本**产物（如自包含 HTML 报告），并复用同一套覆盖守卫。

    HTML 报告与三件套共用同一套 ``--force`` 语义，避免同一条命令下
    "三件套拒绝覆盖、报告却直接覆盖"的两套口径：既有文件需要 ``--force``，
    写入过程原子（不留半截 HTML）。
    """
    _ensure_not_overwritten(path, force)
    _write_atomic(path, text)
    return path


def write_three_files(
    prefix: str,
    informative_lines: List[str],
    conflicting_lines: List[str],
    partial_lines: List[str],
    output_style: str = DEFAULT_OUTPUT_STYLE,
    force: bool = False,
) -> Tuple[str, str, str]:
    """写入三个输出文件，返回其路径三元组。

    Args:
        prefix: 输出文件前缀（通常为约束文件路径）。
        informative_lines: 信息性约束行（``"key weight"``）。
        conflicting_lines: 与最优序冲突的约束行（``"key weight"``）。
        partial_lines: 偏序行（``"a b weight black/green"``）。
        output_style: 命名风格 ``"short"``（默认）或 ``"legacy"``。
        force: 允许覆盖已存在的产物文件（对应 CLI ``--force``）。

    Returns:
        (informative_file, conflicting_file, partial_order_file) 路径三元组。
    """
    suf_filtered, suf_conflicting, suf_partial, _ = OUTPUT_SUFFIXES[output_style]
    informative_file = prefix + suf_filtered
    conflicting_file = prefix + suf_conflicting
    partial_file = prefix + suf_partial

    # 三文件是一个**整体产物**：先预检全部目标，再全部写成临时文件，最后统一
    # 提交（os.replace）。这样"第二个文件已存在/写入失败"不会留下只写了一半的结果集
    # （整组事务）。
    targets = [
        (informative_file, informative_lines),
        (conflicting_file, conflicting_lines),
        (partial_file, partial_lines),
    ]
    for path, _lines in targets:
        _ensure_not_overwritten(path, force)

    staged: List[Tuple[str, str]] = []
    try:
        for path, lines in targets:
            _ensure_parent_dir(path)
            parent = os.path.dirname(os.path.abspath(path))
            fd, tmp_path = tempfile.mkstemp(prefix=".maxtic-tmp-", dir=parent)
            with os.fdopen(fd, "w", encoding="utf-8") as fh:
                fh.write("".join(line + "\n" for line in lines))
                fh.flush()
                os.fsync(fh.fileno())
            staged.append((tmp_path, path))
        for tmp_path, path in staged:
            os.replace(tmp_path, path)
            _WRITTEN_BY_THIS_PROCESS[os.path.abspath(path)] = _CURRENT_RUN_TOKEN
    except BaseException:
        for tmp_path, _path in staged:
            try:
                os.unlink(tmp_path)
            except OSError:
                pass
        raise
    return informative_file, conflicting_file, partial_file


def ensure_outputs_available(paths: Iterable[str], force: bool = False) -> None:
    """在**写出任何产物之前**统一做覆盖守卫（BUG-08）。

    三件套、``--random-trees`` 分布文件属于同一次运行的产物集合：旧实现先写
    分布文件、后写三件套，于是"三件套已存在 ⇒ 退出码 3"的失败运行仍会留下
    一个新的分布文件。调用方应在产生任何写入前先调用本函数，让失败运行
    **零新建产物**。

    Raises:
        FileExistsError: 任一目标已存在、非本次运行写出、且未给 ``force``。
    """
    for path in paths:
        _ensure_not_overwritten(path, force)


def write_aux_file(path: str, lines: Iterable[str], force: bool = False) -> str:
    """原子写入一个辅助产物（如 ``--random-trees`` 的能量/相似度分布）。"""
    _atomic_dump(path, lines, force=force)
    return path


__all__ = [
    "ensure_outputs_available",
    "write_three_files",
    "write_aux_file",
    "write_text_file_atomic",
    "format_summary",
]


def _g(x: float) -> str:
    """按原版 ``str(float)`` 的**数值内容**格式化浮点数。

    **注意**：Python 2 与 Python 3 的 ``str(float)`` 并不完全一致。Python 2 的
    ``str()`` 使用 ``repr`` 的 12 位有效数字截断（例如 ``str(1/3.0)`` 得到
    ``'0.333333333333'``），Python 3 使用最短往返表示（``'0.3333333333333333'``）。
    因此"与原版 stdout 逐字节一致"只对**整数和有限位小数**成立；真实 Python 2
    对照应使用数值容差比较，而不是预设字节相等。

    这里保留 ``str(x)``：在本项目已比较的两个实例上，所有目标值都是两位小数，
    两种实现给出相同文本；``"%.12g"`` 会改变 50.0 → "50" 等格式，反而破坏基线。
    """
    return str(x)


def format_summary(result) -> str:
    """生成与原版 print 顺序/措辞一致的 stdout 摘要字符串。

    ``result`` 为 ``maxtic_next.ranking.ranker.Result`` 实例（惰性导入以避免循环依赖）。

    与原版 ``MaxTiC.py`` 的**已记录偏离**（非回归）：

    1. ``uninformative`` 百分比按 ``uninformative / total_weight`` 计（
       原版分母 ``total_transfers + uninformative`` 把无信息权重量双重计入）；
    2. 开启局部搜索时补打原版的 ``after local search ... rejected`` /
       ``best found solution ... (%)`` 两行，使 stdout 不与交付树矛盾；
    3. 空白：原版 ``print a,"uninformative (",b`` 产生**两个**空格，本版与原版
       对齐；
    4. 谱系硬约束 NOTE 的措辞固定为"…并已计入**上方** uninformative 统计（在
       total_weight 分母中只计一次，不重复计权）"。该 NOTE 由 ``Ranker`` 生成、
       经本函数 appended 到摘要**末尾**，故统计行在其**上方**，措辞用"计入上方"；
       "已计入 / 只计一次"是事实口径，
       与 ``tests/baselines/stdout.txt`` 一致。
    """
    from maxtic_next.ranking.ranker import Result  # noqa: F401 (type check only)

    r: Result = result

    total = r.total_weight
    lines: List[str] = []
    lines.append(r.constraint_file)
    # 原版：print "tree with ", N, "internal nodes" -> "tree with  N internal nodes"
    lines.append(f"tree with  {r.internal_node_count} internal nodes")

    lines.append(f"{_g(total)} total weight of constraints from transfers")

    # 分母为 total_weight（其本身已包含 uninformative），不双重计权
    uninf = r.uninformative["total"]
    pct_uninf = (uninf * 100 / total) if total != 0 else 0.0
    lines.append(
        f"{_g(uninf)} uninformative (  {_g(r.uninformative['to_desc'])} to a descendant,"
        f" {_g(r.uninformative['to_leaf'])} to a leaf {_g(r.uninformative['to_anc'])} to an ancestor"
        f" {_g(r.uninformative['to_itself'])} to itself {pct_uninf:.1f}%)"
    )
    if r.from_leaf > 0:
        lines.append(
            "WARNING: there are constraints from leaves, which cannot be met since this"
            " program only orders internal nodes, they are ignored in the scores"
        )
    pct_triv = int(r.trivial_conflict * 100 / total) if total != 0 else 0
    lines.append(
        f"{_g(r.trivial_conflict)} trivially conflicting constraints ({pct_triv}%)"
        " (descendant to ancestor or trivial cycle)"
    )

    def _value_line(label: str, val: float) -> str:
        if total != 0:
            return f"{label} {_g(val)} ({_g(val * 100 / total)}%)"
        return f"{label} {_g(val)}"

    lines.append(_value_line("value of the order given by the input tree", r.values["input"]))
    lines.append(_value_line("value of the greedy heuristic", r.values["greedy"]))
    lines.append(_value_line("value of the mixing heuristic:", r.values["mixing"]))
    lines.append(f"best order is the {r.best_source}")

    # 局部搜索后的真实值与交付序一致地打印（原版 MaxTiC.py:668-669）
    if "local_search" in r.values:
        best_val = r.values.get("best", r.values["local_search"])
        lines.append(f"after local search {_g(r.values['local_search'])} rejected")
        lines.append(_value_line("best found solution", best_val))

    lines.append(r.ranked_newick)
    lines.append(
        f"Similarity of the best order compared with the input order {_g(r.similarity_to_input)}"
    )

    ratio = (r.conflict_with_input / r.partial_total) if r.partial_total != 0 else 0.0
    lines.append(
        f"{_g(ratio)} constraints in agreement with the best tree in conflict with input tree"
    )
    lines.append(
        f"Similarity of the order compared with the input order {_g(r.similarity_to_input)}"
    )

    # --random-trees 统计摘要（等价原版 RANDOM 分支的 4 行打印）
    if r.random_stats is not None:
        rs = r.random_stats
        lines.append(
            f"values from  {rs['n']}  random orders {_g(rs['value_min'])} {_g(rs['value_max'])}"
        )
        # (k+1)/(n+1) 校正，且检验对象为最终交付序（含局部搜索）
        lines.append(
            f"pvalue of the found order: {_g(rs['value_pvalue'])}"
            " [(k+1)/(n+1) corrected; tested order = delivered best order]"
        )
        lines.append(
            f"similarity values from  {rs['n']} random orders"
            f" {_g(rs['sim_min'])} {_g(rs['sim_max'])}"
        )
        lines.append(
            f"pvalue of the similarity with the input order: {_g(rs['sim_pvalue'])}"
            " [(k+1)/(n+1) corrected]"
        )

    # 运行期告警（口径不闭合、选项被忽略、不可复现等）
    for w in getattr(r, "warnings", []) or []:
        lines.append(w)

    return "\n".join(lines)
