"""局部搜索（Metropolis 采样）。

等价原版 ``MaxTiC.optimisation_locale(order, duration)``：以当前排序为起点，在固定时长内
反复做"区间旋转交换"（取 i≠j，将位置 a..b 旋转），用 Metropolis 准则接受/拒绝；
维护历史最优 ``best_order``。

扩展：
* **增量 scoring**（``incremental=True``）：用 ``IncrementalValueComputer`` 在每次
  区间旋转后仅计算增量，避免全量遍历所有边（O(|E|) → O(b-a)）。每 1000 次提交
  自动校正浮点漂移，不消耗随机数。
* **检查点/续跑**（``checkpoint_path`` 不为 None）：定期保存搜索状态（排序、最优解、
  RNG 状态），中断后可从检查点续跑。检查点保存/加载不消耗随机数，不影响复现性。
* **协作式取消**（``stop_check=callable``）：Studio 的「取消」按钮经
  ``maxtic_studio.cancellation.StopToken`` → ``api.rank(stop_check=...)`` → ``Ranker.run`` →
  本函数，在**迭代边界**真正打断搜索（返回截至当下的历史最优，并在 ``stats_out``
  记 ``cancelled=True``）。默认 ``None`` 时与原版行为完全一致。
* **停止策略**（``stop_strategy``）：
    - ``"time_or_iterations"``（默认）：墙钟与迭代上限先到为准（历史行为）；
    - ``"iterations"``：**纯迭代模式**，墙钟不参与停止判断，只按迭代上限停。
      这是唯一能保证"同种子、同迭代数 ⇒ 同结果"的跨机器路径；
    - ``"time"``：只按墙钟停（原版语义）。
  ``stats_out["stop_reason"]`` 记录实际停止原因
  （``iteration_cap`` / ``wall_clock`` / ``cancelled`` / ``completed``），
  ``Ranker`` 据此决定 ``local_search_deterministic``。

> 注：本模块仅实现**核心搜索算法**（与原版逐字节等价的那部分）。
> 基于局部搜索访问解的**稳健性/敏感性摘要**由 ``NearOptimalCollector`` 负责，
> 本模块不产出"置信区间/后验概率"等用语（术语铁律）。``Ranker`` 已为此预留钩子。
"""

import math
import time
from typing import Callable, Dict, List, Optional

from maxtic_next.config import MAX_NUMBER
from maxtic_next.random_ import RandomWrapper, sample_two_distinct
from maxtic_next.ranking.checkpoint import CheckpointManager, checkpoint_fingerprint
from maxtic_next.ranking.value import IncrementalValueComputer, ValueComputer, value
from maxtic_next.robustness.sensitivity import NearOptimalCollector


def optimisation_locale(
    order: List[str],
    edge: Dict[str, float],
    edge_keys: List[str],
    rng: RandomWrapper,
    temperature: float,
    duration: float,
    order_input: Optional[List[str]] = None,
    similarity: Optional[Callable[[List[str], List[str]], float]] = None,
    collector: Optional[NearOptimalCollector] = None,
    value_computer: Optional[ValueComputer] = None,
    incremental: bool = False,
    checkpoint_path: Optional[str] = None,
    checkpoint_interval: float = 60.0,
    max_iterations: int = 0,
    stats_out: Optional[Dict] = None,
    stop_check: Optional[Callable[[], bool]] = None,
    stop_strategy: str = "time_or_iterations",
) -> List[str]:
    """等价原版 ``optimisation_locale``，返回搜索得到的最佳排序。

    Args:
        order: 起始排序。
        edge: 边权重字典。
        edge_keys: 参与计算的边键列表。
        rng: 随机包装器（受 ``--seed`` 驱动）。
        temperature: Metropolis 温度。
        duration: 搜索时长（秒）。``stop_strategy="iterations"`` 时忽略。
        order_input: 输入树给出的排序（用于采样相似度收集，供稳健性摘要使用）。
        similarity: 相似度函数（``similarity(a, b) -> float``），可选。保留参数以
            维持与既有调用方/测试的兼容；当前实现不再于热路径上计算相似度。
        collector: 近优解收集器（``NearOptimalCollector``），可选。传入时在每个被
            接受的排序上记录，用于生成稳健性/敏感性摘要。该调用不消耗
            随机数，不影响原版搜索的复现性。
        value_computer: 价值计算器（``ValueComputer``），可选。若提供且 ``incremental=False``，
            局部搜索使用其 ``value()`` 计算目标值（与全量 ``value`` 严格等价，零漂移）。
            默认 ``None`` 时使用模块级 ``value()``，行为与原版完全一致。
        incremental: 是否使用增量 scoring（``IncrementalValueComputer``）。启用后每次
            区间旋转仅计算增量 O(b-a)，远优于全量 O(|E|)。默认 ``False``（与原版一致）。
        checkpoint_path: 检查点文件路径；``None``（默认）表示禁用检查点。
        checkpoint_interval: 检查点自动保存间隔（秒），默认 60 秒。
        max_iterations: 迭代次数上限（``0`` = 不限，仅受 ``duration`` 约束）。
        stats_out: 可选字典，回填实际迭代次数 / 耗时 / 最优值 / **实际停止原因**，
            供上层记入元数据。
        stop_check: **协作式取消回调**（``() -> bool``）。它作为搜索主循环
            体的**第一条语句**被调用：返回真值时循环立即结束，函数**照常返回当前的
            历史最优排序**（不是异常，也不丢弃已找到的解），并在 ``stats_out`` 里记
            ``"cancelled": True`` 与实际迭代次数。默认 ``None``（不检查），故不传该
            参数时行为与原来**逐字节一致**。调用方约定见
            ``maxtic_studio.cancellation``（独立仓库，``StopToken.should_stop``）。
        stop_strategy: ``"time_or_iterations"``（默认）/ ``"iterations"`` / ``"time"``。
            ``"iterations"`` 是纯迭代模式：墙钟不参与停止判断，必须给出正的
            ``max_iterations``。

    Returns:
        搜索得到的历史最优排序（被取消时为"截至取消点"的历史最优）。
    """
    if temperature <= 0:
        raise ValueError("temperature 必须 > 0；如需纯贪心请把 local_search 设为 0。")
    if duration < 0:
        raise ValueError(f"duration（局部搜索时长）必须 >= 0，收到 {duration}。")
    if max_iterations < 0:
        raise ValueError(f"max_iterations 必须 >= 0，收到 {max_iterations}。")
    if stop_strategy not in ("time_or_iterations", "iterations", "time"):
        raise ValueError(
            f"stop_strategy 只能是 'time_or_iterations' / 'iterations' / 'time'，"
            f"收到 {stop_strategy!r}。"
        )
    if stop_strategy == "iterations" and max_iterations <= 0:
        raise ValueError("stop_strategy='iterations' 需要正的 max_iterations。")
    if stop_strategy == "time" and duration <= 0:
        raise ValueError("stop_strategy='time' 需要正的 duration。")

    # duration == 0 表示"没有墙钟预算"：此时即便策略里含时间项，也只按迭代上限停
    # （``--local-search 0 --local-search-max-iters N`` 的纯迭代运行）。
    use_wall_clock = stop_strategy in ("time_or_iterations", "time") and duration > 0
    use_iterations = stop_strategy in ("time_or_iterations", "iterations")
    if not use_wall_clock and not use_iterations:
        raise ValueError("既没有墙钟也没有迭代上限，局部搜索没有停止条件。")
    if not use_wall_clock and not max_iterations and stop_check is None:
        # 没有墙钟、没有迭代上限、也没有取消回调：原版语义是"不搜索、原样返回"。
        if stats_out is not None:
            stats_out.update(
                {
                    "iterations": 0,
                    "elapsed_sec": 0.0,
                    "best_value": value(order, edge, edge_keys),
                    "max_iterations": max_iterations,
                    "stop_strategy": stop_strategy,
                    "stop_reason": "no_stop_condition",
                    "cancelled": False,
                    "stop_requested": False,
                }
            )
        return list(order)

    # ---- 检查点管理器（身份指纹绑定本次边集与参数）----
    fingerprint = checkpoint_fingerprint(
        edge,
        edge_keys,
        temperature,
        incremental,
        max_iterations,
        stop_strategy,
    )
    ckpt_mgr = CheckpointManager(checkpoint_path, checkpoint_interval, fingerprint=fingerprint)
    resumed_elapsed = 0.0
    resumed_iterations = 0
    loaded_ckpt = ckpt_mgr.load()

    # ---- 增量计算器 ----
    inc: Optional[IncrementalValueComputer] = None
    if incremental:
        inc = IncrementalValueComputer(edge, edge_keys, order)

    # ---- 初始化搜索状态 ----
    if loaded_ckpt is not None:
        # 从检查点恢复
        order = list(loaded_ckpt.current_order)
        best_order = list(loaded_ckpt.best_order)
        current = loaded_ckpt.current_value
        # ：缺键 / None 时不可直接作为浮点使用（旧写法
        # ``best = state.get("best_value")`` 会把 None 带进后续浮点比较）。
        best = loaded_ckpt.best_value
        if best is None:
            best = (
                value(best_order, edge, edge_keys)
                if inc is None
                else IncrementalValueComputer(edge, edge_keys, best_order).current_value
            )
        if current is None:
            current = value(order, edge, edge_keys)
        resumed_elapsed = loaded_ckpt.elapsed or 0.0
        resumed_iterations = getattr(loaded_ckpt, "iteration", 0) or 0
        rng.setstate(loaded_ckpt.rng_state)
        # 恢复增量计算器（若启用）
        if inc is not None:
            inc = IncrementalValueComputer(edge, edge_keys, order)
            current = inc.current_value
        # 恢复收集器状态（完整状态：保留集 + 历史访问计数 + 去重集合）
        if collector is not None and loaded_ckpt.collector_state is not None:
            collector.restore_state(loaded_ckpt.collector_state)
    else:
        current = value(order, edge, edge_keys) if inc is None else inc.current_value
        best = current
        best_order = list(order)

    # 记录初始排序（仅暂存，不消耗随机数，零漂移）
    if collector is not None and loaded_ckpt is None:
        collector.add(list(order), current)

    iterations = resumed_iterations
    cancelled = False
    stop_reason = "completed"
    time0 = time.time()
    while True:
        # 停止判断：纯迭代模式下**不**读取墙钟。
        if stop_check is not None and stop_check():
            cancelled = True
            stop_reason = "cancelled"
            break
        if use_iterations and max_iterations and iterations >= max_iterations:
            stop_reason = "iteration_cap"
            break
        if use_wall_clock and time.time() - time0 + resumed_elapsed >= duration:
            stop_reason = "wall_clock"
            break
        if not use_wall_clock and not (max_iterations and use_iterations):
            # 既没有墙钟也没有迭代上限：只有 stop_check 能停。
            pass
        iterations += 1
        pair = sample_two_distinct(len(order), rng)
        if pair is None:
            stop_reason = "single_node"
            break  # n < 2，无法交换
        i, j = pair
        a = min(i, j)
        b = max(i, j)

        # ---- 目标值计算 ----
        if inc is not None:
            # 增量 scoring：仅计算增量
            v = inc.trial_value(a, b)
        else:
            # 全量计算
            essai = list(order)
            temp = essai[a]
            essai[a:b] = essai[a + 1 : b + 1]
            essai[b] = temp
            if value_computer is not None:
                v = value_computer.value(essai)
            else:
                v = value(essai, edge, edge_keys)

        if v < MAX_NUMBER:
            if v <= current:
                metropolis_ratio: float = 1
            else:
                metropolis_ratio = math.exp((current - v) / temperature)
            coin = rng.random()
            if coin < metropolis_ratio:
                # 接受移动
                if inc is not None:
                    # ：使用 commit_move 的返回值（全量校正后的真值），
                    # 不再沿用校正前的 trial_value，避免增量状态与 current 脱同步。
                    current = inc.commit_move(a, b)
                    order = inc.order
                else:
                    order = essai
                    current = v
                # 记录被接受的排序（零漂移：仅暂存，不消耗随机数）
                if collector is not None:
                    collector.add(list(order), current)
                # 历史最优更新。**必须**用校正后的 current，而不是校正前的 trial v：
                # commit_move 每 1000 次会用全量 value() 重算当前值，此时 v 与
                # current 可能相差浮点漂移，若用 v 更新 best，就会出现
                # best_order / best_value 与最终重算值短暂不一致。
                if current < best:
                    best = current
                    best_order = list(order)

        # ---- 检查点保存 ----
        elapsed = time.time() - time0 + resumed_elapsed
        if ckpt_mgr.should_save(elapsed):
            collector_state = collector.dump_state() if collector is not None else None
            ckpt_mgr.save(
                current_order=order,
                best_order=best_order,
                best_value=best,
                current_value=current,
                elapsed=elapsed,
                rng=rng,
                collector_state=collector_state,
                iteration=iterations,
            )

    # ---- 清理检查点 ----
    # 只有**正常完成**（迭代上限/墙钟）才删除检查点；取消或异常时保留，
    # 便于用户在同一位置续跑。
    if not cancelled:
        ckpt_mgr.cleanup()
    if stats_out is not None:
        stats_out["iterations"] = iterations
        # Q-05：``iterations`` 是**累计**口径（含检查点里续跑前的历史迭代），
        # 与"本次运行实际执行"不同。两个数都显式给出，避免上层把累计值
        # 当成"本次"写进 NOTE/元数据。
        stats_out["resumed_iterations"] = resumed_iterations
        stats_out["iterations_this_run"] = iterations - resumed_iterations
        stats_out["elapsed_sec"] = time.time() - time0 + resumed_elapsed
        stats_out["best_value"] = best
        stats_out["max_iterations"] = max_iterations
        stats_out["stop_strategy"] = stop_strategy
        stats_out["stop_reason"] = stop_reason
        # ：取消是否真的在下层生效，必须由上层可见地记下来
        stats_out["cancelled"] = cancelled
        stats_out["stop_requested"] = stop_check is not None
        if ckpt_mgr.last_rejected_reason:
            stats_out["checkpoint_rejected"] = ckpt_mgr.last_rejected_reason
    return best_order
