"""局部搜索检查点/续跑。

在局部搜索过程中定期保存状态快照，使长时间搜索可在中断后续跑。

**格式与信任边界**：检查点使用 **JSON**，不再使用
``pickle``。检查点通常是用户可指定的路径，而 ``pickle.load`` 会在反序列化时执行
任意对象构造代码；JSON 只解析数据，恶意文件最多导致"检查点被拒绝"，不会执行代码。
旧版 ``pickle`` 检查点会被**拒绝**（给出明确提示），请删除后重新运行。

检查点保存：

* ``current_order`` / ``best_order`` / ``best_value`` / ``current_value``
* 已用搜索时间 ``elapsed`` 与迭代数 ``iteration``
* RNG 内部状态 ``rng_state``（保证续跑可复现）
* 近优解收集器的**完整**状态 ``collector_state``（保留集、累计访问次数、已见序集合）
* ``fingerprint``：边集、温度、增量开关、迭代上限与停止策略的指纹。指纹不同即拒绝
  恢复——旧实现"只要文件存在就恢复"，可能把另一数据集/另一参数的中间状态用于当前
  运行。

注意：检查点保存/加载不消耗随机数，不影响搜索路径的复现性。
"""

import hashlib
import json
import os
import time
from typing import Any, Dict, List, Optional

from maxtic_next.random_ import RandomWrapper

#: 检查点格式版本（JSON schema）。不兼容改动必须递增。
CHECKPOINT_SCHEMA_VERSION = 2


def _jsonable_rng_state(state: Any) -> Any:
    """把 ``random.Random.getstate()`` 的嵌套元组转成 JSON 可序列化的列表。"""
    if isinstance(state, tuple):
        return [_jsonable_rng_state(x) for x in state]
    if isinstance(state, list):
        return [_jsonable_rng_state(x) for x in state]
    return state


def _rng_state_from_json(state: Any) -> Any:
    """把 JSON 读回的列表还原成 ``getstate()`` 需要的嵌套元组。"""
    if isinstance(state, list):
        return tuple(_rng_state_from_json(x) for x in state)
    return state


def checkpoint_fingerprint(
    edge: Dict[str, float],
    edge_keys: List[str],
    temperature: float,
    incremental: bool,
    max_iterations: int,
    stop_strategy: str,
) -> str:
    """计算检查点身份指纹（边集 + 关键参数）。

    只绑定会改变搜索轨迹的量：边权重、参与计算的边键、温度、增量开关、迭代上限与
    停止策略。随机种子不需要单独绑定——RNG 状态本身已在检查点里。
    """
    h = hashlib.sha256()
    for key in sorted(edge_keys):
        h.update(key.encode("utf-8"))
        h.update(b"\x00")
        h.update(repr(float(edge.get(key, 0.0))).encode("ascii"))
        h.update(b"\x00")
    h.update(f"T={float(temperature)!r};".encode("ascii"))
    h.update(f"inc={bool(incremental)};".encode("ascii"))
    h.update(f"maxit={int(max_iterations)};".encode("ascii"))
    h.update(f"stop={stop_strategy}".encode("ascii"))
    return h.hexdigest()


class LocalSearchCheckpoint:
    """局部搜索检查点的内存容器（序列化格式见模块文档，JSON）。"""

    def __init__(
        self,
        current_order: List[str],
        best_order: List[str],
        best_value: Optional[float],
        current_value: Optional[float],
        elapsed: float,
        rng_state: Any,
        collector_state: Optional[Dict] = None,
        iteration: int = 0,
        fingerprint: Optional[str] = None,
    ) -> None:
        self.current_order = list(current_order)
        self.best_order = list(best_order)
        self.best_value = best_value
        self.current_value = current_value
        self.elapsed = elapsed
        self.rng_state = rng_state
        self.collector_state = collector_state
        self.iteration = iteration
        self.fingerprint = fingerprint
        self.saved_at = time.time()

    def to_dict(self) -> Dict:
        """转成 JSON 可序列化字典。"""
        return {
            "schema_version": CHECKPOINT_SCHEMA_VERSION,
            "saved_at": self.saved_at,
            "fingerprint": self.fingerprint,
            "current_order": list(self.current_order),
            "best_order": list(self.best_order),
            "best_value": self.best_value,
            "current_value": self.current_value,
            "elapsed": self.elapsed,
            "rng_state": _jsonable_rng_state(self.rng_state),
            "collector_state": self.collector_state,
            "iteration": self.iteration,
        }

    @classmethod
    def from_dict(cls, data: Dict) -> "LocalSearchCheckpoint":
        """从 JSON 字典还原；缺字段按默认值补齐。"""
        ckpt = cls(
            current_order=data.get("current_order") or [],
            best_order=data.get("best_order") or [],
            best_value=(float(data["best_value"]) if data.get("best_value") is not None else None),
            current_value=(
                float(data["current_value"]) if data.get("current_value") is not None else None
            ),
            elapsed=float(data.get("elapsed") or 0.0),
            rng_state=_rng_state_from_json(data.get("rng_state")),
            collector_state=data.get("collector_state"),
            iteration=int(data.get("iteration") or 0),
            fingerprint=data.get("fingerprint"),
        )
        ckpt.saved_at = float(data.get("saved_at") or ckpt.saved_at)
        return ckpt


def save_checkpoint(path: str, checkpoint: LocalSearchCheckpoint) -> None:
    """把检查点以 JSON 原子写入文件。

    Args:
        path: 检查点文件路径。
        checkpoint: 检查点对象。
    """
    dir_name = os.path.dirname(path)
    if dir_name:
        os.makedirs(dir_name, exist_ok=True)
    # 原子写入：先写临时文件，再重命名
    tmp_path = path + ".tmp"
    with open(tmp_path, "w", encoding="utf-8") as fh:
        json.dump(checkpoint.to_dict(), fh, ensure_ascii=False)
    os.replace(tmp_path, path)


def load_checkpoint(
    path: str, fingerprint: Optional[str] = None
) -> Optional[LocalSearchCheckpoint]:
    """从文件加载检查点。

    Args:
        path: 检查点文件路径。
        fingerprint: 当前运行的身份指纹。给出时，与检查点记录不一致即拒绝恢复，
            返回 ``None``（避免把另一数据集/另一参数的中间状态用于当前运行）。

    Returns:
        检查点对象；文件不存在、损坏、是旧版 pickle、或指纹不匹配时返回 ``None``。
    """
    if not os.path.exists(path):
        return None
    try:
        with open(path, "rb") as fh:
            raw = fh.read()
    except OSError:
        return None
    # 旧版 pickle 检查点：拒绝反序列化（绝不执行 pickle.load）
    if raw[:1] == b"\x80" or raw.startswith(b"c") or raw.startswith(b"("):
        return None
    try:
        data = json.loads(raw.decode("utf-8"))
    except (ValueError, UnicodeDecodeError):
        return None
    if not isinstance(data, dict):
        return None
    if int(data.get("schema_version") or 0) != CHECKPOINT_SCHEMA_VERSION:
        return None
    if fingerprint is not None and data.get("fingerprint") != fingerprint:
        return None
    try:
        return LocalSearchCheckpoint.from_dict(data)
    except (TypeError, ValueError):
        return None


def delete_checkpoint(path: str) -> None:
    """删除检查点文件（搜索完成后清理）。"""
    try:
        if os.path.exists(path):
            os.remove(path)
    except OSError:
        pass


class CheckpointManager:
    """局部搜索检查点管理器：自动定期保存。

    用法：
        mgr = CheckpointManager(path, interval=60, fingerprint=fp)
        # 在搜索循环中
        if mgr.should_save(elapsed):
            mgr.save(...)
        # 正常完成后
        mgr.cleanup()
    """

    def __init__(
        self, path: Optional[str], interval: float = 60.0, fingerprint: Optional[str] = None
    ) -> None:
        """初始化检查点管理器。

        Args:
            path: 检查点文件路径；``None`` 表示禁用检查点。
            interval: 自动保存间隔（秒），默认 60 秒。
            fingerprint: 本次运行的身份指纹；加载时用于拒绝错配的检查点。
        """
        self.path = path
        self.interval = interval
        self.fingerprint = fingerprint
        self._last_save = 0.0
        #: 最近一次加载被拒绝的原因（``None`` = 无检查点或加载成功）
        self.last_rejected_reason: Optional[str] = None

    @property
    def enabled(self) -> bool:
        """是否启用检查点。"""
        return self.path is not None

    def should_save(self, elapsed: float) -> bool:
        """判断是否应该保存检查点。"""
        if not self.enabled:
            return False
        return elapsed - self._last_save >= self.interval

    def save(
        self,
        current_order: List[str],
        best_order: List[str],
        best_value: Optional[float],
        current_value: float,
        elapsed: float,
        rng: RandomWrapper,
        collector_state: Optional[Dict] = None,
        iteration: int = 0,
    ) -> None:
        """保存检查点。"""
        path = self.path
        if path is None:  # 与 `enabled` 同义，但让类型收窄可见
            return
        ckpt = LocalSearchCheckpoint(
            current_order=current_order,
            best_order=best_order,
            best_value=best_value,
            current_value=current_value,
            elapsed=elapsed,
            rng_state=rng.getstate(),
            collector_state=collector_state,
            iteration=iteration,
            fingerprint=self.fingerprint,
        )
        save_checkpoint(path, ckpt)
        self._last_save = elapsed

    def load(self) -> Optional[LocalSearchCheckpoint]:
        """加载检查点；指纹不匹配、格式过旧或损坏时返回 ``None`` 并记录原因。"""
        path = self.path
        if path is None:
            return None
        self.last_rejected_reason = None
        if not os.path.exists(path):
            return None
        ckpt = load_checkpoint(path, fingerprint=self.fingerprint)
        if ckpt is None:
            self.last_rejected_reason = "格式不兼容、已损坏，或与本次数据/参数不匹配"
        return ckpt

    def cleanup(self) -> None:
        """搜索完成后删除检查点文件。"""
        path = self.path
        if path is not None:
            delete_checkpoint(path)
