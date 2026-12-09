"""适配器、导出与局部搜索不变式的回归测试。

覆盖以下关键不变式：

* 自动检测的**输入守恒**：未识别输入默认报错，显式允许时才跳过并留痕；
* 供体为叶的约束是**独立的不可打分类**，不并入 uninformative 总量；
* 局部搜索的**停止原因**决定 ``local_search_deterministic``，
  ``iterations`` 是真正的纯迭代模式；
* 互反减法按工具分别设定（只有 ALE 默认执行）；
* 检查点是 JSON 且校验身份指纹，拒绝旧 pickle；
* 三文件写出是整组事务（预检 + 临时文件 + 统一提交）；
* 约束解析拒绝超额列；
* 近优解收集器的完整状态可保存/恢复（续跑统计连续）。
"""

import json
import os

import pytest

from maxtic_next import api
from maxtic_next.constraints.adapters import registry
from maxtic_next.constraints.adapters._diagnostics import (
    WEIGHT_REPRESENTATIVE_COUNT,
    reciprocal_subtraction_default,
    resolve_reciprocal_subtraction,
)
from maxtic_next.constraints.adapters.artra import convert_from_artra
from maxtic_next.io.output import write_three_files
from maxtic_next.io.parsing import read_newick_file
from maxtic_next.ranking.checkpoint import (
    LocalSearchCheckpoint,
    load_checkpoint,
    save_checkpoint,
)
from maxtic_next.robustness.sensitivity import NearOptimalCollector

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
TREE = os.path.join(ROOT, "examples", "minitree.tree")
CONS = os.path.join(ROOT, "examples", "Cyano_CUTConstraints.tsv")


# ---------------------------------------------------------------------------
# 自动检测的输入守恒
# ---------------------------------------------------------------------------
class TestInputConservation:
    def test_one_recognized_plus_one_unrecognized_fails(self, tmp_path):
        good = os.path.join(HERE, "data", "ranger_dtl_example", "FAM1.dtl")
        bad = tmp_path / "broken.dat"
        bad.write_text("this is not any supported upstream format\n", encoding="utf-8")
        sp = os.path.join(HERE, "data", "ranger_dtl_example", "species.tree")
        with pytest.raises(registry.UnrecognizedInputError) as excinfo:
            registry.convert_auto(read_newick_file(sp), [good, str(bad)])
        assert str(bad) in str(excinfo.value)
        assert excinfo.value.unrecognized == [str(bad)]

    def test_explicit_opt_in_records_discarded_inputs(self, tmp_path):
        good = os.path.join(HERE, "data", "ranger_dtl_example", "FAM1.dtl")
        bad = tmp_path / "broken.dat"
        bad.write_text("not a reconciliation report\n", encoding="utf-8")
        sp = os.path.join(HERE, "data", "ranger_dtl_example", "species.tree")
        cset = registry.convert_auto(
            read_newick_file(sp), [good, str(bad)], allow_unrecognized_inputs=True, quiet=True
        )
        assert cset.diagnostics["discarded_inputs"] == [str(bad)]
        assert any(str(bad) in w for w in cset.diagnostics["warnings"])
        # 可识别的那一份仍然被完整解析
        assert len(cset.constraints) > 0

    def test_mixed_merge_is_rejected_by_default(self):
        ale_dir = os.path.join(HERE, "data", "ale_example")
        ranger_dir = os.path.join(HERE, "data", "ranger_dtl_example")
        sp = read_newick_file(os.path.join(ranger_dir, "species.tree"))
        with pytest.raises(registry.IncompatibleMergeError):
            registry.convert_auto(
                sp,
                [os.path.join(ale_dir, "rec.uml_rec"), os.path.join(ranger_dir, "FAM1.dtl")],
                allow_mixed=True,
                quiet=True,
            )


# ---------------------------------------------------------------------------
# 叶子供体：独立的不可打分类
# ---------------------------------------------------------------------------
def test_from_leaf_is_not_folded_into_uninformative(tmp_path):
    tree = tmp_path / "leaf.tree"
    tree.write_text("((x:1,y:1)A:1,(u:1,v:1)B:1)root;", encoding="utf-8")
    cons = tmp_path / "leaf.tsv"
    # x 是叶（donor 为叶，无法打分）；B -> A 是真正可打分的方向
    cons.write_text("x A 1.0\nB A 1.0\n", encoding="utf-8")
    res = api.rank(
        str(tree),
        str(cons),
        print_summary=False,
        html_report=False,
        output_prefix=str(tmp_path / "out"),
    )
    assert res.from_leaf == pytest.approx(1.0)
    # uninformative 只由四个可打分子类构成，不含 from_leaf
    assert res.uninformative["total"] == pytest.approx(
        res.uninformative["to_desc"]
        + res.uninformative["to_leaf"]
        + res.uninformative["to_anc"]
        + res.uninformative["to_itself"]
    )
    assert res.uninformative["total"] == pytest.approx(0.0)
    assert res.total_weight == pytest.approx(2.0)


# ---------------------------------------------------------------------------
# 局部搜索：停止原因与确定性
# ---------------------------------------------------------------------------
def _run(tmp_path, name, **kw):
    kw.setdefault("html_report", False)
    kw.setdefault("print_summary", False)
    return api.rank(
        TREE, [CONS], output_prefix=str(tmp_path / name), seed=42, **kw
    )


def test_iteration_only_local_search_is_deterministic(tmp_path):
    a = _run(
        tmp_path,
        "a",
        local_search=0.0,
        local_search_max_iterations=200,
        local_search_stop_strategy="iterations",
    )
    b = _run(
        tmp_path,
        "b",
        local_search=0.0,
        local_search_max_iterations=200,
        local_search_stop_strategy="iterations",
    )
    assert a.run_metadata["local_search_stop_reason"] == "iteration_cap"
    assert a.run_metadata["local_search_deterministic"] is True
    assert a.run_metadata["local_search_iterations"] == 200
    assert a.best_order == b.best_order
    assert a.run_metadata["local_search_deterministic"] == b.run_metadata[
        "local_search_deterministic"
    ]


def test_wall_clock_stop_is_not_marked_deterministic(tmp_path):
    r = _run(
        tmp_path,
        "wall",
        local_search=0.02,
        local_search_max_iterations=1_000_000,
        local_search_stop_strategy="time_or_iterations",
    )
    reason = r.run_metadata["local_search_stop_reason"]
    assert reason in ("wall_clock", "iteration_cap")
    if reason == "wall_clock":
        assert r.run_metadata["local_search_deterministic"] is False
        assert any("墙钟" in w for w in (r.warnings or []))


def test_iterations_strategy_requires_a_cap(tmp_path):
    with pytest.raises(ValueError, match="local-search-stop iterations"):
        _run(tmp_path, "bad", local_search=1.0, local_search_stop_strategy="iterations")


# ---------------------------------------------------------------------------
# 互反减法：按工具分别设定
# ---------------------------------------------------------------------------
def test_reciprocal_subtraction_defaults_are_tool_specific():
    assert reciprocal_subtraction_default("ale") is True
    for tool in ("ranger", "artra", "eccetera", "alerax"):
        assert reciprocal_subtraction_default(tool) is False
    assert resolve_reciprocal_subtraction("ranger", True) is True
    assert resolve_reciprocal_subtraction("ale", False) is False


def test_artra_reports_its_reciprocal_choice():
    sp = read_newick_file(os.path.join(HERE, "data", "artra_real", "species.nwk"))
    cset = convert_from_artra(
        sp,
        [os.path.join(HERE, "data", "artra_real", "output.txt")],
        min_family_size=0,
        quiet=True,
    )
    diag = cset.diagnostics
    assert diag["reciprocal_subtraction_applied"] is False
    # 单个打印解 + 声明 24 个最优解 ⇒ 事件计数，不是 1/24
    assert diag["weight_semantics"] == WEIGHT_REPRESENTATIVE_COUNT
    assert diag["support_established"] is False
    assert diag["n_declared_optimal_solutions"] == 24
    assert diag["n_printed_reconciliation_blocks"] == 1
    assert all(abs(c.weight - 1.0) < 1e-12 for c in cset)


# ---------------------------------------------------------------------------
# 检查点：JSON + 身份指纹
# ---------------------------------------------------------------------------
def test_checkpoint_roundtrip_is_json(tmp_path):
    path = str(tmp_path / "ckpt.json")
    ckpt = LocalSearchCheckpoint(
        current_order=["A", "B"],
        best_order=["A", "B"],
        best_value=1.5,
        current_value=2.5,
        elapsed=3.0,
        rng_state=(3, (1, 2, 3), None),
        collector_state={"visited": [[["A", "B"], 1.5, 2]]},
        iteration=7,
        fingerprint="abc",
    )
    save_checkpoint(path, ckpt)
    with open(path, encoding="utf-8") as fh:
        raw = json.load(fh)
    assert raw["schema_version"] == 2
    loaded = load_checkpoint(path, fingerprint="abc")
    assert loaded is not None and loaded.iteration == 7
    assert loaded.rng_state == (3, (1, 2, 3), None)
    # 指纹不匹配 → 拒绝（不把另一数据集的中间状态用于当前运行）
    assert load_checkpoint(path, fingerprint="other") is None


def test_legacy_pickle_checkpoint_is_refused(tmp_path):
    path = str(tmp_path / "old.pkl")
    with open(path, "wb") as fh:
        fh.write(b"\x80\x04K\x01.")
    assert load_checkpoint(path) is None


# ---------------------------------------------------------------------------
# 三文件整组事务
# ---------------------------------------------------------------------------
def test_three_file_write_prechecks_all_targets(tmp_path):
    prefix = str(tmp_path / "out")
    blocked = prefix + ".mt.conflicts.tsv"
    with open(blocked, "w", encoding="utf-8") as fh:
        fh.write("existing\n")
    with pytest.raises(FileExistsError):
        write_three_files(prefix, ["a,b 1"], ["b,a 1"], ["a b 1 black"])
    # 第一个文件不能被单独写出（整组成败）
    assert not os.path.exists(prefix + ".mt.informative.tsv")


# ---------------------------------------------------------------------------
# 约束解析：超额列
# ---------------------------------------------------------------------------
def test_parser_rejects_extra_columns(tmp_path):
    from maxtic_next.io.parsing import read_constraints_file

    space = tmp_path / "space.tsv"
    space.write_text("A B 1.0 2 extra\n", encoding="utf-8")
    with pytest.raises(ValueError, match="空格格式最多 4 列"):
        read_constraints_file(str(space))
    comma = tmp_path / "comma.tsv"
    comma.write_text("fam,A,B,1.0,2,extra\n", encoding="utf-8")
    with pytest.raises(ValueError, match="逗号格式最多 5 列"):
        read_constraints_file(str(comma))


# ---------------------------------------------------------------------------
# 收集器状态：续跑统计连续
# ---------------------------------------------------------------------------
def test_collector_state_restore_is_complete():
    c = NearOptimalCollector(top_k=2)
    c.add(["A", "B"], 1.0)
    c.add(["B", "A"], 2.0)
    c.add(["A", "B"], 1.0)  # A,B 访问 2 次
    c.add(["C", "D"], 3.0)  # 容量 2 → C,D 与 B,A 中最差的被淘汰
    state = c.dump_state()
    restored = NearOptimalCollector(top_k=2)
    restored.restore_state(state)
    assert restored.total_accesses == c.total_accesses
    assert restored._visited == c._visited
    assert restored._archived == c._archived
    assert restored.n_accesses_discarded_by_eviction == c.n_accesses_discarded_by_eviction
    # 续跑后再访问曾被淘汰的序，计数从历史值续接而不是从 1 开始
    before = dict(restored._archived)
    if before:
        key = next(iter(before))
        base = before[key][1]
        restored.add(list(key), 0.5)
        assert restored._visited[key][1] == base + 1