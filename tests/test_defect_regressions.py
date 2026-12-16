"""已确认缺陷 BUG-01 ~ BUG-14 的回归测试。

每条用例对应修复报告中的一个缺陷编号，断言的是**用户可见契约**：
CLI 退出码 / stderr 文案前缀 / 产物文件是否被创建 / 结构化字段，
而不是实现细节。所有用例都不改动 ``tests/baselines/`` 与
``tests/data/original_maxitc/`` 对照数据。
"""

import os
import subprocess
import sys
import tarfile

import pytest

from maxtic_next import api
from maxtic_next.constraints.adapters.ale import convert_from_ale
from maxtic_next.dry_run import dry_run_check
from maxtic_next.io.parsing import read_newick_file
from maxtic_next.prune import prune_constraints

DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
TREE = os.path.join(DATA, "minitree.tree")
CONS = os.path.join(DATA, "Cyano_CUTConstraints.tsv")
ALE_TREE = os.path.join(DATA, "ale_example", "species.tree")
ALE_REC = os.path.join(DATA, "ale_example", "rec.uml_rec")
ALERAX_SPECIES = os.path.join(DATA, "alerax_example", "species.tree")
ALERAX_RUN = os.path.join(DATA, "alerax_example", "run")
ALE_TOPO_SPECIES = os.path.join(DATA, "ale_topology_example", "species_a.tree")
ALE_TOPO_REC = os.path.join(DATA, "ale_topology_example", "fam.uml_rec")

ROOT = os.path.dirname(DATA)
SRC = os.path.join(ROOT, "src")


def _cli(*args):
    """以子进程跑 CLI，返回 ``CompletedProcess``（真实退出码与 stderr）。"""
    env = dict(os.environ, PYTHONPATH=SRC)
    return subprocess.run(
        [sys.executable, "-m", "maxtic_next", *args],
        capture_output=True,
        text=True,
        env=env,
    )


def _tree_from(path):
    return read_newick_file(path)


def _write(tmp_path, name, text):
    path = tmp_path / name
    path.write_text(text, encoding="utf-8")
    return str(path)


# ======================================================================
# BUG-01 输入路径不存在 / 是目录、输出前缀不可写：退出码 4 + 中文提示
# ======================================================================
class TestBug01FileSystemErrors:
    def test_missing_species_tree_exits_4_with_chinese_message(self, tmp_path):
        proc = _cli(str(tmp_path / "nope.tree"), CONS, "--no-html")
        assert proc.returncode == 4, proc.stdout + proc.stderr
        assert "错误：" in proc.stderr
        assert "物种树文件不存在" in proc.stderr
        assert "Traceback" not in proc.stderr

    def test_species_tree_directory_exits_4(self, tmp_path):
        proc = _cli(str(tmp_path), CONS, "--no-html")
        assert proc.returncode == 4, proc.stdout + proc.stderr
        assert "错误：" in proc.stderr
        assert "是一个目录" in proc.stderr
        assert "Traceback" not in proc.stderr

    def test_missing_constraints_file_exits_4(self, tmp_path):
        proc = _cli(TREE, str(tmp_path / "nope.tsv"), "--no-html")
        assert proc.returncode == 4, proc.stdout + proc.stderr
        assert "错误：" in proc.stderr
        assert "约束文件不存在" in proc.stderr

    def test_unwritable_output_prefix_exits_4(self, tmp_path):
        # 让输出前缀的父目录是一个**普通文件**：创建目录必然失败
        blocker = tmp_path / "blocked"
        blocker.write_text("not a directory", encoding="utf-8")
        proc = _cli(TREE, CONS, "--no-html", "-p", str(blocker / "out"))
        assert proc.returncode == 4, proc.stdout + proc.stderr
        assert "错误：" in proc.stderr
        assert "Traceback" not in proc.stderr


# ======================================================================
# BUG-02 Newick 以 [&R] / [&U] 开头：不得造出空名"幽灵根叶"
# ======================================================================
class TestBug02LeadingNewickComment:
    @pytest.mark.parametrize("marker", ["[&R]", "[&U]"])
    def test_root_marker_is_skipped_not_parsed_as_leaf(self, tmp_path, marker):
        newick = open(TREE, encoding="utf-8").read().strip()
        path = _write(tmp_path, "marked.tree", f"{marker} {newick}\n")
        tree = read_newick_file(path)
        original = read_newick_file(TREE)
        assert tree.get_leaves_names() == original.get_leaves_names()
        assert sorted(tree.internal_node_labels()) == sorted(original.internal_node_labels())
        assert "" not in tree.get_leaves_names()

    def test_marked_tree_runs_end_to_end(self, tmp_path):
        newick = open(TREE, encoding="utf-8").read().strip()
        path = _write(tmp_path, "rooted.tree", f"[&R] {newick}\n")
        # 预检不再"假通过"：真正的根标记应在预检里被判为无问题
        tree = read_newick_file(path)
        report = dry_run_check(tree, [CONS])
        assert report["ok"] is True, report["issues"]
        res = api.rank(
            path,
            CONS,
            seed=42,
            print_summary=False,
            html_report=False,
            output_prefix=str(tmp_path / "out"),
        )
        assert res.best_order
        assert len(res.best_order) == len(tree.internal_node_labels())

    def test_unclosed_bracket_comment_is_reported(self, tmp_path):
        path = _write(tmp_path, "bad.tree", "[&R ((A:1,B:1)1:1,C:1)2;\n")
        with pytest.raises(ValueError, match="]"):
            read_newick_file(path)


# ======================================================================
# BUG-03 无内部节点的树：预检与正式运行口径一致
# ======================================================================
class TestBug03NoInternalNodes:
    @pytest.mark.parametrize("newick", ["A;", "();"])
    def test_dry_run_reports_error(self, tmp_path, newick):
        tree = _tree_from(_write(tmp_path, "flat.tree", newick + "\n"))
        report = dry_run_check(tree, [CONS])
        assert report["ok"] is False
        assert any("内部节点" in it["message"] for it in report["issues"])
        assert all(it["severity"] == "error" for it in report["issues"])

    @pytest.mark.parametrize("newick", ["A;", "();"])
    def test_real_run_raises_clear_value_error(self, tmp_path, newick):
        path = _write(tmp_path, "flat.tree", newick + "\n")
        with pytest.raises(ValueError, match="内部节点"):
            api.rank(
                path,
                CONS,
                print_summary=False,
                html_report=False,
                output_prefix=str(tmp_path / "out"),
            )

    def test_cli_exit_code_and_message(self, tmp_path):
        path = _write(tmp_path, "flat.tree", "A;\n")
        proc = _cli(path, CONS, "--no-html", "-p", str(tmp_path / "out"))
        assert proc.returncode == 4, proc.stdout + proc.stderr
        assert "内部节点" in proc.stderr
        assert "错误：-1" not in proc.stderr


# ======================================================================
# BUG-04 AleRax 输出归档（含 run/ 顶层目录）可直接喂入
# ======================================================================
def _make_alerax_archive(dest):
    with tarfile.open(dest, "w:gz") as tf:
        tf.add(ALERAX_RUN, arcname="run")
    return str(dest)


class TestBug04AleraxArchive:
    @pytest.mark.parametrize("tool", ["alerax", "auto"])
    def test_archive_is_expanded_to_alerax_root(self, tmp_path, tool):
        archive = _make_alerax_archive(tmp_path / "alerax_out.tar.gz")
        res = api.rank(
            ALERAX_SPECIES,
            [archive],
            from_tool=tool,
            print_summary=False,
            html_report=False,
            output_prefix=str(tmp_path / f"out_{tool}"),
        )
        assert res.best_order
        assert res.total_weight > 0
        # 归档被展开（成员活在临时目录里，但展开记录必须留痕）
        assert archive in res.run_metadata.get("archives_expanded", {})

    def test_expanded_root_contains_reconciliations_summaries(self, tmp_path):
        from maxtic_next.io.compression import expand_archive_inputs

        archive = _make_alerax_archive(tmp_path / "alerax_out.tar.gz")
        expanded, _notes = expand_archive_inputs([archive], "alerax")
        assert len(expanded) == 1
        assert os.path.isdir(os.path.join(expanded[0], "reconciliations", "summaries"))


# ======================================================================
# BUG-05 --from alerax <目录> --dry-run 不再误报致命错误
# ======================================================================
def test_bug05_alerax_directory_dry_run_passes():
    res = api.rank(
        ALERAX_SPECIES,
        [ALERAX_RUN],
        from_tool="alerax",
        dry_run=True,
        print_summary=False,
        html_report=False,
    )
    assert res.run_metadata["dry_run"] is True
    assert res.run_metadata["dry_run_ok"] is True, res.dry_run_report


# ======================================================================
# BUG-06 -o/--constraints-out 不得静默覆盖既有文件
# ======================================================================
class TestBug06ConstraintsOutOverwrite:
    def test_existing_file_is_refused_without_force(self, tmp_path):
        out = tmp_path / "existing.csv"
        out.write_text("PRESERVE\n", encoding="utf-8")
        with pytest.raises(FileExistsError):
            api.rank(
                ALERAX_SPECIES,
                [ALERAX_RUN],
                from_tool="alerax",
                constraints_out=str(out),
                print_summary=False,
                html_report=False,
            )
        assert out.read_text(encoding="utf-8") == "PRESERVE\n"

    def test_force_allows_overwrite(self, tmp_path):
        out = tmp_path / "existing.csv"
        out.write_text("PRESERVE\n", encoding="utf-8")
        api.rank(
            ALERAX_SPECIES,
            [ALERAX_RUN],
            from_tool="alerax",
            constraints_out=str(out),
            force=True,
            print_summary=False,
            html_report=False,
        )
        assert out.read_text(encoding="utf-8").startswith("#family")

    def test_cli_exits_3(self, tmp_path):
        out = tmp_path / "existing.csv"
        out.write_text("PRESERVE\n", encoding="utf-8")
        proc = _cli(
            ALERAX_SPECIES,
            ALERAX_RUN,
            "--from",
            "alerax",
            "-o",
            str(out),
            "--no-html",
        )
        assert proc.returncode == 3, proc.stdout + proc.stderr
        assert "--force" in proc.stderr
        assert out.read_text(encoding="utf-8") == "PRESERVE\n"


# ======================================================================
# BUG-07 --min-transfer-distance 被忽略：正式运行不得静默成功
# ======================================================================
class TestBug07MinTransferDistanceIgnored:
    def test_real_run_fails_with_clear_error(self, tmp_path):
        with pytest.raises(ValueError, match="被忽略"):
            api.rank(
                TREE,
                CONS,
                min_transfer_distance=3.0,
                print_summary=False,
                html_report=False,
                output_prefix=str(tmp_path / "out"),
            )

    def test_dry_run_and_real_run_agree_on_failure(self, tmp_path):
        tree = _tree_from(TREE)
        report = dry_run_check(tree, [CONS], min_transfer_distance=3.0)
        assert report["ok"] is False
        proc = _cli(TREE, CONS, "--d", "3", "--no-html", "-p", str(tmp_path / "out"))
        assert proc.returncode == 4, proc.stdout + proc.stderr
        # stdout 仍是可机读摘要，不得混入 ERROR: 行
        assert "ERROR:" not in proc.stdout

    def test_partial_distance_columns_still_warn_only(self, tmp_path):
        """只有部分约束带距离列时，删除确实发生了：仍按 warning 处理，不中止。"""
        cons = _write(tmp_path, "mixed.tsv", "61 62 10.0 5.0\n61 67 20.0 0.5\n62 45 30.0\n")
        res = api.rank(
            TREE,
            cons,
            min_transfer_distance=3.0,
            print_summary=False,
            html_report=False,
            output_prefix=str(tmp_path / "out"),
        )
        assert res.best_order


# ======================================================================
# BUG-08 --random-trees 分布文件纳入产物事务
# ======================================================================
class TestBug08RandomDistTransaction:
    def test_failed_run_does_not_create_distribution_file(self, tmp_path):
        prefix = str(tmp_path / "out")
        # 只让三件套中的第一个"已存在"，运行应以 FileExistsError 中止
        open(prefix + ".mt.informative.tsv", "w", encoding="utf-8").write("keep me\n")
        with pytest.raises(FileExistsError):
            api.rank(
                TREE,
                CONS,
                seed=42,
                random_trees=5,
                print_summary=False,
                html_report=False,
                output_prefix=prefix,
            )
        assert not os.path.exists(prefix + ".mt.random_dist.tsv")

    def test_existing_distribution_file_blocks_before_any_write(self, tmp_path):
        prefix = str(tmp_path / "out")
        open(prefix + ".mt.random_dist.tsv", "w", encoding="utf-8").write("keep me\n")
        with pytest.raises(FileExistsError):
            api.rank(
                TREE,
                CONS,
                seed=42,
                random_trees=5,
                print_summary=False,
                html_report=False,
                output_prefix=prefix,
            )
        assert not os.path.exists(prefix + ".mt.informative.tsv")
        assert not os.path.exists(prefix + ".mt.conflicts.tsv")
        assert not os.path.exists(prefix + ".mt.partial_order.tsv")


# ======================================================================
# BUG-09 --target-clade 传叶子标签：显式拒绝，不再静默得到空集
# ======================================================================
class TestBug09TargetCladeLeaf:
    def test_prune_rejects_leaf_label(self):
        tree = _tree_from(TREE)
        with pytest.raises(ValueError, match="叶子"):
            prune_constraints(tree, api.build_constraints(CONS), "CYAP8")

    def test_dry_run_reports_error(self, tmp_path):
        tree = _tree_from(TREE)
        report = dry_run_check(tree, [CONS], target_clade="CYAP8")
        assert report["ok"] is False
        assert any("叶子" in it["message"] for it in report["issues"])

    def test_real_run_fails(self, tmp_path):
        with pytest.raises(ValueError, match="叶子"):
            api.rank(
                TREE,
                CONS,
                target_clade="CYAP8",
                print_summary=False,
                html_report=False,
                output_prefix=str(tmp_path / "out"),
            )


# ======================================================================
# BUG-10 --target-clade-ancestor-map 单独使用：显式拒绝
# ======================================================================
def test_bug10_ancestor_map_without_target_clade_is_rejected(tmp_path):
    with pytest.raises(ValueError, match="target-clade"):
        api.rank(
            TREE,
            CONS,
            ancestor_map=True,
            print_summary=False,
            html_report=False,
            output_prefix=str(tmp_path / "out"),
        )
    proc = _cli(TREE, CONS, "--target-clade-ancestor-map", "--no-html")
    assert proc.returncode == 4, proc.stdout + proc.stderr
    assert "target-clade" in proc.stderr


# ======================================================================
# BUG-11 KeyError 消息不得再套一层引号
# ======================================================================
def test_bug11_keyerror_message_has_no_extra_quotes(tmp_path):
    proc = _cli(TREE, CONS, "--target-clade", "NOPE", "--no-html")
    assert proc.returncode == 4, proc.stdout + proc.stderr
    assert '错误："' not in proc.stderr
    assert "错误：--target-clade" in proc.stderr
    assert proc.stderr.count("NOPE") == 1


# ======================================================================
# BUG-12 ALE 文件级缓存：JSON + 严格校验，坏条目只当未命中
# ======================================================================
class TestBug12AleCache:
    def _convert(self, cache_dir):
        species = _tree_from(ALE_TOPO_SPECIES)
        return convert_from_ale(
            species, [ALE_TOPO_REC], min_family_size=0, cache_dir=cache_dir, quiet=True
        )

    def test_cache_is_json_and_round_trips(self, tmp_path):
        cache = str(tmp_path / "cache")
        first = self._convert(cache)
        files = os.listdir(cache)
        assert files and all(name.endswith(".json") for name in files)
        second = self._convert(cache)
        assert sorted(c.to_edge_key() for c in first.constraints) == sorted(
            c.to_edge_key() for c in second.constraints
        )

    @pytest.mark.parametrize(
        "payload",
        [
            '["a", "b"]',
            '{"x": 1, "y": 2, "z": 3, "w": 4, "v": 5, "u": 6}',
            "[[1], [2], 3, 4, 5, 6]",
            "{not json",
        ],
    )
    def test_malformed_cache_entry_is_ignored(self, tmp_path, payload):
        cache = str(tmp_path / "cache")
        expected = self._convert(cache)
        cache_file = os.path.join(cache, os.listdir(cache)[0])
        with open(cache_file, "w", encoding="utf-8") as fh:
            fh.write(payload)
        # 坏条目必须只意味着"重新解析"，而不是 IndexError / KeyError 崩溃
        got = self._convert(cache)
        assert sorted(c.to_edge_key() for c in got.constraints) == sorted(
            c.to_edge_key() for c in expected.constraints
        )

    def test_legacy_pickle_entry_is_never_read(self, tmp_path):
        """目录里残留的旧 ``.pkl`` 条目不得被反序列化，也不影响解析结果。"""
        import pickle

        cache = tmp_path / "cache"
        cache.mkdir()
        (cache / "deadbeef.pkl").write_bytes(pickle.dumps({"61,62": 999}))
        got = self._convert(str(cache))
        assert got.constraints  # 仍从真实文件解析出约束


# ======================================================================
# BUG-13 --from-ale 与 --from 同时给出：显式冲突
# ======================================================================
class TestBug13ConflictingAdapterOptions:
    def test_conflict_is_rejected(self):
        with pytest.raises(ValueError, match="冲突"):
            api.rank(
                ALE_TREE,
                ALE_REC,
                from_ale=True,
                from_tool="ranger",
                print_summary=False,
                html_report=False,
            )

    def test_equivalent_ale_spelling_is_allowed(self, tmp_path):
        res = api.rank(
            ALE_TREE,
            ALE_REC,
            from_ale=True,
            from_tool="ale",
            print_summary=False,
            html_report=False,
            constraints_out=str(tmp_path / "cons.csv"),
        )
        assert res.best_order == []

    def test_cli_exit_code(self):
        proc = _cli(ALE_TREE, ALE_REC, "--from-ale", "--from", "ranger", "--no-html")
        assert proc.returncode == 4, proc.stdout + proc.stderr
        assert "冲突" in proc.stderr


# ======================================================================
# BUG-14 `(` 后跟 TAB：TAB 与空格同等对待
# ======================================================================
class TestBug14TabAfterOpenParen:
    def test_tab_before_subtree_is_whitespace(self, tmp_path):
        path = _write(tmp_path, "tab.tree", "(\t(A:1,B:1)1:1,C:1)2;\n")
        tree = _tree_from(path)
        assert sorted(tree.get_leaves_names()) == ["A", "B", "C"]
        assert sorted(tree.internal_node_labels()) == ["1", "2"]

    def test_tab_after_comma_and_leading_tab(self, tmp_path):
        for newick in ("((A:1,B:1)1:1,\tC:1)2;", "\t((A:1,B:1)1:1,C:1)2;"):
            tree = _tree_from(_write(tmp_path, "tab2.tree", newick + "\n"))
            assert sorted(tree.get_leaves_names()) == ["A", "B", "C"]

    def test_minitree_with_tab_still_matches(self, tmp_path):
        newick = open(TREE, encoding="utf-8").read().strip().replace("(", "(\t", 1)
        tree = _tree_from(_write(tmp_path, "tab3.tree", newick + "\n"))
        original = read_newick_file(TREE)
        assert tree.get_leaves_names() == original.get_leaves_names()
        assert sorted(tree.internal_node_labels()) == sorted(original.internal_node_labels())
