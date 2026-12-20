"""核心仓"待确认"项 Q-01 ~ Q-06 的复核与回归测试。

覆盖范围（与 PR 正文的逐条结论一一对应）：

* Q-01（D-1）：适配器"零事件"输入在正式运行中也必须失败（与 ``--dry-run`` 对齐），
  且 eccetera 原有的 XML 解析错误路径不受影响；
* Q-02（D-2）：文本模式 + 归档里是上游输出成员 → 报"请加 --from"的可操作错误；
  普通文本约束归档仍照常展开（原本的行为）；
* Q-03（D-3）：CLI 拒绝 ``--mcmc-temperature 0`` 并说明"0 不是 auto 的别名"，
  API 的 ``mcmc_temperature=0.0`` 仍为 auto 哨兵；
* Q-04：``logical_stem`` 的文档示例（``.uml_rec`` 是整体扩展名，词干保留 ``.ale``）；
* Q-05（D-4）：断点续跑后 ``local_search_iterations`` 为累计值，
  新增 ``local_search_iterations_this_run`` 为本次值，NOTE 同时给出两个数；
* Q-06：产物覆盖守卫先于**任何计算**，`-p` 复用既有前缀时不再白跑局部搜索。
"""

import os
import re
import subprocess
import sys
import tarfile
import time

import pytest

from maxtic_next import api
from maxtic_next.io.compression import (
    CompressedArchiveError,
    logical_stem,
    read_text,
)

DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
TREE = os.path.join(DATA, "minitree.tree")
CONS = os.path.join(DATA, "Cyano_CUTConstraints.tsv")
SRC = os.path.dirname(DATA)


def _cli(*args):
    """以子进程跑 CLI，返回 ``CompletedProcess``（真实退出码与 stdout/stderr）。"""
    env = dict(os.environ, PYTHONPATH=SRC)
    return subprocess.run(
        [sys.executable, "-m", "maxtic_next", *args],
        capture_output=True,
        text=True,
        env=env,
    )


# ======================================================================
# Q-06：覆盖守卫前移（先检查、后计算）
# ======================================================================
class TestQ06OverwriteGuardRunsBeforeCompute:
    def test_existing_output_aborts_before_local_search(self, tmp_path):
        """既有三件套 + ``--ls 30``：必须立即失败，而不是搜完 30 秒才失败。"""
        prefix = str(tmp_path / "out")
        open(prefix + ".mt.informative.tsv", "w", encoding="utf-8").write("keep me\n")

        started = time.monotonic()
        with pytest.raises(FileExistsError):
            api.rank(
                TREE,
                CONS,
                seed=42,
                local_search=30.0,
                print_summary=False,
                html_report=False,
                output_prefix=prefix,
            )
        elapsed = time.monotonic() - started
        # 守卫在局部搜索之前：远小于 --ls 30
        assert elapsed < 5.0, f"覆盖守卫仍在计算之后（耗时 {elapsed:.1f}s）"
        # 失败运行不产生其它产物
        assert not os.path.exists(prefix + ".mt.conflicts.tsv")
        assert not os.path.exists(prefix + ".mt.partial_order.tsv")

    def test_existing_distribution_aborts_before_compute(self, tmp_path):
        """既有分布文件 + ``--rd 3``：同样在计算前中止，且不新建三件套。"""
        prefix = str(tmp_path / "out")
        open(prefix + ".mt.random_dist.tsv", "w", encoding="utf-8").write("keep me\n")

        started = time.monotonic()
        with pytest.raises(FileExistsError):
            api.rank(
                TREE,
                CONS,
                seed=42,
                random_trees=3,
                local_search=30.0,
                print_summary=False,
                html_report=False,
                output_prefix=prefix,
            )
        assert time.monotonic() - started < 5.0
        for suffix in (".mt.informative.tsv", ".mt.conflicts.tsv", ".mt.partial_order.tsv"):
            assert not os.path.exists(prefix + suffix)


# ======================================================================
# Q-02：多成员归档的两种入口
# ======================================================================
def _make_tar(path, members):
    """把 ``[(arcname, content), ...]`` 写成一个 tar 归档。"""
    with tarfile.open(path, "w:gz") as tf:
        for arcname, content in members:
            tmp = path.parent / os.path.basename(arcname)
            tmp.write_text(content, encoding="utf-8")
            tf.add(tmp, arcname=arcname)
    return str(path)


class TestQ02MultiMemberArchive:
    def test_text_mode_expands_members_as_constraint_files(self, tmp_path):
        """文本模式（无 ``--from``）下，归档成员被逐个当约束文件解析（当前行为）。"""
        archive = _make_tar(
            tmp_path / "set.tar.gz",
            [("a.tsv", "61 62 1.0\n"), ("b.tsv", "61 45 2.0\n")],
        )
        res = api.rank(
            TREE,
            [archive],
            seed=42,
            print_summary=False,
            html_report=False,
            output_prefix=str(tmp_path / "out"),
        )
        assert res.best_order
        assert archive in res.run_metadata.get("archives_expanded", {})

    def test_archive_read_as_single_text_gives_tar_hint(self, tmp_path):
        """把一个多成员归档当**单个文本**读取：抛带 ``tar -xzOf`` 指引的错误。"""
        archive = _make_tar(
            tmp_path / "set.tar.gz",
            [("a.tsv", "61 62 1.0\n"), ("b.tsv", "61 45 2.0\n")],
        )
        with pytest.raises(CompressedArchiveError) as excinfo:
            read_text(archive)
        message = str(excinfo.value)
        assert "tar -xzOf" in message
        assert "a.tsv" in message


# ======================================================================
# Q-04：logical_stem 文档示例（``.uml_rec`` 是整体扩展名）
# ======================================================================
class TestQ04LogicalStemDocumentedExample:
    def test_compressed_and_plain_share_the_same_stem(self):
        compressed = logical_stem("/x/gene_1.modif.ale.uml_rec.gz")
        plain = logical_stem("/x/gene_1.modif.ale.uml_rec")
        assert compressed == plain == "gene_1.modif.ale"

    def test_simple_extension_is_stripped(self):
        assert logical_stem("/x/fam1.tsv.gz") == "fam1"
        assert logical_stem("/x/fam1.meanTransfers.txt") == "fam1.meanTransfers"


# ======================================================================
# D-1（Q-01）：适配器"零事件"输入 —— 正式运行与 --dry-run 同口径失败
# ======================================================================
class TestD1ZeroEventAdapterFailsRun:
    @pytest.mark.parametrize("tool", ["ale", "ranger", "artra"])
    def test_zero_event_input_raises_in_real_run(self, tmp_path, tool):
        junk = tmp_path / "junk.txt"
        junk.write_text("", encoding="utf-8")
        with pytest.raises(ValueError, match="未产出任何约束"):
            api.rank(
                TREE,
                [str(junk)],
                from_tool=tool,
                print_summary=False,
                html_report=False,
                output_prefix=str(tmp_path / "out"),
            )

    @pytest.mark.parametrize("tool", ["ale", "ranger", "artra"])
    def test_dry_run_and_real_run_agree(self, tmp_path, tool):
        junk = tmp_path / "junk.txt"
        junk.write_text("", encoding="utf-8")
        dry = api.rank(
            TREE,
            [str(junk)],
            from_tool=tool,
            dry_run=True,
            print_summary=False,
            html_report=False,
        )
        assert dry.run_metadata["dry_run_ok"] is False

    def test_cli_exits_4_with_chinese_error(self, tmp_path):
        junk = tmp_path / "junk.txt"
        junk.write_text("", encoding="utf-8")
        proc = _cli(
            TREE,
            str(junk),
            "--from",
            "ale",
            "--no-html",
            "-p",
            str(tmp_path / "out"),
        )
        assert proc.returncode == 4, proc.stdout + proc.stderr
        assert "错误：" in proc.stderr
        assert "未产出任何约束" in proc.stderr

    def test_eccetera_parse_error_path_is_unchanged(self, tmp_path):
        """ecceTERA 的垃圾输入仍走原有 XML 解析错误（不是新的"零约束"错误）。"""
        junk = tmp_path / "junk.txt"
        junk.write_text("not xml at all\n", encoding="utf-8")
        with pytest.raises(ValueError) as excinfo:
            api.rank(
                TREE,
                [str(junk)],
                from_tool="eccetera",
                print_summary=False,
                html_report=False,
                output_prefix=str(tmp_path / "out"),
            )
        message = str(excinfo.value)
        assert "recPhyloXML" in message
        assert "未产出任何约束" not in message


# ======================================================================
# D-2（Q-02）：文本模式 + 上游输出归档 → 提示补 --from
# ======================================================================
class TestD2TextModeArchiveWithUpstreamMembers:
    def test_uml_rec_members_raise_actionable_error(self, tmp_path):
        archive = _make_tar(
            tmp_path / "aleset.tar.gz",
            [("a.uml_rec", "1 reconciled\n"), ("b.uml_rec", "1 reconciled\n")],
        )
        with pytest.raises(ValueError, match="--from"):
            api.rank(
                TREE,
                [archive],
                seed=42,
                print_summary=False,
                html_report=False,
                output_prefix=str(tmp_path / "out"),
            )

    def test_cli_exits_4_with_hint(self, tmp_path):
        archive = _make_tar(
            tmp_path / "aleset.tar.gz",
            [("a.uml_rec", "1 reconciled\n"), ("b.uml_rec", "1 reconciled\n")],
        )
        proc = _cli(TREE, archive, "--no-html", "-p", str(tmp_path / "out"))
        assert proc.returncode == 4, proc.stdout + proc.stderr
        assert "错误：" in proc.stderr
        assert "--from" in proc.stderr

    @pytest.mark.parametrize("member_name", ["fam_transfers.txt", "fam_meanTransfers.txt"])
    def test_alerax_member_names_are_detected(self, tmp_path, member_name):
        archive = _make_tar(
            tmp_path / "aleraxset.tar.gz",
            [(member_name, "A B 0.5\n")],
        )
        with pytest.raises(ValueError, match="--from"):
            api.rank(
                TREE,
                [archive],
                seed=42,
                print_summary=False,
                html_report=False,
                output_prefix=str(tmp_path / "out"),
            )

    def test_plain_constraint_archive_is_not_affected(self, tmp_path):
        """普通文本约束归档（.tsv）仍按成员逐个解析，不被误判为上游输出。"""
        archive = _make_tar(
            tmp_path / "plain.tar.gz",
            [("a.tsv", "61 62 1.0\n"), ("b.tsv", "61 45 2.0\n")],
        )
        res = api.rank(
            TREE,
            [archive],
            seed=42,
            print_summary=False,
            html_report=False,
            output_prefix=str(tmp_path / "out"),
        )
        assert res.best_order


# ======================================================================
# D-3（Q-03）：CLI 仍拒绝 `--mcmc-temperature 0`，API 的 0.0 仍是 auto
# ======================================================================
class TestD3McmcTemperatureZero:
    def test_cli_rejects_zero_with_explicit_hint(self):
        proc = _cli(TREE, CONS, "--mcmc", "--mcmc-temperature", "0", "--no-html")
        assert proc.returncode == 2, proc.stdout + proc.stderr
        assert "不是 auto 的别名" in proc.stderr
        assert "'auto'" in proc.stderr

    def test_cli_accepts_auto(self, tmp_path):
        proc = _cli(
            TREE,
            CONS,
            "--mcmc",
            "--mcmc-iters",
            "20",
            "--mcmc-temperature",
            "auto",
            "--no-html",
            "-p",
            str(tmp_path / "out"),
        )
        # 只要 argparse 接受即可（完整的 MCMC 由其它用例覆盖）
        assert proc.returncode in (0, 3), proc.stdout + proc.stderr

    def test_api_zero_still_means_auto(self, tmp_path):
        res = api.rank(
            TREE,
            CONS,
            seed=42,
            mcmc=True,
            mcmc_iters=20,
            mcmc_temperature=0.0,
            print_summary=False,
            html_report=False,
            output_prefix=str(tmp_path / "out"),
        )
        meta = res.run_metadata
        assert meta["mcmc_temperature_is_auto"] is True
        assert meta["mcmc_temperature"] == pytest.approx(max(res.total_weight, 1.0) / 100)


# ======================================================================
# D-4（Q-05）：续跑后的"本次 / 累计"迭代数
# ======================================================================
def _cancel_after(budget):
    """构造一个在第 ``budget`` 次检查后返回真的 stop_check。"""
    state = {"n": 0}

    def _check():
        state["n"] += 1
        return state["n"] > budget

    return _check, state


class TestD4IterationAccounting:
    def _phase1(self, tmp_path, checkpoint):
        check, state = _cancel_after(200)
        res = api.rank(
            TREE,
            CONS,
            seed=42,
            local_search=5.0,
            local_search_max_iterations=10**9,
            checkpoint_path=checkpoint,
            checkpoint_interval=0.0,
            stop_check=check,
            print_summary=False,
            html_report=False,
            output_prefix=str(tmp_path / "p1"),
        )
        assert res.run_metadata["cancelled"] is True
        return res

    def test_this_run_is_split_from_cumulative(self, tmp_path):
        checkpoint = str(tmp_path / "ck.json")
        first = self._phase1(tmp_path, checkpoint)
        cumulative_first = first.run_metadata["local_search_iterations"]
        assert first.run_metadata["local_search_iterations_this_run"] == cumulative_first
        # 检查点保留（取消时不清理），可续跑
        assert os.path.exists(checkpoint)

        check, _state = _cancel_after(100)
        second = api.rank(
            TREE,
            CONS,
            seed=42,
            local_search=5.0,
            local_search_max_iterations=10**9,
            checkpoint_path=checkpoint,
            checkpoint_interval=0.0,
            stop_check=check,
            print_summary=False,
            html_report=False,
            output_prefix=str(tmp_path / "p2"),
        )
        meta = second.run_metadata
        assert meta["local_search_iterations_this_run"] == 100
        assert meta["local_search_iterations"] == cumulative_first + 100
        assert meta["local_search_iterations_this_run"] != meta["local_search_iterations"]

    def test_wall_clock_note_shows_both_counts(self, tmp_path, capsys):
        checkpoint = str(tmp_path / "ck.json")
        first = self._phase1(tmp_path, checkpoint)
        cumulative_first = first.run_metadata["local_search_iterations"]
        capsys.readouterr()  # 丢弃第一阶段输出

        api.rank(
            TREE,
            CONS,
            seed=42,
            local_search=0.05,
            local_search_max_iterations=10**9,
            checkpoint_path=checkpoint,
            print_summary=False,
            html_report=False,
            output_prefix=str(tmp_path / "p2"),
        )
        err = capsys.readouterr().err
        assert "本次局部搜索实际执行" in err
        assert "本次执行" in err
        this_match = re.search(r"本次执行 (\d+) 次", err)
        total_match = re.search(r"累计 (\d+) 次", err)
        assert this_match is not None, err
        assert total_match is not None, err
        # 两个数都如实给出，且累计 = 续跑前的 200 + 本次执行数
        assert int(total_match.group(1)) == cumulative_first + int(this_match.group(1))
