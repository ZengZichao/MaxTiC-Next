"""核心仓"待确认"项 Q-01 ~ Q-06 的复核与回归测试。

覆盖范围（与 PR 正文的逐条结论一一对应）：

* Q-02：多成员归档在**文本模式**下会被展开为多个成员输入（本文件锁定该行为，
  以及"把归档当单个文本读取"时确实抛带 ``tar -xzOf`` 指引的错误）；
* Q-04：``logical_stem`` 的文档示例（``.uml_rec`` 是整体扩展名，词干保留 ``.ale``）；
* Q-06：产物覆盖守卫先于**任何计算**，`-p` 复用既有前缀时不再白跑局部搜索。

Q-01 / Q-03 / Q-05 属行为口径，本轮只复现、不改语义，故不在此设置断言
（避免把待决策的行为固化成契约）。
"""

import os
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
