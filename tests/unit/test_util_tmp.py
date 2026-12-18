"""
Unit tests for removing the temporary directory, in `util.remove_tmp_dir`
and at the end of `BasePipeline.main`.
"""

import argparse
import errno
import logging
import os
import shutil
import sys
from typing import List

import pytest

sys.path.insert(
    0,
    os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..")),
)

from sentieon_cli import pipeline as pipeline_module  # noqa: E402
from sentieon_cli import util  # noqa: E402
from sentieon_cli.dag import DAG  # noqa: E402
from sentieon_cli.pipeline import BasePipeline  # noqa: E402

PACKAGE_LOGGER = "sentieon_cli"
REAL_RMTREE = shutil.rmtree


class _RecordingHandler(logging.Handler):
    """Collects log records from the package logger."""

    def __init__(self) -> None:
        super().__init__(logging.DEBUG)
        self.records: List[logging.LogRecord] = []

    def emit(self, record: logging.LogRecord) -> None:
        self.records.append(record)


@pytest.fixture
def records():
    """Capture the package logger, which does not propagate to the root."""
    handler = _RecordingHandler()
    package_logger = logging.getLogger(PACKAGE_LOGGER)
    level_before = package_logger.level
    package_logger.addHandler(handler)
    yield handler.records
    package_logger.removeHandler(handler)
    package_logger.setLevel(level_before)


def _warnings(records):
    return [r.getMessage() for r in records if r.levelno == logging.WARNING]


def _populated_dir(base):
    path = base / "tmpdir"
    (path / "sub").mkdir(parents=True)
    (path / "a.txt").write_text("a")
    (path / "sub" / "b.txt").write_text("b")
    return path


def _always_failing_rmtree(path, *args, **kwargs):
    raise OSError(errno.ENOTEMPTY, "Directory not empty", str(path))


# remove_tmp_dir


def test_removes_a_populated_directory(tmp_path, records):
    path = _populated_dir(tmp_path)

    assert util.remove_tmp_dir(path, delay=0) is True
    assert not path.exists()
    assert _warnings(records) == []


def test_retries_after_a_file_appears_during_removal(
    tmp_path, monkeypatch, records
):
    path = _populated_dir(tmp_path)
    calls = []

    def flaky_rmtree(target, *args, **kwargs):
        calls.append(target)
        if len(calls) == 1:
            # Finder drops a .DS_Store while the tree is being emptied
            (path / ".DS_Store").write_text("")
            raise OSError(errno.ENOTEMPTY, "Directory not empty", str(target))
        return REAL_RMTREE(target, *args, **kwargs)

    monkeypatch.setattr(shutil, "rmtree", flaky_rmtree)

    assert util.remove_tmp_dir(path, delay=0) is True
    assert len(calls) == 2
    assert not path.exists()
    assert _warnings(records) == []


def test_warns_and_returns_false_when_every_attempt_fails(
    tmp_path, monkeypatch, records
):
    path = _populated_dir(tmp_path)
    calls = []

    def failing(target, *args, **kwargs):
        calls.append(target)
        _always_failing_rmtree(target)

    monkeypatch.setattr(shutil, "rmtree", failing)

    assert util.remove_tmp_dir(path, attempts=3, delay=0) is False
    assert len(calls) == 3
    warnings = _warnings(records)
    assert len(warnings) == 1
    assert str(path) in warnings[0]
    assert "Directory not empty" in warnings[0]
    assert "deleted manually" in warnings[0]


def test_missing_directory_counts_as_removed(tmp_path, records):
    path = tmp_path / "never-created"

    assert util.remove_tmp_dir(path, delay=0) is True
    assert _warnings(records) == []


# BasePipeline.main


class _DummyPipeline(BasePipeline):
    def validate(self) -> None:
        pass

    def configure(self) -> None:
        pass

    def build_dag(self) -> DAG:
        return DAG()


class _FailingPipeline(_DummyPipeline):
    def build_dag(self) -> DAG:
        raise RuntimeError("boom")


def test_main_succeeds_when_the_tmpdir_cannot_be_removed(
    tmp_path, monkeypatch, records
):
    monkeypatch.setenv("SENTIEON_TMPDIR", str(tmp_path))
    monkeypatch.setattr(shutil, "rmtree", _always_failing_rmtree)
    monkeypatch.setattr(util.time, "sleep", lambda _: None)
    pipeline = _DummyPipeline()
    pipeline.dry_run = True

    pipeline.main(argparse.Namespace(loglevel="INFO"))

    messages = [r.getMessage() for r in records]
    assert any("status: succeeded" in m for m in messages)
    assert not any("status: failed" in m for m in messages)
    assert any("deleted manually" in m for m in _warnings(records))
    assert len(list(tmp_path.iterdir())) == 1  # left behind, not fatal


def test_main_raises_the_dag_error_when_the_tmpdir_cannot_be_removed(
    tmp_path, monkeypatch, records
):
    monkeypatch.setenv("SENTIEON_TMPDIR", str(tmp_path))
    monkeypatch.setattr(shutil, "rmtree", _always_failing_rmtree)
    monkeypatch.setattr(util.time, "sleep", lambda _: None)
    pipeline = _FailingPipeline()

    with pytest.raises(RuntimeError, match="boom"):
        pipeline.main(argparse.Namespace(loglevel="INFO"))

    messages = [r.getMessage() for r in records]
    assert any("status: failed" in m for m in messages)
    assert any("deleted manually" in m for m in _warnings(records))


def test_main_skips_removal_with_retain_tmpdir(tmp_path, monkeypatch):
    monkeypatch.setenv("SENTIEON_TMPDIR", str(tmp_path))
    calls = []
    monkeypatch.setattr(
        pipeline_module,
        "remove_tmp_dir",
        lambda *a, **k: calls.append(a) or True,
    )
    pipeline = _DummyPipeline()
    pipeline.dry_run = True
    pipeline.retain_tmpdir = True

    pipeline.main(argparse.Namespace(loglevel="WARNING"))

    assert calls == []
    assert len(list(tmp_path.iterdir())) == 1
