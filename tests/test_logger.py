"""Tests for the MassFlow logger."""

import subprocess
import sys
from pathlib import Path

import pytest

from massflow.tools.logger import LoggerManager


@pytest.fixture(name="group_logger")
def _group_logger(request: pytest.FixtureRequest):
    """Return a function that configures one logger group and closes it after the test."""

    def configure(name: str, log_dir: Path):
        manager = LoggerManager()
        manager.init_app(log_dir=str(log_dir))
        logger = manager.get_logger(name)

        def close() -> None:
            for handler in logger.handlers[:]:
                logger.removeHandler(handler)
                handler.close()

        request.addfinalizer(close)
        return logger

    return configure


def test_messages_go_to_the_console_and_a_file(group_logger, tmp_path: Path, capsys) -> None:
    logger = group_logger("massflow_log_test", tmp_path / "new" / "logs")

    logger.info("hello")

    assert "hello" in capsys.readouterr().out
    log_file = tmp_path / "new" / "logs" / "massflow_log_test.log"
    assert "hello" in log_file.read_text(encoding="utf-8")


def test_console_is_used_alone_when_the_folder_cannot_be_created(
    group_logger, tmp_path: Path, capsys
) -> None:
    blocked = tmp_path / "blocked"
    blocked.write_text("a file, not a folder", encoding="utf-8")

    logger = group_logger("massflow_console_test", blocked / "logs")
    logger.info("hello")

    output = capsys.readouterr().out
    assert len(logger.handlers) == 1
    assert "No log file" in output
    assert "hello" in output


def test_import_leaves_the_root_logger_alone(tmp_path: Path) -> None:
    code = (
        "import logging, sys\n"
        "logging.basicConfig(stream=sys.stderr, level=logging.INFO)\n"
        "root = logging.getLogger()\n"
        "before = list(root.handlers), root.level\n"
        "import massflow\n"
        "from massflow.tools.logger import get_logger\n"
        "get_logger('massflow').warning('from massflow')\n"
        "assert (list(root.handlers), root.level) == before\n"
        "root.info('from the application')\n"
    )
    result = subprocess.run(
        [sys.executable, "-c", code], cwd=tmp_path, capture_output=True, text=True, check=False
    )

    assert result.returncode == 0, result.stderr
    assert "from the application" in result.stderr
    assert "from massflow" not in result.stderr
    assert "from massflow" in result.stdout
