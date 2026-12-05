"""Loggers of pyleecan: console and log file, the logging of the application kept."""

import subprocess
import sys
from logging import DEBUG, WARNING, Handler, Logger, getLogger, makeLogRecord

import pytest

from pyleecan._core.class_info import ClassInfo
from pyleecan._core.config.loggers import (
    DEFAULT_LOG_NAME,
    LOG_MAX_BYTES,
    ConsoleHandler,
    UserFileHandler,
    get_log_file,
    set_console_level,
    set_logger,
)
from pyleecan._core.config.paths import USER_DIR
from pyleecan._core.incomplete import incomplete_object
from pyleecan._core.logger_context import get_logger

# Class information rebuilt from the dataclasses themselves
class_list = list(ClassInfo().get_dict().values())


@pytest.mark.parametrize("class_dict", class_list, ids=lambda c: c["name"])
def test_loggers(class_dict):
    test_obj = incomplete_object(class_dict["class"])
    logger = get_logger(test_obj)
    logger.info("test")
    assert isinstance(logger, Logger)


def test_log_file_of_the_user():
    """pyleecan.log in the folder of the user, limited in size: one previous file kept."""
    logger = getLogger(DEFAULT_LOG_NAME)
    assert get_log_file(logger).replace("\\", "/") == USER_DIR + "/pyleecan.log"
    (handler,) = [h for h in logger.handlers if isinstance(h, UserFileHandler)]
    assert handler.maxBytes == LOG_MAX_BYTES == 10 * 1024**2
    assert handler.backupCount == 1  # Without it, no rollover


def test_log_file_rollover(tmp_path):
    path = tmp_path / "user" / "pyleecan.log"
    handler = UserFileHandler(path, maxBytes=100, backupCount=1, delay=True)
    record = makeLogRecord({"msg": "x" * 60})
    for _ in range(3):
        handler.emit(record)
    handler.close()
    assert path.stat().st_size <= 100
    assert (tmp_path / "user" / "pyleecan.log.1").stat().st_size <= 100
    assert sorted(p.name for p in path.parent.iterdir()) == [
        "pyleecan.log",
        "pyleecan.log.1",
    ]


def run(code):
    """Output of a new process (stdout, stderr)."""
    result = subprocess.run(
        [sys.executable, "-c", code], capture_output=True, text=True, check=True
    )
    return result.stdout, result.stderr


def test_import_keeps_the_logging_of_the_application():
    """The handlers of the application kept; the messages of pyleecan given to them once, at their level."""
    stdout, stderr = run(
        "\n".join(
            [
                "import logging",
                "logging.basicConfig(level=logging.INFO, format='app %(name)s %(message)s')",
                "handlers = list(logging.getLogger().handlers)",
                "import pyleecan",
                "assert logging.getLogger().handlers == handlers",
                "log = logging.getLogger('Pyleecan.Machine')",
                "log.info('info')",
                "log.debug('debug')",
            ]
        )
    )
    assert stderr.splitlines() == ["app Pyleecan.Machine info"]
    assert stdout == ""


def test_console_without_logging_of_the_application():
    stdout, stderr = run(
        "\n".join(
            [
                "import logging, pyleecan",
                "log = logging.getLogger('Pyleecan.Machine')",
                "log.info('info')",
                "log.debug('debug')",
            ]
        )
    )
    assert stdout.endswith("] info\n") and "debug" not in stdout
    assert stderr == ""


class Recorder(Handler):
    """Handler of the application: its records, and whether it was closed."""

    def __init__(self):
        super().__init__()
        self.records, self.closed = [], False

    def emit(self, record):
        self.records.append(record)

    def close(self):
        self.closed = True
        super().close()


def test_set_logger(tmp_path):
    """A logger of a simulation: console and log file, set up again without duplicate; the handlers of the
    application neither closed nor removed.
    """
    application = Recorder()
    getLogger("application").addHandler(application)
    try:
        path = tmp_path / "simu" / "simu.log"
        set_logger("simu_test", str(path))
        logger = set_logger("simu_test", str(path))  # Set up again: no duplicate
        assert [type(h) for h in logger.handlers] == [ConsoleHandler, UserFileHandler]
        assert get_log_file(logger) == str(path)
        getLogger("simu_test.Magnetics").debug("in the file")
        assert "in the file" in path.read_text()
        assert not application.closed
        assert getLogger("application").handlers == [application]
        set_console_level(logger, WARNING)
        assert logger.handlers[0].level == WARNING
        assert logger.handlers[1].level == DEBUG
    finally:
        for handler in getLogger("simu_test").handlers:
            handler.close()
        getLogger("application").removeHandler(application)


def test_console_to_the_application():
    """With a handler on the root logger, a message is given to it, not printed."""
    application = Recorder()
    root = getLogger()
    root.addHandler(application)
    try:
        record = makeLogRecord({"msg": "to the application", "levelno": WARNING})
        ConsoleHandler().handle(record)
        assert application.records == [record]
    finally:
        root.removeHandler(application)
