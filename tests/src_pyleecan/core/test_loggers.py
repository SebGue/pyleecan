from pyleecan._core.incomplete import incomplete_object
from logging import Logger, makeLogRecord

import pytest

from pyleecan._core.class_info import ClassInfo
from pyleecan._core.config.loggers import (
    LOG_MAX_BYTES,
    UserFileHandler,
    gen_logger_config_dict,
)
from pyleecan._core.config.paths import USER_DIR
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
    config = gen_logger_config_dict("Pyleecan")["handlers"]["file_handler"]
    assert config["filename"] == USER_DIR + "/pyleecan.log"
    assert config["maxBytes"] == LOG_MAX_BYTES == 10 * 1024**2
    assert config["backupCount"] == 1  # Without it, no rollover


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
