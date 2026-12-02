from pyleecan._core.incomplete import incomplete_object
from logging import Logger

import pytest

from pyleecan._core.class_info import ClassInfo
from pyleecan._core.logger_context import get_logger

# Class information rebuilt from the dataclasses themselves
class_list = list(ClassInfo().get_dict().values())


@pytest.mark.parametrize("class_dict", class_list, ids=lambda c: c["name"])
def test_loggers(class_dict):
    test_obj = incomplete_object(class_dict["class"])
    logger = get_logger(test_obj)
    logger.info("test")
    assert isinstance(logger, Logger)
