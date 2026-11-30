"""The widgets edit objects which are not filled yet."""

import pytest

from pyleecan._core.incomplete import incomplete_allowed


@pytest.fixture(autouse=True, scope="package")
def incomplete_objects():
    with incomplete_allowed():
        yield
