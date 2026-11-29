"""A machine file loads the same with the legacy and the pydantic load."""

from glob import glob
from os.path import basename, join

import pytest

from pyleecan.classes_common.equality import values_equal
from pyleecan.definitions import DATA_DIR
from pyleecan.Functions.load import load as load_legacy
from pyleecan.Functions_pydantic.load import load


@pytest.mark.parametrize(
    "path",
    sorted(glob(join(DATA_DIR, "Machine", "*.json"))),
    ids=lambda path: basename(path),
)
def test_load_machine_like_legacy(path):
    assert values_equal(load(path).as_dict(), load_legacy(path).as_dict())
