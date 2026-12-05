"""Configuration of the documentation (docs/conf.py): the Attributes sections given to napoleon."""

import sys

from tests.data import REPO_DIR

sys.path.insert(0, str(REPO_DIR / "docs"))

from conf import list_defaults_in_description  # noqa: E402


def test_list_defaults_in_description():
    """A list default goes to the description: napoleon would split it on its brackets (broken markup)."""
    section = [
        "solution_list : list of {'B', 'H'}, default ['B'], minimum 1",
        "    Solutions kept",
        "names : list of str, default ['a', 'b']",
        "Nt_tot : int, default 120, minimum 1",
        "    Number of time steps",
    ]
    assert list_defaults_in_description(section) == [
        "solution_list : list of {'B', 'H'}, minimum 1",
        "    Solutions kept (default ``['B']``)",
        "names : list of str",
        "    Default ``['a', 'b']``",
        "Nt_tot : int, default 120, minimum 1",
        "    Number of time steps",
    ]
