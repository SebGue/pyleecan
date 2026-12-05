"""A matplotlib figure is shown by `show_fig(fig)` (its window, or the interactive viewer of a marimo notebook),
never by `fig.show()` or `plt.show()` (scidatatool/plot/figure.py).
"""

import ast

import pytest

from pyleecan.definitions import MAIN_DIR
from tests.conventions.modules import package_modules

ALLOWED = {"scidatatool/plot/figure.py"}
"""show_fig itself"""

TO_UPDATE = {
    "import_data/import_gen_pwm.py",
    "machine/machine.py",
    "scidatatool/utils/filter_spectral_leakage.py",
}
"""plt.show() of several figures or of an animation (debug plots)"""


def shows(tree):
    """Lines of the calls fig.show(), figure.show(), plt.show() (figures of matplotlib)."""
    for node in ast.walk(tree):
        if (
            isinstance(node, ast.Call)
            and isinstance(node.func, ast.Attribute)
            and node.func.attr == "show"
            and isinstance(node.func.value, ast.Name)
            and (node.func.value.id == "plt" or node.func.value.id.startswith("fig"))
        ):
            yield node.lineno


@pytest.mark.parametrize(
    "path",
    [
        pytest.param(path, id=name)
        for path in package_modules()
        if (name := path.relative_to(MAIN_DIR).as_posix()) not in ALLOWED | TO_UPDATE
        and not name.startswith("gui/")
    ],
)
def test_show_fig(path):
    lines = list(shows(ast.parse(path.read_text(encoding="utf-8"))))
    assert lines == [], f"show_fig(fig) in place of the show() of the lines {lines}"


def test_found():
    code = "fig.show()\nfig_2.show()\nplt.show()\npv_plotter.show()\nshow_fig(fig)\n"
    assert list(shows(ast.parse(code))) == [1, 2, 3]
