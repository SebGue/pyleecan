"""DXF dialogs: hole with magnets, name of the saved figure, no file."""

from os.path import join

import matplotlib.pyplot as plt
from unittest import mock
import numpy as np
import pytest
from PySide6 import QtWidgets

from pyleecan import load
from pyleecan.gui.dxf.dxf_hole import TYPE_COL, DXF_Hole
from pyleecan.gui.dxf.dxf_slot import DXF_Slot
from pyleecan.gui.dxf.dxf_surf import DXF_Surf
from tests.data import TEST_DATA_DIR

pytestmark = pytest.mark.gui
DXF = join(TEST_DATA_DIR, "prius_test.dxf")


@pytest.fixture(scope="module", autouse=True)
def app():
    yield QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    plt.close("all")


def open_dxf(cls, **kwargs):
    """Open the file without conversion (FEMM)."""
    widget = cls(**kwargs)
    widget.is_convert.setChecked(False)
    widget.dxf_path = DXF
    widget.open_document()
    return widget


def select_surface(widget):
    """Select the first closed surface of the file, as a click does."""
    for line in range(len(widget.line_list)):
        for side in (0, 1):
            lines = [line]
            if widget.get_connected_lines(lines, line, widget.line2point[line, side]):
                widget.selected_line[lines] = 1
                widget.add_surface()
                return lines
    raise AssertionError("No closed surface")


def test_hole_with_magnet(tmp_path):
    """Material of the magnets to be set in the GUI (was an error)."""
    widget = open_dxf(DXF_Hole, Zh=8, Lmag=0.1)
    select_surface(widget)
    assert widget.w_surface_list.rowCount() == 1
    assert widget.get_combobox(0, TYPE_COL).currentText() == "Hole"
    assert widget.get_hole().magnet_dict == {}

    widget.get_combobox(0, TYPE_COL).setCurrentIndex(1)
    hole = widget.get_hole()
    magnet = hole.magnet_dict["magnet_0"]
    assert magnet.mat_type is None
    assert magnet.Lmag == 0.1
    assert hole.Zh == 8
    assert "magnet_0" in hole.magnetization_dict_offset

    path = str(tmp_path / "hole.json")
    with mock.patch(
        "PySide6.QtWidgets.QFileDialog.getSaveFileName", return_value=(path, "")
    ):
        widget.save()
    assert load(path).magnet_dict["magnet_0"].mat_type is None


@pytest.mark.parametrize("cls", [DXF_Hole, DXF_Slot, DXF_Surf])
def test_figure_name_and_zoom(cls):
    """The button to save the figure calls get_default_filename (it was a text)."""
    widget = open_dxf(cls)
    assert widget.canvas.get_default_filename().endswith("_visu.png")
    xlim = np.diff(widget.axes.get_xlim())[0]
    event = mock.Mock(xdata=0, ydata=0, button="up", step=1)
    widget.canvas.callbacks.process("scroll_event", event)
    assert np.diff(widget.axes.get_xlim())[0] == pytest.approx(0.8 * xlim)


@pytest.mark.parametrize("cls", [DXF_Hole, DXF_Slot, DXF_Surf])
def test_no_file(cls):
    """Nothing to open (was an error)."""
    cls().open_document()
