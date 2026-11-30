"""Machine setup: unknown machine, simulation which fails, drawing in GMSH"""

from os.path import isfile, join

import matplotlib.pyplot as plt
import mock
import pytest
from PySide6 import QtWidgets

from pyleecan import load
from pyleecan.definitions import DATA_DIR
from pyleecan.gui.dialog.d_machine_setup.d_machine_setup import DMachineSetup
from pyleecan.gui.dialog.d_machine_setup.s_preview.s_preview import SPreview
from pyleecan.gui.dialog.d_machine_setup.s_simu.s_simu import SSimu
from pyleecan.machine import MachineSCIM, MachineUD

pytestmark = pytest.mark.gui
WARNING = "PySide6.QtWidgets.QMessageBox.warning"
CRITICAL = "PySide6.QtWidgets.QMessageBox.critical"
FEMM = "pyleecan.interfaces.femm.femm_pyleecan.femm_pyleecan"
RUN = "pyleecan.simulation.simulation.Simulation.run"


@pytest.fixture(scope="module", autouse=True)
def app():
    yield QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    plt.close("all")


@pytest.fixture(scope="module")
def machine():
    return load(join(DATA_DIR, "machine", "Toyota_Prius.json"))


def test_unknown_machine():
    """Message, and first machine of the list (was a ValueError)"""
    with mock.patch(CRITICAL) as critical:
        widget = DMachineSetup(machine=MachineUD(), material_dict={})
    assert critical.called
    assert critical.call_args.args[-1] == "Unknown machine type"
    assert type(widget.machine) is MachineSCIM


def test_simulation_error(machine, tmp_path):
    """The error of the simulation is shown (then out did not exist)"""
    config = {"MAIN": {"RESULT_DIR": str(tmp_path)}}
    widget = SSimu(
        machine=machine, material_dict={}, is_stator=False, test_config_dict=config
    )
    with (
        mock.patch(FEMM),
        mock.patch(RUN, side_effect=ValueError("It failed")),
        mock.patch(WARNING) as warning,
        mock.patch(CRITICAL) as critical,
    ):
        widget.run()
    assert not warning.called
    assert critical.call_args.args[-1] == widget.test_err_msg  # Popup
    assert widget.test_err_msg == "Error while running simulation:\nIt failed"
    assert widget.last_out is None


@pytest.mark.gmsh
def test_draw_gmsh(machine, tmp_path):
    """Button of the preview (was an error)"""
    path = str(tmp_path / "machine.msh")
    widget = SPreview(machine=machine, material_dict={}, is_stator=False)
    table = widget.tab_machine
    with (
        mock.patch.object(table, "get_save_path", return_value=path),
        mock.patch(CRITICAL) as critical,
    ):
        table.draw_GMSH()
    assert not critical.called
    assert isfile(path)
