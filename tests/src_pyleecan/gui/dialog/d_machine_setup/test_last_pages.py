"""The pages of the lamination, simulation and materials check the values."""

from os.path import join

import mock
import pytest

from pyleecan import load_machine
from pyleecan._core.io.load import load, load_matlib
from pyleecan.definitions import DATA_DIR
from pyleecan.gui.dialog.d_machine_setup import mach_list
from pyleecan.gui.dialog.d_machine_setup.d_machine_setup import DMachineSetup
from pyleecan.gui.dialog.d_machine_setup.s_lam_shape.s_lam_shape import SLamShape
from pyleecan.gui.dialog.d_machine_setup.s_simu.s_simu import SSimu
from pyleecan.gui.dialog.d_mat_lib.d_mat_lib import LIB_KEY, MACH_KEY, DMatLib
from pyleecan.material.material import Material
from tests.src_pyleecan.gui import gui_option as _  # Set unit as [m]

CRITICAL = "PySide6.QtWidgets.QMessageBox.critical"


@pytest.fixture
def machine():
    return load_machine("Toyota_Prius")


@pytest.fixture
def materials():
    return load_matlib(join(DATA_DIR, "material"))


def type_text(page, name, text):
    edit = getattr(page, "lf_" + name)
    edit.setText(text)
    edit.editingFinished.emit()


def test_lamination(qapp, machine, materials):
    page = SLamShape(machine, materials)
    rotor = machine.rotor
    assert page.problem() is None
    for name, limit in (("L1", ">= 0"), ("Kf1", ">= 0")):
        text = getattr(page, "lf_" + name).text()
        before = getattr(rotor, name)
        type_text(page, name, "")
        assert page.problem() == f"You must set {name} !"
        type_text(page, name, "-1")
        assert page.problem() == f"{name} must be {limit}"
        assert getattr(rotor, name) == before
        type_text(page, name, text)
        assert page.problem() is None
    type_text(page, "Kf1", "1.2")
    assert page.problem() == "Kf1 must be <= 1"
    type_text(page, "Kf1", "0.9")
    # The magnets follow the length
    type_text(page, "L1", "0.1")
    assert rotor.L1 == 0.1 and rotor.Kf1 == 0.9
    assert rotor.hole[0].magnet_0.Lmag == rotor.hole[0].magnet_1.Lmag == 0.1


def test_radial_ventilation(qapp, machine, materials):
    stator = machine.stator
    page = SLamShape(machine, materials, is_stator=True)
    page.g_radial.setChecked(True)
    type_text(page, "Wrvd", "")
    assert page.problem() == "You must set Wrvd !"
    type_text(page, "Wrvd", "0.01")
    page.si_Nrvd.setValue(3)
    assert page.problem() is None
    assert (stator.Nrvd, stator.Wrvd) == (3, 0.01)
    length = stator.L1 + 0.03
    assert page.out_length.text() == f"Stator total length = {length:.4g} [m]"
    type_text(page, "Wrvd", "-1")
    page.g_radial.setChecked(False)
    assert page.problem() is None
    assert (stator.Nrvd, stator.Wrvd) == (0, 0)


def test_simulation(qapp, machine, materials):
    page = SSimu(machine, materials, False, test_config_dict={"MAIN": {}})
    assert page.problem() is None
    assert page.si_Na_tot.minimum() == 1 and page.lf_N0.toolTip() != ""
    for name, label in (("N0", "N0"), ("Kmesh", "Kmesh"), ("T_mag", "T_mag")):
        text = getattr(page, "lf_" + name).text()
        type_text(page, name, "")
        with mock.patch(CRITICAL) as popup:
            page.run()  # Not run
        assert popup.call_args.args[-1] == f"You must set {label} !"
        type_text(page, name, text)
    type_text(page, "I1", "")
    assert page.problem() == "You must set Id !"
    type_text(page, "I1", "3")
    assert page.problem() is None
    assert page.simu.input.OP.Id_ref == 3
    page.g_losses_model.setChecked(True)
    type_text(page, "Tsta", "")
    assert page.problem() == "You must set Tsta !"
    page.g_losses_model.setChecked(False)
    assert page.problem() is None


@pytest.fixture
def matlib(qapp, tmp_path):
    material = Material(name="Mat1", path=(tmp_path / "Mat1.json").as_posix())
    dialog = DMatLib(material_dict={LIB_KEY: [material], MACH_KEY: []})
    return dialog.w_setup, dialog


def test_material(matlib):
    page, dialog = matlib
    type_text(page, "rho_elec", "-1")
    assert page.lf_rho_elec.toolTip().startswith("rho must be >= 0")
    with mock.patch(CRITICAL) as popup, mock.patch.object(dialog, "save_material"):
        page.b_save.clicked.emit()
    assert popup.call_args.args[-1] == "rho must be >= 0"
    type_text(page, "rho_elec", "0.1")
    assert page.problem() is None and page.mat.elec.rho == 0.1
    # Empty values (an error before for E, G and alpha_Br)
    for name in ("E", "G", "nu", "L", "alpha_Br", "Ex", "cost_unit"):
        type_text(page, name, "")
    assert page.problem() is None
    struct = page.mat.struct
    assert struct.Ex is struct.Ey is struct.Gxz is struct.nu_yz is None
    assert page.mat.HT.lambda_z is None and page.mat.mag.alpha_Br is None
    # Isotropic values and units
    type_text(page, "E", "210")
    type_text(page, "alpha_Br", "-0.1")
    assert struct.Ex == struct.Ey == struct.Ez == 210e9
    assert page.mat.mag.alpha_Br == -0.001
    # Not rounded
    page.mat.elec.alpha = 0.12345678901234
    page.set_material(page.mat)
    type_text(page, "rho_elec", "0.2")
    assert page.mat.elec.alpha == 0.12345678901234


@pytest.mark.parametrize("mach", mach_list, ids=lambda mach: mach["name"])
def test_new_machine(qapp, materials, mach, tmp_path):
    """Empty machine: every page opened, saved and loaded."""
    machine = mach["init_machine"].model_copy(deep=True)
    widget = DMachineSetup(machine=machine, material_dict=materials)
    assert widget.last_index == 0
    path = (tmp_path / "new.json").as_posix()
    with mock.patch(
        "PySide6.QtWidgets.QFileDialog.getSaveFileName", return_value=(path, "")
    ):
        assert widget.s_save()
    loaded = load(path)
    assert type(loaded) is type(machine) and loaded.stator.Rint is None
    widget.is_save_needed = False
    widget.close()
