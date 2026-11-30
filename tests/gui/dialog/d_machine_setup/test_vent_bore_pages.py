"""The pages of the ventilations and bores edit drafts."""

from os.path import join

import mock
import pytest

from pyleecan._core.incomplete import allow_incomplete, is_incomplete_allowed
from pyleecan._core.io.load import load, load_matlib
from pyleecan.definitions import DATA_DIR
from pyleecan.gui.dialog.d_machine_setup.d_bore.d_bore import DBore
from pyleecan.gui.dialog.d_machine_setup.s_lam_shape.s_lam_shape import SLamShape
from pyleecan.gui.dialog.d_machine_setup.dav_duct.dav_duct import DAVDuct
from pyleecan.machine.bore_flower import BoreFlower
from pyleecan.machine.bore_sine_pole import BoreSinePole
from pyleecan.machine.lam_hole import LamHole
from pyleecan.machine.lamination import Lamination
from pyleecan.slot.hole_m50 import HoleM50
from pyleecan.slot.ventilation_circ import VentilationCirc
from pyleecan.slot.ventilation_polar import VentilationPolar
from pyleecan.slot.ventilation_trap import VentilationTrap
from tests.gui import gui_option as _  # Set unit as [m]

VALUES = {
    VentilationCirc: {"H0": 0.02, "D0": 0.01},
    VentilationPolar: {"H0": 0.02, "D0": 0.01, "W1": 0.1},
    VentilationTrap: {"H0": 0.02, "D0": 0.01, "W1": 0.01, "W2": 0.02},
}


@pytest.fixture(autouse=True)
def no_global_switch():
    """The pages do not need the empty fields to be accepted everywhere"""
    before = is_incomplete_allowed()
    allow_incomplete(False)
    yield
    allow_incomplete(before)


def type_text(page, name, text):
    edit = getattr(page, "lf_" + name)
    edit.setText(text)
    edit.editingFinished.emit()


@pytest.mark.parametrize("vent_type", VALUES)
def test_vent(qapp, vent_type):
    lam = Lamination(Rint=0.05, Rext=0.2, is_stator=False, is_internal=True)
    lam.axial_vent = [vent_type(Zh=8, **VALUES[vent_type])]
    dialog = DAVDuct(lam)
    page = dialog.tab_vent.widget(0).w_vent
    assert dialog.check() is None
    for name in VALUES[vent_type]:
        text = getattr(page, "lf_" + name).text()
        type_text(page, name, "")
        assert page.is_missing_shown or page.out_problem.isHidden()
        assert dialog.check() == f"Vent 1: You must set {name} !"
        type_text(page, name, "-1")
        assert dialog.check() == f"Vent 1: {name} must be >= 0"
        type_text(page, name, text)
        assert dialog.check() is None
    page.si_Zh.setValue(7)
    type_text(page, "H0", "0.03")
    assert dialog.lam.axial_vent[0].Zh == 7
    assert dialog.lam.axial_vent[0].H0 == 0.03
    assert lam.axial_vent[0].H0 == 0.02  # Until OK
    dialog.b_ok.clicked.emit()
    assert lam.axial_vent[0].H0 == 0.03


def test_several_vents(qapp):
    lam = Lamination(Rint=0.05, Rext=0.2, is_stator=False, is_internal=True)
    dialog = DAVDuct(lam)
    assert dialog.check() == "Vent 1: You must set H0, D0 !"
    dialog.b_new.clicked.emit()
    page = dialog.tab_vent.widget(1).w_vent
    type_text(page, "H0", "0.02")  # Unfinished
    dialog.tab_vent.widget(1).lf_Alpha0.setValue(0.3)
    dialog.tab_vent.widget(1).lf_Alpha0.editingFinished.emit()
    dialog.s_remove(0)
    tab = dialog.tab_vent.widget(0)
    assert tab.w_vent.lf_H0.value() == 0.02 and tab.lf_Alpha0.value() == 0.3
    type_text(tab.w_vent, "D0", "0.01")
    assert dialog.check() is None
    vent = dialog.lam.axial_vent[0]
    assert (vent.H0, vent.D0, vent.Alpha0, vent.Zh) == (0.02, 0.01, 0.3, 8)
    # Another type, with the angle, and back
    tab.c_vent_type.setCurrentIndex(2)
    assert isinstance(dialog.lam.axial_vent[0], VentilationPolar)
    assert dialog.lam.axial_vent[0].Alpha0 == 0.3
    assert dialog.check() == "Vent 1: You must set H0, D0, W1 !"
    tab.c_vent_type.setCurrentIndex(0)
    assert dialog.check() is None
    assert dialog.lam.axial_vent[0].H0 == 0.02


def test_polar_angle(qapp):
    lam = Lamination(Rint=0.05, Rext=0.2, is_stator=False, is_internal=True)
    lam.axial_vent = [VentilationPolar(Zh=8, **VALUES[VentilationPolar])]
    dialog = DAVDuct(lam)
    page = dialog.tab_vent.widget(0).w_vent
    type_text(page, "W1", "7")
    assert page.check() == "W1 must be <= 6.29"
    page.c_W1_unit.setCurrentIndex(1)
    assert page.check() is None
    assert page.vent.W1 == pytest.approx(0.122173)


@pytest.fixture
def bore_lam():
    lam = LamHole(Rint=0.02, Rext=0.08, is_stator=False, is_internal=True)
    lam.hole = [HoleM50(Zh=8)]
    lam.bore = BoreFlower(N=8, Rarc=0.06, alpha=0.39)
    return lam


def test_bore(qapp, bore_lam):
    dialog = DBore(bore_lam)
    page = dialog.w_bore
    assert dialog.check() is None
    type_text(page, "Rarc", "")
    assert dialog.check() == "You must set Rarc !"
    assert dialog.lam.bore.Rarc == 0.06
    with mock.patch("PySide6.QtWidgets.QMessageBox.critical") as popup:
        dialog.b_ok.clicked.emit()
    assert popup.call_args.args[-1] == "You must set Rarc !"
    type_text(page, "Rarc", "-1")
    assert dialog.check() == "Rarc must be >= 0"
    type_text(page, "Rarc", "0.061")
    assert dialog.check() is None and dialog.lam.bore.Rarc == 0.061
    dialog.lf_alpha.clear()
    dialog.lf_alpha.editingFinished.emit()
    assert dialog.lam.bore.alpha == 0
    assert bore_lam.bore.Rarc == 0.06  # Until OK
    # Another type and back
    dialog.c_bore_type.setCurrentIndex(1)
    bore = dialog.lam.bore
    assert isinstance(bore, BoreSinePole) and bore.N == 8
    assert dialog.check() == "You must set W0, delta_d, delta_q !"
    assert dialog.w_bore.lf_k.value() == 1
    dialog.c_bore_type.setCurrentIndex(0)
    assert dialog.lam.bore.Rarc == 0.061


def test_impossible_bore(qapp, bore_lam):
    """Errors of the geometry"""
    dialog = DBore(bore_lam)
    type_text(dialog.w_bore, "Rarc", "0.001")
    assert dialog.check() is not None
    assert dialog.lam.bore.Rarc == 0.06
    assert "?" in dialog.w_bore.w_out.out_Rmin.text()


def test_remove_bore(qapp):
    """Bore removed by its own checkbox"""
    machine = load(join(DATA_DIR, "machine", "Toyota_Prius.json"))
    machine.rotor.bore = BoreFlower(N=8, Rarc=0.06, alpha=0.39)
    step = SLamShape(machine, load_matlib(join(DATA_DIR, "material")))
    assert step.g_bore.isChecked()
    step.g_notches.setChecked(True)
    step.g_bore.setChecked(False)
    assert machine.rotor.bore is None
