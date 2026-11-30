"""Every page of a hole edits a draft (``HolePage``)."""

from os.path import join

import mock
import pytest

from pyleecan._core.incomplete import allow_incomplete, is_incomplete_allowed
from pyleecan._core.io.load import load, load_matlib
from pyleecan.definitions import DATA_DIR
from pyleecan.gui import gui_option
from pyleecan.gui.dialog.d_machine_setup.d_machine_setup import DMachineSetup
from pyleecan.gui.dialog.d_machine_setup.sm_hole_mag.hole_page import HolePage
from pyleecan.gui.dialog.d_machine_setup.sm_hole_mag.p_hole_m51.p_hole_m51 import (
    PHoleM51,
)
from pyleecan.gui.dialog.d_machine_setup.sm_hole_mag.p_hole_m61.p_hole_m61 import (
    PHoleM61,
)
from pyleecan.gui.dialog.d_machine_setup.sm_hole_mag.p_hole_m62.p_hole_m62 import (
    PHoleM62,
)
from pyleecan.gui.dialog.d_machine_setup.sm_hole_mag.p_hole_m63.p_hole_m63 import (
    PHoleM63,
)
from pyleecan.gui.dialog.d_machine_setup.sm_hole_mag.sm_hole_mag import SMHoleMag
from pyleecan.gui.dialog.d_machine_setup.sm_hole_mag.w_hole_mag.w_hole_mag import (
    WIDGET_LIST,
)
from pyleecan.gui.dialog.d_mat_lib.d_mat_lib import LIB_KEY, MACH_KEY
from pyleecan.gui.resources import pixmap_dict
from pyleecan.machine.lam_hole import LamHole
from pyleecan.machine.machine_lspm import MachineLSPM
from pyleecan.machine.machine_syrm import MachineSyRM
from pyleecan.material.material import Material
from tests.gui import gui_option as _  # Set unit as [m]

PAGES = [page for page in WIDGET_LIST if issubclass(page, HolePage)]
VALUES = {
    "M50": {
        "Zh": 8,
        "W0": 50e-3,
        "W1": 2e-3,
        "W2": 1e-3,
        "W3": 1e-3,
        "W4": 20.6e-3,
        "H0": 17.3e-3,
        "H1": 1.25e-3,
        "H2": 0.5e-3,
        "H3": 6.8e-3,
    },
    "M51": {
        "Zh": 8,
        "W0": 0.016,
        "W1": 0.5,
        "W2": 0.004,
        "W3": 0.01,
        "W4": 0.002,
        "W5": 0.01,
        "W6": 0.002,
        "W7": 0.01,
        "H0": 0.01096,
        "H1": 0.0015,
        "H2": 0.0055,
    },
    "M52": {"Zh": 8, "W0": 30e-3, "W3": 15e-3, "H0": 12e-3, "H1": 18e-3, "H2": 2e-3},
    "M52R": {
        "Zh": 8,
        "W0": 30e-3,
        "W1": 1e-3,
        "H0": 12e-3,
        "H1": 18e-3,
        "H2": 2e-3,
        "R0": 1e-3,
    },
    "M53": {
        "Zh": 8,
        "H0": 0.02,
        "H1": 0.001,
        "H2": 0.01,
        "H3": 0.003,
        "W1": 0.005,
        "W2": 0,
        "W3": 0.01,
        "W4": 0.78,
    },
    "M54": {"Zh": 8, "W0": 0.4, "H0": 30e-3, "H1": 10e-3, "R1": 60e-3},
    "M57": {
        "Zh": 8,
        "W0": 2.5,
        "W1": 10e-3,
        "W2": 0.0,
        "W3": 5e-3,
        "W4": 10e-3,
        "H1": 3e-3,
        "H2": 5e-3,
    },
    "M58": {
        "Zh": 8,
        "W0": 20e-3,
        "W1": 16e-3,
        "W2": 2e-3,
        "W3": 0.4,
        "H0": 15e-3,
        "H1": 5e-3,
        "H2": 5e-3,
        "R0": 1e-3,
    },
    "M60": {
        "Zh": 4,
        "W0": 0.6,
        "W1": 1e-3,
        "W2": 2e-2,
        "W3": 5e-3,
        "H0": 3e-3,
        "H1": 5e-3,
    },
    "M61": {
        "Zh": 4,
        "W0": 2e-2,
        "W1": 2e-2,
        "W2": 20e-3,
        "W3": 12e-3,
        "H0": 61e-3,
        "H1": 10e-3,
        "H2": 10e-3,
    },
    "M62": {"Zh": 4, "W0": 80e-3, "H0": 20e-3, "H1": 30e-3, "W0_is_rad": False},
    "M63": {"Zh": 4, "W0": 80e-3, "H0": 20e-3, "H1": 30e-3, "top_flat": False},
}
NAMES = ("Air", "MagnetPrius", "Steel")


@pytest.fixture(autouse=True)
def no_global_switch():
    """The pages do not need the empty fields to be accepted everywhere"""
    before = is_incomplete_allowed()
    allow_incomplete(False)
    yield
    allow_incomplete(before)


@pytest.fixture
def materials():
    return {LIB_KEY: [Material(name=name) for name in NAMES], MACH_KEY: []}


def make(page_type, is_mag=True):
    name = page_type.hole_type.__name__[4:]
    Rext = 0.0802 if name == "M50" else 0.12
    lam = LamHole(Rint=0.03, Rext=Rext, is_internal=True, is_stator=False)
    lam.hole = [page_type.hole_type(**VALUES[name])]
    if not is_mag and lam.hole[0].has_magnet():
        lam.hole[0].remove_magnet()
    return lam


def type_text(page, name, text):
    edit = getattr(page, "lf_" + name)
    edit.setText(text)
    edit.editingFinished.emit()


@pytest.mark.parametrize("is_mag", [True, False])
@pytest.mark.parametrize("page_type", PAGES)
def test_page(qapp, materials, page_type, is_mag):
    lam = make(page_type, is_mag)
    page = page_type(lam.hole[0], materials, lam=lam)
    assert page.problem() is None
    assert page.out_problem.isHidden()
    assert "?" not in page.out_slot_surface.text()
    w_out = page.get_out_widget()
    layout = w_out.parentWidget().layout()
    assert layout.indexOf(page.out_problem) == layout.indexOf(w_out) - 1 >= 0
    for name in page.needed_fields(lam.hole[0]):
        # Missing
        before = lam.hole[0]
        value = getattr(before, name)
        text = getattr(page, "lf_" + name).text()
        type_text(page, name, "")
        assert lam.hole[0] is before
        assert page.out_problem.text() in ("", f"You must set {name} !")
        assert page.problem() == f"You must set {name} !"
        # Refused
        type_text(page, name, "-1")
        assert page.problem() == f"{name} must be >= 0"
        assert "border" in getattr(page, "lf_" + name).styleSheet()
        assert lam.hole[0] is before
        # Valid
        type_text(page, name, text)
        assert page.problem() is None
        assert lam.hole[0] is not before
        assert getattr(lam.hole[0], name) == pytest.approx(value)


@pytest.mark.parametrize("page_type", PAGES)
def test_units(qapp, materials, page_type):
    """The unit of the class is one of the widgets, or there is a combobox"""
    lam = make(page_type)
    page = page_type(lam.hole[0], materials, lam=lam)
    for name in page.fields:
        unit = page.float_fields[name].edit.unit
        if name in page.unit_combos:
            assert unit in page.unit_combos[name]
        else:
            assert unit in ("m", "rad")
            label = getattr(page, "unit_" + name).text()
            expected = gui_option.unit.get_m_name() if unit == "m" else "rad"
            assert label.strip("[]") == expected


@pytest.mark.parametrize("page_type", PAGES)
def test_materials(qapp, materials, page_type):
    """Image and widgets of the materials, with and without magnet"""
    lam = make(page_type)
    page = page_type(lam.hole[0], materials, lam=lam)
    for name in (page.image, page.empty_image):
        assert name is None or name in pixmap_dict
    for widget, name in page.mats.items():
        w_mat = getattr(page, widget)
        w_mat.c_mat_type.setCurrentIndex(2)
        obj = lam.hole[0]
        mat = obj.mat_void if name == "mat_void" else getattr(obj, name).mat_type
        assert mat.name == "Steel"
    lam = make(page_type, is_mag=False)
    machine = MachineSyRM(rotor=lam)
    page = page_type(lam.hole[0], materials, lam=lam, machine=machine)
    assert page.get_image() == page.empty_image
    for widget, name in page.mats.items():
        assert getattr(page, widget).isHidden() == (name != "mat_void")


def test_magnets_of_51(qapp, materials):
    lam = make(PHoleM51)
    page = PHoleM51(lam.hole[0], materials, lam=lam, machine=MachineLSPM())
    assert page.lf_W2.isEnabled()
    page.is_magnet_1.setChecked(False)
    assert lam.hole[0].magnet_1 is None and not page.w_mat_2.isEnabled()
    page.is_magnet_1.setChecked(True)
    magnet = lam.hole[0].magnet_1
    assert magnet.mat_type.name == "MagnetPrius" and page.w_mat_2.isEnabled()
    assert (magnet.type_magnetization, magnet.Lmag) == (1, None)


def test_magnets_of_61(qapp, materials):
    """Size of the magnets"""
    lam = make(PHoleM61, is_mag=False)
    lam.hole[0].W1 = lam.hole[0].W2 = None
    page = PHoleM61(lam.hole[0], materials, lam=lam)
    assert page.problem() is None


def test_radial_62(qapp, materials):
    lam = make(PHoleM62)
    page = PHoleM62(lam.hole[0], materials, lam=lam)
    page.ck_is_radial.setChecked(True)
    assert page.c_W0_unit.currentIndex() == 1
    assert lam.hole[0].W0_is_rad and lam.hole[0].W0 == 0.08
    assert page.get_image() == "HoleM62_mag_int_rotor_radial"
    page.c_W0_unit.setCurrentIndex(2)
    type_text(page, "W0", "45")
    assert page.ck_is_radial.isChecked()
    assert lam.hole[0].W0 == pytest.approx(0.785398)
    assert "?" not in page.out_slot_surface.text()
    page.c_W0_unit.setCurrentIndex(0)
    assert not page.ck_is_radial.isChecked()
    assert page.get_image() == "HoleM62_mag_int_rotor"


def test_top_flat_63(qapp, materials):
    lam = make(PHoleM63)
    page = PHoleM63(lam.hole[0], materials, lam=lam)
    surface = page.out_slot_surface.text()
    page.ck_is_top_flat.setChecked(True)
    assert lam.hole[0].top_flat
    assert page.get_image() == "HoleM63_mag_int_rotor_top_flat"
    assert page.out_slot_surface.text() != surface


def test_several_holes(qapp):
    """Each hole has its draft and its magnets, the index follows"""
    machine = load(join(DATA_DIR, "machine", "Toyota_Prius.json"))
    materials = load_matlib(join(DATA_DIR, "material"))
    step = SMHoleMag(machine, materials, is_stator=False)
    step.b_add.clicked.emit()
    step.b_add.clicked.emit()
    holes = machine.rotor.hole
    assert len(holes) == 3 and holes[1] == holes[2]
    assert holes[1].magnet_0 is not holes[0].magnet_0
    assert holes[1].magnet_0.mat_type == holes[0].magnet_0.mat_type
    assert holes[1].magnet_1.mat_type.name == "MagnetPrius"
    assert step.problem().startswith("Hole Set 2: You must set W0, ")
    page = step.tab_hole.widget(2).w_hole
    values = VALUES["M50"] | {"H4": 0.0}
    for name in page.fields:
        getattr(page, "lf_" + name).setValue(values[name])
    assert page.problem() is None
    assert machine.rotor.hole[2].W0 == values["W0"]
    assert machine.rotor.hole[2].mat_void.name == "Air"
    assert machine.rotor.hole[1].W0 is None
    # The tab 3 edits the hole 2 from now on
    step.s_remove(1)
    assert step.tab_hole.tabText(1) == "Hole Set 2"
    page.lf_W0.setValue(50.5e-3)
    assert step.problem() is None
    assert len(machine.rotor.hole) == 2
    assert machine.rotor.hole[1].W0 == pytest.approx(50.5e-3)
    step.tab_hole.widget(1).c_hole_type.setCurrentIndex(2)
    assert type(machine.rotor.hole[1]).__name__ == "HoleM52"
    assert type(machine.rotor.hole[0]).__name__ == "HoleM50"
    step.tab_hole.widget(1).c_hole_type.setCurrentIndex(0)
    assert machine.rotor.hole[1].W0 == pytest.approx(50.5e-3)


def test_steps(qapp):
    machine = load(join(DATA_DIR, "machine", "Toyota_Prius.json"))
    widget = DMachineSetup(
        machine=machine, material_dict=load_matlib(join(DATA_DIR, "material"))
    )
    rows = [widget.nav_step.item(ii).text() for ii in range(widget.nav_step.count())]
    row = next(ii for ii, text in enumerate(rows) if "Rotor Hole" in text)
    widget.nav_step.setCurrentRow(row)
    page = widget.w_step.tab_hole.widget(0).w_hole
    W0 = machine.rotor.hole[0].W0
    type_text(page, "W0", "")
    with mock.patch("PySide6.QtWidgets.QMessageBox.critical") as popup:
        widget.w_step.b_next.clicked.emit()
    assert popup.call_args.args[-1] == "You must set W0 !"
    assert widget.nav_step.currentRow() == row and machine.rotor.hole[0].W0 == W0
    widget.w_step.b_previous.clicked.emit()
    assert machine.rotor.hole[0].W0 is None
    assert widget.last_index == row
    widget.is_save_needed = False
    widget.close()
