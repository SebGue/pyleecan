"""Every page of a slot edits a draft (``SlotPage``)."""

import pytest

from pyleecan._core.incomplete import allow_incomplete, is_incomplete_allowed
from pyleecan.gui import gui_option
from pyleecan.gui.dialog.d_machine_setup.sw_slot.pw_slot11.pw_slot11 import PWSlot11
from pyleecan.gui.dialog.d_machine_setup.sw_slot.pw_slot14.pw_slot14 import PWSlot14
from pyleecan.gui.dialog.d_machine_setup.sw_slot.pw_slot16.pw_slot16 import PWSlot16
from pyleecan.gui.dialog.d_machine_setup.sw_slot.pw_slot22.pw_slot22 import PWSlot22
from pyleecan.gui.dialog.d_machine_setup.sw_slot.pw_slot23.pw_slot23 import PWSlot23
from pyleecan.gui.dialog.d_machine_setup.sw_slot.slot_page import SlotPage
from pyleecan.gui.dialog.d_machine_setup.sw_slot.sw_slot import WIDGET_LIST
from pyleecan.gui.dialog.d_machine_setup.sm_slot.sm_slot import WIDGET_LIST as MAG_LIST
from pyleecan.gui.dialog.d_machine_setup.sm_slot.pm_slot10.pm_slot10 import PMSlot10
from pyleecan.gui.dialog.d_machine_setup.sm_slot.pm_slot11.pm_slot11 import PMSlot11
from pyleecan.gui.dialog.d_machine_setup.sm_slot.pm_slot17.pm_slot17 import PMSlot17
from pyleecan.gui.dialog.d_machine_setup.sm_slot.w_slot_circ.w_slot_circ import (
    WSlotCirc,
)
from pyleecan.gui.dialog.d_mat_lib.d_mat_lib import LIB_KEY, MACH_KEY
from pyleecan.gui.dialog.d_machine_setup.sw_pole.pw_slot60.pw_slot60 import PWSlot60
from pyleecan.gui.dialog.d_machine_setup.sw_pole.pw_slot61.pw_slot61 import PWSlot61
from pyleecan.gui.dialog.d_machine_setup.sw_pole.pw_slot62.pw_slot62 import PWSlot62
from pyleecan.gui.dialog.d_machine_setup.sw_pole.pw_slot63.pw_slot63 import PWSlot63
from pyleecan.machine.lam_slot_mag import LamSlotMag
from pyleecan.machine.notch_even_dist import NotchEvenDist
from pyleecan.material.material import Material
from pyleecan.gui.resources import pixmap_dict
from pyleecan.machine.lam_slot_wind import LamSlotWind
from pyleecan.slot.slot_w11_2 import SlotW11_2
from pyleecan.slot.slot_w16 import SlotW16
from tests.gui import gui_option as _  # Set unit as [m]

INTERNAL = ("SlotW16", "SlotW60", "SlotW61", "SlotW62", "SlotW63")
PAGES = [page for page in WIDGET_LIST if issubclass(page, SlotPage)]
PAGES += [page for page in MAG_LIST if issubclass(page, SlotPage)] + [WSlotCirc]
PAGES += [PWSlot60, PWSlot61, PWSlot62, PWSlot63]
CASES = [(page, page.slot_type) for page in PAGES] + [(PWSlot11, SlotW11_2)]
VALUES = {
    "W60": {
        "R1": 0.2,
        "W1": 25e-3,
        "W2": 12e-3,
        "H1": 2e-2,
        "H2": 2e-2,
        "W3": 2e-3,
        "H3": 2e-3,
        "H4": 1e-3,
    },
    "W61": {
        "W0": 30e-3,
        "W1": 25e-3,
        "W2": 12e-3,
        "H0": 1e-2,
        "H1": 2e-2,
        "H2": 2e-2,
        "W3": 1e-3,
        "H3": 1e-3,
        "H4": 1e-3,
    },
    "W62": {
        "W0": 2e-2,
        "W1": 3e-2,
        "W2": 3e-3,
        "H0": 2e-2,
        "H1": 1e-2,
        "H2": 1e-2,
        "W3": 1e-3,
        "H3": 1e-3,
    },
    "W63": {"W0": 2e-2, "W1": 3e-2, "W2": 3e-3, "H0": 3e-2, "H1": 0.7, "H2": 1e-2},
    "M13": {"W0": 0.02, "W1": 0.018, "H0": 2e-3, "H1": 5e-3, "Rtopm": 0.05},
    "M14": {"W0": 0.15, "W1": 0.14, "H0": 2e-3, "H1": 5e-3, "Rtopm": 0.1},
    "M15": {"W0": 0.15, "W1": 0.02, "H0": 2e-3, "H1": 5e-3, "Rtopm": 0.1},
    "M16": {"W0": 4e-3, "W1": 8e-3, "H0": 2e-3, "H1": 0.02},
    "W11": {
        "W0": 3e-3,
        "W1": 8e-3,
        "W2": 9e-3,
        "H0": 1e-3,
        "H1": 2e-3,
        "H2": 0.02,
        "R1": 1e-3,
    },
    "W11_2": {
        "W0": 3e-3,
        "W1": 8e-3,
        "W2": 9e-3,
        "H0": 1e-3,
        "H1": 2e-3,
        "H2": 0.02,
        "R1": 1e-3,
    },
    "W13": {
        "W0": 3e-3,
        "W1": 8e-3,
        "W2": 7e-3,
        "W3": 8e-3,
        "H0": 1e-3,
        "H1": 2e-3,
        "H2": 0.02,
    },
    "W16": {"W0": 0.1, "W3": 10e-3, "H0": 5e-3, "H2": 0.03, "R1": 5e-3},
    "W25": {"W3": 8e-3, "W4": 1e-2, "H1": 5e-3, "H2": 0.02},
    "W27": {
        "W0": 3e-3,
        "W1": 8e-3,
        "W2": 1e-2,
        "W3": 8e-3,
        "H0": 2e-3,
        "H1": 1e-2,
        "H2": 1e-2,
    },
    "W29": {"W0": 3e-3, "W1": 8e-3, "W2": 6e-3, "H0": 1e-3, "H1": 2e-3, "H2": 0.02},
    "W23": {"W0": 3e-3, "W1": 8e-3, "W2": 9e-3, "H0": 1e-3, "H1": 2e-3, "H2": 0.02},
    "W26": {"W0": 3e-3, "H0": 2e-3, "H1": 5e-3, "R1": 5e-3, "R2": 4e-3},
}

MATERIALS = {
    LIB_KEY: [
        Material(name="M400-50A"),
        Material(name="MagnetPrius"),
        Material(name="Steel1"),
    ],
    MACH_KEY: [],
}


@pytest.fixture(autouse=True)
def no_global_switch():
    """The pages do not need the empty fields to be accepted everywhere"""
    before = is_incomplete_allowed()
    allow_incomplete(False)
    yield
    allow_incomplete(before)


def make(slot_type, **kwargs):
    values = VALUES.get(slot_type.__name__[4:], {})
    name = slot_type.__name__
    Zs = 2 if name == "SlotM17" else 24
    if name.startswith("SlotM"):
        lam = LamSlotMag(Rint=0.05, Rext=0.2, is_internal=True, is_stator=False)
    else:
        is_internal = name in INTERNAL
        lam = LamSlotWind(Rint=0.1, Rext=0.2, is_internal=is_internal, is_stator=True)
    lam.slot = slot_type(Zs=Zs, **{**values, **kwargs})
    return lam


def type_text(page, name, text):
    edit = getattr(page, "lf_" + name)
    edit.setText(text)
    edit.editingFinished.emit()


@pytest.mark.parametrize("page_type, slot_type", CASES)
def test_page(qapp, page_type, slot_type):
    lam = make(slot_type)
    page = page_type(lam, MATERIALS)
    assert page.problem() is None
    assert page.out_problem.isHidden()
    w_out = page.get_out_widget()
    out_slot_height = getattr(page, "out_slot_height", None) or w_out.out_slot_height
    assert "?" not in out_slot_height.text()
    layout = w_out.parentWidget().layout()
    assert layout.indexOf(page.out_problem) == layout.indexOf(w_out) - 1 >= 0
    for name in page.needed_fields(lam.slot)[1:]:
        # Missing
        before = lam.slot
        value = getattr(before, name)
        text = getattr(page, "lf_" + name).text()
        type_text(page, name, "")
        assert lam.slot is before
        assert page.draft.missing == [name]
        assert page.out_problem.text() in ("", f"You must set {name} !")
        assert page.problem() == f"You must set {name} !"
        # Refused
        type_text(page, name, "-1")
        assert page.problem() == f"{name} must be >= 0"
        assert "border" in getattr(page, "lf_" + name).styleSheet()
        assert lam.slot is before
        # Valid
        type_text(page, name, text)
        assert page.problem() is None
        assert getattr(page, "lf_" + name).styleSheet() == ""
        assert lam.slot is not before
        assert getattr(lam.slot, name) == pytest.approx(value)


@pytest.mark.parametrize("page_type, slot_type", CASES)
def test_units(qapp, page_type, slot_type):
    """The unit of the class is one of the widgets, or there is a combobox"""
    page = page_type(make(slot_type), MATERIALS)
    for name in page.fields:
        unit = page.float_fields[name].edit.unit
        if name in page.unit_combos:
            assert unit in page.unit_combos[name]
            combo = getattr(page, f"c_{name}_unit")
            assert combo.count() == len(page.unit_combos[name])
        else:
            assert unit in ("m", "rad")
            label = getattr(page, "unit_" + name).text()
            expected = gui_option.unit.get_m_name() if unit == "m" else "rad"
            assert label.strip("[]") == expected


def test_no_geometry(qapp):
    """Design rules fulfilled, but no geometry"""
    lam = make(SlotW16, W0=0.02, W3=6e-3, H0=2e-3, H2=0.02, R1=1e-3)
    assert lam.slot.check(lam=lam) is None
    page = PWSlot16(lam)
    assert page.problem().startswith("Unable to compute")
    assert page.w_out.out_slot_height.text() == "Slot height: ?"


@pytest.mark.parametrize("page_type", PAGES)
def test_images(qapp, page_type):
    page = page_type(make(page_type.slot_type), MATERIALS)
    names = [getattr(page, name) for name in dir(page_type) if name.endswith("image")]
    for name in [name for name in names if isinstance(name, str)]:
        if name.endswith(("_empty", "_key")):  # Notch
            assert name + "_int_rotor" in pixmap_dict
            assert name + "_ext_stator" in pixmap_dict
        else:
            assert name in pixmap_dict
    assert page.get_image() in (None, page.image) or page_type is WSlotCirc
    if page.wedge_image is not None:
        assert page.get_image() == page.image


def test_units_of_angles(qapp):
    lam = make(PWSlot22.slot_type)
    page = PWSlot22(lam)
    type_text(page, "W0", "0.02")
    assert lam.slot.W0 == 0.02
    type_text(page, "W0", "2")
    page.c_W0_unit.setCurrentIndex(1)  # deg
    assert lam.slot.W0 == pytest.approx(0.0349066)
    page.c_W2_unit.setCurrentIndex(1)
    assert page.slot.W2 == pytest.approx(PWSlot22.slot_type().W2 / 180 * 3.14159265)


@pytest.mark.parametrize("page_type", [PWSlot11, PWSlot23])
def test_constant_tooth(qapp, page_type):
    lam = make(page_type.slot_type)
    page = page_type(lam, MATERIALS)
    wedge_mat = lam.slot.wedge_mat
    page.is_cst_tooth.setChecked(True)
    assert page.get_image() == page.cst_tooth_image
    assert page.lf_W3.isEnabled() and not page.lf_W1.isEnabled()
    assert (page.lf_W1.text(), page.lf_W2.text()) == ("", "")
    assert page.problem() == "You must set W3 !"
    assert not lam.slot.is_cstt_tooth
    type_text(page, "W3", "0.018")
    assert page.problem() is None
    assert lam.slot.is_cstt_tooth and lam.slot.W3 == 0.018
    assert lam.slot.wedge_mat is wedge_mat is None
    # The widths follow the other fields
    W1, W2 = lam.slot.W1, lam.slot.W2
    type_text(page, "H2", "0.03")
    assert (lam.slot.W1, lam.slot.W2) == pytest.approx((W1, lam.slot.W2))
    assert lam.slot.W2 > W2
    # Opened again
    page = page_type(lam, MATERIALS)
    assert page.is_cst_tooth.isChecked() and page.lf_W1.text() == ""
    assert page.problem() is None
    # Slot mode: widths as computed
    page.is_cst_tooth.setChecked(False)
    assert page.problem() is None
    assert page.lf_W3.text() == "" and lam.slot.W3 is None
    assert page.lf_W1.value() == pytest.approx(W1)
    assert not lam.slot.is_cstt_tooth


def test_wedge_type(qapp):
    lam = make(PWSlot14.slot_type)
    page = PWSlot14(lam, MATERIALS)
    page.g_wedge.setChecked(True)
    assert page.get_image() == page.wedge_image
    page.c_wedge_type.setCurrentIndex(1)
    assert lam.slot.wedge_type == 1
    assert page.get_image() == page.wedge_type_image
    page.g_wedge.setChecked(False)
    assert lam.slot.wedge_mat is None and lam.slot.wedge_type == 0
    assert page.get_image() == page.image


def test_length_of_magnet(qapp):
    lam = make(PMSlot17.slot_type)
    lam.magnet.Lmag = None
    page = PMSlot17(lam, MATERIALS)
    assert page.lf_Lmag.value() == lam.L1 == lam.magnet.Lmag
    type_text(page, "Lmag", "")
    assert page.out_problem.isHidden()
    assert page.problem() == "You must set Lmag !"
    assert lam.magnet.Lmag == lam.L1
    type_text(page, "Lmag", "-1")
    assert page.problem() == "Lmag must be >= 0"
    type_text(page, "Lmag", "0.2")
    assert page.problem() is None
    assert lam.magnet.Lmag == 0.2


@pytest.mark.parametrize("page_type", [PMSlot10, PMSlot11])
def test_key(qapp, page_type):
    """The size of the magnet is the one of the key of a notch"""
    lam = make(page_type.slot_type, W0=0.02, H0=2e-3)
    notch = NotchEvenDist(notch_shape=lam.slot)
    page = page_type(lam, MATERIALS, notch_obj=notch)
    assert page.w_mag.isHidden() and not page.g_key.isHidden()
    assert page.get_image().endswith("_empty_int_rotor")
    assert (page.lf_W1.text(), page.lf_H1.text()) == ("", "")
    assert not page.lf_W1.isEnabled()
    assert page.problem() is None
    assert (lam.slot.W1, lam.slot.H1) == (0, 0)
    # With a key
    page.g_key.setChecked(True)
    assert notch.key_mat.name == "Steel1"
    assert page.get_image().endswith("_key_int_rotor")
    assert page.lf_W1.isEnabled()
    assert page.problem() == "You must set W1, H1 !"
    type_text(page, "W1", "0.001")
    type_text(page, "H1", "0.001")
    assert page.problem() is None
    assert (lam.slot.W1, lam.slot.H1) == (0.001, 0.001)
    # Opened again
    page = page_type(lam, MATERIALS, notch_obj=notch)
    assert page.g_key.isChecked() and page.lf_W1.value() == 0.001
    # Without
    type_text(page, "W1", "-1")
    page.g_key.setChecked(False)
    assert notch.key_mat is None
    assert page.problem() is None
    assert (lam.slot.W1, lam.slot.H1) == (0, 0)


def test_circ(qapp):
    lam = make(WSlotCirc.slot_type)
    page = WSlotCirc(lam)
    type_text(page, "W0", "0")
    assert page.problem() == "W0 must be higher than 0"


def test_angle_of_pole(qapp):
    """The unit of the combobox was ignored"""
    lam = make(PWSlot63.slot_type)
    page = PWSlot63(lam)
    page.c_H1_unit.setCurrentIndex(1)
    type_text(page, "H1", "45")
    assert lam.slot.H1 == pytest.approx(0.785398)


def test_material_replaced(qapp):
    """The library dialog replaces a renamed material in the machine: the draft follows"""
    lam = make(PWSlot14.slot_type)
    lam.slot.wedge_mat = MATERIALS[LIB_KEY][0]
    page = PWSlot14(lam, MATERIALS)
    type_text(page, "W0", "0.003")
    renamed = Material(name="renamed")
    lam.slot.wedge_mat = renamed
    page.w_wedge_mat.saveNeeded.emit()
    type_text(page, "W0", "0.0031")
    assert lam.slot.W0 == 0.0031 and lam.slot.wedge_mat is renamed
    page.w_wedge_mat.c_mat_type.setCurrentIndex(2)
    assert lam.slot.wedge_mat.name == "Steel1" == page.slot.wedge_mat.name
