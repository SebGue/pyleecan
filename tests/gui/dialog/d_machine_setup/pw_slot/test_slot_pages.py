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
from pyleecan.gui.resources import pixmap_dict
from pyleecan.machine.lam_slot_wind import LamSlotWind
from pyleecan.slot.slot_w11_2 import SlotW11_2
from pyleecan.slot.slot_w16 import SlotW16
from tests.gui import gui_option as _  # Set unit as [m]

PAGES = [page for page in WIDGET_LIST if issubclass(page, SlotPage)]
CASES = [(page, page.slot_type) for page in PAGES] + [(PWSlot11, SlotW11_2)]
VALUES = {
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


@pytest.fixture(autouse=True)
def no_global_switch():
    """The pages do not need the empty fields to be accepted everywhere"""
    before = is_incomplete_allowed()
    allow_incomplete(False)
    yield
    allow_incomplete(before)


def make(slot_type, **kwargs):
    values = VALUES.get(slot_type.__name__[4:], {})
    is_internal = slot_type.__name__ == "SlotW16"
    lam = LamSlotWind(Rint=0.1, Rext=0.2, is_internal=is_internal, is_stator=True)
    lam.slot = slot_type(Zs=24, **{**values, **kwargs})
    return lam


def type_text(page, name, text):
    edit = getattr(page, "lf_" + name)
    edit.setText(text)
    edit.editingFinished.emit()


@pytest.mark.parametrize("page_type, slot_type", CASES)
def test_page(qapp, page_type, slot_type):
    lam = make(slot_type)
    page = page_type(lam)
    assert page.problem() is None
    assert page.out_problem.isHidden()
    assert "?" not in page.w_out.out_slot_height.text()
    layout = page.w_out.parentWidget().layout()
    assert layout.indexOf(page.out_problem) == layout.indexOf(page.w_out) - 1 >= 0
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
    page = page_type(make(slot_type))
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
    page = page_type(make(page_type.slot_type))
    names = [getattr(page, name, None) for name in dir(page) if name.endswith("image")]
    assert [
        name for name in names if isinstance(name, str) and name not in pixmap_dict
    ] == []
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
    page = page_type(lam)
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
    page = page_type(lam)
    assert page.is_cst_tooth.isChecked() and page.lf_W1.text() == ""
    assert page.problem() is None
    # Slot mode: widths as computed
    page.is_cst_tooth.setChecked(False)
    assert page.problem() is None
    assert page.lf_W3.text() == "" and lam.slot.W3 is None
    assert page.lf_W1.value() == pytest.approx(W1)
    assert not lam.slot.is_cstt_tooth


def test_wedge_type(qapp):
    from pyleecan.gui.dialog.d_mat_lib.d_mat_lib import LIB_KEY, MACH_KEY
    from pyleecan.material.material import Material

    lam = make(PWSlot14.slot_type)
    page = PWSlot14(lam, {LIB_KEY: [Material(name="M400-50A")], MACH_KEY: []})
    page.g_wedge.setChecked(True)
    assert page.get_image() == page.wedge_image
    page.c_wedge_type.setCurrentIndex(1)
    assert lam.slot.wedge_type == 1
    assert page.get_image() == page.wedge_type_image
    page.g_wedge.setChecked(False)
    assert lam.slot.wedge_mat is None and lam.slot.wedge_type == 0
    assert page.get_image() == page.image
