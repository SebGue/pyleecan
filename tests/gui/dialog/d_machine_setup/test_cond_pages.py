"""The pages of the conductors and bars edit drafts."""

import pytest

from pyleecan._core.incomplete import (
    allow_incomplete,
    is_incomplete_allowed,
    required_fields,
)
from pyleecan.gui.dialog.d_machine_setup.s_bar.s_bar import SBar
from pyleecan.gui.dialog.d_machine_setup.s_wind_cond.s_wind_cond import SWindCond
from pyleecan.gui.dialog.d_machine_setup.s_winding.s_winding import SWinding
from pyleecan.gui.dialog.d_mat_lib.d_mat_lib import LIB_KEY, MACH_KEY
from pyleecan.machine.cond_type11 import CondType11
from pyleecan.machine.cond_type12 import CondType12
from pyleecan.machine.cond_type21 import CondType21
from pyleecan.machine.lam_slot_wind import LamSlotWind
from pyleecan.machine.lam_squirrel_cage import LamSquirrelCage
from pyleecan.machine.machine_scim import MachineSCIM
from pyleecan.material.material import Material
from pyleecan.slot.slot_w22 import SlotW22
from tests.gui import gui_option as _  # Set unit as [m]


@pytest.fixture(autouse=True)
def no_global_switch():
    """The pages do not need the empty fields to be accepted everywhere"""
    before = is_incomplete_allowed()
    allow_incomplete(False)
    yield
    allow_incomplete(before)


@pytest.fixture
def materials():
    names = ("Copper1", "Insulator1", "Steel")
    return {LIB_KEY: [Material(name=name) for name in names], MACH_KEY: []}


@pytest.fixture
def machine():
    machine = MachineSCIM()
    slot = {"H0": 0.001, "H2": 0.02, "W0": 0.05, "W2": 0.1}
    machine.stator = LamSlotWind(is_stator=True, Rint=0.1, Rext=0.2, is_internal=False)
    machine.stator.slot = SlotW22(Zs=36, **slot)
    machine.rotor = LamSquirrelCage(
        is_stator=False, Rint=0.03, Rext=0.09, is_internal=True
    )
    machine.rotor.slot = SlotW22(Zs=28, **slot)
    machine.rotor.winding.conductor = CondType21()
    return machine


def type_text(page, name, text):
    edit = getattr(page, "lf_" + name)
    edit.setText(text)
    edit.editingFinished.emit()


def test_cond11(qapp, machine, materials):
    winding = machine.stator.winding
    winding.conductor = CondType11(Wwire=2e-3, Hwire=3e-3)
    winding.conductor.cond_mat.name = "Copper1"
    step = SWindCond(machine, materials, is_stator=True)
    page = step.w_cond
    assert step.problem() is None
    assert page.lf_Wwire.toolTip().endswith("Wwire >= 0")
    # Names of the fields
    type_text(page, "Wwire", "")
    assert page.out_problem.isHidden()
    assert step.problem() == "You must set Conductor width !"
    page.si_Nwpc1_rad.setValue(2)
    assert step.problem() == "You must set Strand width !"
    type_text(page, "Wwire", "-1")
    assert step.problem() == "Strand width must be >= 0"
    assert winding.conductor.Wwire == 2e-3
    type_text(page, "Wwire", "0.004")
    assert step.problem() is None
    assert (winding.conductor.Wwire, winding.conductor.Nwppc_rad) == (4e-3, 2)
    # End winding
    type_text(page, "Lewout", "")
    assert step.problem() == "You must set End winding length !"
    step.apply_draft()
    assert winding.Lewout is None
    type_text(page, "Lewout", "0.01")
    assert step.problem() is None and winding.Lewout == 0.01
    assert "?" not in page.w_out.out_K.text()


def test_insulation_of_11(qapp, machine, materials):
    """No insulation: no thickness (it was None, the height could not be computed)"""
    winding = machine.stator.winding
    winding.conductor = CondType11(Wwire=2e-3, Hwire=3e-3, Wins_wire=1e-4)
    step = SWindCond(machine, materials, is_stator=True)
    page = step.w_cond
    assert page.g_ins.isChecked()
    page.g_ins.setChecked(False)
    assert step.problem() is None
    assert winding.conductor.Wins_wire == 0
    assert winding.conductor.comp_height() == 3e-3
    page.g_ins.setChecked(True)
    assert winding.conductor.Wins_wire == 1e-4
    type_text(page, "Wins_wire", "")
    assert step.problem() == "You must set Insulator thickness !"
    page.g_ins.setChecked(False)
    assert step.problem() is None


def test_cond12(qapp, machine, materials):
    winding = machine.stator.winding
    winding.conductor = CondType12(Wwire=2e-3, Wins_wire=None, Wins_cond=None)
    step = SWindCond(machine, materials, is_stator=True)
    page = step.w_cond
    assert step.problem() is None
    assert page.lf_Wins_cond.isHidden()
    page.g_ins.setChecked(True)
    assert step.problem() == "You must set Insulator thickness !"
    type_text(page, "Wins_wire", "0.0001")
    assert step.problem() is None
    page.si_Nwpc1.setValue(3)
    assert not page.lf_Wins_cond.isHidden()
    assert step.problem() == "You must set Overall diameter !"
    type_text(page, "Wins_cond", "0.001")
    assert step.problem() == "Overall diameter must be larger than strand diameter"
    type_text(page, "Wins_cond", "0.006")
    assert step.problem() is None
    assert (winding.conductor.Nwppc, winding.conductor.Wins_cond) == (3, 6e-3)


def test_type_and_materials(qapp, machine, materials):
    winding = machine.stator.winding
    winding.conductor = CondType11(Wwire=2e-3, Hwire=3e-3)
    step = SWindCond(machine, materials, is_stator=True)
    step.w_cond.w_mat_0.c_mat_type.setCurrentIndex(2)
    assert winding.conductor.cond_mat.name == "Steel"
    step.c_cond_type.setCurrentIndex(1)
    assert isinstance(winding.conductor, CondType12)
    assert winding.conductor.cond_mat.name == "Steel"
    assert step.problem() == "You must set Conductor diameter !"
    # The material stays with an edit
    type_text(step.w_cond, "Wwire", "0.001")
    renamed = Material(name="renamed")
    winding.conductor.cond_mat = renamed
    type_text(step.w_cond, "Wwire", "0.002")
    assert winding.conductor.Wwire == 0.002
    assert winding.conductor.cond_mat is renamed


def test_bar(qapp, machine, materials):
    step = SBar(machine, materials)
    rotor = machine.rotor
    assert step.problem() is None
    for page, obj, name in (
        (step, rotor, "Hscr"),
        (step, rotor, "Lscr"),
        (step, rotor.winding, "Lewout"),
        (step.w_bar, rotor.winding.conductor, "Hbar"),
        (step.w_bar, rotor.winding.conductor, "Wbar"),
    ):
        before = getattr(obj, name)
        type_text(page, name, "")
        assert step.problem() == f"You must set {name} !"
        assert getattr(obj, name) == before
        type_text(page, name, "-1")
        assert step.problem() == f"{name} must be >= 0"
        type_text(page, name, "0.0123")
        assert step.problem() is None
    assert (rotor.Hscr, rotor.Lscr, rotor.winding.Lewout) == (0.0123, 0.0123, 0.0123)
    conductor = rotor.winding.conductor
    assert (conductor.Hbar, conductor.Wbar) == (0.0123, 0.0123)
    # Unfinished
    type_text(step, "Hscr", "")
    type_text(step.w_bar, "Hbar", "")
    step.apply_draft()
    assert rotor.Hscr is None and rotor.winding.conductor.Hbar is None
    assert step.check(rotor) == "You must set Hscr !"
    step = SBar(machine, materials)
    assert (step.lf_Hscr.text(), step.w_bar.lf_Hbar.text()) == ("", "")
    # Type
    step.c_bar_type.setCurrentIndex(1)
    assert step.w_bar.problem() is None
    assert rotor.winding.conductor.Sbar == rotor.slot.comp_surface(lam=rotor)
    step.w_mat_scr.c_mat_type.setCurrentIndex(2)
    type_text(step, "Hscr", "0.02")
    assert rotor.Hscr == 0.02 and rotor.ring_mat.name == "Steel"


def test_winding(qapp, machine, materials):
    """Limits and help of the spinboxes"""
    step = SWinding(machine, materials, is_stator=True)
    assert (step.si_Ntcoil.minimum(), step.si_qs.minimum()) == (1, 0)
    assert step.si_Nslot.minimum() < 0
    assert step.si_Ntcoil.toolTip() == step.in_Ntcoil.toolTip() != ""
    step.si_Ntcoil.setValue(12)
    assert machine.stator.winding.Ntcoil == 12


def test_no_insulation():
    assert "ins_mat" not in required_fields(CondType21)
