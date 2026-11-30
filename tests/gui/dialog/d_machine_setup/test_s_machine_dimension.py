# -*- coding: utf-8 -*-

import sys
from random import uniform

import pytest
from PySide6 import QtWidgets
from PySide6.QtTest import QTest

from pyleecan._core.incomplete import allow_incomplete, is_incomplete_allowed
from pyleecan._core.io.load import load
from pyleecan.machine.frame import Frame
from pyleecan.machine.lam_slot_wind import LamSlotWind
from pyleecan.machine.lam_squirrel_cage import LamSquirrelCage
from pyleecan.machine.machine_scim import MachineSCIM
from pyleecan.material.material import Material
from pyleecan.gui.dialog.d_mat_lib.d_mat_lib import MACH_KEY, LIB_KEY
from pyleecan.machine.shaft import Shaft
from pyleecan.gui.dialog.d_machine_setup.s_machine_dimension.s_machine_dimension import SMachineDimension


class TestSMachineDimension(object):
    """Test that the widget SMachineDimension behave like it should"""

    @pytest.fixture
    def setup(self):
        """Run at the begining of every test to setup the gui"""

        if not QtWidgets.QApplication.instance():
            self.app = QtWidgets.QApplication(sys.argv)
        else:
            self.app = QtWidgets.QApplication.instance()

        test_obj = MachineSCIM()
        test_obj.stator = LamSlotWind(
            is_stator=True, is_internal=False, Rint=0.21, Rext=0.22
        )
        test_obj.rotor = LamSlotWind(
            is_stator=False, is_internal=True, Rint=0.11, Rext=0.12
        )
        test_obj.frame = Frame(Rint=0.22, Rext=0.24, Lfra=0.25)
        test_obj.shaft = Shaft(Lshaft=0.333, Drsh=test_obj.rotor.Rint * 2)

        material_dict = {LIB_KEY: list(), MACH_KEY: list()}
        material_dict[LIB_KEY] = [
            Material(name="Magnet1"),
            Material(name="Magnet2"),
            Material(name="Magnet3"),
        ]

        widget = SMachineDimension(
            machine=test_obj, material_dict=material_dict, is_stator=False
        )

        yield {"widget": widget, "test_obj": test_obj, "material_dict": material_dict}

        self.app.quit()

    def test_init(self, setup):
        """Check that the Widget spinbox initialise to the lamination value"""

        assert setup["widget"].lf_SRint.value() == 0.21
        assert setup["widget"].lf_SRext.value() == 0.22
        assert setup["widget"].lf_RRint.value() == 0.11
        assert setup["widget"].lf_RRext.value() == 0.12
        assert round(abs(setup["widget"].lf_Wfra.value() - 0.02), 7) == 0
        assert setup["widget"].lf_Lfra.value() == 0.25
        assert setup["widget"].g_frame.isChecked() == True
        assert setup["widget"].g_shaft.isChecked() == True
        assert setup["widget"].out_Drsh.text() == "Drsh = 0.22 [m]"

    def test_init_no_shaft(self, setup):
        """Check that the Widget spinbox initialise to the lamination value"""

        setup["test_obj"].shaft = None
        setup["widget"] = SMachineDimension(
            machine=setup["test_obj"],
            material_dict=setup["material_dict"],
            is_stator=False,
        )
        assert setup["widget"].g_shaft.isChecked() == False
        setup["test_obj"].shaft = Shaft(Drsh=None)
        setup["widget"] = SMachineDimension(
            machine=setup["test_obj"],
            material_dict=setup["material_dict"],
            is_stator=False,
        )
        assert setup["widget"].g_shaft.isChecked() == False
        setup["test_obj"].shaft = Shaft(Drsh=0)
        setup["widget"] = SMachineDimension(
            machine=setup["test_obj"],
            material_dict=setup["material_dict"],
            is_stator=False,
        )
        assert setup["widget"].g_shaft.isChecked() == False

    def test_set_SRint(self, setup):
        """Check that the Widget allow to update SRint"""
        # Clear the field before writing the new value
        setup["widget"].lf_SRint.clear()
        value = round(uniform(0, 1), 4)
        QTest.keyClicks(setup["widget"].lf_SRint, str(value))
        setup["widget"].lf_SRint.editingFinished.emit()  # To trigger the slot

        setup["widget"].apply_draft()  # Even if it is not valid
        assert setup["test_obj"].stator.Rint == value

    def test_set_SRext(self, setup):
        """Check that the Widget allow to update SRext"""
        # Clear the field before writing the new value
        setup["widget"].lf_SRext.clear()
        value = round(uniform(0, 1), 4)
        QTest.keyClicks(setup["widget"].lf_SRext, str(value))
        setup["widget"].lf_SRext.editingFinished.emit()  # To trigger the slot

        setup["widget"].apply_draft()  # Even if it is not valid
        assert setup["test_obj"].stator.Rext == value

    def test_set_RRint(self, setup):
        """Check that the Widget allow to update RRint"""
        # Clear the field before writing the new value
        setup["widget"].lf_RRint.clear()
        value = round(uniform(0, 1), 4)
        QTest.keyClicks(setup["widget"].lf_RRint, str(value))
        setup["widget"].lf_RRint.editingFinished.emit()  # To trigger the slot

        setup["widget"].apply_draft()  # Even if it is not valid
        assert setup["test_obj"].rotor.Rint == value

    def test_set_RRext(self, setup):
        """Check that the Widget allow to update RRext"""
        # Clear the field before writing the new value
        setup["widget"].lf_RRext.clear()
        value = round(uniform(0, 1), 4)
        QTest.keyClicks(setup["widget"].lf_RRext, str(value))
        setup["widget"].lf_RRext.editingFinished.emit()  # To trigger the slot

        setup["widget"].apply_draft()  # Even if it is not valid
        assert setup["test_obj"].rotor.Rext == value

    def test_set_Wfra(self, setup):
        """Check that the Widget allow to update Wfra"""
        # Clear the field before writing the new value
        setup["widget"].lf_Wfra.clear()
        value = round(uniform(0, 1), 4)
        QTest.keyClicks(setup["widget"].lf_Wfra, str(value))
        setup["widget"].lf_Wfra.editingFinished.emit()  # To trigger the slot

        assert setup["test_obj"].frame.Rint == setup["test_obj"].stator.Rext
        assert setup["test_obj"].frame.Rext == setup["test_obj"].stator.Rext + value

    def test_set_Lfra(self, setup):
        """Check that the Widget allow to update Lfra"""
        # Clear the field before writing the new value
        setup["widget"].lf_Lfra.clear()
        value = round(uniform(0, 1), 4)
        QTest.keyClicks(setup["widget"].lf_Lfra, str(value))
        setup["widget"].lf_Lfra.editingFinished.emit()  # To trigger the slot

        assert setup["test_obj"].frame.Lfra == value


@pytest.fixture
def machine():
    machine = MachineSCIM()
    machine.stator = LamSlotWind(is_stator=True, is_internal=False, Rint=0.21, Rext=0.3)
    machine.rotor = LamSquirrelCage(is_stator=False, is_internal=True, Rint=0.1, Rext=0.2)
    machine.frame = Frame(Rint=0.3, Rext=0.32, Lfra=0.25)
    machine.shaft = Shaft(Lshaft=0.333, Drsh=0.2)
    return machine


@pytest.fixture
def make_page(qapp):
    """Page, without empty fields accepted everywhere"""
    before = is_incomplete_allowed()
    allow_incomplete(False)
    names = ("M400-50A", "Steel")
    materials = {LIB_KEY: [Material(name=name) for name in names], MACH_KEY: []}
    pages = []

    def make(machine):
        pages.append(SMachineDimension(machine, materials))
        return pages[-1]

    yield make
    allow_incomplete(before)


def type_text(page, name, text):
    edit = getattr(page, "lf_" + name)
    edit.setText(text)
    edit.editingFinished.emit()


@pytest.mark.parametrize(
    "widget, label",
    [
        ("SRint", "Stator.Rint"),
        ("SRext", "Stator.Rext"),
        ("RRint", "Rotor.Rint"),
        ("RRext", "Rotor.Rext"),
        ("Wfra", "Wfra"),
    ],
)
def test_field(make_page, machine, widget, label):
    before = machine.model_copy(deep=True)
    page = make_page(machine)
    assert page.problem() is None
    text = getattr(page, "lf_" + widget).text()
    type_text(page, widget, "")
    assert page.out_problem.text() == ""  # Until Next
    assert page.problem() == f"You must set {label} !" == page.out_problem.text()
    type_text(page, widget, "-1")
    assert page.problem() == f"{label} must be >= 0"
    assert "border" in getattr(page, "lf_" + widget).styleSheet()
    assert machine == before
    type_text(page, widget, text)
    assert page.problem() is None
    assert machine.stator.Rext == before.stator.Rext
    assert machine.frame.Rext == pytest.approx(before.frame.Rext)


def test_rules(make_page, machine):
    page = make_page(machine)
    type_text(page, "RRext", "0.25")
    message = "For Internal Rotor machine, you must have: Rotor.Rext < Stator.Rint !"
    assert page.out_problem.text() == message == page.problem()
    assert machine.rotor.Rext == 0.2
    assert page.out_airgap.text() == "Airgap magnetic width = -40 [mm]"
    type_text(page, "SRint", "0.26")
    assert page.problem() is None
    assert (machine.rotor.Rext, machine.stator.Rint) == (0.25, 0.26)
    type_text(page, "SRext", "0.2")
    assert "The Stator can't have" in page.problem()


def test_radii_followed(make_page, machine):
    """Shaft: rotor; frame: stator"""
    page = make_page(machine)
    type_text(page, "RRint", "0.11")
    assert machine.shaft.Drsh == 0.22
    type_text(page, "SRext", "0.31")
    assert machine.frame.Rint == 0.31
    assert machine.frame.Rext == pytest.approx(0.33)
    type_text(page, "Wfra", "0.05")
    assert machine.frame.Rext == pytest.approx(0.36)
    type_text(page, "Lshaft", "")  # Optional
    type_text(page, "Lfra", "")
    assert page.problem() is None
    assert machine.shaft.Lshaft is None and machine.frame.Lfra is None


def test_shaft(make_page, machine):
    page = make_page(machine)
    assert page.get_image() == "Dim_In_Rotor_Shaft"
    page.g_shaft.setChecked(False)
    assert page.get_image() == "Dim_In_Rotor_No_Shaft"
    assert page.problem() is None
    assert machine.shaft is None and machine.rotor.Rint == 0
    assert page.lf_RRint.text() == "0" and not page.lf_RRint.isEnabled()
    # Added again: a radius is needed (a shaft without diameter was lost)
    page.g_shaft.setChecked(True)
    assert page.lf_RRint.isEnabled() and page.lf_RRint.text() == ""
    assert machine.shaft.mat_type.name == "M400-50A"
    assert page.problem() == "You must set Rotor.Rint !"
    type_text(page, "RRint", "0")
    assert page.problem() == "You must have Rotor.Rint > 0 with a shaft !"
    type_text(page, "RRint", "0.05")
    assert page.problem() is None
    assert machine.shaft.Drsh == 0.1 and machine.shaft.Lshaft == 0.333
    page.w_mat_0.c_mat_type.setCurrentIndex(1)
    assert machine.shaft.mat_type.name == "Steel"


def test_frame(make_page, machine):
    page = make_page(machine)
    page.g_frame.setChecked(False)
    assert machine.frame is None and page.problem() is None
    page.g_frame.setChecked(True)
    assert (page.lf_Wfra.text(), page.lf_Lfra.text()) == ("", "")
    assert page.problem() == "You must set Wfra !"
    type_text(page, "Wfra", "0.01")
    assert page.problem() is None
    frame = machine.frame
    assert (frame.Rint, frame.Rext, frame.Lfra) == (0.3, pytest.approx(0.31), None)
    assert frame.mat_type.name == "M400-50A"


def test_external_rotor(make_page, machine):
    machine.stator.is_internal, machine.rotor.is_internal = True, False
    machine.stator.Rint, machine.stator.Rext = 0.1, 0.2
    machine.rotor.Rint, machine.rotor.Rext = 0.21, 0.3
    page = make_page(machine)
    assert machine.shaft is None and machine.frame is None
    assert page.get_image() == "Dim_Ext_Rotor"
    assert page.g_shaft.isHidden() and page.lf_RRint.isEnabled()
    assert page.problem() is None
    assert page.out_airgap.text() == "Airgap magnetic width = 10 [mm]"
    type_text(page, "RRint", "0.15")
    assert "For External Rotor machine" in page.problem()
    assert machine.rotor.Rint == 0.21


def test_unfinished(make_page, machine, tmp_path):
    page = make_page(machine)
    type_text(page, "SRext", "")
    type_text(page, "RRint", "")
    page.apply_draft()
    assert machine.stator.Rext is None and machine.rotor.Rint is None
    assert machine.frame.Rint is None and machine.shaft.Drsh is None
    assert page.check(machine) == "You must set Stator.Rext, Rotor.Rint !"
    path = (tmp_path / "unfinished.json").as_posix()
    machine.save(path)
    page = make_page(load(path))
    assert page.lf_SRext.text() == ""
    assert page.problem().startswith("You must set Stator.Rext")
