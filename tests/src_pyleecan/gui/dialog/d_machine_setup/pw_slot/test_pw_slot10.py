# -*- coding: utf-8 -*-

import sys

import pytest
from PySide6 import QtWidgets
from PySide6.QtTest import QTest
from numpy import pi
from pyleecan._core.incomplete import set_empty
from pyleecan._core.io.load import load
from pyleecan.material.material import Material
from pyleecan.gui.dialog.d_mat_lib.d_mat_lib import MACH_KEY, LIB_KEY
from tests.src_pyleecan.gui import gui_option  # Set unit as [m]
from pyleecan.machine.lam_slot_wind import LamSlotWind
from pyleecan.slot.slot_w10 import SlotW10
from pyleecan.gui.dialog.d_machine_setup.sw_slot.pw_slot10.pw_slot10 import PWSlot10


class TestPWSlot10(object):
    """Test that the widget PWSlot10 behave like it should."""

    @classmethod
    def setup_class(cls):
        """Start the app for the test."""
        print("\nStart Test TestPWSlot10")
        if not QtWidgets.QApplication.instance():
            cls.app = QtWidgets.QApplication(sys.argv)
        else:
            cls.app = QtWidgets.QApplication.instance()

    @classmethod
    def teardown_class(cls):
        """Exit the app after the test."""
        cls.app.quit()

    def setup_method(self):
        """Run at the begining of every test to setup the gui."""

        self.material_dict = {LIB_KEY: list(), MACH_KEY: list()}
        self.mat1 = Material(name="Mat1")
        self.mat2 = Material(name="Mat2")
        self.mat3 = Material(name="M400-50A")
        self.mat4 = Material(name="Mat4")
        self.material_dict[LIB_KEY] = [
            self.mat1,
            self.mat2,
            self.mat3,
        ]
        self.material_dict[MACH_KEY] = [
            self.mat4,
        ]

        self.test_obj = LamSlotWind(Rint=0.1, Rext=0.2, mat_type=self.mat3)
        self.test_obj.slot = SlotW10(
            Zs=6,
            H0=0.001,
            H1=0.002,
            H2=0.02,
            W0=0.01,
            W1=0.014,
            W2=0.015,
            H1_is_rad=False,
        )
        self.widget = PWSlot10(self.test_obj, self.material_dict)

    def test_init(self):
        """Check that the Widget spinbox initialise to the lamination value."""

        assert self.widget.lf_H0.value() == 0.001
        assert self.widget.lf_H1.value() == 0.002
        assert self.widget.lf_H2.value() == 0.02
        assert self.widget.lf_W0.value() == 0.01
        assert self.widget.lf_W1.value() == 0.014
        assert self.widget.lf_W2.value() == 0.015
        assert not self.widget.g_wedge.isChecked()
        # Index 0 is m
        assert self.widget.c_H1_unit.currentIndex() == 0

        self.test_obj.slot = SlotW10(
            H0=0.20,
            H1=0.21,
            H2=0.22,
            W0=0.23,
            W1=0.24,
            W2=0.25,
            H1_is_rad=True,
            wedge_mat=self.mat4,
        )
        self.widget = PWSlot10(self.test_obj, self.material_dict)
        assert self.widget.lf_H0.value() == 0.20
        assert self.widget.lf_H1.value() == 0.21
        assert self.widget.lf_H2.value() == 0.22
        assert self.widget.lf_W0.value() == 0.23
        assert self.widget.lf_W1.value() == 0.24
        assert self.widget.lf_W2.value() == 0.25
        assert self.widget.g_wedge.isChecked()
        assert self.widget.w_wedge_mat.c_mat_type.count() == 4
        assert self.widget.w_wedge_mat.c_mat_type.currentText() == "Mat4"
        # Index 1 is rad
        assert self.widget.c_H1_unit.currentIndex() == 1

    def test_set_W0(self):
        """Check that the Widget allow to update W0."""
        self.widget.lf_W0.clear()
        QTest.keyClicks(self.widget.lf_W0, "0.011")
        self.widget.lf_W0.editingFinished.emit()  # To trigger the slot

        assert self.widget.slot.W0 == 0.011
        assert self.test_obj.slot.W0 == 0.011

    def test_set_W1(self):
        """Check that the Widget allow to update W1."""
        self.widget.lf_W1.clear()
        QTest.keyClicks(self.widget.lf_W1, str(0.013))
        self.widget.lf_W1.editingFinished.emit()  # To trigger the slot

        assert self.widget.slot.W1 == 0.013
        assert self.test_obj.slot.W1 == 0.013

    def test_set_W2(self):
        """Check that the Widget allow to update W2."""
        self.widget.lf_W2.clear()
        QTest.keyClicks(self.widget.lf_W2, "0.016")
        self.widget.lf_W2.editingFinished.emit()  # To trigger the slot

        assert self.widget.slot.W2 == 0.016
        assert self.test_obj.slot.W2 == 0.016

    def test_set_H0(self):
        """Check that the Widget allow to update H0."""
        self.widget.lf_H0.clear()
        QTest.keyClicks(self.widget.lf_H0, "0.003")
        self.widget.lf_H0.editingFinished.emit()  # To trigger the slot

        assert self.widget.slot.H0 == 0.003
        assert self.test_obj.slot.H0 == 0.003

    def test_set_H1(self):
        """Check that the Widget allow to update H1."""
        self.widget.lf_H1.clear()
        QTest.keyClicks(self.widget.lf_H1, "0.004")
        self.widget.lf_H1.editingFinished.emit()  # To trigger the slot

        assert self.widget.slot.H1 == 0.004
        assert self.test_obj.slot.H1 == 0.004

        self.widget.c_H1_unit.setCurrentIndex(2)
        self.widget.lf_H1.clear()  # Clear the field before writing
        value = 1.4
        QTest.keyClicks(self.widget.lf_H1, str(value))
        self.widget.lf_H1.editingFinished.emit()  # To trigger the slot

        assert self.widget.slot.H1 == value / 180 * pi
        assert self.test_obj.slot.H1 == value / 180 * pi
        assert self.test_obj.slot.H1_is_rad

    def test_set_H1_is_rad(self):
        """Check that the Widget allow to update H1_is_rad."""
        assert not self.test_obj.slot.H1_is_rad

        self.widget.c_H1_unit.setCurrentIndex(1)  # Index 1 is rad

        assert self.test_obj.slot.H1_is_rad

    def test_set_H2(self):
        """Check that the Widget allow to update H2."""
        self.widget.lf_H2.clear()
        QTest.keyClicks(self.widget.lf_H2, "0.021")
        self.widget.lf_H2.editingFinished.emit()  # To trigger the slot

        assert self.widget.slot.H2 == 0.021
        assert self.test_obj.slot.H2 == 0.021

    def test_set_wedge(self):
        """Check that the GUI enables to edit the wedges."""
        assert self.test_obj.slot.wedge_mat is None
        assert not self.widget.g_wedge.isChecked()
        # Add new wedge
        assert self.widget.w_wedge_mat.c_mat_type.count() == 0
        self.widget.g_wedge.setChecked(True)
        assert self.widget.w_wedge_mat.c_mat_type.count() == 4
        assert self.test_obj.slot.wedge_mat is not None
        assert self.test_obj.slot.wedge_mat.name == "M400-50A"
        # Change material
        assert self.widget.w_wedge_mat.c_mat_type.currentIndex() == 2
        self.widget.w_wedge_mat.c_mat_type.setCurrentIndex(0)
        assert self.test_obj.slot.wedge_mat is not None
        assert self.test_obj.slot.wedge_mat.name == "Mat1"
        # Remove wedge
        self.widget.g_wedge.setChecked(False)
        assert self.test_obj.slot.wedge_mat is None
        # Add wedge again
        self.widget.g_wedge.setChecked(True)
        assert self.widget.w_wedge_mat.c_mat_type.count() == 4
        assert self.test_obj.slot.wedge_mat is not None
        assert self.test_obj.slot.wedge_mat.name == "M400-50A"

    def test_output_txt(self):
        """Check that the Output text is computed and correct."""
        self.test_obj.slot = SlotW10(
            H0=0.005, H1=0.005, H2=0.02, W0=0.01, W1=0.02, W2=0.01, H1_is_rad=False
        )
        self.widget = PWSlot10(self.test_obj, self.material_dict)
        assert self.widget.w_out.out_slot_height.text() == "Slot height: 0.03006 [m]"

    def type_text(self, name, text):
        """Type a text in the widget of a field."""
        edit = getattr(self.widget, "lf_" + name)
        edit.clear()
        QTest.keyClicks(edit, text)
        edit.editingFinished.emit()

    def test_help(self):
        """Unit, help text and limits come from the class (the unit apart, not in the help)."""
        assert self.widget.in_W0.toolTip() == "Slot isthmus width\nW0 >= 0"
        assert self.widget.lf_W0.toolTip() == "Slot isthmus width\nW0 >= 0"
        assert self.widget.unit_W0.text() == "[m]"

    def test_not_edited(self):
        """The slot of the lamination is not touched without an edit."""
        self.test_obj.slot.W0 = 0.01234567890123  # More digits than the widget
        slot = self.test_obj.slot
        self.widget = PWSlot10(self.test_obj, self.material_dict)
        for name in self.widget.fields:
            getattr(self.widget, "lf_" + name).editingFinished.emit()
        self.widget.apply_draft()
        assert self.test_obj.slot is slot
        self.type_text("H2", "0.021")
        assert self.test_obj.slot.W0 == 0.01234567890123

    @pytest.mark.parametrize("name", ["W0", "W1", "W2", "H0", "H1", "H2"])
    def test_missing(self, name):
        """An empty field is shown, and the lamination keeps the last valid slot."""
        before = self.test_obj.slot
        self.type_text(name, "")
        # Shown after the first try to leave the page only
        assert self.widget.out_problem.text() == ""
        assert getattr(self.widget, "lf_" + name).styleSheet() == ""
        assert self.widget.problem() == f"You must set {name} !"
        assert self.widget.out_problem.text() == f"You must set {name} !"
        assert "border" in getattr(self.widget, "lf_" + name).styleSheet()
        assert self.widget.w_out.out_slot_height.text() == "Slot height: ?"
        assert self.test_obj.slot is before
        # Filled again
        self.type_text(name, "0.0135")
        assert getattr(self.widget, "lf_" + name).styleSheet() == ""

    @pytest.mark.parametrize("name", ["W0", "W1", "W2", "H0", "H1", "H2"])
    def test_refused_value(self, name):
        """The message of the class is shown on the field."""
        before = self.test_obj.slot
        self.type_text(name, "-1")
        assert self.widget.problem() == f"{name} must be >= 0"
        edit = getattr(self.widget, "lf_" + name)
        assert edit.text() == "-1"
        assert edit.toolTip().startswith(f"{name} must be >= 0\n")
        assert "border" in edit.styleSheet()
        assert self.test_obj.slot is before

    def test_text_being_typed(self):
        """Text without editingFinished (not a number: Qt does not emit it)."""
        self.widget.lf_W0.setText("1e")
        assert self.widget.problem() == 'W0: "1e" is not a number'
        self.widget.lf_W0.setText("0,011")
        assert self.widget.problem() is None
        assert self.test_obj.slot.W0 == 0.011

    def test_design_rule(self):
        """The lamination gets the slot when the design rules are fulfilled."""
        before = self.test_obj.slot
        self.type_text("W0", "0.0145")  # > W1
        assert self.widget.problem() == "You must have W0 <= W1"
        assert self.test_obj.slot is before
        self.type_text("W1", "0.0148")
        assert self.widget.problem() is None
        assert (self.test_obj.slot.W0, self.test_obj.slot.W1) == (0.0145, 0.0148)
        # One edit more is not in the slot of the lamination before it is valid
        self.type_text("W0", "")
        assert self.test_obj.slot.W0 == 0.0145

    def test_unfinished(self, tmp_path):
        """The lamination gets an unfinished slot when the user leaves the page."""
        self.type_text("W0", "")
        self.widget.apply_draft()
        assert self.test_obj.slot.W0 is None
        assert self.test_obj.slot.W1 == 0.014
        # Saved and loaded, shown with the empty field
        path = (tmp_path / "slot.json").as_posix()
        self.test_obj.slot.save(path)
        slot = load(path)
        assert slot.W0 is None
        self.test_obj.slot = slot
        self.widget = PWSlot10(self.test_obj, self.material_dict)
        assert self.widget.lf_W0.text() == ""
        assert self.widget.problem() == "You must set W0 !"
        self.type_text("W0", "0.01")
        assert self.widget.problem() is None
        assert self.test_obj.slot.W0 == 0.01

    def test_check(self):
        """Check that the check is working correctly."""
        assert PWSlot10.check(self.test_obj) is None
        for name in PWSlot10.fields:
            slot = self.test_obj.slot.model_copy()
            set_empty(slot, name)
            lam = self.test_obj.model_copy(update={"slot": slot})
            assert PWSlot10.check(lam) == f"You must set {name} !"
        self.test_obj.slot.H1_is_rad = True
        self.test_obj.slot.H1 = 1.6
        msg = "With H1 in radian, you must have H1 < pi/2"
        assert PWSlot10.check(self.test_obj) == msg
        self.test_obj.slot = SlotW10(H0=0.10, H1=0.1, H2=0.12, W0=0.01, W1=0.014)
        msg = "The slot height is greater than the lamination !"
        assert PWSlot10.check(self.test_obj) == msg


if __name__ == "__main__":
    a = TestPWSlot10()
    a.setup_class()
    a.setup_method()
    # a.test_init()
    a.test_set_wedge()
    a.teardown_class()
    print("Done")
