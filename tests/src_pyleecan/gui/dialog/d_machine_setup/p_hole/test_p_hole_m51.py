# -*- coding: utf-8 -*-

import sys

import pytest
from PySide6 import QtWidgets
from PySide6.QtTest import QTest
from tests.src_pyleecan.gui import gui_option  # Set unit as [m]
from pyleecan.machine.machine_ipmsm import MachineIPMSM
from pyleecan.slot.hole_m51 import HoleM51
from pyleecan.machine.lam_hole import LamHole
from pyleecan.material.material import Material
from pyleecan.gui.dialog.d_machine_setup.sm_hole_mag.p_hole_m51.p_hole_m51 import PHoleM51
from pyleecan.gui.dialog.d_mat_lib.d_mat_lib import LIB_KEY, MACH_KEY
from PySide6.QtCore import Qt


class TestPHoleM51(object):
    """Test that the widget PHoleM51 behave like it should."""

    @classmethod
    def setup_class(cls):
        """Start the app for the test."""
        print("\nStart Test TestPHoleM51")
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

        test_obj = LamHole(Rint=0.1, Rext=0.2)
        self.machine = MachineIPMSM(rotor=test_obj)
        test_obj.hole = list()
        test_obj.hole.append(
            HoleM51(
                H0=0.10,
                H1=0.11,
                H2=0.12,
                W0=0.13,
                W1=0.14,
                W2=0.15,
                W3=0.16,
                W4=0.17,
                W5=0.18,
                W6=0.19,
                W7=0.2,
            )
        )
        test_obj.hole[0].magnet_0.mat_type.name = "Magnet3"
        test_obj.hole[0].magnet_1.mat_type.name = "Magnet2"
        test_obj.hole[0].magnet_2.mat_type.name = "Magnet1"

        self.material_dict = {LIB_KEY: list(), MACH_KEY: list()}
        self.material_dict[LIB_KEY] = [
            Material(name="Magnet1"),
            Material(name="Magnet2"),
            Material(name="Magnet3"),
        ]

        self.widget = PHoleM51(
            test_obj.hole[0], self.material_dict, lam=test_obj, machine=self.machine
        )

        self.test_obj = test_obj

    def test_init(self):
        """Check that the Widget spinbox initialise to the lamination value."""

        assert self.widget.lf_H0.value() == 0.10
        assert self.widget.lf_H1.value() == 0.11
        assert self.widget.lf_H2.value() == 0.12
        assert self.widget.lf_W0.value() == 0.13
        assert self.widget.lf_W1.value() == 0.14
        assert self.widget.lf_W2.value() == 0.15
        assert self.widget.lf_W3.value() == 0.16
        assert self.widget.lf_W4.value() == 0.17
        assert self.widget.lf_W5.value() == 0.18
        assert self.widget.lf_W6.value() == 0.19
        assert self.widget.lf_W7.value() == 0.2

    def test_init_no_mag(self):
        """Init the widget with all magnets at None."""
        test_obj2 = self.test_obj.model_copy(deep=True)
        machine = MachineIPMSM(rotor=test_obj2)
        test_obj2.hole[0].magnet_0 = None
        test_obj2.hole[0].magnet_1 = None
        test_obj2.hole[0].magnet_2 = None

        widget2 = PHoleM51(
            test_obj2.hole[0], self.material_dict, lam=test_obj2, machine=machine
        )
        # Check material
        assert not widget2.w_mat_1.isHidden()
        assert not widget2.w_mat_1.isEnabled()
        assert widget2.w_mat_1.c_mat_type.currentText() == ""
        assert widget2.w_mat_1.c_mat_type.currentIndex() == -1
        assert widget2.w_mat_1.c_mat_type.count() == 3
        assert not widget2.is_magnet_0.isChecked()

        assert not widget2.w_mat_2.isHidden()
        assert not widget2.w_mat_2.isEnabled()
        assert widget2.w_mat_2.c_mat_type.currentText() == ""
        assert widget2.w_mat_2.c_mat_type.currentIndex() == -1
        assert widget2.w_mat_2.c_mat_type.count() == 3
        assert not widget2.is_magnet_1.isChecked()

        assert not widget2.w_mat_3.isHidden()
        assert not widget2.w_mat_3.isEnabled()
        assert widget2.w_mat_3.c_mat_type.currentText() == ""
        assert widget2.w_mat_3.c_mat_type.currentIndex() == -1
        assert widget2.w_mat_3.c_mat_type.count() == 3
        assert not widget2.is_magnet_2.isChecked()

    def test_remove_add_magnet(self):
        """Check that the magnets can be removed and added back."""
        # Check Init state
        assert not self.widget.w_mat_1.isHidden()
        assert self.widget.w_mat_1.isEnabled()
        assert self.widget.w_mat_1.c_mat_type.currentText() == "Magnet3"
        assert self.widget.w_mat_1.c_mat_type.currentIndex() == 2
        assert self.widget.is_magnet_0.isChecked()

        assert not self.widget.w_mat_2.isHidden()
        assert self.widget.w_mat_2.isEnabled()
        assert self.widget.w_mat_2.c_mat_type.currentText() == "Magnet2"
        assert self.widget.w_mat_2.c_mat_type.currentIndex() == 1
        assert self.widget.is_magnet_1.isChecked()

        assert not self.widget.w_mat_3.isHidden()
        assert self.widget.w_mat_3.isEnabled()
        assert self.widget.w_mat_3.c_mat_type.currentText() == "Magnet1"
        assert self.widget.w_mat_3.c_mat_type.currentIndex() == 0
        assert self.widget.is_magnet_2.isChecked()

        # Remove Magnet_0
        self.widget.is_magnet_0.setCheckState(Qt.Unchecked)
        self.widget.apply_draft()
        self.widget.apply_draft()
        assert self.test_obj.hole[0].magnet_0 is None
        assert not self.widget.w_mat_1.isEnabled()

        self.widget.apply_draft()
        assert self.test_obj.hole[0].magnet_1 is not None
        assert self.widget.w_mat_2.isEnabled()

        self.widget.apply_draft()
        assert self.test_obj.hole[0].magnet_2 is not None
        assert self.widget.w_mat_3.isEnabled()

        # Remove Magnet_1
        self.widget.is_magnet_1.setCheckState(Qt.Unchecked)
        self.widget.apply_draft()
        self.widget.apply_draft()
        assert self.test_obj.hole[0].magnet_0 is None
        assert not self.widget.w_mat_1.isEnabled()

        self.widget.apply_draft()
        assert self.test_obj.hole[0].magnet_1 is None
        assert not self.widget.w_mat_2.isEnabled()

        self.widget.apply_draft()
        assert self.test_obj.hole[0].magnet_2 is not None
        assert self.widget.w_mat_3.isEnabled()

        # Remove Magnet_2
        self.widget.is_magnet_2.setCheckState(Qt.Unchecked)
        self.widget.apply_draft()
        self.widget.apply_draft()
        assert self.test_obj.hole[0].magnet_0 is None
        assert not self.widget.w_mat_1.isEnabled()

        self.widget.apply_draft()
        assert self.test_obj.hole[0].magnet_1 is None
        assert not self.widget.w_mat_2.isEnabled()

        self.widget.apply_draft()
        assert self.test_obj.hole[0].magnet_2 is None
        assert not self.widget.w_mat_3.isEnabled()

        # Add back Magnet_0 (default material is Magnet1)
        self.widget.is_magnet_0.setCheckState(Qt.Checked)
        self.widget.apply_draft()
        self.widget.apply_draft()
        assert self.test_obj.hole[0].magnet_0 is not None
        self.widget.apply_draft()
        assert self.test_obj.hole[0].magnet_0.mat_type.name == "Magnet1"
        assert self.widget.w_mat_1.isEnabled()
        assert self.widget.w_mat_1.c_mat_type.currentText() == "Magnet1"

        self.widget.apply_draft()
        assert self.test_obj.hole[0].magnet_1 is None
        assert not self.widget.w_mat_2.isEnabled()

        self.widget.apply_draft()
        assert self.test_obj.hole[0].magnet_2 is None
        assert not self.widget.w_mat_3.isEnabled()

        # Add back Magnet_1 (default material is Magnet1)
        self.widget.is_magnet_1.setCheckState(Qt.Checked)
        self.widget.apply_draft()
        self.widget.apply_draft()
        assert self.test_obj.hole[0].magnet_0 is not None
        self.widget.apply_draft()
        assert self.test_obj.hole[0].magnet_0.mat_type.name == "Magnet1"
        assert self.widget.w_mat_1.isEnabled()
        assert self.widget.w_mat_1.c_mat_type.currentText() == "Magnet1"

        self.widget.apply_draft()
        assert self.test_obj.hole[0].magnet_1 is not None
        self.widget.apply_draft()
        assert self.test_obj.hole[0].magnet_1.mat_type.name == "Magnet1"
        assert self.widget.w_mat_2.isEnabled()
        assert self.widget.w_mat_2.c_mat_type.currentText() == "Magnet1"

        self.widget.apply_draft()
        assert self.test_obj.hole[0].magnet_2 is None
        assert not self.widget.w_mat_3.isEnabled()

        # Add back Magnet_2 (default material is Magnet1)
        self.widget.is_magnet_2.setCheckState(Qt.Checked)
        self.widget.apply_draft()
        self.widget.apply_draft()
        assert self.test_obj.hole[0].magnet_0 is not None
        self.widget.apply_draft()
        assert self.test_obj.hole[0].magnet_0.mat_type.name == "Magnet1"
        assert self.widget.w_mat_1.isEnabled()
        assert self.widget.w_mat_1.c_mat_type.currentText() == "Magnet1"

        self.widget.apply_draft()
        assert self.test_obj.hole[0].magnet_1 is not None
        self.widget.apply_draft()
        assert self.test_obj.hole[0].magnet_1.mat_type.name == "Magnet1"
        assert self.widget.w_mat_2.isEnabled()
        assert self.widget.w_mat_2.c_mat_type.currentText() == "Magnet1"

        self.widget.apply_draft()
        assert self.test_obj.hole[0].magnet_2 is not None
        self.widget.apply_draft()
        assert self.test_obj.hole[0].magnet_2.mat_type.name == "Magnet1"
        assert self.widget.w_mat_3.isEnabled()
        assert self.widget.w_mat_3.c_mat_type.currentText() == "Magnet1"

    def test_set_W0(self):
        """Check that the Widget allow to update W0."""
        # Clear the field before writing the new value
        self.widget.lf_W0.clear()
        QTest.keyClicks(self.widget.lf_W0, "0.30")
        self.widget.lf_W0.editingFinished.emit()  # To trigger the slot

        assert self.widget.hole.W0 == 0.30
        self.widget.apply_draft()
        assert self.test_obj.hole[0].W0 == 0.30

    def test_set_W1(self):
        """Check that the Widget allow to update W1."""
        # Clear the field before writing the new value
        self.widget.lf_W1.clear()
        QTest.keyClicks(self.widget.lf_W1, "0.31")
        self.widget.lf_W1.editingFinished.emit()  # To trigger the slot

        assert self.widget.hole.W1 == 0.31
        self.widget.apply_draft()
        assert self.test_obj.hole[0].W1 == 0.31

    def test_set_W2(self):
        """Check that the Widget allow to update W2."""
        # Clear the field before writing the new value
        self.widget.lf_W2.clear()
        QTest.keyClicks(self.widget.lf_W2, "0.32")
        self.widget.lf_W2.editingFinished.emit()  # To trigger the slot

        assert self.widget.hole.W2 == 0.32
        self.widget.apply_draft()
        assert self.test_obj.hole[0].W2 == 0.32

    def test_set_W3(self):
        """Check that the Widget allow to update W3."""
        # Clear the field before writing the new value
        self.widget.lf_W3.clear()
        QTest.keyClicks(self.widget.lf_W3, "0.33")
        self.widget.lf_W3.editingFinished.emit()  # To trigger the slot

        assert self.widget.hole.W3 == 0.33
        self.widget.apply_draft()
        assert self.test_obj.hole[0].W3 == 0.33

    def test_set_W4(self):
        """Check that the Widget allow to update W4."""
        # Clear the field before writing the new value
        self.widget.lf_W4.clear()
        QTest.keyClicks(self.widget.lf_W4, "0.34")
        self.widget.lf_W4.editingFinished.emit()  # To trigger the slot

        assert self.widget.hole.W4 == 0.34
        self.widget.apply_draft()
        assert self.test_obj.hole[0].W4 == 0.34

    def test_set_W5(self):
        """Check that the Widget allow to update W5."""
        # Clear the field before writing the new value
        self.widget.lf_W5.clear()
        QTest.keyClicks(self.widget.lf_W5, "0.35")
        self.widget.lf_W5.editingFinished.emit()  # To trigger the slot

        assert self.widget.hole.W5 == 0.35
        self.widget.apply_draft()
        assert self.test_obj.hole[0].W5 == 0.35

    def test_set_W6(self):
        """Check that the Widget allow to update W6."""
        # Clear the field before writing the new value
        self.widget.lf_W6.clear()
        QTest.keyClicks(self.widget.lf_W6, "0.36")
        self.widget.lf_W6.editingFinished.emit()  # To trigger the slot

        assert self.widget.hole.W6 == 0.36
        self.widget.apply_draft()
        assert self.test_obj.hole[0].W6 == 0.36

    def test_set_W7(self):
        """Check that the Widget allow to update W7."""
        # Clear the field before writing the new value
        self.widget.lf_W7.clear()
        QTest.keyClicks(self.widget.lf_W7, "0.37")
        self.widget.lf_W7.editingFinished.emit()  # To trigger the slot

        assert self.widget.hole.W7 == 0.37
        self.widget.apply_draft()
        assert self.test_obj.hole[0].W7 == 0.37

    def test_set_H0(self):
        """Check that the Widget allow to update H0."""
        # Clear the field before writing the new value
        self.widget.lf_H0.clear()
        QTest.keyClicks(self.widget.lf_H0, "0.38")
        self.widget.lf_H0.editingFinished.emit()  # To trigger the slot

        assert self.widget.hole.H0 == 0.38
        self.widget.apply_draft()
        assert self.test_obj.hole[0].H0 == 0.38

    def test_set_H1(self):
        """Check that the Widget allow to update H1."""
        # Clear the field before writing the new value
        self.widget.lf_H1.clear()
        QTest.keyClicks(self.widget.lf_H1, "0.39")
        self.widget.lf_H1.editingFinished.emit()  # To trigger the slot

        assert self.widget.hole.H1 == 0.39
        self.widget.apply_draft()
        assert self.test_obj.hole[0].H1 == 0.39

    def test_set_H2(self):
        """Check that the Widget allow to update H2."""
        # Clear the field before writing the new value
        self.widget.lf_H2.clear()
        QTest.keyClicks(self.widget.lf_H2, "0.40")
        self.widget.lf_H2.editingFinished.emit()  # To trigger the slot

        assert self.widget.hole.H2 == 0.40
        self.widget.apply_draft()
        assert self.test_obj.hole[0].H2 == 0.40

    def test_set_material_0(self):
        """Check that you can change the material of mat_void."""
        self.widget.w_mat_0.c_mat_type.setCurrentIndex(0)

        assert self.widget.w_mat_0.c_mat_type.currentText() == "Magnet1"
        self.widget.apply_draft()
        assert self.test_obj.hole[0].mat_void.name == "Magnet1"

    def test_set_material_1(self):
        """Check that you can change the material of magnet_0."""
        self.widget.w_mat_1.c_mat_type.setCurrentIndex(0)

        assert self.widget.w_mat_1.c_mat_type.currentText() == "Magnet1"
        self.widget.apply_draft()
        assert self.test_obj.hole[0].magnet_0.mat_type.name == "Magnet1"

    def test_set_material_2(self):
        """Check that you can change the material of magnet_1."""
        self.widget.w_mat_2.c_mat_type.setCurrentIndex(0)

        assert self.widget.w_mat_2.c_mat_type.currentText() == "Magnet1"
        self.widget.apply_draft()
        assert self.test_obj.hole[0].magnet_1.mat_type.name == "Magnet1"

    def test_set_material_3(self):
        """Check that you can change the material of magnet_2."""
        self.widget.w_mat_3.c_mat_type.setCurrentIndex(2)

        assert self.widget.w_mat_3.c_mat_type.currentText() == "Magnet3"
        self.widget.apply_draft()
        assert self.test_obj.hole[0].magnet_2.mat_type.name == "Magnet3"

    def test_comp_output(self):
        """Check that comp_output is correctly working."""
        self.test_obj.hole[0].W0 = 0.5
        self.test_obj.hole[0].H0 = 0.00000001
        self.widget = PHoleM51(
            self.test_obj.hole[0], self.material_dict, lam=self.test_obj
        )
        assert not (self.widget.out_alpha.text() == "alpha: ?")
        assert not (self.widget.out_Whole.text() == "Wslot: ?")


if __name__ == "__main__":
    a = TestPHoleM51()
    a.setup_class()
    a.setup_method()
    a.test_init_no_mag()
    a.teardown_class()
    print("Done")
