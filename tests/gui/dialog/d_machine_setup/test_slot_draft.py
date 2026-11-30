"""Draft of the slot in the machine setup: steps, save, slot type, Zs."""

from os.path import join

import mock
import pytest
from PySide6 import QtWidgets

from pyleecan._core.io.load import load, load_matlib
from pyleecan.definitions import DATA_DIR
from pyleecan.gui.dialog.d_machine_setup.d_machine_setup import DMachineSetup
from pyleecan.gui.dialog.d_machine_setup.sw_slot.sw_slot import SWSlot
from pyleecan.slot.slot_w10 import SlotW10
from pyleecan.slot.slot_w11 import SlotW11
from tests._test_paths import TEST_DATA_DIR

SLOT = {"H0": 0.001, "H1": 0.0015, "H2": 0.02, "W0": 0.003, "W1": 0.004, "W2": 0.005}


@pytest.fixture
def widget(qapp):
    machine = load(join(TEST_DATA_DIR, "load_gui", "SCIM_001.json"))
    machine.stator.slot = SlotW10(Zs=machine.stator.slot.Zs, **SLOT)
    widget = DMachineSetup(
        machine=machine, material_dict=load_matlib(join(DATA_DIR, "material"))
    )
    rows = [widget.nav_step.item(ii).text() for ii in range(widget.nav_step.count())]
    widget.slot_row = next(ii for ii, text in enumerate(rows) if "Stator Slot" in text)
    widget.nav_step.setCurrentRow(widget.slot_row)
    assert isinstance(widget.w_step, SWSlot)
    with mock.patch("PySide6.QtWidgets.QMessageBox.critical") as popup:
        widget.popup = popup
        yield widget
    widget.is_save_needed = False
    widget.close()


def type_text(widget, name, text):
    edit = getattr(widget.w_step.w_slot, "lf_" + name)
    edit.setText(text)
    edit.editingFinished.emit()


@pytest.mark.parametrize("way", ["next", "nav"])
def test_forward(widget, way):
    def forward():
        if way == "next":
            widget.w_step.b_next.clicked.emit()
        else:
            widget.nav_step.setCurrentRow(widget.slot_row + 1)

    type_text(widget, "W0", "")
    assert widget.w_step.w_slot.out_problem.text() == ""
    forward()
    assert widget.w_step.w_slot.out_problem.text() == "You must set W0 !"
    assert widget.popup.call_args.args[-1] == "You must set W0 !"
    assert widget.nav_step.currentRow() == widget.slot_row
    assert isinstance(widget.w_step, SWSlot)
    assert widget.machine.stator.slot.W0 == SLOT["W0"]
    type_text(widget, "W0", "0.0035")
    forward()
    assert widget.nav_step.currentRow() == widget.slot_row + 1
    assert widget.popup.call_count == 1
    assert widget.machine.stator.slot.W0 == 0.0035


def test_backward(widget):
    type_text(widget, "W0", "")
    widget.w_step.b_previous.clicked.emit()
    assert widget.popup.call_count == 0
    assert widget.nav_step.currentRow() == widget.slot_row - 1
    assert widget.machine.stator.slot.W0 is None
    # The later steps are not available any more
    assert widget.last_index == widget.slot_row
    assert not widget.nav_step.item(widget.slot_row + 1).flags()
    widget.nav_step.setCurrentRow(widget.slot_row)
    assert widget.w_step.w_slot.out_problem.text() == ""  # Until Next
    widget.w_step.b_next.clicked.emit()
    assert widget.w_step.w_slot.out_problem.text() == "You must set W0 !"


def test_save_unfinished(widget, tmp_path):
    type_text(widget, "W0", "")
    path = (tmp_path / "unfinished.json").as_posix()
    with mock.patch(
        "PySide6.QtWidgets.QFileDialog.getSaveFileName", return_value=(path, "")
    ):
        assert widget.s_save()
    assert widget.w_step.w_slot.lf_W0.text() == ""
    assert widget.w_step.w_slot.out_problem.text() == ""  # Until Next
    machine = load(path)
    assert machine.stator.slot.W0 is None
    assert machine.stator.slot.W1 == SLOT["W1"]
    # Loaded by the GUI, at the first unfinished step
    with mock.patch(
        "PySide6.QtWidgets.QFileDialog.getOpenFileName", return_value=(path, "")
    ):
        widget.s_load()
    assert widget.nav_step.currentRow() == widget.slot_row
    assert widget.w_step.w_slot.lf_W0.text() == ""


def test_load_other_machine(widget):
    """The draft of the machine before is not in the way"""
    type_text(widget, "W0", "")
    path = join(TEST_DATA_DIR, "load_gui", "DFIM_001.json")
    with mock.patch(
        "PySide6.QtWidgets.QFileDialog.getOpenFileName", return_value=(path, "")
    ):
        widget.s_load()
    assert widget.popup.call_count == 0
    assert widget.machine.name == "DFIM_001"
    assert widget.nav_step.currentRow() == widget.last_index
    assert not isinstance(widget.w_step, SWSlot)


def test_slot_type(widget):
    """The draft comes back with its slot type"""
    step = widget.w_step
    type_text(widget, "W0", "")
    type_text(widget, "W1", "0.0045")
    step.c_slot_type.setCurrentIndex(2)
    assert isinstance(widget.machine.stator.slot, SlotW11)
    step.c_slot_type.setCurrentIndex(1)
    assert step.w_slot.lf_W0.text() == ""
    assert step.w_slot.slot.W1 == 0.0045


def test_new_slot(widget):
    """A new slot is empty, but for the fields the page does not show"""
    step = widget.w_step
    Zs = widget.machine.stator.slot.Zs
    step.c_slot_type.setCurrentIndex(2)
    step.previous_slot[SlotW10] = None
    step.c_slot_type.setCurrentIndex(1)
    slot = widget.machine.stator.slot
    assert slot.Zs == Zs
    assert slot.is_bore is True and slot.H1_is_rad is False
    for name, value in SLOT.items():
        assert getattr(slot, name) is None
        type_text(widget, name, str(value))
    assert step.problem() is None
    slot = widget.machine.stator.slot
    assert {name: getattr(slot, name) for name in SLOT} == pytest.approx(
        {name: widget.w_step.w_slot.float_fields[name].edit.value() for name in SLOT}
    )


def test_zs(widget):
    step = widget.w_step
    type_text(widget, "W0", "")
    step.si_Zs.setValue(30)
    assert step.w_slot.slot.Zs == 30
    assert widget.machine.stator.slot.Zs == 30
    type_text(widget, "W0", "0.003")
    assert widget.machine.stator.slot.Zs == 30


def test_plot(widget):
    step = widget.w_step
    step.is_test = True
    type_text(widget, "W0", "-1")
    step.b_plot.clicked.emit()
    msg = "Error in Stator Slot definition:\nW0 must be >= 0"
    assert step.test_err_msg == msg
