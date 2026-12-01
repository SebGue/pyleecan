"""Tools of the GUI: combobox, trees, tables, plots"""

from os.path import join

import matplotlib.pyplot as plt
import numpy as np
import pandas
import pytest
from PySide6 import QtWidgets
from PySide6.QtCore import QModelIndex, Qt

from pyleecan import load
from pyleecan.definitions import DATA_DIR
from pyleecan.gui.widgets.checkable_combo_box import CheckableComboBox
from pyleecan.gui.widgets.class_tree_widget import ClassTreeWidget
from pyleecan.gui.widgets.machine_plot_widget import MachinePlotWidget
from pyleecan.gui.widgets.w_import.w_import_excel import w_import_excel
from pyleecan.gui.widgets.w_import.w_import_excel.w_import_excel import WImportExcel
from pyleecan.gui.widgets.w_mesh_solution.w_mesh_solution import WMeshSolution
from pyleecan.gui.widgets.w_table_data.d_table_data import DTableData
from pyleecan.gui.widgets.w_table_data.w_table_data import WTableData
from pyleecan.gui.widgets.w_table_parameter_edit.w_table_parameter_edit import (
    WTableParameterEdit,
)
from pyleecan.gui.widgets.w_tree_edit.w_tree_edit import WTreeEdit
from pyleecan.mesh import ElementMat, MeshMat, MeshSolution, NodeMat, SolutionMat
from tests._test_paths import TEST_DATA_DIR

pytestmark = pytest.mark.gui


@pytest.fixture(scope="module", autouse=True)
def app():
    yield QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    plt.close("all")


@pytest.fixture(scope="module")
def machine():
    return load(join(DATA_DIR, "machine", "Toyota_Prius.json"))


def test_checkable_combo_box():
    combo = CheckableComboBox(label="L", allowNoSelection=False, singleSelection=True)
    combo.addItems(["a", "b", "c"], [1, 2])  # No data: the text
    assert combo.currentData() == [1]
    combo.items().item(2).setCheckState(Qt.CheckState.Checked)
    assert combo.currentData() == ["c"]
    assert combo.lineEdit().text() == "L: c"


def test_class_tree():
    tree = ClassTreeWidget(keys=["Slot"])
    tree.treeView.setCurrentIndex(tree.model.index(0, 0))
    assert tree.getSelectedClass() == "Slot"
    assert "Package: slot" in tree.text.text()


def test_tree_edit(machine):
    tree = WTreeEdit(machine)
    model = tree.treeView.model()
    root = model.index(0, 0, QModelIndex())
    assert model.rowCount(QModelIndex()) == 1
    assert model.rowCount(root) > 0
    for row in range(model.rowCount(root)):
        index = model.index(row, 0, root)
        assert model.parent(index) == root
        tree.treeView.setCurrentIndex(index)
    tree.update_widget(machine.model_copy(deep=True))
    assert tree.is_save_needed


def test_parameter_edit(machine):
    slot = machine.stator.slot.model_copy(deep=True)
    widget = WTableParameterEdit(slot)
    model = widget._model
    row = [model.index(i, 0).data() for i in range(model.rowCount())].index("Zs")
    columns = [model.headerData(j, Qt.Orientation.Horizontal) for j in range(4)]
    # The role has a default value, as in Qt (it was required)
    index = model.index(row, columns.index("value"))
    assert model.setData(index, "36")
    assert slot.Zs == 36


def test_table_models():
    table = WTableData(np.zeros((2, 2)), editable=True)
    model = table.data_model
    assert (model.rowCount(), model.columnCount()) == (2, 2)
    assert model.setData(model.index(0, 1), "3")
    assert table.data[0, 1] == 3

    table = WTableData([[1, 2], [3, 4]], editable=True)
    model = table.data_model
    assert (model.rowCount(), model.columnCount()) == (2, 2)
    assert model.setData(model.index(1, 0), "5")
    assert table.data == [[1, 2], [5, 4]]


@pytest.mark.parametrize("shape,n_fig", [((3, 2), 1), ((2, 3), 1), ((3, 3), 0)])
@pytest.mark.parametrize("col_header", [None, ["x", "y", "z"]])
def test_plot_table(shape, n_fig, col_header):
    """Without header (was an error) and not a curve (was an error)"""
    plt.close("all")
    data = np.arange(float(np.prod(shape))).reshape(shape)
    DTableData(data=data, col_header=col_header).s_plot()
    assert len(plt.get_fignums()) == n_fig
    if n_fig:
        axes = plt.gcf().axes[0]
        x, y = (data[0], data[1]) if shape[0] == 2 else (data[:, 0], data[:, 1])
        assert np.array_equal(axes.lines[0].get_xydata(), np.array([x, y]).T)
        assert axes.get_xlabel() == ("x" if col_header else "")


def test_enabled_widgets():
    table = DTableData(data=np.zeros((2, 2)))
    table.setEnabled_widgets(False)
    assert not table.w_tab.cellWidget(0, 0).isEnabled()
    assert not table.w_tab.cellWidget(1, 1).isEnabled()


def test_import_excel_without_headers():
    """Two columns without their names (was an error)"""
    assert WImportExcel(nb_cols=2).c_order.isHidden()
    widget = WImportExcel(nb_cols=2, headers=["B(H)", "H(B)"])
    assert widget.c_order.itemText(1) == "H(B)"


def test_machine_plot(machine):
    class Window:
        class DesignWidget:
            pass

    Window.DesignWidget.machine = machine
    widget = MachinePlotWidget(Window)
    widget.update_widget()
    assert len(widget.axes.patches) > 10


def test_mesh_solution():
    """The widget used members removed from MeshSolution"""
    mesh = MeshMat(
        dimension=2,
        element_dict={"triangle": ElementMat(nb_node_per_element=3)},
        node=NodeMat(),
    )
    for coord in ([0, 0], [1, 0], [1, 1], [0, 1]):
        mesh.node.add_node(coord)
    mesh.add_element([0, 1, 2], "triangle")
    mesh.add_element([0, 2, 3], "triangle")
    solution = SolutionMat(
        label="B",
        field=np.array([[1.0, 2.0]]),
        indice=[0, 1],
        axis_name=["time", "indice"],
        axis_size=[1, 2],
    )
    meshsolution = MeshSolution(
        mesh=mesh, solution_dict={"B": solution}, group={"half": [0]}, dimension=2
    )
    widget = WMeshSolution(meshsolution)
    assert widget._vmax == 2
    items = widget.groupSelection.items()
    items.item(1).setCheckState(Qt.CheckState.Checked)
    items.item(0).setCheckState(Qt.CheckState.Unchecked)
    widget.onSelectionChanged()
    assert widget.groupSelection.currentData() == ["half"]
    widget.resetRange()
    assert widget._vmax == 1


@pytest.mark.parametrize("extension", ["xls", "xlsx"])
def test_excel_file_closed(tmp_path, monkeypatch, extension):
    """The file of the user is not locked (Windows)"""
    files = []

    class File(pandas.ExcelFile):
        def __init__(self, *args, **kwargs):
            super().__init__(*args, **kwargs)
            files.append(self)

        def close(self):
            super().close()
            files.remove(self)

    monkeypatch.setattr(w_import_excel, "ExcelFile", File)
    path = join(TEST_DATA_DIR, "test_BH_Import." + extension)
    widget = WImportExcel(load_path=path)
    assert widget.c_sheet.count() > 0
    assert files == []
