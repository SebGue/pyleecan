"""Widget and dialog showing a table (ndarray or list), with their Qt models."""

from numpy import zeros
from PySide6.QtWidgets import QTableView, QDialog, QVBoxLayout
from PySide6.QtCore import Qt, QAbstractTableModel, QModelIndex, Signal


class WTableData(QTableView):
    """Table of a ndarray or of a list."""

    dataChanged = Signal()  # ty: ignore[invalid-attribute-override]
    """Signal: the data changed"""

    def __init__(self, data=zeros((1, 1)), editable=False):
        super(WTableData, self).__init__()
        self.data = data

        if isinstance(data, list):
            self.data_model = TableModelList(self.data, editable=editable)
        else:
            self.data_model = TableModelNumpy(self.data, editable=editable)
        self.setModel(self.data_model)
        self.resizeColumnsToContents()

        self.data_model.dataChanged.connect(self.dataChanged.emit)


class DTableData(QDialog):
    """Dialog to show and edit a table."""

    def __init__(self, data=zeros((1, 1))):
        super(DTableData, self).__init__()
        self.data = data

        self.main_layout = QVBoxLayout(self)
        self.tab = WTableData(data)
        self.main_layout.addWidget(self.tab)


class TableModelNumpy(QAbstractTableModel):
    """Qt model of a ndarray (1 or 2 dimensions)."""

    dataChanged = Signal()
    """Signal: the data changed"""

    def __init__(self, data, editable=False):
        super(TableModelNumpy, self).__init__()
        self._data = data
        self._shape = data.shape
        self._ndims = len(self._shape)
        self._editable = editable

    def data(self, index, role=Qt.ItemDataRole.UserRole):
        """Value of an item (Qt model)."""
        if role == Qt.ItemDataRole.DisplayRole or role == Qt.ItemDataRole.EditRole:
            # Note: self._data[index.row()][index.column()] will also work
            return str(self._data[self.dataIndex(index)])
        elif role == Qt.ItemDataRole.UserRole:
            return self._data[self.dataIndex(index)]

    def setData(self, index, value, role=Qt.ItemDataRole.EditRole):
        """Change the value of an item, False if it is refused (Qt model)."""
        if role == Qt.ItemDataRole.EditRole:
            try:
                type(self.data(index))(value)
            except ValueError:
                return False
            self._data[self.dataIndex(index)] = value
            self.dataChanged.emit()
            return True
        return False

    def flags(self, index):
        """What can be done with an item (Qt model)."""
        if self._editable:
            return Qt.ItemFlag.ItemIsSelectable | Qt.ItemFlag.ItemIsEnabled | Qt.ItemFlag.ItemIsEditable
        else:
            return Qt.ItemFlag.ItemIsSelectable | Qt.ItemFlag.ItemIsEnabled

    def rowCount(self, parent=QModelIndex()):
        """Number of rows (Qt model)."""
        return self._shape[0]

    def columnCount(self, parent=QModelIndex()):
        """Number of columns (Qt model)."""
        if self._ndims == 1:
            return 1
        else:
            return self._shape[1]

    def dataIndex(self, index):
        """Index of an item in the array."""
        if self._ndims == 1:
            return index.row()
        else:
            return index.row(), index.column()


class TableModelList(QAbstractTableModel):
    """Qt model of a list, or of a list of lists."""

    dataChanged = Signal()
    """Signal: the data changed"""

    def __init__(self, data, editable=False):
        super(TableModelList, self).__init__()
        self._data = data
        self._editable = editable

        self._rows = len(data)
        self._columns = len(data[0]) if isinstance(data[0], list) else 0
        self._valid = True
        for item in data:
            if isinstance(item, list) and len(item) != self._columns:
                self._valid = False
                self._editable = False

    def data(self, index, role=Qt.ItemDataRole.UserRole):
        """Value of an item (Qt model)."""
        # TODO typ check
        if role == Qt.ItemDataRole.DisplayRole or role == Qt.ItemDataRole.EditRole:
            # Note: self._data[index.row()][index.column()] will also work
            return str(self._get_data(index)) if self._valid else "unsupported size"
        elif role == Qt.ItemDataRole.UserRole:
            return self._get_data(index) if self._valid else None

    def setData(self, index, value, role=Qt.ItemDataRole.EditRole):
        """Change the value of an item, False if it is refused (Qt model)."""
        if role == Qt.ItemDataRole.EditRole:
            try:
                value = type(self.data(index))(value)
                self._set_data(index, value)
            except ValueError:
                return False
            self.dataChanged.emit()
            return True
        return False

    def flags(self, index):
        """What can be done with an item (Qt model)."""
        if self._editable and self._valid:
            return Qt.ItemFlag.ItemIsSelectable | Qt.ItemFlag.ItemIsEnabled | Qt.ItemFlag.ItemIsEditable
        else:
            return Qt.ItemFlag.ItemIsSelectable | Qt.ItemFlag.ItemIsEnabled

    def rowCount(self, parent=QModelIndex()):
        """Number of rows (Qt model)."""
        return self._rows

    def columnCount(self, parent=QModelIndex()):
        """Number of columns (Qt model)."""
        return self._columns if self._columns != 0 else 1

    def _get_data(self, index):
        """Value of an item."""
        if not self._valid:
            return None
        item = self._data[index.row()]
        if self._columns == 0:
            return item
        return item[index.column()]

    def _set_data(self, index, value):
        """Change the value of an item."""
        if not self._valid:
            return
        if self._columns == 0:
            self._data[index.row()] = value
        else:
            self._data[index.row()][index.column()] = value
