"""Combobox whose items can be checked."""

# https://gis.stackexchange.com/questions/350148/qcombobox-multiple-selection-pyqt5

from typing import cast

from PySide6.QtWidgets import QComboBox, QLineEdit, QStyledItemDelegate, QApplication
from PySide6.QtGui import QPalette, QStandardItem, QStandardItemModel
from PySide6.QtCore import QEvent, Qt, Signal


class CheckableComboBox(QComboBox):
    """Combobox whose items can be checked."""

    selectionChanged = Signal()
    """Signal: the checked items changed"""

    # Subclass Delegate to increase item height
    class Delegate(QStyledItemDelegate):
        """Items higher than the default ones."""

        def sizeHint(self, option, index):
            """Size of an item."""
            size = super().sizeHint(option, index)
            size.setHeight(20)
            return size

    def __init__(
        self, *args, label=None, singleSelection=False, allowNoSelection=True, **kwargs
    ):
        super().__init__(*args, **kwargs)

        self._label = label
        self._singleSelection = singleSelection
        self._allowNoSelection = allowNoSelection
        self._selectionChanged = False

        # Make the combo editable to set a custom text, but readonly
        self.setEditable(True)
        self.line().setReadOnly(True)
        # Make the lineedit the same color as QPushButton
        palette = QApplication.palette()
        palette.setBrush(QPalette.ColorRole.Base, palette.button())
        self.line().setPalette(palette)

        # Use custom delegate
        self.setItemDelegate(CheckableComboBox.Delegate())

        # Update the text when an item is toggled
        self.model().dataChanged.connect(self.onDataChanged)

        # Hide and show popup when clicking the line edit
        self.line().installEventFilter(self)
        self.closeOnLineEditClick = False

        # Prevent popup from closing when clicking on an item
        self.view().viewport().installEventFilter(self)

    def addItem(self, text, data=None):  # ty: ignore[invalid-method-override]
        """Add an item."""
        item = QStandardItem()
        item.setText(text)
        if data is None:
            item.setData(text)
        else:
            item.setData(data)
        item.setFlags(Qt.ItemFlag.ItemIsEnabled | Qt.ItemFlag.ItemIsUserCheckable)
        item.setData(Qt.CheckState.Unchecked, Qt.ItemDataRole.CheckStateRole)
        self.items().appendRow(item)
        self.onDataChanged()

    def addItems(self, texts, datalist=None):
        """Add several items."""
        for i, text in enumerate(texts):
            has_data = datalist is not None and i < len(datalist)
            data = datalist[i] if has_data else None
            self.addItem(text, data)
        self.onDataChanged()

    def currentData(self):  # ty: ignore[invalid-method-override]
        """Data of the checked items."""
        # Return the list of selected items data
        res = []
        for i in range(self.model().rowCount()):
            if self.items().item(i).checkState() == Qt.CheckState.Checked:
                res.append(self.items().item(i).data())
        return res

    def eventFilter(self, object, event):
        """Click on the line or on an item: the popup is shown, hidden or updated."""
        if object == self.lineEdit():
            if event.type() == QEvent.Type.MouseButtonRelease:
                if self.closeOnLineEditClick:
                    self.hidePopup()
                else:
                    self.showPopup()
                return True
            return False

        if object == self.view().viewport():
            if event.type() == QEvent.Type.MouseButtonRelease:
                index = self.view().indexAt(event.pos())
                item = self.items().item(index.row())

                if item.checkState() == Qt.CheckState.Checked:
                    item.setCheckState(Qt.CheckState.Unchecked)
                else:
                    item.setCheckState(Qt.CheckState.Checked)
                return True
        return False

    def hidePopup(self):
        """Hide the items, and notify the changes of selection."""
        super().hidePopup()
        # Used to prevent immediate reopening when clicking on the lineEdit
        self.startTimer(100)
        # Refresh the display text when closing
        self.updateText()
        if self._selectionChanged:
            self.selectionChanged.emit()
            self._selectionChanged = False

    def items(self) -> QStandardItemModel:
        """Model of the combobox (the one of a QComboBox without setModel)."""
        return cast(QStandardItemModel, self.model())

    def line(self) -> QLineEdit:
        """Line of the combobox (editable: it has one)."""
        return cast(QLineEdit, self.lineEdit())

    def onDataChanged(self, topLeft=None, bottomRight=None):
        """Update the text and keep at least an item checked, if needed."""
        current = self.currentData()

        item = None
        if topLeft is not None and topLeft.isValid():
            item = self.items().itemFromIndex(topLeft)

        if not self._allowNoSelection:
            if not current and self.model().rowCount() > 0:
                self.items().item(0).setCheckState(Qt.CheckState.Checked)

        if self._singleSelection:
            if item is not None and item.checkState() == Qt.CheckState.Checked:
                text = item.text()
                for i in range(self.model().rowCount()):
                    others = self.items().item(i)
                    if others.checkState() == Qt.CheckState.Checked and others.text() != text:
                        self.items().item(i).setCheckState(Qt.CheckState.Unchecked)

        self._selectionChanged = True
        self.updateText()

    def resizeEvent(self, event):
        """Elide the text for the new width."""
        # Recompute text to elide as needed
        self.updateText()
        super().resizeEvent(event)

    def showPopup(self):
        """Show the items."""
        super().showPopup()
        # When the popup is displayed, a click on the lineedit should close it
        self.closeOnLineEditClick = True

    def timerEvent(self, event):
        """A click on the line shows the items again."""
        # After timeout, kill timer, and reenable click on line edit
        self.killTimer(event.timerId())
        self.closeOnLineEditClick = False

    def updateText(self):
        """Show the texts of the checked items."""
        texts = []
        for i in range(self.model().rowCount()):
            if self.items().item(i).checkState() == Qt.CheckState.Checked:
                texts.append(self.items().item(i).text())
        text = self._label + ": " if self._label else ""
        text += ", ".join(texts)

        # Compute elided text (with "...")
        # metrics = QFontMetrics(self.lineEdit().font())
        # elidedText = metrics.elidedText(text, Qt.ElideRight, self.lineEdit().width())
        # self.lineEdit().setText(elidedText)

        self.line().setText(text)  # no elided text for now
