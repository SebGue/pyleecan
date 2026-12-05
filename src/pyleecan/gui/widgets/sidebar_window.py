"""Main window, with a sidebar to choose the widget shown."""

from __future__ import annotations

import sys
from typing import TYPE_CHECKING

from PySide6 import QtWidgets, QtCore

if TYPE_CHECKING:
    from pyleecan.gui.dialog.d_machine_setup.d_machine_setup import DMachineSetup

"""
def _setColor(widget):
    widget.setAutoFillBackground(True)
    p = widget.palette()
    p.setColor(widget.backgroundRole(), QtCore.Qt.red)
    widget.setPalette(p)
"""


class SidebarWindow(QtWidgets.QMainWindow):
    """Main window, with a sidebar to choose the widget shown."""

    DesignWidget: DMachineSetup
    """Machine setup (set by run_GUI)"""

    def __init__(self):
        # === App-Init ===
        super(SidebarWindow, self).__init__()
        self._title = "Pyleecan"
        self.setWindowTitle(self._title)
        self._main = QtWidgets.QWidget()
        self.setCentralWidget(self._main)

        # === Main Widgets ===
        # Navigation Panel with Button Group
        self.nav_panel = QtWidgets.QFrame()

        self.nav_btn_grp = QtWidgets.QButtonGroup()
        self.nav_btn_grp.setExclusive(True)
        self.nav_btn_grp.idClicked.connect(self.switch_stack)
        self.btn_grp_fct = []

        self.nav_layout = QtWidgets.QVBoxLayout(self.nav_panel)
        self.nav_layout.setContentsMargins(2, 2, 2, 2)
        self.nav_layout.addStretch(1)  # add stretch first

        # Sub Window Stack
        self.io_stack = QtWidgets.QStackedWidget(self)

        # Seperator Line
        line = QtWidgets.QFrame()
        line.setStyleSheet("QFrame { background-color: rgb(200, 200, 200) }")
        line.setFixedWidth(2)

        # === Main Layout ===
        main_layout = QtWidgets.QHBoxLayout()
        main_layout.addWidget(self.nav_panel)
        main_layout.addWidget(line)
        main_layout.addWidget(self.io_stack)

        self._main.setLayout(main_layout)

        self.show()
        self.centerOnScreen()

    def addSubWindow(self, name, widget, btn_fct=None):
        """Add a new sub window to the stack including the coresponding button."""
        # Button
        btn = QtWidgets.QPushButton(name)
        btn.setFixedSize(100, 40)
        btn.setCheckable(True)

        self.nav_btn_grp.addButton(btn, self.io_stack.count())
        self.nav_layout.insertWidget(self.io_stack.count(), btn)
        self.btn_grp_fct.insert(self.io_stack.count(), btn_fct)

        # Stack
        self.io_stack.addWidget(widget)

    def centerOnScreen(self):
        """centerOnScreen() - Centers the window on the screen."""
        screen = self.screen()
        geometry = screen.availableGeometry()
        x = (geometry.width() - self.width()) // 2 + geometry.x()
        y = (geometry.height() - self.height()) // 2 + geometry.y()
        self.move(x, y)

    def close_application(self):
        """Close the application."""
        sys.exit()

    def closeEvent(self, event):
        """Overload the methode to call DesignWidget.closeEvent."""
        self.DesignWidget.closeEvent(event)

    def eventFilter(self, obj, event):
        """
        Event Filter to disable 'Esc'-Key in a Widgets.
        To install eventFilter on a Widget:
            widget.installEventFilter(instance_of_main_window).
        """
        if event.type() == QtCore.QEvent.Type.KeyPress:
            if event.key() in (QtCore.Qt.Key.Key_Escape,):
                return True
        return super(SidebarWindow, self).eventFilter(obj, event)

    def switch_stack(self, btn):
        """Show the widget of a button and run its function."""
        # print('Button Nbr. %2d pressed' % btn)
        self.io_stack.setCurrentIndex(btn)  # set stack
        if self.btn_grp_fct[btn] is not None:  # execute user function
            self.btn_grp_fct[btn]()
