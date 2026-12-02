from PySide6 import QtWidgets, QtGui, QtCore
from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg as FigureCanvas
from matplotlib.pyplot import subplots

import numpy as np


DEBUG = True
"""Not used"""


# =============================================================================
class MachinePlotWidget(QtWidgets.QGroupBox):
    """Box with the plot of the machine"""

    def __init__(self, parent, label="", *args, **kwargs):
        QtWidgets.QGroupBox.__init__(self, label, *args, **kwargs)
        self.main_window = parent
        layout = QtWidgets.QGridLayout()
        self.setLayout(layout)

        self.fig, self.axes = subplots()
        self.canvas = FigureCanvas(self.fig)

        layout.addWidget(self.canvas, 0, 0, 1, 1)

        self.axes.axis("equal")

    def update_widget(self):
        """Plot the machine"""
        if self.main_window.DesignWidget.machine is not None:
            self.axes.clear()
            # new method to be compatible with pyleecan's plot-methods
            setattr(self.fig, "show", self.canvas.draw)
            plot_obj = self.main_window.DesignWidget.machine
            plot_obj.plot(fig=self.fig, sym=1, alpha=0, delta=0)
