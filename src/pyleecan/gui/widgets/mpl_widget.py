"""Matplotlib figure with its toolbar."""

from PySide6.QtCore import Qt
from PySide6.QtWidgets import QHBoxLayout, QSizePolicy, QVBoxLayout, QWidget

from pyleecan.gui.widgets.mpl_canvas import MPLCanvas

from matplotlib.backends.backend_qtagg import NavigationToolbar2QT

"""
class NavigationToolbar(NavigationToolbar2QT):
    # only display the buttons we need
    toolitems = [t for t in NavigationToolbar2QT.toolitems if
                 t[0] in ('Home', 'Pan', 'Zoom', 'Save', None)]
"""


class MPLWidget(QWidget):
    """Matplotlib figure with its toolbar."""

    def __init__(self, *args, is_toolbar=True, is_horizontal=True, **kwargs):
        QWidget.__init__(self, *args, **kwargs)
        self.setupUi(is_toolbar=is_toolbar, is_horizontal=is_horizontal)

    def draw(self):
        """Draw the canvas."""
        self.canvas.draw()

    def get_figure(self):
        """Figure of the canvas."""
        fig = self.canvas.fig
        return fig

    def setupUi(self, is_toolbar=True, is_horizontal=False):
        """Setup of the canvas and of its toolbar."""
        # toolbar; only use 'vertical' with coordinates 'False' due to size issue
        coords = False
        orient = Qt.Orientation.Vertical
        if is_horizontal:
            coords = True
            orient = Qt.Orientation.Horizontal

        # === Widgets ===
        self.canvas = MPLCanvas()
        self.canvas.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Expanding)

        self.toolbar = NavigationToolbar2QT(self.canvas, self, coordinates=coords)
        self.toolbar.setOrientation(orient)

        # === Layout ===
        if is_horizontal:  # the layout is opposite to the toolbar orientation
            self.mainLayout = QVBoxLayout()
        else:
            self.mainLayout = QHBoxLayout()

        if is_toolbar:
            self.mainLayout.addWidget(self.toolbar)
        self.mainLayout.addWidget(self.canvas)
        self.setLayout(self.mainLayout)
