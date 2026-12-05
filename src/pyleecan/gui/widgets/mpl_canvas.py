"""Canvas of a matplotlib figure."""

from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg as FigureCanvas
from matplotlib.figure import Figure


class MPLCanvas(FigureCanvas):
    """Canvas of a matplotlib figure."""

    def __init__(self, parent=None, width=5, height=4, dpi=100):
        self.fig = Figure()
        self.axes = self.fig.add_subplot(111)
        super(MPLCanvas, self).__init__(self.fig)

    def refresh_fig(self):
        """Replace the figure by a new one."""
        self.fig = Figure()
        self.axes = self.fig.add_subplot(111)
