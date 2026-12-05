"""Icon of the windows of the plots."""

import matplotlib.pyplot as plt
from PySide6.QtCore import QSize
from PySide6.QtGui import QIcon

from pyleecan.gui.resources import pixmap_dict


def set_plot_gui_icon():
    """Add the software icon on the current plot."""
    thismanager = plt.get_current_fig_manager()
    if hasattr(thismanager, "window"):  # Not the case without GUI (Agg)
        icon = QIcon()
        icon.addFile(pixmap_dict["soft_icon"], QSize(), QIcon.Mode.Normal, QIcon.State.Off)
        getattr(thismanager, "window").setWindowIcon(icon)
