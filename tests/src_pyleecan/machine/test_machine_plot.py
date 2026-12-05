"""Plot of a machine (Machine.plot)."""

import logging

import matplotlib.pyplot as plt
import pytest

from pyleecan import load_machine


@pytest.mark.parametrize("name", ["Toyota_Prius", "SCIM_006"])
def test_plot_limits_kept(name, caplog):
    """Equal aspect with fixed limits: the box adapts, no limit ignored by matplotlib."""
    machine = load_machine(name)
    with caplog.at_level(logging.WARNING, logger="matplotlib"):
        fig, ax = machine.plot(is_show_fig=False)
        xlim, ylim = ax.get_xlim(), ax.get_ylim()
        fig.canvas.draw()
    assert not [record for record in caplog.records if "Ignoring fixed" in record.message]
    assert (ax.get_xlim(), ax.get_ylim()) == (xlim, ylim)
    assert ax.get_aspect() == 1
    plt.close(fig)
