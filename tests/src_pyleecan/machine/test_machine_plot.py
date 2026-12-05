"""Plot of a machine (Machine.plot)."""

import logging

import matplotlib.pyplot as plt
import pytest
from matplotlib.colors import to_rgb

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


def test_plot_phase_legend():
    """An entry by phase and coil direction: the color of the phase, the motif of the direction."""
    machine = load_machine("Toyota_Prius")
    fig, ax = machine.plot(is_show_fig=False)
    legend = ax.get_legend()
    entries = {
        text.get_text(): patch
        for text, patch in zip(legend.get_texts(), legend.get_patches(), strict=True)
    }
    stator = machine.stator
    for index, phase in enumerate("ABC"):
        for sign, hatch in (("+", stator.PLUS_HATCH), ("-", stator.MINUS_HATCH)):
            patch = entries[f"Stator Phase {phase} {sign}"]
            assert patch.get_hatch() == hatch
            assert patch.get_facecolor()[:3] == pytest.approx(
                to_rgb(stator.PHASE_COLORS[index])
            )
    assert "Phase +" not in entries and "Stator Phase A" not in entries
    plt.close(fig)
