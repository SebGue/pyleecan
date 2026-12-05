"""Legend of the phases of a winding: the color of each phase, with the motif of each coil direction."""

from __future__ import annotations

from typing import TYPE_CHECKING

from pyleecan._core.lazy_modules import mpl_patches

if TYPE_CHECKING:
    from collections.abc import Sequence

    from matplotlib.patches import Patch


def phase_legend(
    phase_names: Sequence[str],
    colors: Sequence,
    hatches: dict[str, str] | None = None,
    edgecolor: str = "k",
) -> tuple[list[Patch], list[str]]:
    """Patches and labels of the legend of the phases.

    Parameters
    ----------
    phase_names : list of str
        Name of each phase ("Stator Phase A"...)
    colors : list
        Colors of the phases (used in turn when there are more phases)
    hatches : dict or None
        Motif of each coil direction ({"+": "++", "-": ".."}): an entry by phase and direction
        ("Stator Phase A +"); None: an entry by phase, its color only
    edgecolor : str
        Color of the edges and of the motifs, as in the plot

    Returns
    -------
    patches : list of Patch
        Patches of the legend
    labels : list of str
        Labels of the legend
    """
    patches, labels = [], []
    for index, name in enumerate(phase_names):
        color = colors[index % len(colors)]
        if not hatches:
            patches.append(mpl_patches.Patch(facecolor=color, edgecolor=edgecolor))
            labels.append(name)
            continue
        for sign, hatch in hatches.items():
            patches.append(
                mpl_patches.Patch(facecolor=color, edgecolor=edgecolor, hatch=hatch)
            )
            labels.append(f"{name} {sign}")
    return patches, labels
