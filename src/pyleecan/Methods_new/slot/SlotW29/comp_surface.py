import numpy as np
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from ....Classes_pydantic.machine.lamination import Lamination
    from ....Classes_pydantic.machine.notch import Notch


def comp_surface(self, lam: Lamination | Notch | None = None) -> float:
    """Compute the Slot total surface (by analytical computation).
    Caution, the bottom of the Slot is an Arc

    Parameters
    ----------
    self : SlotW29
        A SlotW29 object
    lam : Lamination or Notch, optional
        Lamination (or notch) holding the slot (default: the parent)

    Returns
    -------
    S: float
        Slot total surface [m**2]

    """

    if self.wedge_type == 1:
        return (
            self.comp_surface_active(lam=lam)
            + self.comp_surface_opening(lam=lam)
            + self.comp_surface_wedge(lam=lam)
        )

    return self.comp_surface_active(lam=lam) + self.comp_surface_opening(lam=lam)
