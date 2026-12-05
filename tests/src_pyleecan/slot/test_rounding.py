"""Geometries on a limit: same result whatever the rounding (found on Linux)."""

from math import isfinite

import numpy as np
import pytest

from pyleecan.machine.lam_hole import LamHole
from pyleecan.machine.lam_slot import LamSlot
from pyleecan.slot.hole_m50 import HoleM50
from pyleecan.slot.slot_w16 import SlotW16


@pytest.mark.parametrize("Rext", np.linspace(0.1, 0.3, 60))
def test_slot_w16(Rext):
    """Fillet tangent to the circle of the isthmus."""
    lam = LamSlot(is_internal=True, Rext=Rext)
    R1 = 5e-3
    lam.slot = SlotW16(Zs=24, W0=0.1, W3=10e-3, H0=5e-3, H2=30e-3, R1=R1)
    Z = lam.slot._comp_point_coordinate(lam=lam)
    assert abs(Z["Z3"]) == pytest.approx(Rext - 5e-3, abs=1e-12)
    assert isfinite(lam.slot.comp_surface(lam=lam))


@pytest.mark.parametrize("Rext", np.linspace(0.0802, 0.0806, 60))
def test_hole_m50_without_H4(Rext):
    """Same radius for Z1 and Z11."""
    lam = LamHole(Rint=0.03, Rext=Rext, is_internal=True, is_stator=False)
    lam.hole = [
        HoleM50(
            Zh=8,
            W0=50e-3,
            W1=2e-3,
            W2=1e-3,
            W3=1e-3,
            W4=20.6e-3,
            H0=17.3e-3,
            H1=1.25e-3,
            H2=0.5e-3,
            H3=6.8e-3,
            H4=0,
        )
    ]
    lam.hole[0].check(lam=lam)
