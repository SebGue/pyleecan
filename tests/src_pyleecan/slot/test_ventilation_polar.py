# -*- coding: utf-8 -*-

import pytest
from numpy import pi

from pyleecan._core.errors import PolarArcBuildGeometryError
from pyleecan.machine.lamination import Lamination
from pyleecan.slot.hole import Hole
from pyleecan.slot.ventilation_polar import VentilationPolar

"""unittest for VentilationPolar"""


class Test_VentilationPolar(object):
    @pytest.fixture
    def lam(self):
        """Run at the begining of every test to setup the VentilationPolar."""
        test_obj = VentilationPolar(Zh=8, H0=0.08, D0=0.01, W1=pi / 8, Alpha0=pi / 8)
        return Lamination(is_stator=True, axial_vent=[test_obj])

    @pytest.fixture
    def vent(self, lam):
        return lam.axial_vent[0]

    def test_build_geometry_errors(self, vent, lam):
        """Test that build_geometry can raise some errors."""
        with pytest.raises(PolarArcBuildGeometryError):
            vent.build_geometry(alpha="dz", lam=lam)
        with pytest.raises(PolarArcBuildGeometryError):
            vent.build_geometry(alpha=1, delta="dz", lam=lam)

    def test_comp_surface(self, vent, lam):
        """Check that the computation of the surface is correct."""
        # Check that the analytical method returns the same result as the numerical one
        a = vent.comp_surface(lam=lam)
        b = Hole.comp_surface(vent, lam=lam)
        msg = "Return " + str(a) + " expected " + str(b)
        assert abs((a - b) / a - 0) < 1e-4, msg

    def test_get_center(self, vent, lam):
        """One center per duct, in the middle of its surface (v1 gave Zh times the same wrong point)."""
        from numpy import abs as np_abs
        from numpy import angle

        centers = vent.get_center()
        assert len(centers) == 8
        for ii, center in enumerate(centers):
            assert np_abs(center) == pytest.approx(0.08 + 0.01 / 2)
            assert angle(center) % (2 * pi) == pytest.approx((pi / 8 + ii * 2 * pi / 8) % (2 * pi))
        # The first duct of build_geometry (the others are its rotations)
        (surface,) = vent.build_geometry(lam=lam)
        assert centers[0] == pytest.approx(surface.point_ref)
