# v2
# -*- coding: utf-8 -*-

from os.path import join
import pytest
from numpy import pi

from pyleecan.Classes_pydantic.machine.lamination import Lamination
from pyleecan.Classes_pydantic.slot.ventilation_polar import VentilationPolar
from pyleecan.classes_common.errors import PolarArcBuildGeometryError
from pyleecan.Classes_pydantic.slot.hole import Hole

"""unittest for VentilationPolar"""


class Test_VentilationPolar(object):
    @pytest.fixture
    def lam(self):
        """Run at the begining of every test to setup the VentilationPolar"""
        test_obj = VentilationPolar(Zh=8, H0=0.08, D0=0.01, W1=pi / 8, Alpha0=pi / 8)
        return Lamination(is_stator=True, axial_vent=[test_obj])

    @pytest.fixture
    def vent(self, lam):
        return lam.axial_vent[0]

    def test_build_geometry_errors(self, vent, lam):
        """Test that build_geometry can raise some errors"""
        with pytest.raises(PolarArcBuildGeometryError) as context:
            vent.build_geometry(alpha="dz", lam=lam)
        with pytest.raises(PolarArcBuildGeometryError) as context:
            vent.build_geometry(alpha=1, delta="dz", lam=lam)

    def test_comp_surface(self, vent, lam):
        """Check that the computation of the surface is correct"""
        # Check that the analytical method returns the same result as the numerical one
        a = vent.comp_surface(lam=lam)
        b = Hole.comp_surface(vent, lam=lam)
        msg = "Return " + str(a) + " expected " + str(b)
        assert abs((a - b) / a - 0) < 1e-4, msg
