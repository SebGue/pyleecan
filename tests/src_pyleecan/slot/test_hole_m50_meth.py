# -*- coding: utf-8 -*-

import pytest

from pyleecan._core.incomplete import incomplete_allowed
from pyleecan.slot.hole_m50 import HoleM50
from pyleecan.machine.lam_hole import LamHole
from pyleecan.geometry.surf_line import SurfLine
from pyleecan.machine.magnet import Magnet
from pyleecan._core.errors import S50_NoneError, S50_W01CheckError, S50_H23CheckError, S50_H01CheckError, S50_W5CheckError, S50_W3CheckError, S50_SpCheckError

# For AlmostEqual
DELTA = 1e-4


class Test_HoleM50_meth(object):
    """Pytest for HoleM50 methods."""

    def test_comp_alpha(self):
        """Check that the computation of the alpha is correct."""
        test_obj = LamHole(is_internal=True, Rext=0.075)
        test_obj.hole = list()
        test_obj.hole.append(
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
            )
        )
        result = test_obj.hole[0].comp_alpha(lam=test_obj)

        a = result
        b = 0.45304022
        assert abs((a - b) / a - 0) < DELTA

    def test_comp_magnet_surface(self):
        """Check that the computation of the magnet surface."""
        test_obj = LamHole(is_internal=True, Rext=0.075)
        test_obj.hole = list()
        test_obj.hole.append(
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
            )
        )
        result = test_obj.hole[0].comp_surface_magnets(lam=test_obj)

        a = result
        b = 1.4008e-4 * 2
        assert abs((a - b) / a - 0) < DELTA

    def test_comp_surface(self):
        """Check that the computation of the slot surface is correct."""
        test_obj = LamHole(is_internal=True, Rext=0.075)
        test_obj.hole = list()
        test_obj.hole.append(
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
            )
        )
        result = test_obj.hole[0].comp_surface(lam=test_obj)
        a = result
        b = 3.7803e-04
        assert abs((a - b) / a - 0) < DELTA

    def test_comp_W5(self):
        """Check that the computation of W5 is correct."""
        test_obj = LamHole(is_internal=True, Rext=0.075)
        test_obj.hole = list()
        test_obj.hole.append(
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
            )
        )
        result = test_obj.hole[0].comp_W5(lam=test_obj)

        a = result
        b = 5.09275e-3
        assert abs((a - b) / a - 0) < DELTA

    def test_build_geometry_two_hole_no_mag(self):
        """Check that curve_list is correct (two holes no magnet)."""
        test_obj = LamHole(is_internal=True, is_stator=False, Rext=0.075)
        test_obj.hole = list()
        test_obj.hole.append(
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
                H4=1e-3,
                magnet_0=None,
                magnet_1=None,
            )
        )
        result = test_obj.hole[0].build_geometry(lam=test_obj)

        assert len(result) == 2
        for surf in result:
            assert type(surf) is SurfLine

        assert result[0].label == "Rotor_HoleVoid_R0-T0-S0"
        assert len(result[0].line_list) == 11

        assert result[1].label == "Rotor_HoleVoid_R0-T1-S0"
        assert len(result[1].line_list) == 11

    def test_build_geometry_one_hole_no_mag(self):
        """Check that curve_list is correct (one hole no mag)."""
        test_obj = LamHole(is_internal=True, Rext=0.075)
        test_obj.hole = list()
        test_obj.hole.append(
            HoleM50(
                Zh=8,
                W0=52e-3,
                W1=0,
                W2=1e-3,
                W3=1e-3,
                W4=20.6e-3,
                H0=17.3e-3,
                H1=1.25e-3,
                H2=0.5e-3,
                H3=6.8e-3,
                H4=0,
                magnet_0=None,
                magnet_1=None,
            )
        )

        result = test_obj.hole[0].build_geometry(lam=test_obj)
        assert len(result) == 1
        for surf in result:
            assert type(surf) is SurfLine

        assert result[0].label == "Stator_HoleVoid_R0-T0-S0"
        assert len(result[0].line_list) == 16

    def test_build_geometry_one_hole_with_magnet(self):
        """Check that curve_list is correct (one hole)."""
        test_obj = LamHole(is_internal=True, is_stator=True, Rext=0.075)
        test_obj.hole = list()
        test_obj.hole.append(
            HoleM50(
                Zh=8,
                W0=52e-3,
                W1=0,
                W2=1e-3,
                W3=1e-3,
                W4=20.6e-3,
                H0=17.3e-3,
                H1=1.25e-3,
                H2=0.5e-3,
                H3=6.8e-3,
                H4=0,
                magnet_0=Magnet(),
            )
        )

        result = test_obj.hole[0].build_geometry(lam=test_obj)
        assert len(result) == 5
        for surf in result:
            assert type(surf) is SurfLine

        assert result[0].label == "Stator_HoleVoid_R0-T0-S0"
        assert len(result[0].line_list) == 5

        assert result[1].label == "Stator_HoleMag_R0-T0-S0"
        assert len(result[1].line_list) == 6

        assert result[2].label == "Stator_HoleVoid_R0-T1-S0"
        assert len(result[2].line_list) == 6

        assert result[3].label == "Stator_HoleMag_R0-T1-S0"
        assert len(result[3].line_list) == 6

        assert result[4].label == "Stator_HoleVoid_R0-T2-S0"
        assert len(result[4].line_list) == 5

    def test_build_geometry_two_hole_with_magnet(self):
        """Check that curve_list is correct (one hole)."""
        test_obj = LamHole(is_internal=True, is_stator=False, Rext=0.075)
        test_obj.hole = list()
        test_obj.hole.append(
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
                H4=1e-3,
                magnet_0=Magnet(),
            )
        )
        result = test_obj.hole[0].build_geometry(lam=test_obj)
        assert len(result) == 6
        for surf in result:
            assert type(surf) is SurfLine

        assert result[0].label == "Rotor_HoleVoid_R0-T0-S0"
        assert len(result[0].line_list) == 7

        assert result[1].label == "Rotor_HoleMag_R0-T0-S0"
        assert len(result[1].line_list) == 6

        assert result[2].label == "Rotor_HoleVoid_R0-T1-S0"
        assert len(result[2].line_list) == 4

        assert result[3].label == "Rotor_HoleVoid_R0-T2-S0"
        assert len(result[3].line_list) == 4

        assert result[4].label == "Rotor_HoleMag_R0-T1-S0"
        assert len(result[4].line_list) == 6

        assert result[5].label == "Rotor_HoleVoid_R0-T3-S0"
        assert len(result[5].line_list) == 7

    def test_build_geometry_two_hole_with_magnet_is_simplified(self):
        """Check that curve_list is correct (one hole)."""
        test_obj = LamHole(is_internal=True, is_stator=False, Rext=0.075)
        test_obj.hole = list()
        test_obj.hole.append(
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
                H4=1e-3,
                magnet_0=Magnet(),
            )
        )
        result = test_obj.hole[0].build_geometry(is_simplified=True, lam=test_obj)
        assert len(result) == 6
        for surf in result:
            assert type(surf) is SurfLine

        assert result[0].label == "Rotor_HoleVoid_R0-T0-S0"
        assert len(result[0].line_list) == 7

        assert result[1].label == "Rotor_HoleMag_R0-T0-S0"
        assert len(result[1].line_list) == 2

        assert result[2].label == "Rotor_HoleVoid_R0-T1-S0"
        assert len(result[2].line_list) == 4

        assert result[3].label == "Rotor_HoleVoid_R0-T2-S0"
        assert len(result[3].line_list) == 4

        assert result[4].label == "Rotor_HoleMag_R0-T1-S0"
        assert len(result[4].line_list) == 2

        assert result[5].label == "Rotor_HoleVoid_R0-T3-S0"
        assert len(result[5].line_list) == 7

    def test_comp_radius_mid_yoke(self):
        test_obj = LamHole(is_internal=True, is_stator=False, Rext=0.325, Rint=0.032121)
        test_obj.hole.append(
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
                H4=1e-3,
            )
        )
        assert test_obj.comp_radius_mid_yoke() == 0.1661908960397621

        test_obj = LamHole(
            is_internal=False, is_stator=False, Rext=0.325, Rint=0.032121
        )
        test_obj.hole.append(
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
                H4=1e-3,
            )
        )
        # Hole is defined on Rext, so mid yoke is around Rext, Rext H1
        assert test_obj.comp_radius_mid_yoke() == 0.324375

    def test_comp_surface_magnet_id(self):
        """Check that id is 0."""
        hole = HoleM50(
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
        )
        assert hole.comp_surface_magnet_id(3, lam=LamHole(Rint=0.01, Rext=0.1, hole=[hole])) == 0

    @incomplete_allowed()
    def test_check(self):
        """Check that the check method can detect incorrect definitions."""
        # Prius config
        lam = LamHole(is_internal=True, Rext=80.2e-3, Rint=55.32e-3)
        lam.hole = list()
        lam.hole.append(
            HoleM50(
                Zh=8,
                W0=42e-3,
                W1=0e-3,
                W2=0e-3,
                W3=14e-3,
                W4=18.9e-3,
                H0=10.96e-3,
                H1=1.5e-3,
                H2=1e-3,
                H3=6.5e-3,
                H4=0,
            )
        )

        # Hole is correctly defined by default
        lam.hole[0].check(lam=lam)
        # Check all None parameters
        with pytest.raises(S50_NoneError) as context:
            test_obj = lam.model_copy(deep=True)
            test_obj.hole[0].W0 = None
            test_obj.hole[0].check(lam=test_obj)
        with pytest.raises(S50_NoneError) as context:
            test_obj = lam.model_copy(deep=True)
            test_obj.hole[0].W1 = None
            test_obj.hole[0].check(lam=test_obj)
        with pytest.raises(S50_NoneError) as context:
            test_obj = lam.model_copy(deep=True)
            test_obj.hole[0].W2 = None
            test_obj.hole[0].check(lam=test_obj)
        with pytest.raises(S50_NoneError) as context:
            test_obj = lam.model_copy(deep=True)
            test_obj.hole[0].W3 = None
            test_obj.hole[0].check(lam=test_obj)
        with pytest.raises(S50_NoneError) as context:
            test_obj = lam.model_copy(deep=True)
            test_obj.hole[0].W4 = None
            test_obj.hole[0].check(lam=test_obj)
        with pytest.raises(S50_NoneError) as context:
            test_obj = lam.model_copy(deep=True)
            test_obj.hole[0].H0 = None
            test_obj.hole[0].check(lam=test_obj)
        with pytest.raises(S50_NoneError) as context:
            test_obj = lam.model_copy(deep=True)
            test_obj.hole[0].H1 = None
            test_obj.hole[0].check(lam=test_obj)
        with pytest.raises(S50_NoneError) as context:
            test_obj = lam.model_copy(deep=True)
            test_obj.hole[0].H2 = None
            test_obj.hole[0].check(lam=test_obj)
        with pytest.raises(S50_NoneError) as context:
            test_obj = lam.model_copy(deep=True)
            test_obj.hole[0].H3 = None
            test_obj.hole[0].check(lam=test_obj)
        with pytest.raises(S50_NoneError) as context:
            test_obj = lam.model_copy(deep=True)
            test_obj.hole[0].H4 = None
            test_obj.hole[0].check(lam=test_obj)
        # Wrong definition
        with pytest.raises(S50_W01CheckError) as context:
            test_obj = lam.model_copy(deep=True)
            test_obj.hole[0].W0 = test_obj.hole[0].W1 * 0.8
            test_obj.hole[0].check(lam=test_obj)
        with pytest.raises(S50_H23CheckError) as context:
            test_obj = lam.model_copy(deep=True)
            test_obj.hole[0].H3 = test_obj.hole[0].H2 * 0.8
            test_obj.hole[0].check(lam=test_obj)
        with pytest.raises(S50_H01CheckError) as context:
            test_obj = lam.model_copy(deep=True)
            test_obj.hole[0].H0 = test_obj.hole[0].H1 * 0.8
            test_obj.hole[0].check(lam=test_obj)
        with pytest.raises(S50_W3CheckError) as context:
            test_obj = lam.model_copy(deep=True)
            test_obj.hole[0].W3 = 0.1 * 1e-3
            test_obj.hole[0].check(lam=test_obj)


if __name__ == "__main__":
    a = Test_HoleM50_meth()
    a.test_check()
    print("Done")
