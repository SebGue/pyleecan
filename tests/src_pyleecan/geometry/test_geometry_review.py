"""Step 14 geometry review: default edge colors of get_patches, empty SurfLine,
missing FEMM_dict of Surface.draw_FEMM."""

import mock
import numpy as np
import pytest
from matplotlib.colors import to_rgba

from pyleecan.geometry.arc1 import Arc1
from pyleecan.geometry.arc3 import Arc3
from pyleecan.geometry.circle import Circle
from pyleecan.geometry.polar_arc import PolarArc
from pyleecan.geometry.surf_line import SurfLine
from pyleecan.geometry.surf_ring import SurfRing
from pyleecan.geometry.trapeze import Trapeze
from pyleecan.definitions import config_dict

COLOR_DICT = config_dict["PLOT"]["COLOR_DICT"]


@pytest.mark.parametrize(
    "is_edge_only, key", [(False, "PATCH_EDGE"), (True, "PATCH_EDGE_ALPHA")]
)
def test_default_edgecolor(is_edge_only, key):
    (patch,) = Circle(center=0, radius=1).get_patches(is_edge_only=is_edge_only)
    assert patch.get_edgecolor() == to_rgba(COLOR_DICT[key])


def test_dashed_edgecolor():
    (patch,) = Circle(center=0, radius=1).get_patches(edgecolor="r--")
    assert patch.get_edgecolor() == to_rgba("r")
    assert patch.get_linestyle() == "--"


def test_surf_line_without_lines_has_no_patch():
    assert SurfLine(line_list=[]).get_patches() == []


def test_draw_femm_needs_femm_dict():
    with pytest.raises(ValueError, match="FEMM_dict"):
        Circle(center=0, radius=1).draw_FEMM(femm=None)


def test_surf_ring():
    ring = SurfRing(out_surf=Circle(radius=2), in_surf=Circle(radius=1))
    # Middle of the first half of each circle
    assert ring.comp_point_ref(is_set=True) == pytest.approx(1.5j)
    assert ring.point_ref == pytest.approx(1.5j)
    points = ring.discretize(Npoint=3)
    assert len(points) == 16 and len(ring.discretize()) > 16
    assert {round(abs(point), 9) for point in points} == {1, 2}
    ring.rotate(np.pi)
    assert ring.point_ref == pytest.approx(-1.5j)


def test_discretize_npoint():
    trapeze = Trapeze(point_ref=5, height=1, W1=1, W2=2)
    assert len(trapeze.discretize(Npoint=2)) == 12
    polar = PolarArc(point_ref=5, height=1, angle=0.5)
    assert len(polar.discretize(2)) == 12 and len(polar.discretize()) > 12


def test_scale_without_point_ref():
    lines = [Arc3(begin=1, end=-1), Arc3(begin=-1, end=1)]
    surf = SurfLine(line_list=lines, point_ref=None)
    surf.scale(2)
    assert surf.point_ref is None and surf.line_list[0].begin == 2


@pytest.mark.parametrize(
    "surf",
    [
        PolarArc(point_ref=None, height=1, angle=0.5),
        Trapeze(point_ref=None, height=1, W1=1, W2=2),
    ],
    ids=["PolarArc", "Trapeze"],
)
def test_needs_point_ref(surf):
    for method in (surf.get_lines, surf.comp_point_ref):
        with pytest.raises(ValueError, match="needs point_ref"):
            method()


@pytest.mark.parametrize("is_trigo", [True, False])
def test_draw_femm_long_arc(is_trigo):
    """Arc above 180 deg: drawn in two halves, each one selected by its middle"""
    arc = Arc1(
        begin=1,
        end=-1j if is_trigo else 1j,
        radius=-1 if is_trigo else 1,
        is_trigo_direction=is_trigo,
    )
    angle = arc.get_angle()
    if abs(angle) < np.pi:
        arc.radius *= -1
        angle = arc.get_angle()
    assert abs(angle) == pytest.approx(3 * np.pi / 2)
    femm = mock.Mock()
    arc.draw_FEMM(femm=femm, element_size=0)
    selected = femm.handler.mi_selectarcsegment.call_args_list
    selected = {complex(*call.args) for call in selected}
    expected = [np.exp(1j * angle / 4), np.exp(3j * angle / 4)]
    assert len(selected) == 2
    for Z in expected:
        assert min(abs(Z - point) for point in selected) < 1e-9
