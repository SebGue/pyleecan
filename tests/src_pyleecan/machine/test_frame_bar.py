# -*- coding: utf-8 -*-

from os.path import join

import pytest

from pyleecan import load_machine, load_material
from pyleecan.machine.frame_bar import FrameBar

# Add FrameBar to machine template
machine = load_machine("Toyota_Prius")
frame_mat = load_material("Steel1")
frame = FrameBar(
    Nbar=9, wbar=0.01, Lfra=0.12, Rint=0.140, Rext=0.145, mat_type=frame_mat
)
machine.frame = frame

# # For AlmostEqual
DELTA = 1e-4


def test_comp_height_gap():
    """Test computation of gap height of FrameBar."""
    gap_height = frame.comp_height_gap(machine=machine) * 1000
    assert gap_height == pytest.approx(5.38)


def test_comp_surface_bar():
    """Test computation of bar surface area of FrameBar."""
    bar_area = frame.comp_surface_bar(machine=machine) * 1e6
    assert bar_area == pytest.approx(493.989, rel=DELTA)


def test_comp_surface_gap():
    """Test computation of gap surface area of FrameBar."""
    gap_area = frame.comp_surface_gap(machine=machine) * 1e6
    assert gap_area == pytest.approx(3982.7805, rel=DELTA)


def test_comp_surface():
    """Test computation of total frame surface area of FrameBar."""
    frame_area = frame.comp_surface(machine=machine) * 1e6
    assert frame_area == pytest.approx(4970.7585, rel=DELTA)


def test_build_geometry(tmp_path):
    """Test creation of geometry of of FrameBar."""
    machine.plot(is_show_fig=False, save_path=join(tmp_path, "test_FrameBar.png"))
