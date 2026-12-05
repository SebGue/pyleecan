# -*- coding: utf-8 -*-
import pytest
from mock import MagicMock
from pyleecan.geometry.arc1 import Arc1
from pyleecan.geometry.arc2 import Arc2
from pyleecan.geometry.segment import Segment
from pyleecan.geometry.surf_line import SurfLine
from numpy import pi


class Test_SurfLine_meth(object):
    """Unittest for SurfLine methods."""

    def test_comp_length(self, monkeypatch):
        """Check that you can compute the length of the Surface."""
        line1 = Arc1(begin=1, end=1j, radius=1)
        length1 = MagicMock(return_value=1)
        monkeypatch.setattr(Arc1, "comp_length", length1)
        line2 = Arc2(begin=1, center=0, angle=pi / 2)
        length2 = MagicMock(return_value=1)
        monkeypatch.setattr(Arc2, "comp_length", length2)
        line3 = Segment(begin=1j, end=0)
        length3 = MagicMock(return_value=1)
        monkeypatch.setattr(Segment, "comp_length", length3)

        surface = SurfLine(line_list=[line1, line2, line3], label="test", point_ref=0)
        length = surface.comp_length()
        length1.assert_called_once()
        length2.assert_called_once()
        length3.assert_called_once()
        assert round(abs(abs(length - 3) - 0), 7) == 0

    def test_rotate(self):
        """Check that you can rotate the surface."""
        line1 = Arc1(begin=1, end=1j, radius=1)
        line2 = Arc2(begin=1, center=0, angle=pi / 2)
        line3 = Segment(begin=1j, end=0)
        surface = SurfLine(line_list=[line1, line2, line3], label="test", point_ref=0)
        surface.rotate(pi / 2)
        assert round(abs(abs(line1.begin - 1j) - 0), 7) == 0
        assert round(abs(abs(line1.end + 1) - 0), 7) == 0
        assert round(abs(abs(line2.begin - 1j) - 0), 7) == 0
        assert round(abs(line2.center - 0), 7) == 0
        assert round(abs(abs(line3.begin + 1) - 0), 7) == 0
        assert round(abs(line3.end - 0), 7) == 0

    def test_translate(self):
        """Check that you can rotate the surface."""
        line1 = Arc1(begin=1, end=1j, radius=1)
        line2 = Arc2(begin=1, center=0, angle=pi / 2)
        line3 = Segment(begin=1j, end=0)
        surface = SurfLine(line_list=[line1, line2, line3], label="test", point_ref=0)
        surface.translate(1j)
        assert round(abs(abs(line1.begin - 1j) - 1), 7) == 0
        assert round(abs(line1.end - 2j), 7) == 0
        assert round(abs(abs(line2.begin - 1j) - 1), 7) == 0
        assert round(abs(abs(line2.center - 1j) - 0), 7) == 0
        assert round(abs(abs(line3.begin - 2j) - 0), 7) == 0
        assert round(abs(line3.end - 1j), 7) == 0
