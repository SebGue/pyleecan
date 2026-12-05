# -*- coding: utf-8 -*-

from os.path import join

import matplotlib.pyplot as plt
from numpy import pi

from pyleecan.geometry.segment import Segment
from pyleecan.geometry.surf_line import SurfLine
from pyleecan.machine.lamination import Lamination
from pyleecan.machine.utils.labels import HOLEV_LAB
from pyleecan.slot.hole_ud import HoleUD
from pyleecan.slot.ventilation_circ import VentilationCirc


def test_HoleUD_vent_plot(tmp_path):
    plt.close("all")

    test_obj = Lamination(is_internal=True, Rint=0.1, Rext=0.2, is_stator=False, L1=0.7)
    # Square Vent as HoleUD align on Ox axis
    vent = HoleUD(Zh=8)
    line_list = list()
    W = 0.01
    C = 0.15
    line_list.append(Segment(begin=C - W - 1j * W, end=C + W - 1j * W))
    line_list.append(Segment(begin=C + W - 1j * W, end=C + W + 1j * W))
    line_list.append(Segment(begin=C + W + 1j * W, end=C - W + 1j * W))
    line_list.append(Segment(begin=C - W + 1j * W, end=C - W - 1j * W))
    vent.surf_list = [SurfLine(line_list=line_list, label=HOLEV_LAB)]
    # Circular Vent on "tooth" axis
    vent2 = VentilationCirc(Zh=8, H0=0.15, D0=0.02, Alpha0=pi / 8)

    test_obj.axial_vent = [vent, vent2]
    test_obj.plot(is_show_fig=False, save_path=join(tmp_path, "Vent_nosym.png"))
    test_obj.plot(is_show_fig=False, sym=2, save_path=join(tmp_path, "Vent_sym2.png"))
    test_obj.plot(is_show_fig=False, sym=4, save_path=join(tmp_path, "Vent_sym4.png"))
