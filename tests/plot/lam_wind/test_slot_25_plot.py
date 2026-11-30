# v2
# -*- coding: utf-8 -*-
from os.path import join

import matplotlib.pyplot as plt
from numpy import array, pi, zeros

from pyleecan.Classes_pydantic.machine.frame import Frame
from pyleecan.Classes_pydantic.machine.lam_slot_wind import LamSlotWind
from pyleecan.Classes_pydantic.machine.lam_squirrel_cage import LamSquirrelCage
from pyleecan.Classes_pydantic.machine.machine_dfim import MachineDFIM
from pyleecan.Classes_pydantic.machine.shaft import Shaft
from pyleecan.Classes_pydantic.slot.ventilation_circ import VentilationCirc
from pyleecan.Classes_pydantic.slot.ventilation_polar import VentilationPolar
from pyleecan.Classes_pydantic.slot.ventilation_trap import VentilationTrap
from pyleecan.Classes_pydantic.machine.winding import Winding
from pyleecan.Classes_pydantic.machine.winding_ud import WindingUD
from pyleecan.Classes_pydantic.material.mat_magnetics import MatMagnetics
from pyleecan.Classes_pydantic.slot.slot_w25 import SlotW25

from Tests.New._test_paths import save_plot_path as save_path
from Tests.New.Plot.LamWind import wind_mat

import pytest

"""pytest for Lamination with winding plot"""


class Test_Slot_25_plot(object):
    def test_Lam_Wind_25_wind_22(self):
        """Test machine plot with Slot 25 and winding rad=2, tan=2"""
        print("\nTest plot Slot 25")
        plt.close("all")
        test_obj = MachineDFIM()
        test_obj.rotor = LamSlotWind(
            Rint=0,
            Rext=0.5,
            is_internal=True,
            is_stator=False,
            L1=0.9,
            Nrvd=1,
            Wrvd=0.1,
        )
        test_obj.rotor.slot = SlotW25(Zs=6, W4=150e-3, W3=75e-3, H1=30e-3, H2=150e-3)
        test_obj.rotor.winding = WindingUD(wind_mat=wind_mat, qs=4, p=4, Lewout=100e-3)
        test_obj.rotor.mat_type.mag = MatMagnetics(Wlam=0.5e-3)
        test_obj.shaft = Shaft(Drsh=test_obj.rotor.Rint * 2, Lshaft=1)

        test_obj.stator = LamSlotWind(
            Rint=0.51,
            Rext=0.8,
            is_internal=False,
            is_stator=True,
            L1=0.9,
            Nrvd=1,
            Wrvd=0.1,
        )
        test_obj.stator.slot = SlotW25(Zs=18, W4=150e-3, W3=75e-3, H1=30e-3, H2=150e-3)
        test_obj.stator.winding = Winding(qs=3, p=3, Nlayer=2, coil_pitch=2)
        test_obj.stator.mat_type.mag = MatMagnetics(Wlam=0.5e-3)
        test_obj.stator.winding.Lewout = 100e-3
        test_obj.frame = Frame(Rint=0.8, Rext=0.8, Lfra=1)

        test_obj.plot(is_show_fig=False)
        fig = plt.gcf()
        fig.savefig(join(save_path, "test_Lam_Wind_s25_1-Machine.png"))
        # Rotor + Stator + 0 for frame + 0 for shaft
        assert len(fig.axes[0].patches) == 63

        test_obj.rotor.plot(is_show_fig=False, machine=test_obj)
        fig = plt.gcf()
        fig.savefig(join(save_path, "test_Lam_Wind_s25_2-Rotor.png"))
        # 1 for lam + 6*4 for wind
        assert len(fig.axes[0].patches) == 25

        test_obj.stator.plot(is_show_fig=False, machine=test_obj)
        fig = plt.gcf()
        fig.savefig(join(save_path, "test_Lam_Wind_s25_3-Stator.png"))
        # 2 for lam + 18*2 for wind
        assert len(fig.axes[0].patches) == 38

        tooth = test_obj.rotor.slot.get_surface_tooth(lam=test_obj.rotor)
        tooth.plot(color="r", is_show_fig=False)
        fig = plt.gcf()
        fig.savefig(join(save_path, "test_Lam_Wind_s25_Tooth_in.png"))

        tooth = test_obj.stator.slot.get_surface_tooth(lam=test_obj.stator)
        tooth.plot(color="r", is_show_fig=False)
        fig = plt.gcf()
        fig.savefig(join(save_path, "test_Lam_Wind_s25_Tooth_out.png"))


if __name__ == "__main__":
    a = Test_Slot_25_plot()
    a.test_Lam_Wind_25_wind_22()
    print("Done")
