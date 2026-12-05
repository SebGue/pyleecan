# -*- coding: utf-8 -*-

from os.path import join

import matplotlib.pyplot as plt

from pyleecan.machine.lam_slot_wind import LamSlotWind
from pyleecan.machine.winding_ud import WindingUD
from pyleecan.slot.slot_w15 import SlotW15

from tests.data.windings import wind_mat


"""pytesy for Lamination with winding plot"""


class Test_Slot_15_plot(object):
    def test_Lam_Wind_15_wind_22(self, tmp_path):
        """Test machine plot with Slot 15 and winding rad=2, tan=2."""
        print("\nTest plot Slot 15 rad=2, tan=2")
        plt.close("all")
        test_obj = LamSlotWind(
            Rint=92.5e-3,
            Rext=0.2,
            is_internal=False,
            is_stator=True,
            L1=0.95,
            Nrvd=1,
            Wrvd=0.05,
        )
        test_obj.slot = SlotW15(
            Zs=6, W0=10e-3, W3=30e-3, H0=5e-3, H1=20e-3, H2=50e-3, R1=15e-3, R2=10e-3
        )
        test_obj.winding = WindingUD(wind_mat=wind_mat, qs=4, p=4, Lewout=60e-3)

        test_obj.plot(is_show_fig=False)
        fig = plt.gcf()
        fig.savefig(join(tmp_path, "test_Lam_Wind_s15.png"))
        # 2 for lam + 6*4 for wind
        assert len(fig.axes[0].patches) == 26

        tooth = test_obj.slot.get_surface_tooth(lam=test_obj)
        tooth.plot(color="r", is_show_fig=False)
        fig = plt.gcf()
        fig.savefig(join(tmp_path, "test_Lam_Wind_s15_Tooth_out.png"))
