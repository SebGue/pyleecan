# -*- coding: utf-8 -*-
from os.path import join

import matplotlib.pyplot as plt

from pyleecan._core.io.load import load
from pyleecan.definitions import DATA_DIR


class Test_get_polar_eq(object):
    """unittest to convert machine to polar and plot them"""

    def test_get_polar_eq_SCIM(self, tmp_path):
        """Test that you can create polar equivalent of SCIM machine"""
        SCIM_001 = load(join(DATA_DIR, "machine", "Railway_Traction.json"))
        polar_eq = SCIM_001.get_polar_eq()

        plt.close("all")
        SCIM_001.plot(comp_machine=polar_eq, is_show_fig=False)

        fig = plt.gcf()
        fig.savefig(join(tmp_path, "test_get_polar_eq_SCIM_001.png"))
        # 8 Vent + 1 shaft + (2 stator + 2 rotor + 36 slot *2 layers + 28 slot * 1 layer+ 1 SCR)*2
        assert len(fig.axes[0].patches) == 219
