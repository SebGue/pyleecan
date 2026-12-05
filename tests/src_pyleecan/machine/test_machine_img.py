from os.path import join

import pytest

from pyleecan._core.io.load import library_path, load
from pyleecan.scidatatool.plot.figure import init_fig

mach_test = list()
mach_test.append(
    {"json_path": library_path("machine", "Railway_Traction"), "machine_name": "SCIM"}
)
mach_test.append(
    {"json_path": library_path("machine", "Toyota_Prius"), "machine_name": "IPMSM"}
)
mach_test.append(
    {"json_path": library_path("machine", "SynRM_001"), "machine_name": "SynRM"}
)
mach_test.append(
    {"json_path": library_path("machine", "Benchmark"), "machine_name": "SPMSM"}
)
mach_test.append(
    {"json_path": library_path("machine", "LSPM_001"), "machine_name": "LSPM"}
)


class Test_machine_img(object):
    @pytest.mark.parametrize("test_dict", mach_test)
    def test_machine(self, test_dict, tmp_path):
        """Machine Illustration images (first page of the GUI)."""
        file_name = "machine_" + test_dict["machine_name"] + ".png"
        save_path = join(tmp_path, file_name)
        # Save schematics
        test_obj = load(test_dict["json_path"])
        fig, ax, _, _ = init_fig(shape="square")
        test_obj.plot(
            fig=fig,
            ax=ax,
            save_path=None,
            is_show_fig=False,
        )
        # Clean axes
        ax.set_title("")
        W = test_obj.stator.Rext * 1.05
        ax.set_xlim(-W, W)
        ax.set_ylim(-W, W)
        ax.get_legend().remove()
        ax.set_axis_off()
        # Save
        fig.savefig(save_path)
