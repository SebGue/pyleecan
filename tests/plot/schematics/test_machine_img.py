import pytest
from pyleecan._core.io.load import load

from pyleecan.definitions import DATA_DIR
from os.path import join
from pyleecan.scidatatool.plot.figure import init_fig


MACH_PATH = join(DATA_DIR, "machine")
mach_test = list()
mach_test.append(
    {"json_path": join(MACH_PATH, "Railway_Traction.json"), "machine_name": "SCIM"}
)
mach_test.append(
    {"json_path": join(MACH_PATH, "Toyota_Prius.json"), "machine_name": "IPMSM"}
)
mach_test.append(
    {"json_path": join(MACH_PATH, "SynRM_001.json"), "machine_name": "SynRM"}
)
mach_test.append(
    {"json_path": join(MACH_PATH, "Benchmark.json"), "machine_name": "SPMSM"}
)
mach_test.append(
    {"json_path": join(MACH_PATH, "LSPM_001.json"), "machine_name": "LSPM"}
)


class Test_machine_img(object):
    @pytest.mark.parametrize("test_dict", mach_test)
    def test_machine(self, test_dict, tmp_path):
        """Machine Illustration images (first page of the GUI)"""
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
