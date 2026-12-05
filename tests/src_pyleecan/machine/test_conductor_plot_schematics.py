from os.path import join

import pytest

from pyleecan.machine.cond_type11 import CondType11
from pyleecan.machine.cond_type12 import CondType12

cond_test = list()
cond_test.append(
    {
        "test_obj": CondType11(),
    }
)
cond_test.append(
    {
        "test_obj": CondType12(),
    }
)


class Test_cond_schematics(object):
    @pytest.mark.parametrize("test_dict", cond_test)
    def test_cond(self, test_dict, tmp_path):
        """Conductor Schematics."""
        file_name = type(test_dict["test_obj"]).__name__ + ".png"
        file_path = join(tmp_path, file_name)
        # Plot / Save schematics
        test_obj = test_dict["test_obj"]
        test_obj.plot_schematics(
            is_default=True,
            is_add_schematics=True,
            is_add_main_line=True,
            save_path=file_path,
            is_show_fig=False,
        )
        file_name_single = type(test_dict["test_obj"]).__name__ + "_single.png"
        file_path_single = join(tmp_path, file_name_single)
        test_obj.plot_schematics(
            is_default=True,
            is_add_schematics=True,
            is_add_main_line=True,
            save_path=file_path_single,
            is_show_fig=False,
            is_single=True,
        )
