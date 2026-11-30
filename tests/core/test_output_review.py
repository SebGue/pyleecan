"""Step 6 review of output: bugs found by ty."""

import matplotlib.pyplot as plt
import numpy as np
import pytest

from pyleecan.output.out_loss_model import OutLossModel
from pyleecan.output.output import Output
from pyleecan.output.xoutput import XOutput
from pyleecan.simulation.data_keeper import DataKeeper
from pyleecan.simulation.param_explorer_set import ParamExplorerSet
from pyleecan.simulation.simu1 import Simu1


@pytest.fixture
def xoutput():
    return XOutput(
        simu=Simu1(),
        output_list=[Output(), Output()],
        paramexplorer_list=[ParamExplorerSet(name="P", symbol="P", value=[1, 2])],
        xoutput_dict={
            "T": DataKeeper(name="T", symbol="T", unit="N.m", result=[3.0, 4.0]),
            "ngen": DataKeeper(name="ngen", symbol="ngen", result=[0, 1]),
            "is_valid": DataKeeper(name="is_valid", symbol="is_valid", result=[1, 1]),
        },
    )


def test_list(xoutput):
    first, second = xoutput.output_list
    assert xoutput.get_param_simu(1) == [2]
    assert xoutput.pop(0) is first
    assert xoutput.output_list[0] is second and len(xoutput.output_list) == 1


def test_plots(xoutput):
    xoutput.plot_multi("P", "T", is_show_fig=False)
    xoutput.plot_multi("P", "T", c_symbol="T", is_show_fig=False)
    xoutput.plot_generation("P", "T")
    plt.close("all")


def test_plot_pareto_needs_solver(xoutput):
    with pytest.raises(ValueError, match="You must set solver"):
        xoutput.plot_pareto("P", "T")


def test_print_memory(xoutput, capsys):
    """Infinite recursion before in a daughter class"""
    from pyleecan.output.lut_dq import LUTdq

    LUTdq(simu=Simu1()).print_memory()
    assert "Total XOutput size" in capsys.readouterr().out


def test_loss_scalar():
    assert OutLossModel(coeff_dict=None, scalar_value=None).get_loss_scalar(1) is None
    assert OutLossModel(coeff_dict={}).get_loss_scalar(5) == 0
    assert OutLossModel(coeff_dict={"2": 3}).get_loss_scalar(2) == 12
    total = OutLossModel(
        name="a", group="a", loss_density=np.ones((1, 2)), coeff_dict={}
    )
    total = total + OutLossModel(
        name="b", group="b", loss_density=np.ones((1, 2)), coeff_dict={"1": 1}
    )
    assert total.name == "a + b" and total.loss_density.tolist() == [[2, 2]]
