"""Step 6 review of output: bugs found by ty."""

from sys import getsizeof

import matplotlib.pyplot as plt
import numpy as np
import pytest

from pyleecan._core.memory import size_of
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
    with pytest.raises(TypeError, match="solver"):
        xoutput.plot_pareto("P", "T")


def test_print_memory(xoutput, capsys):
    """Infinite recursion before in a daughter class."""
    from pyleecan.output.lut_dq import LUTdq

    LUTdq(simu=Simu1()).print_memory()
    assert "Total XOutput size" in capsys.readouterr().out
    xoutput.print_memory(detail_level=4)
    text = capsys.readouterr().out
    assert "elec.N0" not in text and "elec.OP: " in text
    assert "model_" not in text and "__" not in text


def test_size():
    """With the fields and their items."""
    empty = OutLossModel(coeff_dict={})
    full = OutLossModel(loss_density=np.ones((100, 1000)), coeff_dict={})
    assert getsizeof(full) - getsizeof(empty) > 100 * 1000 * 8 - 200
    view = np.ones((100, 1000))[:, :500]
    assert size_of(view) >= view.nbytes
    out = Output(simu=Simu1())
    assert getsizeof(out) > getsizeof(out.simu) > 1000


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


def test_failed_simulation_output():
    """A simulation which failed (stop_if_error=False) has no output: the error says so."""
    xoutput = XOutput(output_list=[Output(), None])
    assert xoutput.get_output(0) is xoutput.output_list[0]
    with pytest.raises(ValueError, match="simulation 1 failed"):
        xoutput.get_output(1)
    xoutput.print_memory(detail_level=3, is_print=False)  # Skips the failed one


def test_loss_without_density():
    """Losses are combined with their densities."""
    with pytest.raises(ValueError, match="a loss density is missing"):
        OutLossModel(name="a", loss_density=np.ones(2)) + OutLossModel(name="b")
    total = OutLossModel(name="a", group="g", loss_density=np.ones(2)) + OutLossModel(
        name="b", group="h", loss_density=np.ones(2)
    )
    assert total.name == "a + b" and total.group == "g + h"
    assert np.array_equal(total.loss_density, 2 * np.ones(2))


def test_loss_scalar_without_felec():
    with pytest.raises(ValueError, match="needs felec"):
        OutLossModel(coeff_dict={"1": 2.0}).get_loss_scalar()


def test_mag_meshsolution_not_stored():
    """OutMag.get_meshsolution without mesh solution: what to run."""
    from pyleecan._core.errors import FieldMissingError

    with pytest.raises(FieldMissingError, match="is_get_meshsolution=True"):
        Output().mag.get_meshsolution()
