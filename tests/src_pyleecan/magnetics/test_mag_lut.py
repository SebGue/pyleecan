"""MagLUT: magnetic results read in a look-up table computed with FEMM (Toyota Prius, 3 x 3 grid)"""

import numpy as np
import pytest

from pyleecan import load_machine
from pyleecan.errors import InputError
from pyleecan.magnetics import MagFEMM, MagLUT
from pyleecan.output import LUTdq, LUTdqGrid
from pyleecan.simulation import InputCurrent, OPdq, Simu1, VarLoadCurrent

ID = [-100.0, -50.0, 0.0]
IQ = [0.0, 100.0, 200.0]
"""Currents of the table [Arms]"""


def simulation(N0, Id, Iq, mag):
    """Simulation of the Toyota Prius at one operating point"""
    simu = Simu1(name="mag_lut", machine=load_machine("Toyota_Prius"))
    simu.input = InputCurrent(
        OP=OPdq(N0=N0, Id_ref=Id, Iq_ref=Iq), Nt_tot=16, Na_tot=1024
    )
    simu.mag = mag
    return simu


@pytest.fixture(scope="module")
def LUT():
    """Table at 1000 rpm, with the outputs of its simulations and their mesh solutions"""
    mag = MagFEMM(
        is_periodicity_a=True,
        is_periodicity_t=True,
        nb_worker=4,
        Kmesh_fineness=0.5,
        is_get_meshsolution=True,
    )
    simu = simulation(1000, 0, 0, mag)
    Id, Iq = np.meshgrid(ID, IQ, indexing="ij")
    OP = np.column_stack([np.full(Id.size, 1000.0), Id.ravel(), Iq.ravel()])
    simu.var_simu = VarLoadCurrent(is_keep_all_output=True)
    simu.var_simu.set_OP_array(
        OP, "N0", "Id", "Iq", is_update_input=True, input_index=0, simu=simu
    )
    LUT = LUTdq(simu=simu)
    LUT.simu.run(output=LUT)
    return LUT


def mag_lut(LUT, **kwargs):
    return MagLUT(
        LUT_enforced=LUT, is_periodicity_a=True, is_periodicity_t=True, **kwargs
    )


@pytest.mark.femm
def test_other_speed(LUT):
    """Results of the table at 2000 rpm: same torque, time axis divided by 2, power doubled"""
    output = simulation(2000, -50, 100, mag_lut(LUT)).run()
    ref = LUT.output_list[4]  # Id = -50, Iq = 100
    assert ref.elec.OP.get_Id_Iq() == {"Id": -50, "Iq": 100}
    assert output.mag.Tem_av == ref.mag.Tem_av
    assert output.mag.Tem_av == pytest.approx(230.7, rel=0.03)  # FEMM 5.0
    assert output.mag.Pem_av == pytest.approx(2 * ref.mag.Pem_av)
    np.testing.assert_allclose(
        output.mag.Tem.axes[0].get_values(), ref.mag.Tem.axes[0].get_values() / 2
    )
    B, B_ref = output.mag.B.components["radial"], ref.mag.B.components["radial"]
    np.testing.assert_array_equal(B.values, B_ref.values)
    assert set(output.mag.meshsolution.solution_dict) == set(
        ref.mag.meshsolution.solution_dict
    )


@pytest.mark.femm
def test_mesh_for_losses(LUT):
    """type_meshsolution=1: the solutions needed by the losses only"""
    output = simulation(1000, 0, 200, mag_lut(LUT, type_meshsolution=1)).run()
    keys = set(output.mag.meshsolution.solution_dict)
    assert keys and {key.removesuffix("_S").removesuffix("_R") for key in keys} <= {
        "B",
        "A_z^{element}",
    }
    assert len(keys) < len(LUT.output_list[0].mag.meshsolution.solution_dict)


@pytest.mark.femm
def test_not_in_table(LUT):
    with pytest.raises(InputError, match="not in the look-up table"):
        simulation(1000, -10, 100, mag_lut(LUT)).run()


@pytest.mark.femm
def test_multi_simulation(LUT):
    """Operating points read in the table, one table shared by the simulations (not one copy each)"""
    simu = simulation(1000, 0, 0, mag_lut(LUT))
    OP = np.array([[1000.0, -100, 200], [1500.0, 0, 100]])
    simu.var_simu = VarLoadCurrent(is_keep_all_output=True)
    simu.var_simu.set_OP_array(OP, "N0", "Id", "Iq", simu=simu)
    xoutput = simu.run()
    np.testing.assert_allclose(
        xoutput["Tem_av"].result,
        [LUT.output_list[2].mag.Tem_av, LUT.output_list[7].mag.Tem_av],
    )
    tables = {id(out.simu.mag.LUT_enforced) for out in xoutput.output_list}
    assert len(tables) == 1  # One table for all the simulations


@pytest.mark.femm
def test_grid(LUT):
    """LUTdqGrid of a table computed with FEMM: torque of the table, positive inductances"""
    grid = LUTdqGrid()
    grid.set_from_LUTdq(LUT)
    assert grid.Tem_av[1, 1] == LUT.output_list[4].mag.Tem_av
    for name in ("Lds", "Lqs", "Ldi", "Lqi"):
        assert np.all(getattr(grid, name) > 0), name
    assert grid.interp("Tem_av", -50, 100) == pytest.approx(grid.Tem_av[1, 1])
