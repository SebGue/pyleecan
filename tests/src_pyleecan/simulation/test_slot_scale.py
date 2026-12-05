# Multisimulation objects
from pyleecan import load_machine
from pyleecan.simulation.op_dq import OPdq
from pyleecan.simulation.var_param_sweep import VarParamSweep
from pyleecan.simulation.param_explorer_set import ParamExplorerSet
from pyleecan.simulation.data_keeper import DataKeeper
import numpy as np

## Reference simulation
from pyleecan.simulation.simu1 import Simu1
from numpy import zeros, linspace
from os.path import join

from pyleecan.simulation.simu1 import Simu1

from pyleecan.simulation.input_current import InputCurrent
from pyleecan.import_data.import_gen_vect_lin import ImportGenVectLin
from pyleecan.import_data.import_matrix_val import ImportMatrixVal
from pyleecan.magnetics.mag_femm import MagFEMM

# Load the machine
from os.path import join

import pytest
from numpy.testing import assert_allclose


@pytest.mark.femm
def test_slot_scale(tmp_path):
    Toyota_Prius = load_machine("Toyota_Prius")
    ref_simu = Simu1(name="test_slot_scale", machine=Toyota_Prius)

    # Definition of the enforced output of the electrical module
    Is_mat = zeros((1, 3))
    Is_mat[0, :] = np.array([0, 12.2474, -12.2474])
    Is = ImportMatrixVal(value=Is_mat)
    time = ImportGenVectLin(start=0, stop=0, num=1, endpoint=False)
    Na_tot = 2048

    ref_simu.input = InputCurrent(
        Is=Is,
        Ir=None,  # No winding on the rotor
        OP=OPdq(N0=2504),
        time=time,
        Na_tot=Na_tot,
        angle_rotor_initial=0.86,
    )

    # Definition of the magnetic simulation
    ref_simu.mag = MagFEMM(
        type_BH_stator=0,
        type_BH_rotor=0,
        is_periodicity_a=True,
        Kgeo_fineness=0.2,
        Kmesh_fineness=0.2,
    )

    # Multi-simulation to variate the slot size
    multisim = VarParamSweep(
        stop_if_error=True,
        is_reuse_femm_file=False,
    )

    ref_simu.var_simu = multisim

    def slot_scale(simu, scale_factor):
        """
        Edit stator slot size according to a percentage.

        Parameters
        ----------
        simu: Simulation
            simulation to modify
        scale_factor: float
            stator slot scale factor
        """
        simu.machine.stator.slot.W0 *= scale_factor
        simu.machine.stator.slot.W1 *= scale_factor
        simu.machine.stator.slot.W2 *= scale_factor
        simu.machine.stator.slot.H0 *= scale_factor
        simu.machine.stator.slot.H1 *= scale_factor
        simu.machine.stator.slot.H2 *= scale_factor
        simu.machine.stator.slot.R1 *= scale_factor

    # List of ParamExplorer to define multisimulation input values
    paramexplorer_list = [
        ParamExplorerSet(
            name="Stator slot scale factor",
            symbol="stat_slot",
            unit="",
            setter=slot_scale,
            value=[0.1, 0.6, 1.1],  # 11 values in v1
        )
    ]

    multisim.paramexplorer_list = paramexplorer_list

    error_keeper_mag_flux = "lambda simu: np.nan * np.zeros(len(simu.mag.B.Time.get_values()), len(simu.mag.B.Angle.get_values()))"

    # List of DataKeeper to store results
    datakeeper_list = [
        DataKeeper(
            name="Average Torque",
            unit="N.m",
            symbol="Tem_av",
            keeper="lambda output: output.mag.Tem_av",
            error_keeper="lambda simu: np.nan",
        ),
        DataKeeper(
            name="Radial Airgap flux density",
            unit="H",
            symbol="B",
            keeper="lambda output: output.mag.B.components['radial'].get_along('time','angle')['B_{rad}']",
            error_keeper=error_keeper_mag_flux,
        ),
    ]

    multisim.datakeeper_list = datakeeper_list

    # Execute every simulation
    results = ref_simu.run()
    # The torque decreases with the slot size (FEMM 5.0)
    assert len(results["Tem_av"].result) == 3
    assert_allclose(results["Tem_av"].result, [19.06, 18.41, 17.06], rtol=0.05)
    assert len(results["B"].result) == 3

    results.plot_multi(
        x_symbol="stat_slot",
        y_symbol="Tem_av",
        title="Average torque in function of the stator slot scale factor ",
        is_show_fig=False,
        save_path=join(tmp_path, "test_slot_scale"),
    )
