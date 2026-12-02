"""FEMM with and without the symmetries of the machine (IPMSM_xxx): the same results."""

from numpy import pi, array, linspace
from os.path import join
import matplotlib.pyplot as plt
from multiprocessing import cpu_count
import pytest

from pyleecan import load_machine
from pyleecan.simulation.op_dq import OPdq
from pyleecan.simulation.simu1 import Simu1
from pyleecan.simulation.input_current import InputCurrent
from pyleecan.import_data.import_matrix_val import ImportMatrixVal
from pyleecan.magnetics.mag_femm import MagFEMM
from pyleecan.definitions import dict_2D


@pytest.mark.slow
@pytest.mark.femm
def test_FEMM_compare_IPMSM_xxx(tmp_path):
    """Test compute the Flux in FEMM of machine IPMSM_xxx, with and without symmetry"""
    IPMSM_xxx = load_machine("IPMSM_xxx")
    simu = Simu1(name="test_FEMM_compare_IPMSM_xxx", machine=IPMSM_xxx)

    # Initialization of the simulation starting point
    simu.input = InputCurrent()
    # Set time and space discretization
    simu.input.time = ImportMatrixVal(
        value=linspace(start=0, stop=0.015, num=4, endpoint=True)
    )
    simu.input.Na_tot = 1024

    # Definition of the enforced output of the electrical module
    simu.input.Is = ImportMatrixVal(
        value=array(  # Stator currents as a function of time
            [
                [6.97244193e-06, 2.25353053e02, -2.25353060e02],
                [-2.60215295e02, 1.30107654e02, 1.30107642e02],
                [-6.97244208e-06, -2.25353053e02, 2.25353060e02],
                [2.60215295e02, -1.30107654e02, -1.30107642e02],
            ]
        )
    )
    simu.input.Ir = None  # SPMSM machine => no rotor currents to define
    simu.input.OP = OPdq(N0=3000)  # Rotor speed [rpm]
    simu.input.angle_rotor_initial = 0.5216 + pi  # Rotor position at t=0 [rad]

    # Definition of the magnetic simulation (no symmetry)
    simu.mag = MagFEMM(
        type_BH_stator=2, type_BH_rotor=2, is_periodicity_a=False, nb_worker=cpu_count()
    )
    simu.force = None
    simu.struct = None

    assert IPMSM_xxx.comp_periodicity_spatial() == (4, True)
    # Copy the simu and activate the symmetry
    simu_sym = Simu1.from_object(simu)
    simu_sym.mag.is_periodicity_a = True

    out = simu.run()
    out.export_to_mat(join(tmp_path, "test_FEMM_compare_IPMSM_xxx.mat"))

    out2 = simu_sym.run()

    # Plot the result by comparing the two simulation
    plt.close("all")
    out.mag.B.plot_2D_Data(
        "angle{°}",
        data_list=[out2.mag.B],
        legend_list=["No symmetry", "1/4 symmetry"],
        save_path=join(tmp_path, "test_FEMM_compare_IPMSM_xxx.png"),
        is_show_fig=False,
        **dict_2D,
    )


@pytest.mark.slow
@pytest.mark.femm
def test_FEMM_compare_IPMSM_xxx_lam_sym(tmp_path):
    """Test compute the Flux in FEMM of machine IPMSM_xxx, with is_fast_draw at True (with lamination symetry) or False (without)"""
    IPMSM_xxx = load_machine("IPMSM_xxx")
    simu = Simu1(name="test_FEMM_compare_IPMSM_xxx_lam_sym", machine=IPMSM_xxx)

    # Initialization of the simulation starting point
    simu.input = InputCurrent()
    # Set time and space discretization
    simu.input.time = ImportMatrixVal(
        value=linspace(start=0, stop=0.015, num=4, endpoint=True)
    )
    simu.input.Na_tot = 1024

    # Definition of the enforced output of the electrical module
    simu.input.Is = ImportMatrixVal(
        value=array(  # Stator currents as a function of time
            [
                [6.97244193e-06, 2.25353053e02, -2.25353060e02],
                [-2.60215295e02, 1.30107654e02, 1.30107642e02],
                [-6.97244208e-06, -2.25353053e02, 2.25353060e02],
                [2.60215295e02, -1.30107654e02, -1.30107642e02],
            ]
        )
    )
    simu.input.Ir = None  # SPMSM machine => no rotor currents to define
    simu.input.OP = OPdq(N0=3000)  # Rotor speed [rpm]
    simu.input.angle_rotor_initial = 0.5216 + pi  # Rotor position at t=0 [rad]

    # Definition of the magnetic simulation (no lam symmetry)
    simu.mag = MagFEMM(
        type_BH_stator=2,
        type_BH_rotor=2,
        is_periodicity_a=True,
        nb_worker=cpu_count(),
        is_fast_draw=False,
    )
    simu.force = None
    simu.struct = None

    assert IPMSM_xxx.comp_periodicity_spatial() == (4, True)
    assert IPMSM_xxx.stator.comp_periodicity_geo() == (48, False)
    assert IPMSM_xxx.rotor.comp_periodicity_geo() == (8, False)

    # Copy the simu and activate the symmetry
    simu_sym = Simu1.from_object(simu)
    simu_sym.mag.is_fast_draw = True

    out = simu.run()

    out2 = simu_sym.run()

    # Plot the result by comparing the two simulation
    plt.close("all")
    out.mag.B.plot_2D_Data(
        "angle{°}",
        data_list=[out2.mag.B],
        legend_list=["WIthout lam symmetry", "With lam symmetry"],
        save_path=join(tmp_path, "test_FEMM_compare_IPMSM_xxx.png"),
        is_show_fig=False,
        **dict_2D,
    )
