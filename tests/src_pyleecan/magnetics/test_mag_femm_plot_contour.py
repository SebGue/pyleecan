from os import cpu_count
from os.path import join

import numpy as np
import pytest

from pyleecan import load_machine
from pyleecan.machine.skew import Skew
from pyleecan.magnetics.mag_femm import MagFEMM
from pyleecan.simulation.input_current import InputCurrent
from pyleecan.simulation.op_dq import OPdq
from pyleecan.simulation.simu1 import Simu1


@pytest.mark.femm
def test_SPMSM015_plot_contour_B_FEMM(tmp_path):
    """Validation of the implementaiton of periodic angle axis in Magnetic (MagFEMM) and Force (ForceMT) modules."""

    SPMSM_015 = load_machine("SPMSM_015")

    simu = Simu1(name="test_plot_contour_SPMSM_015", machine=SPMSM_015)

    # Definition of the enforced output of the electrical module
    I0_rms = 250 / np.sqrt(2)
    Phi0 = 140 * np.pi / 180  # Maximum Torque Per Amp

    Id_ref = (I0_rms * np.exp(1j * Phi0)).real
    Iq_ref = (I0_rms * np.exp(1j * Phi0)).imag

    simu.input = InputCurrent(
        OP=OPdq(Id_ref=Id_ref, Iq_ref=Iq_ref, N0=1000),
        Na_tot=252 * 9,
        Nt_tot=4 * 9,
    )

    # Definition of the magnetic simulation: with periodicity
    simu.mag = MagFEMM(
        type_BH_stator=1,
        type_BH_rotor=1,
        is_periodicity_a=False,
        is_periodicity_t=True,
        nb_worker=int(0.5 * cpu_count()),
        is_get_meshsolution=True,
        Kmesh_fineness=0.5,
    )

    out = simu.run()

    mag_mesh = out.mag.get_meshsolution()

    mag_mesh.plot_contour(is_show_fig=False, save_path=join(tmp_path, "plot_mesh.png"))
    mag_mesh.get_group("stator core").plot_contour(
        is_show_fig=False,
        save_path=join(tmp_path, "plot_mesh_stator.png"),
    )
    assert {x.name for x in tmp_path.iterdir()} >= {"plot_mesh.png", "plot_mesh_stator.png"}
    # out.mag.get_meshsolution().plot_contour(
    #     is_animated=True,
    #     group_names="stator core",
    #     is_show_fig=False,
    #     save_path=join(tmp_path, "plot_mesh_stator.gif"),
    # )


@pytest.mark.femm
def test_Benchmark_plot_contour_B_FEMM(tmp_path):
    """Validation of the implementaiton of periodic angle axis in Magnetic (MagFEMM) and Force (ForceMT) modules."""

    Benchmark = load_machine("Benchmark")
    simu = Simu1(name="test_plot_contour_Benchmark", machine=Benchmark)

    simu.input = InputCurrent(
        OP=OPdq(Id_ref=0, Iq_ref=0, N0=2504),
        Na_tot=256,
        Nt_tot=3,  # The plots are tested, not the field (time[2] plotted with skew)
    )

    simu.mag = MagFEMM(
        type_BH_stator=0,
        type_BH_rotor=0,
        is_periodicity_a=False,
        is_periodicity_t=False,
        is_get_meshsolution=True,
        nb_worker=3,
        Kmesh_fineness=0.5,
    )

    out = simu.run()

    out.plot_B_mesh(save_path=join(tmp_path, "plot_B_mesh.png"))

    # out.plot_B_mesh(
    #     group_names="stator core",
    #     is_animated=True,
    #     is_show_fig=False,
    #     save_path=join(tmp_path, "plot_B_mesh.gif"),
    # )

    mag_mesh = out.mag.get_meshsolution()

    mag_mesh.get_group(["rotor magnets", "rotor core"]).plot_contour(
        is_show_fig=False,
        save_path=join(tmp_path, "plot_mesh_stator.png"),
    )
    assert out.mag.B.components["radial"].values.shape[0] == 3  # Time steps
    assert {x.name for x in tmp_path.iterdir()} >= {"plot_B_mesh.png", "plot_mesh_stator.png"}


@pytest.mark.femm
def test_Benchmark_skew_plot_contour_B_FEMM(tmp_path):
    """Validation of the implementaiton of periodic angle axis in Magnetic (MagFEMM) and Force (ForceMT) modules."""

    Benchmark = load_machine("Benchmark")
    simu = Simu1(name="test_plot_contour_Benchmark", machine=Benchmark)

    simu.input = InputCurrent(
        OP=OPdq(Id_ref=0, Iq_ref=0, N0=2504),
        Na_tot=256,
        Nt_tot=3,  # The plots are tested, not the field (time[2] plotted with skew)
    )

    simu.mag = MagFEMM(
        type_BH_stator=0,
        type_BH_rotor=0,
        is_periodicity_a=False,
        is_periodicity_t=False,
        is_get_meshsolution=True,
        nb_worker=3,
        Kmesh_fineness=0.5,
    )

    simu.machine.rotor.skew = Skew(
        type_skew="linear",
        is_step=True,
        Nstep=2,
    )

    out = simu.run()

    out.plot_B_mesh(
        "time[2]", "indice", "z[1]", save_path=join(tmp_path, "plot_B_mesh.png")
    )

    # out.plot_B_mesh(
    #     group_names="stator core",
    #     is_animated=True,
    #     is_show_fig=False,
    #     save_path=join(tmp_path, "plot_B_mesh.gif"),
    # )

    mag_mesh = out.mag.get_meshsolution()

    mag_mesh.get_group(["rotor magnets", "rotor core"]).plot_contour(
        is_show_fig=False,
        save_path=join(tmp_path, "plot_mesh_stator.png"),
    )
    assert out.mag.B.components["radial"].values.shape[0] == 3  # Time steps
    assert {x.name for x in tmp_path.iterdir()} >= {"plot_B_mesh.png", "plot_mesh_stator.png"}
