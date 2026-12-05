from os.path import join

import matplotlib.pyplot as plt
import pytest
from numpy import (
    abs as np_abs,
)
from numpy import (
    angle as np_angle,
)
from numpy import (
    array,
    cos,
    linspace,
    pi,
    sqrt,
    zeros,
)
from numpy.testing import assert_array_almost_equal

from pyleecan import load_machine
from pyleecan._core.errors import InputError
from pyleecan.definitions import dict_2D
from pyleecan.import_data.import_gen_vect_lin import ImportGenVectLin
from pyleecan.import_data.import_matrix_val import ImportMatrixVal
from pyleecan.machine.lam_slot_wind import LamSlotWind
from pyleecan.machine.machine_dfim import MachineDFIM
from pyleecan.output.output import Output
from pyleecan.simulation.input import CURRENT_DIR_REF, ROT_DIR_REF
from pyleecan.simulation.input_current import InputCurrent
from pyleecan.simulation.op_dq import OPdq
from pyleecan.simulation.simulation import Simulation

Toyota_Prius = load_machine("Toyota_Prius")
InputCurrent_Error_test = list()
time_wrong = ImportMatrixVal(value=zeros((10, 2)))
time = ImportGenVectLin(start=0, stop=10, num=100)

angle_wrong = ImportMatrixVal(value=zeros((10, 4)))
angle = ImportGenVectLin(start=0, stop=2 * pi, num=1024)

I_1 = ImportMatrixVal(value=zeros((100, 3)))
I_2 = ImportMatrixVal(value=zeros((100, 2)))
I_3 = ImportMatrixVal(value=zeros((2, 100)))
I_4 = ImportMatrixVal(value=zeros((100)))

angle_rotor_wrong = ImportMatrixVal(value=zeros((10, 2)))
angle_rotor_wrong2 = ImportMatrixVal(value=zeros((102)))
angle_rotor = ImportMatrixVal(value=zeros((100)))

# Quick fix added by Cedric 30/07/20 Nr -> N0
N0_wrong = 1
N0_wrong2 = 1
N0 = 1

# Winding stator only
M1 = MachineDFIM()
M1.stator = LamSlotWind()
M1.stator.winding.qs = 3
M1.rotor.winding.qs = 0
# Winding rotor only
M2 = MachineDFIM()
M2.rotor = LamSlotWind()
M2.rotor.winding.qs = 2
M2.stator.winding.qs = 0
# Winding rotor + stator
M3 = MachineDFIM()
M3.stator = LamSlotWind()
M3.stator.winding.qs = 3
M3.rotor = LamSlotWind()
M3.rotor.winding.qs = 2


# Wrong time
test_obj = Simulation(machine=Toyota_Prius)
test_obj.input = InputCurrent(time=None, OP=OPdq())
InputCurrent_Error_test.append(
    {"test_obj": test_obj, "exp": "ERROR: InputCurrent.time missing"}
)
# Wrong time shape
test_obj = Simulation(machine=Toyota_Prius)
test_obj.input = InputCurrent(time=time_wrong, OP=OPdq())
InputCurrent_Error_test.append(
    {
        "test_obj": test_obj,
        "exp": "ERROR: InputCurrent.time should be a vector, (10, 2) shape found",
    }
)
# Wrong angle shape
test_obj = Simulation(machine=Toyota_Prius)
test_obj.input = InputCurrent(time=time, angle=angle_wrong, OP=OPdq())
InputCurrent_Error_test.append(
    {
        "test_obj": test_obj,
        "exp": "ERROR: InputCurrent.angle should be a vector, (10, 4) shape found",
    }
)
# Missing Is
test_obj = Simulation(machine=M1)
test_obj.input = InputCurrent(time=time, angle=angle, Is=None, OP=OPdq())
InputCurrent_Error_test.append(
    {
        "test_obj": test_obj,
        "exp": "ERROR: InputCurrent.Is, InputCurrent.Id_ref, and InputCurrent.Iq_ref missing",
    }
)
# Is wrong shape
test_obj = Simulation(machine=M1)
test_obj.input = InputCurrent(time=time, angle=angle, Is=I_3, OP=OPdq())
InputCurrent_Error_test.append(
    {
        "test_obj": test_obj,
        "exp": "ERROR: InputCurrent.Is must be a matrix with the shape (100, 3) (len(time), stator phase number), (2, 100) returned",
    }
)
test_obj = Simulation(machine=M1)
test_obj.input = InputCurrent(time=time, angle=angle, Is=I_4, OP=OPdq())
InputCurrent_Error_test.append(
    {
        "test_obj": test_obj,
        "exp": "ERROR: InputCurrent.Is must be a matrix with the shape (100, 3) (len(time), stator phase number), (100,) returned",
    }
)
# Wrong Ir
test_obj = Simulation(machine=M2)
test_obj.input = InputCurrent(time=time, angle=angle, Ir=None, OP=OPdq())
InputCurrent_Error_test.append(
    {"test_obj": test_obj, "exp": "ERROR: InputCurrent.Ir missing"}
)
test_obj = Simulation(machine=M2)
test_obj.input = InputCurrent(time=time, angle=angle, Ir=I_3, OP=OPdq())
InputCurrent_Error_test.append(
    {
        "test_obj": test_obj,
        "exp": "ERROR: InputCurrent.Ir must be a matrix with the shape (100, 2) (len(time), rotor phase number), (2, 100) returned",
    }
)
test_obj = Simulation(machine=M2)
test_obj.input = InputCurrent(time=time, angle=angle, Ir=I_4, OP=OPdq())
InputCurrent_Error_test.append(
    {
        "test_obj": test_obj,
        "exp": "ERROR: InputCurrent.Ir must be a matrix with the shape (100, 2) (len(time), rotor phase number), (100,) returned",
    }
)

idq_test = list()
idq_test.append({"Id": 2, "Iq": 0})
idq_test.append({"Id": 0, "Iq": 2})
idq_test.append({"Id": sqrt(2), "Iq": sqrt(2)})


class Test_InCurrent_meth(object):
    """Unittest for InputCurrent object methods."""

    @pytest.mark.parametrize("test_dict", InputCurrent_Error_test)
    def test_InputCurrent_Error_test(self, test_dict):
        """Check that the input current raises the correct errors."""
        output = Output(simu=test_dict["test_obj"])
        with pytest.raises(InputError) as context:
            output.simu.input.gen_input(output=output, simu=output.simu)
            assert test_dict["exp"] == str(context.exception)

    @pytest.mark.parametrize("test_dict", idq_test)
    def test_InputCurrent_DQ(self, test_dict, tmp_path):
        """Enforce Id/Iq, check Is then enforce Is, check Id/Iq."""
        test_obj = Simulation(machine=Toyota_Prius)
        output = Output(simu=test_obj)
        Nt_tot = 70
        Na_tot = 20
        N0 = 2000

        # In RMS cf .csv conventions
        Id_ref = test_dict["Id"]
        Iq_ref = test_dict["Iq"]

        # Compute expected current
        A_rms = np_abs(Id_ref + 1j * Iq_ref)
        Phi0 = np_angle(Id_ref + 1j * Iq_ref)
        qs = Toyota_Prius.stator.winding.qs
        p = Toyota_Prius.stator.get_pole_pair_number()
        time_exp = linspace(0, 60 / N0, Nt_tot, endpoint=False)
        felec = p * N0 / 60
        current_dir = CURRENT_DIR_REF
        assert current_dir == -1
        rot_dir = ROT_DIR_REF
        assert rot_dir == -1
        # mmf_dir is the rotation direction of the fundamental magnetic field
        mmf_dir = Toyota_Prius.stator.comp_mmf_dir(
            current_dir=current_dir, machine=Toyota_Prius
        )
        assert mmf_dir == 1
        Ia = (
            A_rms
            * sqrt(2)
            * cos(current_dir * (2 * pi * felec * time_exp + 0 * 2 * pi / qs) + Phi0)
        )
        Ib = (
            A_rms
            * sqrt(2)
            * cos(current_dir * (2 * pi * felec * time_exp + 1 * 2 * pi / qs) + Phi0)
        )
        Ic = (
            A_rms
            * sqrt(2)
            * cos(current_dir * (2 * pi * felec * time_exp + 2 * 2 * pi / qs) + Phi0)
        )
        Is_exp = array([Ia, Ib, Ic])

        # Compute expected rotor position
        angle_rotor_initial = Toyota_Prius.comp_angle_rotor_initial()

        # Then rotor position is -1 * mmf_dir
        angle_rotor_exp = (
            linspace(0, rot_dir * 2 * pi, Nt_tot, endpoint=False) + angle_rotor_initial
        )

        test_obj.input = InputCurrent(
            Nt_tot=Nt_tot,
            Na_tot=Na_tot,
            Is=None,
            OP=OPdq(Id_ref=Id_ref, Iq_ref=Iq_ref, N0=N0),
            Ir=None,
        )

        # Generate Is according to Id/Iq
        test_obj.input.gen_input(simu=test_obj, output=output)
        assert_array_almost_equal(
            output.geo.axes_dict["time"].get_values(is_oneperiod=False),
            time_exp,
        )
        assert_array_almost_equal(
            output.geo.axes_dict["angle"].get_values(is_oneperiod=False),
            linspace(0, 2 * pi, Na_tot, endpoint=False),
        )
        assert_array_almost_equal(output.elec.get_Is(output=output).values, Is_exp.T)
        assert_array_almost_equal(output.get_angle_rotor(), angle_rotor_exp)
        assert_array_almost_equal(output.elec.OP.get_N0(), N0)
        assert_array_almost_equal(output.geo.rot_dir, -mmf_dir)

        # Check Id/Iq by enforcing Is
        test_obj.input = InputCurrent(
            Nt_tot=Nt_tot,
            Na_tot=Na_tot,
            Is=Is_exp.transpose(),
            OP=OPdq(Id_ref=None, Iq_ref=None, N0=N0),
            Ir=None,
        )
        out = Output(simu=test_obj)
        test_obj.input.gen_input(simu=test_obj, output=out)
        assert out.elec.OP.get_Id_Iq()["Id"] == pytest.approx(test_dict["Id"], abs=0.01)
        assert out.elec.OP.get_Id_Iq()["Iq"] == pytest.approx(test_dict["Iq"], abs=0.01)

        # Plot 3-phase current function of time
        # out.plot_2D_Data("elec.Is", "time", "phase", is_show_fig=False)
        out.elec.get_Is(output=out).plot_2D_Data(
            "time", "phase[]", is_show_fig=False, **dict_2D
        )

        # Save picture
        title = "Id=" + str(test_dict["Id"]) + " Iq=" + str(test_dict["Iq"])
        fig = plt.gcf()
        plt.title(title)
        fig.savefig(
            join(
                tmp_path,
                "test_InCurrent_Id="
                + str(test_dict["Id"])
                + "_Iq="
                + str(test_dict["Iq"])
                + ".png",
            )
        )
        plt.close("all")


# To run it without pytest
# out.plot_2D_Data(
#         "elec.Is",
#         "time",
#         "phase",
#         is_show_fig=False
#     )

# title = "Id=" + str(test_dict["Id"]) + " Iq=" + str(test_dict["Iq"])
# fig = plt.gcf()
# plt.title(title)
# fig.savefig(
#     join(
#         save_path,
#         "test_InCurrent_Id="
#         + str(test_dict["Id"])
#         + "_Iq="
#         + str(test_dict["Iq"])
#         + ".png",
#     )
# )
# plt.close("all")


def test_input_without_operating_point():
    """InputCurrent.OP is optional: the methods needing it say so."""
    import pytest

    from pyleecan._core.errors import InputError
    from pyleecan.simulation.input_current import InputCurrent

    with pytest.raises(InputError, match="InputCurrent.OP is not set"):
        InputCurrent().set_Id_Iq(I0=10, Phi0=0)
    with pytest.raises(InputError, match="InputCurrent.OP is not set"):
        InputCurrent().comp_axis_time(p=4)


def test_comp_axis_time_one_sample_per_period():
    """8 time steps on 4 antiperiods (fidelity "fast"): one sample, the full axis rebuilt."""
    input = InputCurrent(OP=OPdq(N0=1000), Nt_tot=8)
    Time = input.comp_axis_time(p=4, per_t=4, is_antiper_t=True)
    assert Time.get_values(is_smallestperiod=True).size == 1
    full = input.comp_axis_time(p=4).get_values()
    assert full.size == 8
    assert_array_almost_equal(Time.get_values(), full)
