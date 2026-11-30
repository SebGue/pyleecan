from numpy import ones, pi, array, linspace, zeros
from os.path import join
import pytest

from pyleecan._core.equality import differences
from pyleecan.simulation.simu1 import Simu1
from pyleecan.simulation.input_current import InputCurrent
from pyleecan.import_data.import_gen_vect_lin import ImportGenVectLin
from pyleecan.import_data.import_matrix_val import ImportMatrixVal
from pyleecan.machine.winding_ud import WindingUD
from pyleecan.magnetics.mag_femm import MagFEMM
from pyleecan.post.post_plot import PostPlot
from pyleecan.post.post_function import PostFunction
from pyleecan.simulation.op_dq import OPdq
from pyleecan._core.io.load import load
from pyleecan.definitions import DATA_DIR


@pytest.mark.MagFEMM
@pytest.mark.IPMSM
@pytest.mark.periodicity
@pytest.mark.SingleOP
def test_compare():
    """Test the compare method"""
    # Create reference object
    Toyota_Prius = load(join(DATA_DIR, "machine", "Toyota_Prius.json"))
    simu = Simu1(name="test_compare", machine=Toyota_Prius)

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
    simu.mag = MagFEMM(type_BH_stator=2, type_BH_rotor=2, is_periodicity_a=False)
    simu.force = None
    simu.struct = None
    simu.postproc_list = [
        PostPlot(param_list=[1, 2], param_dict={"test": 2}),
        PostFunction(run="lambda out: out.elec.OP.get_N0()"),
    ]

    # Create the differences
    simu2 = simu.model_copy(deep=True)
    simu2.name = "test_compare2"
    simu2.machine.stator.L1 = 2  # float
    simu2.machine.rotor.hole[0].magnet_0.mat_type.name = "Test "  # str
    simu2.input.Nt_tot = 1234  # int
    simu2.mag.is_periodicity_a = True  # bool
    # complex
    simu2.input.Is = zeros((4, 2))
    # list(ndarray)
    # dict(ndarray)
    simu2.mag.transform_list = ["bla"]  # len(list)
    simu2.postproc_list[0].param_list = [1, 3]  # list diff
    simu2.postproc_list[0].param_dict["test2"] = 3  # len(dict)
    simu2.postproc_list[1].run = "lambda out: out.elec.OP.N0"  # function
    # dict diff
    simu2.machine.stator.winding = WindingUD()  # pyleecan type diff
    # pyleecan dict
    # SciDataTool list
    # SciDataTool dict

    # Compare
    diff_list = differences(simu, simu2, "simu")
    assert "simu.name" in diff_list
    assert "simu.machine.stator.L1" in diff_list
    assert "simu.machine.rotor.hole[0].magnet_0.mat_type.name" in diff_list
    assert "simu.input.Nt_tot" in diff_list
    assert "simu.mag.is_periodicity_a" in diff_list
    assert "simu.mag.transform_list" in diff_list
    assert "simu.postproc_list[0].param_list" in diff_list
    assert "simu.postproc_list[0].param_dict" in diff_list
    assert "type(simu.machine.stator.winding)" in diff_list
    assert "simu.input.Is.value" in diff_list
    assert "simu.postproc_list[1].run" in diff_list
    assert len(diff_list) == 11


def test_compare_ignore():
    """Test the compare method ignore_list parameter"""
    # Create reference object
    Mat1 = load(join(DATA_DIR, "material", "M400-50A.json"))
    Mat2 = Mat1.model_copy(deep=True)
    Mat2.name = "test"
    Mat2.path = "different/path"
    Mat2.mag.mur_lin = 2512
    Mat2.elec.rho = 1234

    diff_list = differences(Mat1, Mat2)
    assert len(diff_list) == 4
    assert "self.name" in diff_list
    assert "self.path" in diff_list
    assert "self.mag.mur_lin" in diff_list
    assert "self.elec.rho" in diff_list

    diff_list2 = differences(Mat1, Mat2, ignore=["self.name", "self.elec.rho"])
    assert len(diff_list2) == 2
    assert "self.path" in diff_list2
    assert "self.mag.mur_lin" in diff_list2


def test_femm_handlers_equal():
    """The handlers saved with the results hold no value."""
    from pyleecan.interfaces.femm.femm_handler import _FEMMHandler

    assert _FEMMHandler() == _FEMMHandler()
    assert _FEMMHandler() != 1


if __name__ == "__main__":
    test_compare()
    test_compare_ignore()
