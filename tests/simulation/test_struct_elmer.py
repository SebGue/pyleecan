from os.path import join
from numpy import pi
import pytest
from tests._test_paths import TEST_DATA_DIR
from pyleecan.simulation.op_dq import OPdq
from pyleecan.definitions import DATA_DIR

from pyleecan.machine.lam_slot_mag import LamSlotMag
from pyleecan.slot.slot_m11 import SlotM11
from pyleecan.machine.machine_sipmsm import MachineSIPMSM
from pyleecan.simulation.simu1 import Simu1
from pyleecan.structural.struct_elmer import StructElmer
from pyleecan.simulation.input_voltage import InputVoltage
from pyleecan.output.output import Output
from pyleecan._core.io.load import load


# get the machine
machine_1 = load(join(DATA_DIR, "machine", "Toyota_Prius.json"))
# mesh settings, original line label names have to be used (not the translated)
n1 = 3
n2 = 20

mesh_dict_1 = {
    "Magnet_0_Top": n2,
    "Magnet_0_Bottom": n2,
    "Magnet_0_Left": n1,
    "Magnet_0_Right": n1,
    "Magnet_1_Top": n2,
    "Magnet_1_Bottom": n2,
    "Magnet_1_Left": n1,
    "Magnet_1_Right": n1,
    "Hole_0_Top": 0,
    "Hole_0_Left": n1,
    "Hole_0_Right": n1,
    "Hole_1_Top": 0,
    "Hole_1_Left": n1,
    "Tangential_Bridge": 40,
    "Radial_Bridge": 40,
    "ROTOR_BORE_CURVE": 100,
    "Lamination_Rotor_Bore_Radius_Ext": 100,
}


@pytest.mark.slow
@pytest.mark.elmer
class Test_StructElmer(object):
    """Test some basic workflow of StructElmer simulations"""

    @pytest.mark.skip(reason="StructElmer: boundary labels broken in v1 (docs/v2/backlog.md)")
    def test_StructElmer_HoleM50(self, tmp_path):
        """Test StructElmer simulation with 2 magnets on HoleM50 rotor"""

        # copy the machine
        machine = machine_1.model_copy(deep=True)

        # some modifications to geometry
        machine.rotor.hole[0].W2 = 1.0e-3

        # setup the simulation
        simu = Simu1(name="test_StructElmer_HoleM50", machine=machine)
        output = Output(simu=simu)
        output.path_result = tmp_path.as_posix()

        simu.struct = StructElmer()
        simu.struct.FEA_dict_enforced = mesh_dict_1
        simu.struct.is_get_mesh = True

        # set rotor speed and run simulation
        simu.input = InputVoltage(OP=OPdq(N0=10000))  # rpm
        simu.run(output=output)

        return output

    @pytest.mark.skip(reason="StructElmer: boundary labels broken in v1 (docs/v2/backlog.md)")
    def test_StructElmer_HoleM50_no_magnets(self, tmp_path):
        """Test StructElmer simulation without magnets on HoleM50 rotor"""

        # get the machine
        machine = machine_1.model_copy(deep=True)

        # some modifications to geometry
        machine.rotor.hole[0].W2 = 1.0e-3
        # machine.rotor.hole[0].H2 = 0.0e-3
        # machine.rotor.hole[0].W1 = 1.0e-3

        # setup the simulation
        simu = Simu1(name="test_StructElmer_HoleM50_no_magnets", machine=machine)
        output = Output(simu=simu)
        output.path_result = tmp_path.as_posix()

        simu.struct = StructElmer()
        simu.struct.FEA_dict_enforced = mesh_dict_1
        simu.struct.include_magnets = False
        simu.struct.is_get_mesh = True

        # set rotor speed and run simulation
        simu.input = InputVoltage(OP=OPdq(N0=10000))  # rpm
        simu.run(output=output)

        return output

    @pytest.mark.skip(reason="StructElmer: boundary labels broken in v1 (docs/v2/backlog.md)")
    def test_StructElmer_disk(self, tmp_path):
        """Test StructElmer simulation with disc geometry (i.e. slotless rotor)"""
        # TODO compare to analytical values

        # setup new machine and copy stator props of ref. machine
        machine = MachineSIPMSM()
        machine.stator = machine_1.stator.model_copy(deep=True)
        machine.rotor = LamSlotMag()

        machine.rotor.Rint = machine_1.rotor.Rint
        machine.rotor.Rext = machine_1.rotor.Rext
        machine.rotor.mat_type = machine_1.rotor.mat_type.model_copy(deep=True)

        machine.rotor.slot = SlotM11(H0=0, W0=pi / 16)
        machine.rotor.slot.Zs = 8
        machine.rotor.is_stator = False

        # setup the simulation
        simu = Simu1(name="test_StructElmer_disk", machine=machine)
        output = Output(simu=simu)
        output.path_result = tmp_path.as_posix()

        simu.struct = StructElmer()
        # simu.struct.FEA_dict_enforced = mesh_dict_1
        simu.struct.include_magnets = False
        simu.struct.is_get_mesh = True

        # set rotor speed and run simulation
        simu.input = InputVoltage(OP=OPdq(N0=10000))  # rpm
        simu.run(output=output)

        return output
