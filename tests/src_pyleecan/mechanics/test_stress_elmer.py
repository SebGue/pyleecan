from numpy import pi
import pytest
from pyleecan import load_machine
from tests.data import TEST_DATA_DIR
from pyleecan.simulation.op_dq import OPdq
from pyleecan.definitions import DATA_DIR

from pyleecan.machine.lam_slot_mag import LamSlotMag
from pyleecan.slot.slot_m11 import SlotM11
from pyleecan.machine.machine_sipmsm import MachineSIPMSM
from pyleecan.simulation.simu1 import Simu1
from pyleecan.mechanics.mechanics import Mechanics
from pyleecan.mechanics.stress_elmer import StressElmer
from pyleecan.simulation.input_voltage import InputVoltage
from pyleecan.output.output import Output


# get the machine
machine_1 = load_machine("Toyota_Prius")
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
@pytest.mark.elmer
class Test_StressElmer(object):
    """Test some basic workflow of StressElmer simulations."""

    @pytest.mark.skip(reason="StressElmer: boundary labels broken in v1 (docs/v2/backlog.md)")
    def test_StressElmer_HoleM50(self, tmp_path):
        """Test StressElmer simulation with 2 magnets on HoleM50 rotor."""

        # copy the machine
        machine = machine_1.model_copy(deep=True)

        # some modifications to geometry
        machine.rotor.hole[0].W2 = 1.0e-3

        # setup the simulation
        simu = Simu1(name="test_StressElmer_HoleM50", machine=machine)
        output = Output(simu=simu)
        output.path_result = tmp_path.as_posix()

        simu.mech = Mechanics(stress=StressElmer())
        simu.mech.stress.FEA_dict_enforced = mesh_dict_1
        simu.mech.stress.is_get_mesh = True

        # set rotor speed and run simulation
        simu.input = InputVoltage(OP=OPdq(N0=10000))  # rpm
        simu.run(output=output)

        return output

    @pytest.mark.skip(reason="StressElmer: boundary labels broken in v1 (docs/v2/backlog.md)")
    def test_StressElmer_HoleM50_no_magnets(self, tmp_path):
        """Test StressElmer simulation without magnets on HoleM50 rotor."""

        # get the machine
        machine = machine_1.model_copy(deep=True)

        # some modifications to geometry
        machine.rotor.hole[0].W2 = 1.0e-3
        # machine.rotor.hole[0].H2 = 0.0e-3
        # machine.rotor.hole[0].W1 = 1.0e-3

        # setup the simulation
        simu = Simu1(name="test_StressElmer_HoleM50_no_magnets", machine=machine)
        output = Output(simu=simu)
        output.path_result = tmp_path.as_posix()

        simu.mech = Mechanics(stress=StressElmer())
        simu.mech.stress.FEA_dict_enforced = mesh_dict_1
        simu.mech.stress.include_magnets = False
        simu.mech.stress.is_get_mesh = True

        # set rotor speed and run simulation
        simu.input = InputVoltage(OP=OPdq(N0=10000))  # rpm
        simu.run(output=output)

        return output

    @pytest.mark.skip(reason="StressElmer: boundary labels broken in v1 (docs/v2/backlog.md)")
    def test_StressElmer_disk(self, tmp_path):
        """Test StressElmer simulation with disc geometry (i.e. slotless rotor)."""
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
        simu = Simu1(name="test_StressElmer_disk", machine=machine)
        output = Output(simu=simu)
        output.path_result = tmp_path.as_posix()

        simu.mech = Mechanics(stress=StressElmer())
        # simu.mech.stress.FEA_dict_enforced = mesh_dict_1
        simu.mech.stress.include_magnets = False
        simu.mech.stress.is_get_mesh = True

        # set rotor speed and run simulation
        simu.input = InputVoltage(OP=OPdq(N0=10000))  # rpm
        simu.run(output=output)

        return output
