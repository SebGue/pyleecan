"""OutElec.get_electrical in the frequency domain (PWM voltage, a DataDual).

The legacy code applied the DataFreq transformation n2dqh_DataFreq to the
field whatever its class; Step 8 made it a method, and a DataDual has its
own (time) n2dqh, which does not take the current direction and frequency:
the electrical simulation with PWM raised a TypeError.
"""

from os.path import join

import pytest

from pyleecan.Classes_pydantic.electrical.eec_pmsm import EEC_PMSM
from pyleecan.Classes_pydantic.electrical.electrical import Electrical
from pyleecan.Classes_pydantic.import_data.import_gen_pwm import ImportGenPWM
from pyleecan.Classes_pydantic.simulation.input_voltage import InputVoltage
from pyleecan.Classes_pydantic.simulation.op_dq import OPdq
from pyleecan.Classes_pydantic.simulation.simu1 import Simu1
from pyleecan.Functions_pydantic.load import load
from pyleecan.definitions import DATA_DIR


@pytest.mark.long_5s
def test_elec_simulation_with_pwm():
    machine = load(join(DATA_DIR, "Machine", "Toyota_Prius.json"))
    simu = Simu1(name="test_elec_pwm_dqh", machine=machine)
    simu.input = InputVoltage(
        OP=OPdq(N0=1000, Ud_ref=50, Uq_ref=0),
        Na_tot=256,
        Nt_tot=256,
        PWM=ImportGenPWM(fmax=20000, fswi=5000, Vdc1=500, typePWM=8, U0=50),
    )
    simu.elec = Electrical(
        eec=EEC_PMSM(Ld=0.0005, Lq=0.001, Phid_mag=0.1, Phiq_mag=0),
        freq_max=10000,
    )
    out = simu.run()
    assert out.elec.Us is not None
    assert out.elec.Is is not None
    assert out.elec.PWM.get_modulation_index() == pytest.approx(
        2 * 2**0.5 * 50 / 500
    )
