from pyleecan._core.errors import CheckTypeError

"""UseCaseLUT: look-up table of the Toyota Prius computed with FEMM, at the fidelity "fast" (2 x 2 grid)"""

import numpy as np
import pytest

from pyleecan.magnetics import MagFEMM
from pyleecan.output import LUTdq, LUTdqGrid
from pyleecan.simulation import InputCurrent, OPdq
from pyleecan.use_case import Reference, UseCaseLUT

USE_CASE = UseCaseLUT(
    name="Toyota_Prius_LUT",
    description="Flux linkages, inductances and torque of the Toyota Prius on a grid of dq currents",
    machine_name="Toyota_Prius",
    input=InputCurrent(OP=OPdq(N0=1000), Nt_tot=120, Na_tot=2048),
    mag=MagFEMM(is_periodicity_a=True, is_periodicity_t=True, nb_worker=4),
    Id=np.linspace(-200, 0, 5),
    Iq=np.linspace(0, 200, 5),
    fast={
        "Id": np.array([-50.0, 0.0]),
        "Iq": np.array([0.0, 100.0]),
        "input.Nt_tot": 16,
        "input.Na_tot": 1024,
        "mag.Kmesh_fineness": 0.5,
    },
    results={"N_simu": "simu.var_simu.nb_simu"},
    references=[
        Reference(
            name="grid.Tem_av.0.1",
            value=230.7,
            rtol=0.03,
            fidelity="fast",
            source="FEMM 5.0, Id = -50 A, Iq = 100 A (as test_mag_lut)",
        )
    ],
)
"""Look-up table: 5 x 5 grid at "full", 2 x 2 at "fast\""""


@pytest.mark.femm
def test_fast():
    result = USE_CASE(fidelity="fast")
    result.check()
    assert isinstance(result.output, LUTdq) and len(result.output.output_list) == 4
    grid = result.values["grid"]
    assert isinstance(grid, LUTdqGrid) and grid.Tem_av.shape == (2, 2)
    assert result.values["N_simu"] == 4
    assert USE_CASE.Id.size == 5  # The definition unchanged


def test_grid_required():
    """The currents of the grid are required"""
    with pytest.raises(CheckTypeError, match="Id, Iq"):
        UseCaseLUT(name="LUT")
