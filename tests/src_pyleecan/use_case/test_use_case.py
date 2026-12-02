"""UseCase: simulation built from its objects, fidelities, values asked, references (an electrical model given by a
look-up table: no FEMM, exact values)"""

import numpy as np
import pytest

from pyleecan import load
from pyleecan.electrical import Electrical
from pyleecan.machine import MachineIPMSM
from pyleecan.output import LUTdqGrid
from pyleecan.simulation import InputCurrent, OPdq, Simu1
from pyleecan.use_case import Reference, UseCase

LD, PHIM = 1e-3, 0.1
"""d-axis inductance [H] and magnet flux linkage [Wb] of the linear machine"""


def use_case():
    """Flux linkage of the Toyota Prius at Id = -50 A, from a linear look-up table"""
    Id, Iq = np.array([-100.0, 0.0]), np.array([0.0, 200.0])
    grid = LUTdqGrid(Id=Id, Iq=Iq, phidm=PHIM, phid=PHIM + LD * Id[:, None] + 0 * Iq)
    for name in ("phiq", "Lds", "Lqs", "Ldi", "Lqi"):
        setattr(grid, name, np.full((2, 2), 1e-3))
    return UseCase(
        name="flux",
        machine_name="Toyota_Prius",
        simu=Simu1(mag=None),
        input=InputCurrent(
            OP=OPdq(N0=1000, Id_ref=-50, Iq_ref=100), Nt_tot=8, Na_tot=64
        ),
        elec=Electrical(LUT_enforced=grid),
        fast={"input.Nt_tot": 4},
        results={"Phid": "elec.eec.Phid", "Nt_tot": "simu.input.Nt_tot"},
        references=[
            Reference(
                name="Phid", value=PHIM - 50 * LD, rtol=1e-9, source="analytical"
            ),
            Reference(name="Nt_tot", value=4, fidelity="fast", source="fast settings"),
        ],
    )


def test_call():
    """Values read in the output, references of the fidelity, the use case unchanged"""
    case = use_case()
    result = case()
    assert result.name == "flux" and result.fidelity == "full"
    assert result.values == {"Phid": pytest.approx(PHIM - 50 * LD), "Nt_tot": 8}
    assert [ref.name for ref in result.references] == ["Phid"]
    result.check()
    assert result.compare() == {"Phid": pytest.approx(0, abs=1e-12)}
    assert case == use_case()  # Not changed by the run


def test_fast():
    result = use_case()(fidelity="fast")
    assert result.values["Nt_tot"] == 4
    assert [ref.name for ref in result.references] == ["Phid", "Nt_tot"]
    result.check()
    with pytest.raises(ValueError, match="fidelity"):
        use_case()(fidelity="coarse")


def test_check_fails():
    case = use_case()
    case.references[0].value = 2 * PHIM
    with pytest.raises(
        AssertionError, match="flux \\(full\\): Phid: relative error 0.75.*analytical"
    ):
        case().check()


def test_compare_results():
    """Two simulations compared: the numerical values of both"""
    case = use_case()
    result = case()
    case.fast["input.OP.Id_ref"] = 0  # Phid = PHIM
    errors = result.compare(case(fidelity="fast"))
    assert errors == {"Phid": pytest.approx(0.5, rel=1e-6), "Nt_tot": pytest.approx(1)}


def test_get_simu():
    """The objects given replace the ones of simu, copies; the machine of the library by its name"""
    case = use_case()
    simu = case.get_simu()
    assert isinstance(simu.machine, MachineIPMSM) and simu.name == "flux"
    assert simu.input == case.input and simu.input is not case.input
    assert simu.mag is None and simu.elec.LUT_enforced is not case.elec.LUT_enforced


def test_save_load(tmp_path):
    case = use_case()
    case.save(tmp_path / "use_case.json")
    assert load(tmp_path / "use_case.json") == case
