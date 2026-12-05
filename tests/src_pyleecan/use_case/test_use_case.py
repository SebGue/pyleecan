"""UseCase, the engine of the use cases: simulation of the study, fidelities, variants compared, dependencies, files
(UseCaseSimu with an electrical model given by a look-up table: no FEMM, exact values).
"""

import numpy as np
import pytest

from pyleecan import load
from pyleecan.electrical import ElecLUTdq
from pyleecan.machine import MachineIPMSM
from pyleecan.output import LUTdq, Output
from pyleecan.output.xoutput import XOutput
from pyleecan.simulation import InputCurrent, OPdq, VarParamSweep
from pyleecan.use_case import Reference, UseCase, UseCaseSimu

LD, PHIM = 1e-3, 0.1
"""d-axis inductance [H] and magnet flux linkage [Wb] of the linear machine"""


def linear_grid():
    """Grid of a linear machine."""
    i_d, i_q = np.array([-100.0, 0.0]), np.array([0.0, 200.0])
    grid = LUTdq(Id=i_d, Iq=i_q, phidm=PHIM, phid=PHIM + LD * i_d[:, None] + 0 * i_q)
    for name in ("phiq", "Lds", "Lqs", "Ldi", "Lqi"):
        setattr(grid, name, np.full((2, 2), 1e-3))
    return grid


def use_case(**kwargs):
    """Flux linkage of the Toyota Prius at Id = -50 A, from a linear look-up table.

    The keyword arguments replace the fields given here.
    """
    kwargs.setdefault("machines", ["Toyota_Prius"])
    return UseCaseSimu(
        name="flux",
        input=InputCurrent(
            OP=OPdq(N0=1000, Id_ref=-50, Iq_ref=100), Nt_tot=8, Na_tot=64
        ),
        elec=ElecLUTdq(LUT_enforced=linear_grid()),
        fast={"input": {"Nt_tot": 4}},
        results={"Phid": "elec.eec.Phid", "Nt_tot": "simu.input.Nt_tot"},
        references=[
            Reference(
                name="Phid", value=PHIM - 50 * LD, rtol=1e-9, source="analytical"
            ),
            Reference(name="Nt_tot", value=4, fidelity="fast", source="fast settings"),
        ],
        **kwargs,
    )


def test_call():
    """Values read in the output, references of the fidelity, the use case unchanged."""
    case = use_case()
    result = case()
    assert result.name == "flux" and result.fidelity == "full"
    assert result.values == {"Phid": pytest.approx(PHIM - 50 * LD), "Nt_tot": 8}
    assert result.variants == []
    assert [ref.name for ref in result.references] == ["Phid"]
    result.check()
    assert result.compare() == {"Phid": pytest.approx(0, abs=1e-12)}
    assert case == use_case()  # Not changed by the run


def test_fast():
    """The changes of fast: keyword arguments by field, nested for the objects held."""
    result = use_case()(fidelity="fast")
    assert result.values["Nt_tot"] == 4
    assert [ref.name for ref in result.references] == ["Phid", "Nt_tot"]
    result.check()
    with pytest.raises(ValueError, match="fidelity"):
        use_case()(fidelity="coarse")


def test_fast_misspelt():
    case = use_case()
    case.fast = {"input": {"Nt": 4}}
    with pytest.raises(AttributeError, match="InputCurrent has no field Nt"):
        case(fidelity="fast")


def test_check_fails():
    case = use_case()
    case.references[0].value = 2 * PHIM
    with pytest.raises(
        AssertionError, match="flux \\(full\\): Phid: relative error 0.75.*analytical"
    ):
        case().check()


def test_compare_results():
    """Two simulations compared: the numerical values of both."""
    case = use_case()
    result = case()
    case.fast["input"]["OP"] = {"Id_ref": 0}  # Phid = PHIM
    errors = result.compare(case(fidelity="fast"))
    assert errors == {"Phid": pytest.approx(0.5, rel=1e-6), "Nt_tot": pytest.approx(1)}


def test_get_simu():
    """The objects given, copies; the machine of the library by its name."""
    case = use_case()
    simu = case.get_simu()
    assert isinstance(simu.machine, MachineIPMSM) and simu.name == "flux"
    assert simu.input == case.input and simu.input is not case.input
    assert simu.mag is None and simu.elec.LUT_enforced is not case.elec.LUT_enforced


def test_no_machine():
    with pytest.raises(ValueError, match="no machine"):
        UseCaseSimu(name="none").get_simu()


def test_simu_changes():
    """Changes of the simulation built."""
    result = use_case(simu_changes={"input": {"OP": {"Id_ref": 0}}})()
    assert result.values["Phid"] == pytest.approx(PHIM)


def test_variants():
    """An axis of comparison: a parameter sweep of the variants, the first one the reference simulation (run
    once), simu_changes applied to each.
    """
    case = use_case(
        axes={
            "current": {
                "Id = -50 A": {},
                "Id = 0": {"input": {"OP": {"Id_ref": 0}}},
                "Id = -100 A": {"input": {"OP": {"Id_ref": -100}}},
            }
        },
        simu_changes={"input": {"Nt_tot": 16}},
    )
    result = case()
    assert result.variants == ["Id = -50 A", "Id = 0", "Id = -100 A"]
    assert isinstance(result.output, XOutput)
    assert isinstance(result.output.simu.var_simu, VarParamSweep)
    assert result.output.xoutput_ref_index == 0  # The reference is the first variant
    phid = case.map_variants(result.output, lambda out: out.elec.eec.Phid)
    assert phid == {
        "Id = -50 A": pytest.approx(PHIM - 50 * LD),
        "Id = 0": pytest.approx(PHIM),
        "Id = -100 A": pytest.approx(PHIM - 100 * LD),
    }
    nt_tot = case.map_variants(result.output, lambda out: out.simu.input.Nt_tot)
    assert set(nt_tot.values()) == {16}


def test_variants_product():
    """Two axes: every pair, the labels joined."""
    case = use_case(
        axes={
            "d": {"Id0": {"input": {"OP": {"Id_ref": 0}}}, "Id-100": {}},
            "q": {"Iq100": {}, "Iq200": {"input": {"OP": {"Iq_ref": 200}}}},
        }
    )
    assert case.get_variants() == [
        "Id0, Iq100",
        "Id0, Iq200",
        "Id-100, Iq100",
        "Id-100, Iq200",
    ]


def test_machines_axis():
    """Several machines: an axis of comparison, labelled by their names."""
    machine = use_case().get_simu().machine
    machine.name = "copy"
    case = use_case(machines=["Toyota_Prius", machine])
    assert list(case.get_axes()) == ["machine"]
    assert case.get_variants() == ["Toyota_Prius", "copy"]
    with pytest.raises(ValueError, match="two machines named"):
        use_case(machines=["Toyota_Prius", "Toyota_Prius"]).get_axes()


class UseCaseFromFlux(UseCase):
    """Study using the output of another use case."""

    flux: UseCase | Output | None = None
    """Use case of the flux, replaced by its output when the use case runs"""

    def run_simu(self):
        assert isinstance(self.flux, Output)  # The dependency ran first
        return self.flux

    def get_values(self, *, output):
        return {"Nt_tot": output.simu.input.Nt_tot}


def test_dependency():
    """A use case held by a field runs first, at the same fidelity."""
    case = UseCaseFromFlux(name="from flux", flux=use_case())
    assert case().values == {"Nt_tot": 8}
    assert case(fidelity="fast").values == {"Nt_tot": 4}
    assert isinstance(case.flux, UseCase)  # The definition unchanged


def test_save_reuse(tmp_path, monkeypatch):
    """The output saved (a file by fidelity), loaded instead of running with is_reuse_output."""
    case = use_case(save_path=str(tmp_path / "flux"))
    assert case.get_save_path("fast") == str(tmp_path / "flux_fast.json")
    result = case(fidelity="fast")
    assert (tmp_path / "flux_fast.json").is_file()
    assert not (tmp_path / "flux.json").is_file()
    case.is_reuse_output = True

    def fail(self):
        raise AssertionError("run instead of loaded")

    monkeypatch.setattr(UseCaseSimu, "run_simu", fail)
    reused = case(fidelity="fast")
    assert reused.values == result.values


def test_save_load(tmp_path):
    case = use_case(axes={"current": {"Id0": {"input": {"OP": {"Id_ref": 0}}}}})
    case.save(tmp_path / "use_case.json")
    assert load(tmp_path / "use_case.json") == case
