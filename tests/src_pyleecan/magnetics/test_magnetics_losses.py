"""Losses of the magnetic model: loss_dict computed after the models of the simulation, power balance."""

import numpy as np
import pytest

from pyleecan import load, load_machine
from pyleecan.electrical import Electrical
from pyleecan.errors import FieldMissingError
from pyleecan.loss import (
    LossFEA,
    LossModel,
    LossModelBertotti,
    LossModelMagnet,
    LossModelProximity,
    LossModelSteinmetz,
)
from pyleecan.loss.utils.axes import comp_loss_axes
from pyleecan.magnetics import MagFEMM
from pyleecan.mesh import MeshSolution
from pyleecan.output import OutLoss, Output
from pyleecan.scidatatool import Data1D, DataLinspace
from pyleecan.simulation import InputCurrent, OPdq, Simu1

FELEC = 100.0
"""Electrical frequency [Hz]"""


class LossModelFixed(LossModel):
    """Loss model giving fixed losses, recording the temperatures."""

    temperatures: tuple[float, float] | None = None
    """Temperatures of the last computation (Tsta, Trot)"""

    def comp_loss_freq(self, *, Tsta, Trot, output):
        self.temperatures = (Tsta, Trot)
        self.coeff_dict = {"1": 0.3, "2": 0.001}  # 30 + 10 W at 100 Hz
        values = np.array([30.0, 10.0])
        return np.zeros((1, 2)), {self.group + " losses": values}, np.array([0, 200])


def output(loss_dict, **kwargs):
    """Output of a simulation after its magnetic model (mesh solution, electromagnetic power)."""
    simu = Simu1(
        name="losses",
        elec=Electrical(Tsta=80),
        mag=MagFEMM(loss_dict=loss_dict, T_mag=60, **kwargs),
    )
    out = Output(simu=simu)
    out.elec.OP = OPdq(N0=1500, felec=FELEC, Id_ref=-50, Iq_ref=100)
    out.mag.meshsolution = MeshSolution()
    out.mag.Pem_av = 1000.0
    return out


def test_comp_losses():
    """Losses by name in OutLoss, temperatures of the windings and magnets, mesh solution removed unless asked."""
    out = output({"stator core": LossModelFixed(group="stator core")})
    out.simu.mag.comp_losses(output=out)
    loss = out.loss.loss_dict["stator core"]
    assert loss.scalar_value == 40
    assert loss.get_loss_scalar(FELEC) == pytest.approx(40)
    assert loss.loss_model == "LossModelFixed"
    assert out.simu.mag.loss_dict["stator core"].temperatures == (80, 60)
    assert out.mag.meshsolution is None
    out = output({"stator core": LossModelFixed()}, is_get_meshsolution=True)
    out.simu.mag.comp_losses(output=out)
    assert out.mag.meshsolution is not None


def test_mesh_needed():
    """The mesh solution is computed when the losses need it."""
    assert not MagFEMM()._is_mesh_needed()
    assert MagFEMM(is_get_meshsolution=True)._is_mesh_needed()
    assert MagFEMM(loss_dict={"rotor core": LossModelFixed()})._is_mesh_needed()


def test_comp_losses_without_mesh():
    out = output({"stator core": LossModelFixed()})
    out.mag.meshsolution = None
    with pytest.raises(FieldMissingError, match="mesh solution"):
        out.simu.mag.comp_losses(output=out)


def test_comp_power():
    """Overall losses and power balance: the input power without Joule losses is the electromagnetic one."""
    out = output(
        {
            "stator core": LossModelFixed(group="stator core"),
            "rotor magnets": LossModelFixed(group="rotor magnets"),
        }
    )
    out.simu.mag.comp_losses(output=out)
    out.loss.comp_power(output=out)
    overall = out.loss.loss_dict["overall"]
    assert overall.name == "stator core + rotor magnets"
    assert overall.coeff_dict == {"1": 0.6, "2": 0.002}
    assert out.loss.P_in == 1000
    assert out.loss.P_out == pytest.approx(920)
    assert out.loss.efficiency == pytest.approx(0.92)
    assert out.loss.Tmech_av == pytest.approx(920 / (2 * np.pi * 1500 / 60))
    out.loss.comp_power(output=out)  # Again: "overall" not counted
    assert out.loss.P_out == pytest.approx(920)


def test_get_loss_models():
    """Loss models of the magnetic losses of a machine, as LossFEA: no magnets, no magnet losses."""
    mag = MagFEMM()
    loss_dict = mag.get_loss_models(machine=load_machine("Toyota_Prius"))
    assert list(loss_dict) == [
        "stator core",
        "stator proximity",
        "rotor core",
        "rotor magnets",
    ]
    assert isinstance(loss_dict["stator core"], LossModelSteinmetz)
    assert loss_dict["stator proximity"].group == "stator winding"
    loss_dict = mag.get_loss_models(
        machine=load_machine("SCIM_006"), type_loss_model_core="Bertotti"
    )
    assert list(loss_dict) == ["stator core", "stator proximity", "rotor core"]
    assert isinstance(loss_dict["rotor core"], LossModelBertotti)
    MagFEMM(loss_dict=loss_dict)  # Accepted by the magnetic model


def test_loss_axes():
    """The axes of the losses stored with them (OutLoss.get_meshsolution): those of Magnetics.comp_axes."""
    out = output({"stator core": LossModelFixed(group="stator core")})
    time = DataLinspace(
        name="time", unit="s", initial=0, final=0.01, number=8, include_endpoint=False
    )
    indices = Data1D(name="indice", values=np.arange(2), is_components=True)
    loss_axes, _ = comp_loss_axes({"time": time})
    out.mag.axes_dict = {
        "time": time,
        "time_loss": loss_axes["time"],
        "freqs_loss": loss_axes["freqs"],
        "indice_element": indices,
    }
    out.simu.mag.comp_losses(output=out)
    assert set(out.loss.axes_dict) == {"time", "freqs", "indice_element"}
    np.testing.assert_array_equal(out.loss.axes_dict["freqs"].get_values(), [0.0])
    out.loss.axes_dict = None
    out.mag.meshsolution = MeshSolution()  # Removed by the first call
    out.mag.axes_dict = {"time": time, "indice_element": indices}  # Another model
    out.simu.mag.comp_losses(output=out)
    assert set(out.loss.axes_dict) == {"time", "freqs", "indice_element"}


def test_save_load(tmp_path):
    """The loss models of the magnetic model are saved."""
    mag = MagFEMM(loss_dict={"stator core": LossModelSteinmetz(group="stator core")})
    mag.save(tmp_path / "mag.json")
    assert load(tmp_path / "mag.json") == mag


@pytest.mark.femm
def test_femm_same_as_loss_fea():
    """Losses of MagFEMM: the same as LossFEA on the same mesh solution."""
    simu = Simu1(name="losses", machine=load_machine("Toyota_Prius"))
    simu.input = InputCurrent(
        OP=OPdq(N0=1200, Id_ref=-100, Iq_ref=150), Nt_tot=16, Na_tot=1024
    )
    simu.mag = MagFEMM(
        is_periodicity_a=True,
        is_periodicity_t=True,
        Kmesh_fineness=0.5,
        is_get_meshsolution=True,
        loss_dict={
            "stator core": LossModelSteinmetz(
                group="stator core", is_stacking_factor=True
            ),
            "rotor core": LossModelSteinmetz(
                group="rotor core", is_stacking_factor=True
            ),
            "rotor magnets": LossModelMagnet(group="rotor magnets"),
            "stator proximity": LossModelProximity(group="stator winding"),
        },
    )
    out = simu.run()
    assert out.loss.P_in == out.mag.Pem_av  # No Joule losses
    assert out.loss.P_out == pytest.approx(
        out.mag.Pem_av - out.loss.loss_dict["overall"].get_loss_scalar(output=out)
    )
    ref = out.model_copy(deep=True)
    ref.loss = OutLoss()
    LossFEA(type_loss_model_core="Steinmetz").run(output=ref)
    for name in simu.mag.loss_dict:
        assert out.loss.loss_dict[name].scalar_value == pytest.approx(
            ref.loss.loss_dict[name].scalar_value, rel=1e-9
        ), name
