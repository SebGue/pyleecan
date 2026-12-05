"""Mechanics: the mechanical model holding the stress model."""

from pyleecan import load
from pyleecan.mechanics import Mechanics, Stress, StressElmer
from pyleecan.simulation import Simu1


class StressCalled(Stress):
    """Stress model recording its runs."""

    calls: int = 0
    """Number of runs"""

    def run(self, *, output):
        self.calls += 1


def test_run_stress():
    """The stress model runs with the mechanical model; without it, nothing to run."""
    mech = Mechanics(stress=StressCalled())
    mech.run(output=None)
    assert mech.stress.calls == 1
    Mechanics().run(output=None)


def test_simu_mech(tmp_path):
    """simu.mech holds the stress model, saved and loaded."""
    simu = Simu1(name="mech", mech=Mechanics(stress=StressElmer(include_magnets=False)))
    simu.save(tmp_path / "simu.json")
    loaded = load(tmp_path / "simu.json")
    assert isinstance(loaded.mech.stress, StressElmer)
    assert loaded.mech.stress.include_magnets is False


def test_get_loss_models():
    """The windage losses of the air gap, by the name of the losses of the simulation."""
    loss_dict = Mechanics().get_loss_models()
    assert list(loss_dict) == ["windage"]
    assert loss_dict["windage"].group == "airgap"
