"""Step 6 machine review: missing objects, check, plots, skew."""

import json
from unittest import mock

import matplotlib.pyplot as plt
import numpy as np
import pytest

from pyleecan import load, load_machine
from pyleecan._core.errors import CheckTypeError
from pyleecan.machine.bore_flower import BoreFlower
from pyleecan.machine.lam_hole import LamHole
from pyleecan.machine.lam_slot import LamSlot
from pyleecan.machine.lam_slot_mag import LamSlotMag
from pyleecan.machine.lam_slot_multi import LamSlotMulti
from pyleecan.machine.lam_slot_wind import LamSlotWind
from pyleecan.machine.notch_even_dist import NotchEvenDist
from pyleecan.machine.skew import Skew
from pyleecan.machine.winding import Winding
from pyleecan.material.mat_magnetics import MatMagnetics
from pyleecan.material.material import Material
from pyleecan.slot.slot_w10 import SlotW10


@pytest.fixture(autouse=True)
def close_figures():
    yield
    plt.close("all")


def machine(name):
    return load_machine(name)


@pytest.mark.parametrize(
    "cls, name",
    [
        (LamSlot, "slot"),
        (LamSlotWind, "winding"),
        (Winding, "conductor"),
        (LamSlotMag, "magnet"),
        (LamSlotMulti, "alpha"),
        (Material, "mag"),
    ],
)
def test_required(cls, name):
    """The objects a complete lamination, winding or material always has: None refused."""
    with pytest.raises(CheckTypeError):
        cls(**{name: None})


def test_none_in_file_is_default(tmp_path):
    """mag: null (v1 files of the conductors and insulators) loads the default."""
    path = tmp_path / "material.json"
    Material(name="Copper").save(str(path))
    data = json.loads(path.read_text(encoding="utf-8"))
    data["mag"] = None
    path.write_text(json.dumps(data), encoding="utf-8")
    assert load(str(path)).mag == MatMagnetics()


def test_lamination_without_hole():
    """The pole pair number of a lamination without hole is not defined."""
    with pytest.raises(ValueError, match="without hole"):
        LamHole(hole=[]).get_pole_pair_number()


@pytest.mark.parametrize(
    "name",
    [
        "Toyota_Prius",  # IPMSM
        "SPMSM_001",
        "Railway_Traction",
        "Renault_Zoe",  # WRSM
        "SynRM_001",
        "AUDI_eTron",  # CondType22 bars
    ],
)
def test_check(name):
    """Infinite recursion before (super(type(self), self)), shaft needed."""
    obj = machine(name)
    obj.check()
    obj.shaft = None
    obj.check()


def test_check_of_daughter_class():
    class MyLam(LamSlotMag):
        pass

    obj = machine("SPMSM_001")
    MyLam.from_object(obj.rotor).check()


@pytest.mark.parametrize("is_stator", [True, False])
def test_bore_plot(is_stator):
    lam = LamSlot(Rint=0.1, Rext=0.2, is_internal=False, is_stator=is_stator)
    bore = BoreFlower(N=8, Rarc=0.01, alpha=0)
    _, ax = bore.plot(lam=lam)
    color = bore.STATOR_COLOR if is_stator else bore.ROTOR_COLOR
    assert np.allclose(
        ax.patches[0].get_facecolor(), plt.matplotlib.colors.to_rgba(color)
    )


def test_key_without_label():
    lam = LamSlot(Rint=0.05, Rext=0.1, is_internal=True, is_stator=False)
    notch = NotchEvenDist(
        alpha=0,
        notch_shape=SlotW10(Zs=4, W0=5e-3, W1=5e-3, W2=5e-3, H0=0, H1=0, H2=5e-3),
        key_mat=Material(),
    )
    surfaces = notch.build_geometry_key(index=0, lam=lam)
    assert len(surfaces) == 4
    assert surfaces[0].label.startswith(lam.get_label())


def test_skew_default_angle():
    obj = machine("SPMSM_001")
    pitch = 2 * np.pi / obj.stator.get_Zs()
    skew = Skew(type_skew="linear", is_step=False)
    skew.comp_angle(lam=obj.rotor, machine=obj)
    assert skew.angle_overall == pytest.approx(pitch)
    assert skew.angle_list == pytest.approx([-pitch / 2, pitch / 2])
    angles, z_list = skew.comp_pattern()  # Already computed: no lamination needed
    assert len(angles) == len(z_list) == 2
    with pytest.raises(ValueError, match="needs lam and machine"):
        Skew().comp_pattern()


@pytest.mark.parametrize("name", ["Toyota_Prius", "Railway_Traction"])
def test_plot_anim_rotor(name):
    obj = machine(name)
    with (
        mock.patch("matplotlib.animation.FuncAnimation") as anim,
        mock.patch("matplotlib.pyplot.show"),
    ):
        result = obj.plot_anim_rotor(Nframe=4, Tanim=100)
    assert result is anim.return_value  # Kept by the caller, else it stops
    (fig, update), kwargs = anim.call_args
    patches = kwargs["init_func"]()
    before = [patch.get_path().vertices[0].copy() for patch in patches]
    assert update(0) == patches
    moved = [
        not np.allclose(patch.get_path().vertices[0], old)
        for patch, old in zip(patches, before, strict=True)
        if hasattr(patch, "set_xy")
    ]
    assert any(moved)
