"""Step 6 machine review: missing objects, check, plots, skew."""

from os.path import join

import matplotlib.pyplot as plt
import mock
import numpy as np
import pytest

from pyleecan._core.io.load import load
from pyleecan.definitions import DATA_DIR
from pyleecan.machine.bore_flower import BoreFlower
from pyleecan.machine.lam_slot import LamSlot
from pyleecan.machine.lam_slot_mag import LamSlotMag
from pyleecan.machine.lam_slot_multi import LamSlotMulti
from pyleecan.machine.lam_slot_wind import LamSlotWind
from pyleecan.machine.notch_even_dist import NotchEvenDist
from pyleecan.machine.skew import Skew
from pyleecan.machine.winding import Winding
from pyleecan.material.material import Material
from pyleecan.slot.slot_w10 import SlotW10


@pytest.fixture(autouse=True)
def close_figures():
    yield
    plt.close("all")


def machine(name):
    return load(join(DATA_DIR, "machine", name + ".json"))


@pytest.mark.parametrize(
    "method, message",
    [
        (LamSlot(slot=None).needed_slot, "LamSlot needs a slot"),
        (LamSlot(slot=None).check, "LamSlot needs a slot"),
        (LamSlotWind(winding=None).needed_winding, "LamSlotWind needs a winding"),
        (Winding(conductor=None).needed_conductor, "Winding needs a conductor"),
        (LamSlotMag(magnet=None).needed_magnet, "You must set magnet"),
        (LamSlotMag(magnet=None).get_all_mag_obj, "You must set magnet"),
        (LamSlotMulti().needed_alpha, "You must set alpha"),
        (
            LamSlotWind(winding=None).needed_pole_pair_number,
            "You must set the pole pair number",
        ),
        (Material(mag=None).needed_mag, "You must set the magnetic properties"),
    ],
)
def test_needed(method, message):
    with pytest.raises(ValueError, match=message):
        method()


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
    """Infinite recursion before (super(type(self), self)), shaft needed"""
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
    with pytest.raises(ValueError, match="You must set lam"):
        Skew().comp_pattern()


@pytest.mark.parametrize("name", ["Toyota_Prius", "Railway_Traction"])
def test_plot_anim_rotor(name):
    obj = machine(name)
    with (
        mock.patch("matplotlib.animation.FuncAnimation") as anim,
        mock.patch("matplotlib.pyplot.show"),
    ):
        obj.plot_anim_rotor(Nframe=4, Tanim=100)
    (fig, update), kwargs = anim.call_args
    patches = kwargs["init_func"]()
    before = [patch.get_path().vertices[0].copy() for patch in patches]
    assert update(0) == patches
    moved = [
        not np.allclose(patch.get_path().vertices[0], old)
        for patch, old in zip(patches, before)
        if hasattr(patch, "set_xy")
    ]
    assert any(moved)
