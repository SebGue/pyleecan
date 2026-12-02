"""Step 6 slot review: fields to give, magnetization offset, schematics, plots."""

import matplotlib.pyplot as plt
import numpy as np
import pytest

from pyleecan._core.errors import CheckTypeError, SlotCheckError
from pyleecan._core.incomplete import incomplete_object
from pyleecan._core.io.load import load
from pyleecan.machine.lam_hole import LamHole
from pyleecan.machine.lam_slot import LamSlot
from pyleecan.slot.hole_m50 import HoleM50
from pyleecan.slot.hole_m51 import HoleM51
from pyleecan.slot.hole_m52 import HoleM52
from pyleecan.slot.hole_m52r import HoleM52R
from pyleecan.slot.hole_m53 import HoleM53
from pyleecan.slot.hole_m57 import HoleM57
from pyleecan.slot.hole_m58 import HoleM58
from pyleecan.slot.hole_m60 import HoleM60
from pyleecan.slot.hole_m61 import HoleM61
from pyleecan.slot.hole_m62 import HoleM62
from pyleecan.slot.hole_m63 import HoleM63
from pyleecan.slot.hole_m_lsrpm import HoleMLSRPM
from pyleecan.slot.slot_m18_2 import SlotM18_2
from pyleecan.slot.slot_w10 import SlotW10
from pyleecan.slot.slot_w11 import SlotW11
from pyleecan.slot.slot_w11_2 import SlotW11_2
from pyleecan.slot.slot_w23 import SlotW23

NEEDED = {
    SlotW11: ["W0", "H0", "H1", "H2", "R1"],
    SlotW11_2: ["W0", "H0", "H1", "H2", "R1"],
    SlotW23: ["W0", "H0", "H1", "H2"],
    HoleM60: ["W0", "W1", "W2", "W3", "H0", "H1"],
    HoleM61: ["W0", "W3", "H0", "H1", "H2"],
    HoleM62: ["W0", "H0", "H1"],
    HoleM63: ["W0", "H0", "H1"],
}
HOLES = [
    HoleM50,
    HoleM51,
    HoleM52,
    HoleM52R,
    HoleM53,
    HoleM57,
    HoleM58,
    HoleM60,
    HoleM61,
    HoleM62,
    HoleM63,
    HoleMLSRPM,
]


@pytest.fixture(autouse=True)
def close_figures():
    yield
    plt.close("all")


@pytest.mark.parametrize("cls", NEEDED)
def test_fields_to_give(cls, tmp_path):
    names = NEEDED[cls]
    with pytest.raises(CheckTypeError) as error:
        cls()
    assert str(error.value) == f"You must set {', '.join(names)} ({cls.__name__})"
    with pytest.raises(CheckTypeError):
        cls(**{**dict.fromkeys(names, 0.01), "W0": None})
    obj = cls(**dict.fromkeys(names, 0.01))
    with pytest.raises(CheckTypeError):
        obj.W0 = None
    # Files with missing values, and converters
    empty = incomplete_object(cls, H0=0.02)
    assert empty.H0 == 0.02
    assert all(getattr(empty, name) is None for name in names if name != "H0")
    path = (tmp_path / "obj.json").as_posix()
    empty.save(path)
    assert load(path) == empty
    data = {"__class__": cls.__name__, "H0": 0.02}
    assert load(data) == empty  # Fields not in the file


@pytest.mark.parametrize("cls", [SlotW11, SlotW11_2, SlotW23])
def test_constant_tooth(cls):
    values = dict(W0=5e-3, H0=1e-3, H1=2e-3, H2=0.03)
    if cls is not SlotW23:
        values["R1"] = 1e-3
    lam = LamSlot(Rint=0.1, Rext=0.2, is_internal=False)
    lam.slot = cls(Zs=36, **values)
    with pytest.raises(SlotCheckError, match="W1 and W2"):
        lam.slot.comp_surface(lam=lam)
    lam.slot = cls(Zs=36, is_cstt_tooth=True, **values)
    with pytest.raises(SlotCheckError, match="W3"):
        lam.slot.comp_surface(lam=lam)
    lam.slot.W3 = 9e-3
    lam.slot.check(lam=lam)
    assert lam.slot.comp_surface(lam=lam) > 0
    assert lam.slot.W1 > 0 and lam.slot.W2 > 0


def default_lam(cls):
    hole = incomplete_object(cls)
    _ = plt.figure()
    lam = hole.plot_schematics(
        is_default=True, is_return_default=True, is_show_fig=False
    )
    return lam


@pytest.mark.parametrize("cls", HOLES)
def test_magnetization_offset(cls):
    lam = default_lam(cls)
    hole = lam.hole[0]
    before = hole.comp_magnetization_dict(lam=lam)
    hole.magnetization_dict_offset = {"magnet_0": 0.1}
    after = hole.comp_magnetization_dict(lam=lam)
    assert after.pop("magnet_0") == pytest.approx(before.pop("magnet_0") + 0.1)
    assert after == before


@pytest.mark.parametrize("cls", HOLES)
def test_schematics_keep_the_magnets(cls):
    lam = default_lam(cls)
    hole = lam.hole[0]
    assert hole.has_magnet()
    hole.plot_schematics(
        is_default=False,
        is_add_point_label=False,
        is_add_schematics=False,
        is_add_main_line=False,
        type_add_active=0,
        is_show_fig=False,
        lam=lam,
    )
    assert hole.has_magnet()


def test_hole_plot_reference():
    lam = default_lam(HoleM50)
    _, ax = lam.hole[0].plot(is_add_ref=True, is_show_fig=False, lam=lam)
    assert len(ax.lines) == len(lam.hole[0].build_geometry(lam=lam))


@pytest.mark.parametrize("is_stator", [True, False])
def test_slot_plot_color(is_stator):
    lam = LamSlot(Rint=0.1, Rext=0.2, is_internal=False, is_stator=is_stator)
    lam.slot = SlotW10(Zs=36)
    _, ax = lam.slot.plot(lam=lam, is_show_fig=False)
    color = SlotW10.STATOR_COLOR if is_stator else SlotW10.ROTOR_COLOR
    assert np.allclose(
        ax.patches[0].get_facecolor(), plt.matplotlib.colors.to_rgba(color)
    )


def test_schematics_m18_2():
    SlotM18_2().plot_schematics(is_default=True, is_show_fig=False)


def test_ndisc_on_every_slot():
    lam = LamSlot(Rint=0.1, Rext=0.2, is_internal=False)
    lam.slot = SlotW10(Zs=36)
    for name in ("comp_height", "comp_surface", "comp_surface_active"):
        method = getattr(lam.slot, name)
        assert method(Ndisc=400, lam=lam) == method(lam=lam)
