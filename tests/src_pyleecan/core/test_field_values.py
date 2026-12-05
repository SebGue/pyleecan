"""Conversion and checks of the values of the fields."""

import numpy as np
import pytest

from pyleecan._core.class_lookup import LOOKUP
from pyleecan._core.equality import differences
from pyleecan._core.errors import CheckError
from pyleecan._core.functions import SourceFunction
from pyleecan._core.io.encoding import encode
from pyleecan._core.io.load import load

INVALID = (ValueError, TypeError, CheckError)


@pytest.fixture
def import_class():
    return LOOKUP.import_class


def test_integral_float_for_int(import_class):
    obj = import_class("InputCurrent")(Nt_tot=8.0)
    assert obj.Nt_tot == 8 and type(obj.Nt_tot) is int
    with pytest.raises(INVALID):
        obj.Nt_tot = 8.5


def test_min_still_checked(import_class):
    with pytest.raises(INVALID):
        import_class("InputCurrent")(Nt_tot=0)
    with pytest.raises(INVALID):
        import_class("Lamination")(L1=-1.0)


def test_type_still_checked(import_class):
    with pytest.raises(INVALID):
        import_class("Lamination")(L1="a")
    with pytest.raises(INVALID):
        import_class("Lamination")(is_internal=1)


def test_function_source(import_class):
    post = import_class("PostFunction")(run="lambda x: 2 * x")
    assert isinstance(post.run, SourceFunction) and post.run(2) == 4
    assert encode(post)["run"] == {"__function__": "lambda x: 2 * x"}
    assert load(encode(post)) == post
    with pytest.raises(INVALID):
        post.run = "not a function"


def test_import_matrix_from_array(import_class):
    obj = import_class("InputCurrent")(Is=np.array([[1.0, 2.0]]))
    assert type(obj.Is).__name__ == "ImportMatrixVal"
    assert np.array_equal(obj.Is.value, [[1.0, 2.0]])


def test_parent_links(import_class):
    lam = import_class("LamSlotWind")()
    assert not hasattr(lam.winding, "parent")  # Phase 2: no parent links


def test_legacy_compare_paths(import_class):
    surf = import_class("SurfLine")
    segment = import_class("Segment")
    left = surf(line_list=[segment(begin=0, end=1), segment(begin=1, end=2)])
    right = surf(line_list=[segment(begin=0, end=1), segment(begin=1, end=3)])
    assert differences(left, right) == ["self.line_list[1].end"]
    assert differences(left, surf(line_list=[segment()])) == ["len(self.line_list)"]


def test_from_object(import_class):
    """Change of class: the values of the shared fields, copied."""
    SlotW10 = import_class("SlotW10")
    lam = import_class("LamSlotWind")(L1=0.3, slot=SlotW10(W0=1.0, H0=2.0))
    magnet_lam = import_class("LamSlotMag").from_object(lam)
    assert type(magnet_lam) is import_class("LamSlotMag")
    assert magnet_lam.L1 == 0.3 and magnet_lam.slot == lam.slot
    assert magnet_lam.slot is not lam.slot
    plain = import_class("Lamination").from_object(lam)
    assert type(plain) is import_class("Lamination") and plain.L1 == 0.3


def test_init_dict_removed(import_class):
    SlotW10 = import_class("SlotW10")
    for name in ("init_dict", "init_str"):
        with pytest.raises(TypeError, match=name):
            SlotW10(**{name: {}})


def test_copy_and_compare_removed(import_class):
    slot = import_class("SlotW10")()
    with pytest.raises(AttributeError, match="model_copy"):
        slot.copy()
    assert not hasattr(slot, "compare")


def test_custom_setter(import_class):
    """Assigning W3 runs the legacy setter SlotW11._set_W3: W1 and W2 cleared
    (the setter has no lamination), recomputed by the next method given it.
    """
    slot = import_class("SlotW11")(
        W3=0.01, is_cstt_tooth=True, Zs=12, H0=1e-3, W0=2e-3, H1=1e-3, H2=0.02, R1=1e-3
    )
    lam = import_class("LamSlotWind")(Rint=0.1, Rext=0.2, is_internal=False, slot=slot)
    slot.comp_surface(lam=lam)
    W1, W2 = slot.W1, slot.W2
    assert W1 is not None and W2 is not None  # Computed with the lamination
    slot.W3 = 0.005
    assert slot.W3 == 0.005 and (slot.W1, slot.W2) == (None, None)
    slot.comp_surface(lam=lam)
    assert (slot.W1, slot.W2) != (W1, W2)
    with pytest.raises(INVALID):
        slot.W3 = -1.0  # The inner assignment is still validated
