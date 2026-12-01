"""Step 6 review of the converter (pyleecan to Motor-CAD): bugs found by ty."""

from os.path import join

import pytest

from pyleecan._core.incomplete import incomplete_object
from pyleecan._core.io.load import load
from pyleecan.interfaces.motorcad.convert_mc import ConvertMC
from pyleecan.interfaces.motorcad.rule_complex import RuleComplex
from pyleecan.interfaces.motorcad.rule_simple import RuleSimple
from pyleecan.definitions import DATA_DIR
from pyleecan.machine.notch_even_dist import NotchEvenDist
from pyleecan.slot.hole_m62 import HoleM62
from pyleecan.slot.slot_m19 import SlotM19
from pyleecan.slot.ventilation_circ import VentilationCirc
from pyleecan.slot.ventilation_polar import VentilationPolar


@pytest.fixture
def converter():
    machine = load(join(DATA_DIR, "machine", "Toyota_Prius.json"))
    return ConvertMC(machine=machine, is_P_to_other=True)


def test_needed_machine():
    with pytest.raises(ValueError, match="You must set machine"):
        ConvertMC().convert_hole_to_other()


@pytest.mark.parametrize(
    "duct, name",
    [
        (VentilationCirc(), "Rotor_Circular_Ducts"),
        (VentilationPolar(), "Rotor_Arc_Ducts"),
    ],
)
def test_duct(converter, duct, name):
    converter.machine.rotor.axial_vent = [duct]
    converter.convert_duct_to_other(is_stator=False)
    assert name in converter.other_dict["[Through_Vent]"].values()


@pytest.mark.parametrize(
    "is_rad, name", [(False, "Embedded_Parallel"), (True, "Embedded_Radial")]
)
def test_hole_m62(converter, is_rad, name):
    hole = incomplete_object(HoleM62, W0_is_rad=is_rad)
    converter.machine.rotor.hole = [hole]
    converter.convert_hole_to_other()
    assert name in str(converter.other_dict)


def test_notch(converter):
    notch = NotchEvenDist(notch_shape=SlotM19())
    converter.machine.rotor.notch = [notch]
    converter.select_notch_rules(is_stator=False)
    assert len(converter.rules_list) > 0


def test_winding_layer():
    """The dict of the other rules was lost (None)"""
    rule = RuleComplex(fct_name="winding_layer", folder="MotorCAD")
    other_dict = {"[Dimensions]": {"a": 1}}
    assert rule.convert_to_other(other_dict, None, {}) is other_dict


def test_rule_without_path():
    with pytest.raises(ValueError, match="You must set P_obj_path"):
        RuleSimple().convert_to_other({}, None, {})
