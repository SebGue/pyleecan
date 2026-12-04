"""Check that ClassInfo rebuilds the class information from the classes."""

from pyleecan._core.class_info import ClassInfo

class_dict = ClassInfo().get_dict()


def test_inherited_properties_and_mothers():
    info = ClassInfo()
    assert info.get_mothers("Arc1") == ["Arc", "Line"]
    assert {"begin", "end", "radius", "prop_dict"} <= set(
        info.get_dict()["Arc1"]["prop_dict"]
    )
    assert "Line" in info.get_base_classes()


def test_prop_types():
    lam = class_dict["LamSlotWind"]["prop_dict"]
    assert lam["Ksfill"]["type"] == "float"
    assert (lam["Ksfill"]["min"], lam["Ksfill"]["max"]) == (0, 1)
    assert lam["winding"]["type"] == "Winding"
    assert class_dict["SurfLine"]["prop_dict"]["line_list"]["type"] == "[Line]"


def test_attributes_section():
    """Attributes section of the documentation: own fields, type, description, unit, default, limits"""
    from pyleecan._core.class_info import attributes_section
    from pyleecan.machine.lam_slot_wind import LamSlotWind
    from pyleecan.slot.slot_w11 import SlotW11

    lines = attributes_section(SlotW11)
    assert lines[:5] == [
        "Attributes",
        "----------",
        "W0 : float",
        "    Slot isthmus width.",
        "    Unit: m; Minimum: 0",
    ]
    assert "Zs : int" not in lines  # Field of Slot, documented there
    assert "W1 : float or None" in lines
    assert "    Default: False" in lines  # H1_is_rad
    lines = attributes_section(LamSlotWind)
    assert "    Default: None; Minimum: 0; Maximum: 1" in lines  # Ksfill
    assert "    Default: Winding()" in lines  # Default factory


def test_attributes_section_every_class():
    """A section for every class with own fields; no field without description"""
    from pyleecan._core.class_info import _own_annotations, attributes_section

    for name, info in class_dict.items():
        cls = info["class"]
        lines = attributes_section(cls)
        own = [field for field in cls.model_fields if field in _own_annotations(cls)]
        headers = [line.split(" : ")[0] for line in lines[2:] if not line.startswith(" ")]
        assert headers == own, name
