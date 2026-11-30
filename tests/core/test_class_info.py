"""Check that ClassInfo rebuilds the class information from the classes."""

from pyleecan.Classes_pydantic._class_info import ClassInfo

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
