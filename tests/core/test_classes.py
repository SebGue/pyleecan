# v2
from collections.abc import Mapping

import pytest
from pydantic import ValidationError

from pyleecan.Classes_pydantic._class_info import PYLEECAN_BASES, ClassInfo
from pyleecan.Classes_pydantic._import import import_class
from pyleecan.classes_common.errors import (
    CheckMaxError,
    CheckMinError,
    CheckTypeError,
    InitUnKnowClassError,
)
from Tests.New.find import PYTHON_TYPE, find_test_value

# Get the dict of all the classes and their information
gen_dict = ClassInfo().get_dict()  # dict of class dict
# Remove one list level (packages Machine, Simulation, Material...)
class_list = list(gen_dict.values())
# The classes are resolved by their CSV name (import_class accepts the legacy
# names of the renamed classes, e.g. Norm_ref -> NormRef)


class _ClassNamespace(Mapping):
    """Pyleecan classes by name, to evaluate the CSV default values (e.g. "Segment()")"""

    def __getitem__(self, name):
        try:
            return import_class(name)
        except InitUnKnowClassError:
            raise KeyError(name) from None

    def __iter__(self):
        return iter(())

    def __len__(self):
        return 0


CLASSES = _ClassNamespace()

# Errors raised by an invalid value: legacy check errors (legacy layer) or
# pydantic ValidationError
TYPE_ERRORS = (CheckTypeError, ValidationError)
MIN_ERRORS = (CheckMinError, ValidationError)
MAX_ERRORS = (CheckMaxError, ValidationError)

"""
This test check that all the classes matches the current documentation
It makes sure that the class generator works and was run
"""


@pytest.mark.parametrize("class_dict", class_list)
def test_class_set_None(class_dict):
    """Check that _set_None set to None every non pyleecantype properties"""

    test_obj = import_class(class_dict["name"])()
    test_obj._set_None()
    prop_list = class_dict["properties"]
    for prop in prop_list:
        # ndarray set as None are set as array([])
        if prop["type"] in PYTHON_TYPE or prop["type"] == "ndarray":
            assert test_obj.__getattribute__(prop["name"]) == None


@pytest.mark.parametrize("class_dict", class_list)
def test_class_inherit(class_dict):
    """Check if the class inherit of its mother class"""
    if class_dict["mother"] != "":
        assert (
            issubclass(import_class(class_dict["name"]), import_class(class_dict["mother"]))
            == True
        )
    else:
        assert issubclass(import_class(class_dict["name"]), PYLEECAN_BASES) == True


@pytest.mark.parametrize("class_dict", class_list)
def test_class_methods(class_dict):
    """Check if the class has all its methods"""
    test_obj = import_class(class_dict["name"])()

    meth_list = class_dict["methods"]
    for meth in meth_list:
        meth = meth.split(".")[-1]  # Get the methods name if in a folder

        # Check if the method exists, shouldn't be raised because of the class generator
        assert hasattr(import_class(class_dict["name"]), meth) == True, (
            class_dict["name"] + " has no method: " + meth
        )

        meth_obj = getattr(import_class(class_dict["name"]), meth)
        assert not isinstance(meth_obj, property), meth_obj.fget("")


@pytest.mark.parametrize("class_dict", class_list)
def test_class_type_float(class_dict):
    """Check if the setter is type sensitive for float"""
    test_obj = import_class(class_dict["name"])()

    prop_list = class_dict["properties"]
    for prop in prop_list:
        value = find_test_value(prop, "float")
        msg = "Error for class " + class_dict["name"] + " with " + prop["name"]
        # Check the doc to know if it should raise an error or not
        if prop["type"] in ["float", "complex", "", None]:
            # No error expected
            test_obj.__setattr__(prop["name"], value)

            assert test_obj.__getattribute__(prop["name"]) == value, msg
        elif (
            prop["type"] == "int"
            and prop["min"] not in ["", None]
            and prop["max"] not in ["", None]
            and prop["min"] == prop["max"]
        ):
            # Integer with only one value possible => find_test_value returns this value as float so it passes
            test_obj.__setattr__(prop["name"], value)
            assert test_obj.__getattribute__(prop["name"]) == value, msg
        else:
            # CheckTypeError expected
            with pytest.raises(TYPE_ERRORS):
                # print(msg + " value " + str(value) + " type " + str(type(value)))
                test_obj.__setattr__(prop["name"], value)


@pytest.mark.parametrize("class_dict", class_list)
def test_class_min(class_dict):
    """Check if the setter respect the specified min"""
    # Setup
    test_obj = import_class(class_dict["name"])()

    prop_list = class_dict["properties"]
    for prop in prop_list:
        if prop["min"] not in ("", None) and prop["type"] in ["float", "int"]:
            min_val = eval(prop["type"] + "(" + str(prop["min"]) + ")")
            # Test Ok
            test_obj.__setattr__(prop["name"], min_val)
            assert test_obj.__getattribute__(prop["name"]) == min_val, (
                "Error for class "
                + class_dict["name"]
                + " for property: "
                + prop["name"]
            )

            # Test Fail
            with pytest.raises(MIN_ERRORS):
                test_obj.__setattr__(prop["name"], min_val - 1)


@pytest.mark.parametrize("class_dict", class_list)
def test_class_max(class_dict):
    """Check if the setter respect the specified max"""
    # Setup
    test_obj = import_class(class_dict["name"])()

    prop_list = class_dict["properties"]
    for prop in prop_list:
        if prop["max"] not in ("", None) and prop["type"] in ["float", "int"]:
            max_val = eval(prop["type"] + "(" + str(prop["max"]) + ")")
            # Test Ok
            test_obj.__setattr__(prop["name"], max_val)
            assert test_obj.__getattribute__(prop["name"]) == max_val, (
                "Error for class "
                + class_dict["name"]
                + " for property: "
                + prop["name"]
            )

            # Test Fail
            with pytest.raises(MAX_ERRORS):
                test_obj.__setattr__(prop["name"], max_val + 1)


@pytest.mark.parametrize("class_dict", class_list)
def test_class_copy(class_dict):
    """Check if the copy method is correct"""

    test_obj = import_class(class_dict["name"])()
    result = test_obj.copy()
    assert test_obj == result


if __name__ == "__main__":
    # for class_dict0 in class_list:
    #     # test_class_as_dict(class_dict0)

    #     test_class_inherit(class_dict0)

    test_class_as_dict(class_list[116])

    # test_class_init_default(class_list[179])
