"""Tests for empty container literals in inlined methods."""


import pytest

from pyleecan.Generator.ClassGenerator.New.modernize import _replace_empty_containers


def test_empty_calls_are_replaced_without_altering_other_text():
    source = (
        "def method(self):\n"
        "    text = 'dict() list()'\n"
        "    values = list()  # dict() list()\n"
        "    data = dict(\n"
        "    )\n"
        "    return text, values, data, list((1,)), dict(a=1)\n"
    )
    transformed = _replace_empty_containers(source)
    assert "values = []  # dict() list()" in transformed
    assert "data = {}" in transformed
    assert "'dict() list()'" in transformed
    assert "list((1,)), dict(a=1)" in transformed
    namespace = {}
    exec(transformed, namespace)
    assert namespace["method"](None) == ("dict() list()", [], {}, [1], {"a": 1})


@pytest.mark.parametrize(
    "source",
    [
        "def method(self, list):\n    return list()\n",
        "def method(self):\n    list = lambda: 7\n    return list()\n",
        "def method(self):\n    from custom import dict\n    return dict()\n",
        "def method(self):\n    try:\n        pass\n    except Exception as list:\n        return list()\n",
        "def method(self):\n    return list( # keep\n    )\n",
    ],
)
def test_shadowed_or_commented_calls_are_preserved(source):
    assert _replace_empty_containers(source) == source


def test_module_binding_blocks_rewrite():
    source = "def method(self):\n    return list(), dict()\n"
    assert _replace_empty_containers(source, {"list"}) == (
        "def method(self):\n    return list(), {}\n"
    )
