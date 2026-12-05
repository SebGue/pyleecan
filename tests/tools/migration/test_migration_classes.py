"""Converter of the user classes v1 -> v2 (pyleecan_migration.classes)."""

import ast
from inspect import cleandoc
import json
import sys
from pathlib import Path

import pytest

from tests.data import REPO_DIR

ROOT = REPO_DIR
sys.path.insert(0, str(ROOT / "tools" / "migration"))

from pyleecan_migration import __main__ as command  # noqa: E402
from pyleecan_migration.convert import MigrationMap  # noqa: E402
from pyleecan_migration.classes import (  # noqa: E402
    V1_PATH,
    absolute_imports,
    convert_classes,
    indent,
    module_name,
    read_class,
)

HEADER = (
    "Variable name,Unit,Description (EN),Size,Type,Default value,Minimum value,"
    "Maximum value,as_dict Type\n"
)
SLOT_CSV = (
    HEADER
    + """W0,m,Slot opening,0,float,"0,01",0,,
name,,Name,0,str,mine,,,
is_open,,Open,0,bool,1,,,
_code,,Private,0,int,2,0,5,
holes,,Holes,,[Hole],,,,
other,,My other class,,MyBore,None,,,
table,,Table,,ndarray,None,,,
data,,Data,,dict,{},,,
,,,,,,,,
Package,Inherit,Methods,Constant Name,Constant Value,Class description,,,
Slot,Slot,comp_surface,VERSION,1,My slot,,,
,,comp_half,IS_SYMMETRICAL,1,,,,
,,get_logger_name,,,,,,
"""
)
BORE_CSV = (
    HEADER
    + """D,m,Size,0,float,None,,,
,,,,,,,,
Package,Inherit,Methods,Constant Name,Constant Value,Class description,,,
Slot,Bore,comp_size,VERSION,1,My bore,,,
"""
)
METHODS = {
    "SlotMine/__init__.py": (
        "from ....Methods.Slot.Slot import SlotCheckError\n\n\n"
        "class MineError(SlotCheckError):\n    pass\n"
    ),
    "SlotMine/comp_surface.py": (
        "# -*- coding: utf-8 -*-\n"
        "from numpy import abs, pi\n"
        "from ....Classes.Arc1 import Arc1\n"
        "from ....Functions.Load.import_class import import_class\n"
        "from ....Methods.Slot.SlotMine import MineError\n\n"
        "K = 2\n\n\n"
        "def comp_surface(self):\n"
        '    """Surface\n\n    of the slot"""\n'
        '    MyBore = import_class("pyleecan.Classes", "MyBore")\n'
        "    if self.W0 > 1:\n"
        '        raise MineError("too large")\n'
        "    line = Arc1(0, 1, (self.W0 + 1))\n"
        "    return K * abs(pi * self.parent.get_Rext()) + self.comp_radius()[0]\n"
    ),
    "SlotMine/comp_half.py": (
        "K = 3\n\n\n"
        "def comp_half(self, n=2, **kwargs):\n"
        "    return K + self.comp_surface() / n\n"
    ),
    "SlotMine/get_logger_name.py": (
        "def get_logger_name(self):\n"
        "    return super(type(self), self).get_logger_name()\n\n\n"
        'if __name__ == "__main__":\n    print(1)\n'
    ),
    "MyBore/comp_size.py": "def comp_size(self):\n    return self.D\n",
}


@pytest.fixture
def user(tmp_path):
    (tmp_path / "SlotMine.csv").write_text(SLOT_CSV, encoding="utf-8")
    (tmp_path / "MyBore.csv").write_text(BORE_CSV, encoding="utf-8")
    for name, source in METHODS.items():
        path = tmp_path / "Methods" / "Slot" / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(source, encoding="utf-8")
    return tmp_path


def convert(user, **kwargs):
    files, converter = convert_classes(
        [user], [user / "Methods"], package="my_package", **kwargs
    )
    for source in files.values():
        ast.parse(source)
    return files, converter


def test_fields(user):
    source = convert(user)[0]["slot_mine.py"]
    for line in (
        "class SlotMine(Slot):",
        "W0: float = Field(default=0.01, ge=0)",
        '"""Slot opening [m]"""',  # The unit at the end of the description
        'name: str = "mine"',
        "is_open: bool = True",
        'code: int = Field(default=2, alias="_code", ge=0, le=5)',
        "holes: list[Hole] = Field(default_factory=list)",
        "other: MyBore | None = None",
        "table: NDArray | None = None",
        "data: dict[str, Any] = Field(default_factory=dict)",
        "IS_SYMMETRICAL: ClassVar = 1",
        "from my_package.my_bore import MyBore",
        "from pyleecan.slot import Hole, Slot",
    ):
        assert line in source, line
    assert "VERSION" not in source


def test_fields_described(user):
    """Attributes section as pyleecan writes it, docstrings below the fields; the descriptions read without the
    source."""
    from pyleecan._core.class_info import attributes_section
    from pyleecan._core.docstring_sections import section_span

    source = convert(user)[0]["my_bore.py"]
    assert "    D : float or None, default None\n        Size [m]\n" in source
    assert (
        '"""Size [m]"""' in source
    )  # Docstring below the field (hover of the editors)
    namespace = {"__name__": "my_package.my_bore"}
    exec(compile(source, "<no source>", "exec"), namespace)  # inspect finds no source
    cls = namespace["MyBore"]
    assert cls.model_fields["D"].description == "Size [m]"
    lines = cleandoc(cls.__doc__).splitlines()
    start, end = section_span(lines, "Attributes")
    assert lines[start:end] == attributes_section(cls)


def test_methods(user):
    """Containers as arguments, names of the modules kept apart."""
    source = convert(user)[0]["slot_mine.py"]
    for line in (
        "def comp_surface(self, lam=None):",
        "lam.get_Rext()) + self.comp_radius(lam=lam)[0]",
        "def comp_half(self, n=2, lam=None, **kwargs):",
        "return _comp_half_K + self.comp_surface(lam=lam) / n",
        "line = Arc1(begin=0, end=1, radius=(self.W0 + 1))",
        "super().get_logger_name()",
        "class MineError(SlotCheckError):",
        "        from numpy import abs\n",  # Hides a builtin: in the method
        "        from my_package.my_bore import MyBore",
    ):
        assert line in source, line
    for text in ("import_class", "self.parent", "__main__", "import MineError"):
        assert text not in source, text


def test_package(user):
    files, converter = convert(user)
    assert "from my_package.slot_mine import SlotMine" in files["__init__.py"]
    assert not converter.unchanged
    kinds = {item["kind"] for item in converter.reports["SlotMine"].todo}
    assert "parent" in kinds  # The replacement is reported


def test_missing_method(user):
    (user / "Methods/Slot/SlotMine/comp_half.py").unlink()
    _, converter = convert(user)
    messages = [item["message"] for item in converter.reports["SlotMine"].todo]
    assert any("comp_half: file not found" in message for message in messages)


def test_modified_class(tmp_path):
    """A pyleecan class: subclass with the changes only, nothing if unchanged."""
    v1 = json.loads(V1_PATH.read_text(encoding="utf-8"))
    shaft = v1["Shaft"]
    rows = [
        f"{name},,,0,{spec[0]},{spec[1]},{spec[2]},{spec[3]},"
        for name, spec in shaft["properties"].items()
    ]
    tail = (
        ",,,,,,,,\nPackage,Inherit,Methods,Constant Name,Constant Value,"
        "Class description,,,\nMachine,,{},VERSION,1,Shaft,,,\n"
    )
    methods = list(shaft["methods"])
    table = "".join(f",,{method},,,,,,\n" for method in methods[1:])
    path = tmp_path / "Shaft.csv"
    path.write_text(HEADER + "\n".join(rows) + "\n" + tail.format(methods[0]) + table)
    files, converter = convert_classes([path], package="my_package")
    assert converter.unchanged == ["Shaft"] and list(files) == ["__init__.py"]

    rows.append("key,m,Key width,0,float,0.005,0,,")
    path.write_text(
        HEADER
        + "\n".join(rows)
        + "\n"
        + tail.format(methods[0])
        + table
        + ",,comp_key,,,,,,\n"
    )
    folder = tmp_path / "Methods" / "Machine" / "Shaft"
    folder.mkdir(parents=True)
    (folder / "comp_key.py").write_text("def comp_key(self):\n    return self.key\n")
    files, converter = convert_classes(
        [path], [tmp_path / "Methods"], package="my_package"
    )
    source = files["my_shaft.py"]
    assert "class MyShaft(Shaft):" in source
    assert "key: float" in source and "def comp_key(self):" in source
    for name in shaft["properties"]:
        assert f"    {name}:" not in source
    kinds = {item["kind"] for item in converter.reports["Shaft"].todo}
    assert "subclass" in kinds


def test_side_by_side_csv(tmp_path):
    """First layout of the CSV files: the two tables side by side."""
    path = tmp_path / "Mine.csv"
    path.write_text(
        HEADER.strip()
        + ",Package,Inherit,Methods,Constant Name,Constant Value,Class description\n"
        "a,,First,0,float,1,,,,Slot,Slot,run,VERSION,1,My class\n"
        "b,,Second,0,int,2,,,,,,stop,,,\n"
    )
    legacy = read_class(path)
    assert [p["name"] for p in legacy.properties] == ["a", "b"]
    assert legacy.methods == ["run", "stop"]
    assert (legacy.package, legacy.mother, legacy.desc) == ("Slot", "Slot", "My class")


def test_not_a_class(tmp_path):
    path = tmp_path / "data.csv"
    path.write_text("a,b\n1,2\n")
    with pytest.raises(ValueError):
        read_class(path)


def test_relative_imports():
    source = (
        "from .... import __version__\nfrom ....Classes.Arc1 import (\n    Arc1,\n)\n"
    )
    parts = ["pyleecan", "Methods", "Slot", "SlotMine"]
    assert absolute_imports(source, parts) == (
        "from pyleecan import __version__\nfrom pyleecan.Classes.Arc1 import (\n    Arc1,\n)\n"
    )


def test_indent():
    """The text of a string on several lines is kept, not the one of a docstring."""
    source = 'def f(self):\n    """Doc\n    string"""\n    return """a\nb"""'
    assert indent(source) == (
        '    def f(self):\n        """Doc\n        string"""\n        return """a\nb"""'
    )


def test_command(user, capsys):
    output = user / "my_package"
    arguments = [str(user / "SlotMine.csv"), str(user / "MyBore.csv"), "--methods"]
    arguments += [str(user / "Methods"), "--output", str(output)]
    assert command.main(["classes", *arguments]) == 0
    assert sorted(path.name for path in output.iterdir()) == [
        "__init__.py",
        "my_bore.py",
        "slot_mine.py",
    ]
    assert "SlotMine -> SlotMine" in capsys.readouterr().out


def test_command_code(user, capsys):
    """The code using the user classes imports them from their package."""
    script = user / "scripts" / "script.py"
    script.parent.mkdir()
    script.write_text("from pyleecan.Classes.SlotMine import SlotMine\n")
    arguments = [str(script.parent), "--classes", str(user), "--write"]
    arguments += ["--methods", str(user / "Methods")]
    with pytest.raises(SystemExit):
        command.main(arguments)
    assert "--classes needs --package" in capsys.readouterr().err
    assert command.main([*arguments, "--package", "my_package"]) == 0
    assert script.read_text() == "from my_package.slot_mine import SlotMine\n"


@pytest.mark.parametrize(
    "name, expected",
    [
        ("SlotMine2", "slot_mine2"),  # The rule
        ("LUTdqGrid", "lut_dq_grid"),  # After the module of LUTdq (not lu_tdq_grid)
        ("OPdqMine", "op_dq_mine"),
        ("Data1DMine", "data_1d_mine"),
        ("SlotW11Mine", "slot_w11_mine"),  # The longest class name
        ("Slotted", "slotted"),  # Not a class name followed by a word
        ("LUTdq", "lut_dq"),
    ],
)
def test_module_name(name, expected):
    """Module of a user class: the module of the v2 class its name starts with."""
    assert module_name(name, MigrationMap().classes) == expected


def test_module_name_file(tmp_path):
    """The file written is the module imported by __init__.py."""
    csv = HEADER + ",,,,,,,,\nPackage,Inherit,Methods,Constant Name,Constant Value,"
    csv += "Class description,,,\nOutput,LUTdq,,VERSION,1,My table,,,\n"
    (tmp_path / "LUTdqGrid.csv").write_text(csv, encoding="utf-8")
    files = convert(tmp_path)[0]
    assert sorted(files) == ["__init__.py", "lut_dq_grid.py"]
    assert files["__init__.py"] == "from my_package.lut_dq_grid import LUTdqGrid\n"
