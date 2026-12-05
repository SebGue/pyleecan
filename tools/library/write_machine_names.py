"""Write the names of the machines of the library, by class, for the types of ``load_machine``.

    uv run python tools/library/write_machine_names.py           # rewrite the module
    uv run python tools/library/write_machine_names.py --check   # exit code 1 if it is outdated

``src/pyleecan/_core/io/machine_names.py`` holds a ``Literal`` of the names of each subfolder of
``library/machine`` (one class of machine by subfolder): the overloads of ``load_machine`` give the
class of the machine from its name (``load_machine("Toyota_Prius")``: a ``MachineIPMSM`` for the
editors and ty). ``tests/tools/library/test_write_machine_names.py`` checks that it is up to date.
"""

import argparse
import json
import sys
from pathlib import Path

REPO_DIR = Path(__file__).resolve().parents[2]
"""Root of the repository"""
MACHINE_DIR = REPO_DIR / "src" / "pyleecan" / "library" / "machine"
"""Machines of the library, a subfolder by class"""
MODULE_PATH = REPO_DIR / "src" / "pyleecan" / "_core" / "io" / "machine_names.py"
"""Module written by the tool"""


def machine_classes():
    """{class name: sorted names of its machines} of the library, by subfolder."""
    classes = {}
    for folder in sorted(path for path in MACHINE_DIR.iterdir() if path.is_dir()):
        files = sorted(folder.glob("*.json"))
        if not files:
            continue
        kinds = {
            json.loads(path.read_text(encoding="utf-8-sig"))["__class__"]
            for path in files
        }
        if len(kinds) != 1:
            raise ValueError(
                f"{folder.name}: one class of machine by subfolder, not {sorted(kinds)}"
            )
        classes[kinds.pop()] = [path.stem for path in files]
    return dict(sorted(classes.items()))


def module_source():
    """Source of the module of the names."""
    lines = [
        '"""Names of the machines of the library by class, for the types of ``load_machine``.',
        "",
        "Written by ``tools/library/write_machine_names.py`` from ``library/machine``: do not edit.",
        '"""',
        "",
        "from typing import Literal",
    ]
    for cls, names in machine_classes().items():
        if len(names) == 1:  # As ruff formats it
            lines += ["", f'{cls}Name = Literal["{names[0]}"]']
        else:
            lines += ["", f"{cls}Name = Literal["]
            lines += [f'    "{name}",' for name in names]
            lines += ["]"]
        lines.append(f'"""Machines of the library of class {cls}"""')
    return "\n".join(lines) + "\n"


def main(argv=None):
    """Command line: rewrite the module, or check it (``--check``)."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--check", action="store_true", help="check the module only")
    args = parser.parse_args(argv)
    source = module_source()
    current = MODULE_PATH.read_text(encoding="utf-8") if MODULE_PATH.exists() else ""
    if args.check:
        if current != source:
            print(f"{MODULE_PATH.relative_to(REPO_DIR).as_posix()} is outdated")
            return 1
        return 0
    with open(MODULE_PATH, "w", encoding="utf-8", newline="\n") as file:
        file.write(source)
    print(f"{MODULE_PATH.relative_to(REPO_DIR).as_posix()} written")
    return 0


if __name__ == "__main__":
    sys.exit(main())
