"""Compile the Qt Designer files (.ui) and the resources (.qrc) of the GUI.

    uv run python tools/gui/compile_ui.py s_skew.ui      # ui_s_skew.py (one or several)
    uv run python tools/gui/compile_ui.py --all          # every .ui file
    uv run python tools/gui/compile_ui.py --resources    # pyleecan_rc.py (icons, images)

pyside6-uic and pyside6-rcc come with PySide6. The gen_*.py modules (limits and help
texts of the widgets) are edited by hand.
"""

import argparse
import re
import subprocess
from pathlib import Path

GUI = Path(__file__).resolve().parents[2] / "src" / "pyleecan" / "gui"
RESOURCES = GUI / "resources"
FONT = "DejaVu Sans"
HEADER = (
    "# Compiled from {name} by tools/gui/compile_ui.py: edit the .ui file instead\n"
)


def clean(source, name):
    """Compiled source: no header of Qt (its version), absolute imports, font."""
    start = source.index("from PySide6")
    source = HEADER.format(name=name) + "\n" + source[start:]
    first = "from pyleecan.gui.resources import pyleecan_rc\n"
    source = source.replace("import pyleecan_rc\n", first, 1)
    source = re.sub(r"^import pyleecan_rc\n", "", source, flags=re.M)
    # A font existing on every system in the help texts
    source = source.replace("MS Shell Dlg 2", FONT)
    old, new = 'span style=\\" font-size', "span style=\\\" font-family:'{}'; font-size"
    return source.replace(old, new.format(FONT))


def compile_ui(path):
    """Compile a .ui file in the ui_*.py module next to it."""
    output = path.with_name(f"ui_{path.stem}.py")
    command = ["pyside6-uic", str(path)]
    source = subprocess.run(command, capture_output=True, check=True).stdout
    text = source.decode("utf-8").replace("\r\n", "\n")
    output.write_text(clean(text, path.name), encoding="utf-8", newline="\n")
    subprocess.run(["ruff", "format", "-q", str(output)], check=True)
    return output


def compile_resources():
    """Compile the icons and images."""
    output = RESOURCES / "pyleecan_rc.py"
    command = ["pyside6-rcc", str(RESOURCES / "pyleecan.qrc"), "-o", str(output)]
    subprocess.run(command, check=True)
    return output


def find(names):
    """Paths of .ui files given by name or by path."""
    files = {path.name: path for path in sorted(GUI.rglob("*.ui"))}
    for name in names:
        path = Path(name)
        if not path.is_file():
            if path.name not in files:
                raise SystemExit(f"{name}: not found in {GUI}")
            path = files[path.name]
        yield path


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.partition("\n")[0])
    parser.add_argument("files", nargs="*", help=".ui files (name or path)")
    parser.add_argument("--all", action="store_true", help="every .ui file")
    parser.add_argument("--resources", action="store_true", help="icons and images")
    args = parser.parse_args(argv)
    if not (args.files or args.all or args.resources):
        parser.error("give .ui files, --all or --resources")
    for path in sorted(GUI.rglob("*.ui")) if args.all else find(args.files):
        print(compile_ui(path).relative_to(GUI))
    if args.resources:
        print(compile_resources().relative_to(GUI))


if __name__ == "__main__":
    main()
