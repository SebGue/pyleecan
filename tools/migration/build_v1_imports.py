"""Write the table of the errors of the v1 imports (``pyleecan._core.v1_imports``).

    uv run python tools/migration/build_v1_imports.py

From ``migration_map.json``: to run after a change of the map (checked by
``tests/src_pyleecan/core/test_v1_imports.py``).
"""

import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
MAP = ROOT / "tools/migration/pyleecan_migration/migration_map.json"
TABLE = ROOT / "src/pyleecan/_core/v1_imports.json"


def replacement(spec):
    """What to use in v2, from an entry of the migration map."""
    if "to" in spec:
        module, _, name = spec["to"].partition(":")
        return f"from {module} import {name}"
    if "method" in spec:
        text = f"method {spec['method']}"
        if "module" in spec:
            holder = spec["method"].partition(".")[0]
            text += f" (from {spec['module']} import {holder})"
        return f"{text}, {spec['note']}" if "note" in spec else text
    if "class_constant" in spec:
        return f"class constant {spec['class_constant']}"
    text = f"removed, {spec['removed']}"
    return f"{text} (value: {spec['value']})" if "value" in spec else text


def build():
    """{v1 module: {name: replacement}}."""
    data = json.loads(MAP.read_text(encoding="utf-8"))
    table = {}
    for module, names in data["imports"].items():
        if module.startswith("pyleecan."):
            table[module] = {name: replacement(spec) for name, spec in names.items()}
    for module, target in data["modules"].items():
        table.setdefault(module, {})["*"] = f"module {target}"
    return dict(sorted(table.items()))


def text():
    """Content of the table."""
    return json.dumps(build(), indent=0) + "\n"


if __name__ == "__main__":
    TABLE.write_bytes(text().encode("utf-8"))
    print(TABLE)
