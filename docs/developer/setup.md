# Setup

The project is managed with [uv](https://docs.astral.sh/uv/) (`pyproject.toml`, `uv.lock`); Python 3.11 to 3.14.

```
git clone https://github.com/Eomys/pyleecan
cd pyleecan
uv sync --all-extras          # Environment in .venv, with the test tools
uv run pytest tests/src_pyleecan/slot
```

| Task | Command |
|---|---|
| fast tests (as the CI) | `uv run pytest -m "not slow and not very_slow and not femm and not elmer"` |
| one Python version | `uvx --with tox-uv tox -e 3.11` |
| lint, format | `uvx ruff check`, `uvx ruff format` (not the GUI) |
| types | `uv run ty check` |
| documentation | `uv run --group docs sphinx-build -W -j auto docs docs/_build/html` |
| GUI | `uv run pyleecan` |

The GUI is in PySide6: the `ui_*.py` modules are compiled from the `.ui` files by `tools/gui/compile_ui.py`.

A change comes with its test, an entry in `CHANGELOG.md`, and no warning of `ruff`, `ty` or the documentation.
