# Tests

`tests/` mirrors the repository:

| Folder | Content |
|---|---|
| `src_pyleecan/<package>` | unit and non-regression tests of `src/pyleecan/<package>` (`_core`: `core`): short, the smallest simulation showing the feature, with a checked value |
| `conventions/` | rules over the whole code (layout, docstrings, imports, names) |
| `docs/` | the code of the pages of this documentation |
| `tools/`, `tutorials/`, `packaging/` | the tools, the tutorials, the wheel |
| `validation/` | long comparisons with publications or other codes, run on demand |
| `data/` | files and helpers of the tests (`from tests.data import TEST_DATA_DIR`) |

A test module is named after the module it tests: `test_<module>[_<feature>].py`
(`magnetics/test_mag_femm_periodicity.py`).

## Markers

| Marker | Meaning |
|---|---|
| `slow`, `very_slow` | more than 5 s, more than 1 min |
| `femm`, `gmsh`, `elmer` | needs the program (skipped without it) |
| `gui` | test of the GUI |

The CI runs the fast tests on Windows and Linux (Python 3.11 and 3.14) and the short FEMM tests on Linux with
FEMM 5.0.

## Rules

- No window: the tests run with `MPLBACKEND=Agg` and `QT_QPA_PLATFORM=offscreen` (set by `tests/conftest.py`).
- The tests write in `tmp_path`, never in the repository; the folder of the user is a temporary one.
- A fix comes with the test which failed before it.

## Coverage

```
uv run pytest -m "not slow and not very_slow and not femm and not elmer" --cov=pyleecan --cov-report=html
```

The fast tests cover 74 % of the lines (2026-12-05); the CI fails below 72 % (`fail_under` of
`[tool.coverage.report]` in `pyproject.toml`, on Ubuntu with Python 3.14), raised when the coverage grows. A run of
a few tests with `--cov` reports the floor as failed: only the whole fast suite is compared with it. The coverage per
package and the code never run: `docs/v2/coverage.md`.
