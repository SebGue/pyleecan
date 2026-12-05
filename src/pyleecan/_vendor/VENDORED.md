# Vendored code

Third-party code kept in pyleecan. It is installed under `pyleecan._vendor`, not
as top-level packages, so that it never clashes with the original projects. It
is not generated. Each package is self-contained: it only imports its own
modules (relative imports) and external packages.

## smoot

| | |
|---|---|
| Project | SMOOT, surrogate-based multi-objective optimization (OneraHub) |
| Vendored from | https://github.com/Eomys/smoot, 2026-11-01 (commit 43f486b48 of pyleecan; the commit of the fork was not recorded) |
| License | BSD 3-Clause, [smoot/LICENSE](smoot/LICENSE) |
| Used by | `OptiBayesAlgSmoot` |
| Needs | `smt`, `pymoo` (dependency group `optimization`) |

Local changes: `utils.py` uses the pymoo indicators; modules formatted with
`ruff`; imports made relative.

## swat_em

| | |
|---|---|
| Project | SWAT-EM 0.6.3, winding analysis of electrical machines (Martin Baun) |
| Vendored from | https://gitlab.com/CedMrnl/swat-em.git, 2026-11-01 (commit 46a5f17eb of pyleecan; the commit of the fork was not recorded) |
| License | MIT, [swat_em/LICENSE](swat_em/LICENSE) |
| Used by | `Winding`, `LamSlotWind` |
| Needs | `openpyxl` for the xlsx export only (imported in `export_xlsx`); `PySide6` for the plots only (`plots.py`, imported on demand) |

Subset of the project: winding model, generator, analysis, reports and plots.

Local changes: PyQt and pyqtgraph replaced by PySide6 (`_qtcharts.py`),
xlsxwriter by openpyxl, imported by `export_xlsx` only (not needed to compute a winding);
modules formatted with `ruff`; imports made relative.
The HTML report template (`template/report.html`) is not included.
