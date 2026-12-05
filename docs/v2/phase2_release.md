# Phase 2: the pyleecan v2 release

Status: **in progress** (from 2026-11-28, branch `release_v2`).
Overview: [roadmap.md](roadmap.md). Before: [phase1_benchmark.md](phase1_benchmark.md).
Detailed tasks: [backlog.md](backlog.md#phase-2). Decisions still open:
[backlog.md](backlog.md#open-decisions-for-the-v2-release).

Phase 2 keeps the pydantic backend, removes the legacy code, the CSV files and
the compatibility layer, and moves the repository to its final layout. The
class definitions become the single source.

Working rules: one commit per increment; the legacy folders are not touched
until the switch (Step 4), each file is renamed once.

The switch was done on 2026-11-30: the paths below are those of before it (old and
new paths: `tools/migration/name_map.csv`).

## Steps

Proposed order; Steps 6 to 8 can run in parallel with the others. Steps 10 to 13 (performance,
FEMM 5.0, tests, look-up tables) come before the release itself, the last items of Step 9 (added by
the maintainer, 2026-11-30 and 2026-12-02).

| Step | Status |
|---|---|
| 0. Pydantic backend accepted | done |
| 1. Dataclass backend deleted | done |
| 2. Absolute imports | done |
| 3. Names | done |
| 4. Switch to the final layout | done |
| 5. Legacy compatibility layer removed | done |
| 6. Carried over from Phase 1 (type hints, GUI validation) | done, except the comparison of the GUI with v1 |
| 7. Tests and configuration | done, except the skipped tests of FEMM, LUT and Elmer |
| 8. Data, packaging, executables | done, except the executables |
| 9. Documentation, migration tool, release | to do |
| 10. Performance (before the release) | done |
| 11. FEMM 5.0 (before the release) | in progress |
| 12. Tests: non-regression apart from validation, short (before the release) | to do |
| 13. Look-up tables: `LUTdq` on a grid, losses split by model (before the release) | in progress |
| 14. Use cases: validation and non-regression on the same definitions | in progress (maintainer, 2026-12-02) |
| 15. Mechanical model: `structural` -> `mechanics` (done), modal, vibration, noise (before the release) | in progress |
| 16. Unused code: methods, fields, tests never used, deleted or wired (before the release) | to do |
| 17. Variables possibly unbound: ty `possibly-unresolved-reference` in every package (before the release) | in progress |
| 18. Conventions and standards: lint rules, public API and its stability, project files (before the release) | in progress |

### Step 0: pydantic backend accepted — done

- [x] Parent links removed from the pydantic classes (2026-11-28): the
      methods, functions and GUI pass the containers the tests and the
      benchmark still read from the parents (frame, skew, end winding,
      equivalent circuit, operating point, FEMM / GMSH drawing, labels).
- [x] Benchmark acceptance (2026-11-28, pydantic / legacy, threshold):
      first rerun without the parent links, `build_geometry` 4.7 (3,
      missed), 37 machine files 2.2 (2, missed), simulations 0.9 and 1.3
      (1.5, met); after the fast paths of the legacy layer (number and
      object values, the field names checked before `getattr_static`):
      `build_geometry` 2.2, 37 files 1.0, simulations 1.06 and 1.24: met.
- [x] Public import form: `from ...slot import SlotW11` (lazy sub-package
      `__init__.py`, 2026-11-29).

### Step 1: dataclass backend deleted — done

- [x] (2026-11-29) `Classes_new`, `Functions_new`, `GUI_new`, dacite and the
      `--backend` option deleted: (A) vendored code in `src/pyleecan/_vendor/`;
      (B) `Functions_pydantic` hand-written; (C) `GUI_pydantic` hand-written, its
      `Gen_*` modules generated; (D) the class generator builds
      `Classes_pydantic` only, `Methods_new` imports the pydantic names; (E) one
      backend in the tests, dead generator tests removed. The generated classes
      are unchanged; folder-mode loading fixed on the way (details in the
      backlog).

### Step 2: absolute imports — done

- [x] (2026-11-29) Classes, functions, GUI and `classes_common`; enforced by `ruff`
      (`TID252`) and a test. `Methods_new` (inlined at the switch) and `_vendor`
      keep relative imports.

### Step 3: names — done

- [x] Class modules (2026-11-29): no `_` before a number (`slot_w11`, `arc1`),
      `machine_syrm`, `slot_w_lsrpm`, `hole_m_lsrpm`.
- [x] **Every folder and module in lowercase snake_case** (2026-11-30, with the switch), not only the Python
      packages of `src`: `tests/` (2026-11-29: 42 folders and 248 files of
      `Tests/New` with capitals, `Methods/Slot/test_SlotW11_meth.py`), `docs/`,
      `tutorials/`, `data/`, GUI resources. Kept: class names, names of the
      machine and material files (known to the users), folders of the user
      directory.
- [x] Table old -> new of every file prepared (2026-11-29):
      [names.md](names.md), `tools/migration/name_map.csv`; nothing renamed yet,
      names decided.
- [x] Functions, methods and GUI packages and modules: one mapping old -> new
      name (`name_map.csv`), used for the migration map, the release note and the rename
      commits.
- [x] Checked by `ruff` (`N999`) and a test on the folder names
      (`tests/conventions/test_names.py`). Case-only
      renames (`Tests` -> `tests`) need a complete move in one commit on
      Windows.

### Step 4: switch to the final layout — done

- [x] Git history procedure: octopus merge, tested locally and on GitHub
      (2026-11-29, backlog).
- [x] Scripts of the switch, from the name mapping (2026-11-29): final tree
      (`switch_tree.py`) and commits (`switch_history.py`), tried in throwaway clones
      (backlog).
- [x] Switch done on the branch (2026-11-30): legacy code tagged
      (`v2-before-switch`), then deleted with the CSV files and the generator.
- [x] Branch `legacy`, created at the switch from upstream `master` (1e940df98, last
      v1 fixes included), kept as it is (no planned maintenance).
- [x] Migration map (old -> new) extracted from the generator tables
      (2026-11-29): `tools/migration/pyleecan_migration/migration_map.json`, rebuilt and checked
      against the code by `build_migration_map.py` until the switch.
- [x] No alias of the old imports (2026-11-30): the deprecated functions, modules
      and aliases are deleted; an old import raises an error naming the new one
      (`_core/v1_imports.py`). Load and save as one class each: Step 8.

### Step 5: legacy compatibility layer removed

- [x] Parent fallbacks and their helpers removed, the container arguments are
      required where the method always needs them (2026-11-30, backlog).
- [x] `None` only in the fields typed `X | None`, `-1` is no default value any more
      (2026-11-30, backlog); incomplete objects (files, GUI) until Step 6.
- [x] `copy`, `compare`, `init_dict=` / `init_str=`, `_package` removed (2026-11-30).
- [x] Value conversions of `LegacyModel` sorted: in `PyleecanModel`, loading only, or
      removed (2026-11-30, backlog).
- [x] `as_dict` / `from_dict` and `LegacyModel` deleted (2026-11-30, with the file format).
- [x] Parent fallback of the loggers and base `get_logger` removed (2026-11-30).
- [x] Benchmark without the legacy layer (2026-11-30, v2 / v1): `build_geometry` 1.4 (accepted
      3), 37 machine files 1.8 (2), copy 0.75, save 0.4, `LamSlotWind()` 0.5. No need to:
      if a
      scenario misses its acceptance figure (`build_geometry` above 3 times
      legacy first), investigate skipping the validation where the values
      are already valid: objects built by the methods from validated data
      (`model_construct`), narrower validators of the geometry classes,
      validation on assignment relaxed per class. Validation kept on every
      user input (constructor, assignment, load).

### Step 6: carried over from Phase 1

- [x] Type hints left by Steps 14 and 15: `ty` at 287 diagnostics on
      `Methods_new` and 126 on `Functions_new` (2026-11-28, vendored code
      included); review lists in the backlog; package by package (`_core`,
      `geometry`, `slot`, `machine`, the rest), each one checked by the CI at zero.
      [x] `_core`, `geometry`, `slot`, `machine`, `simulation`, `mesh`, `loss`, `output`, `electrical`, `converter`, `scidatatool` and the small
      packages (2026-11-30); all of `src/pyleecan`, but `_vendor` and the `ui_*` modules.
- [x] (2026-11-30) Type hints of the GUI: widgets, dialogs and their slots, checked with
      `ty`; the generated Qt Designer modules (`Ui_*`) excluded or typed by
      their generator.
- [x] GUI input validation on the target model (Step 17): decided (2026-11-30): a page
      edits a draft, given to the machine when it is valid; errors per field; an
      unfinished machine can be saved. [x] Field layer, trial page `SlotW10` (backlog),
      accepted; missing fields shown after a first Next. [x] Slots, magnets, notches, poles,
      holes, conductors, bars, ventilations, bores, dimensions, lamination,
      materials, simulation; `allow_incomplete`, `_set_None` and the `gen_*` files removed
      (2026-11-30). The pages from a DXF file edit the object itself.
- [ ] The machines built with the GUI give the same dump as with the legacy
      GUI: checked for one edited machine (Step 18), to extend before the legacy
      GUI is deleted.

### Step 7: tests and configuration

Today (2026-11-29, `Tests/New`): 445 files; 46 markers declared in `pytest.ini`, several used once or not
at all, one misspelled (`DEV` for `dev`); 44 `skip` and 6 `failed` marks; 2
collection errors in `Functions` (fixed since); 136 failures of the older generator tests
(removed since, Step 1);
no coverage measure, no parallel run, no CI. `tox.toml` listed Python 3.9 to
3.13 and installed an external SciDataTool (replaced since).

- [x] Coverage measured first (`pytest-cov`, 2026-11-30): 74 % with the fast tests (per
      package in the backlog).
- [x] Tests organized as the package (`tests/src_pyleecan/slot/`, `tests/src_pyleecan/machine/`, ...), with separate `gui`,
      `validation`, `plot`, `repository` and `tutorials` folders (at the switch).
- [x] Generated class tests (2250) replaced by one contract of every class
      (`tests/src_pyleecan/core/test_every_class.py`, 2026-11-30).
- [x] Markers reduced to what selects tests: `slow`, `very_slow`, `femm`, `gmsh`, `elmer`, `gui`
      (45 before); `--strict-markers`; a test whose tool is missing is skipped.
- [x] Skipped tests: 24 left, each one with its reason (FEMM, LUT, decisions; 2026-12-01, backlog).
- [x] Isolation: folder of the user, results and configuration in a temporary folder, no window,
      same random values in every run (2026-11-30).
- [x] Warnings as errors, `tmp_path` instead of `tests/results` (2026-12-01). Memory of a full run: 3.6 -> 2.4 GB.
- [x] `pyproject.toml` as the single configuration file: pytest, coverage, ruff, `ty` and tox;
      `ruff check` passes (syntax, undefined names, module names, imports).
- [x] **Python 3.11 to 3.14** (2026-11-29): code, dependencies and tox; same
      results on the four versions (details in the backlog).
- [x] CI (`.github/workflows/tests.yml`, 2026-11-30): lint and fast tests on each push, Windows
      and Ubuntu, Python 3.11 and 3.14; first runs green the same day. [ ] Long tests (FEMM) on
      demand.
- [x] Minimum versions (2026-12-05): job `lowest` of the CI (`uv sync --resolution lowest-direct`, fast tests);
      the floors raised to the first versions working with numpy 2 and Python 3.11.
- [x] The tests are moved once: the rename-only commits of the switch first
      (Step 4), then the refactoring.

### Step 8: data, packaging, executables

- [x] Data: package library and user files separated (2026-11-30, backlog). It was a
      **release blocker**: a version change deleted the machines and materials saved
      by the users in their pyleecan folder.
- [x] Files: one v2 format, `.json` written and read with orjson (2026-11-30, backlog):
      exact round trip of every value (NaN, infinity, complex, arrays, tuples...), arrays of
      more than 1000 values in base64; `Loader` and `Saver` in `_core/io`; folder mode kept;
      v1 `.json` and `.json.gz` files load; `.h5` converted by `pyleecan-migrate files`,
      `.pkl` dropped (`h5py` and `cloudpickle` are no dependencies any more).
- [x] Packaging (2026-11-30, backlog): content of the wheel set in `pyproject.toml` and tested
      (44 -> 10 MB), dependencies and extras (`gmsh`, `optimization`, `omp`, `all`), installed
      in a clean environment; default results in the folder of the user.
- [x] Optional extras (2026-12-05): `gui` (PySide6, openpyxl, xlrd), `femm`, `mesh` (PyVista, meshio, pyuff),
      `excel`, `gif`, `motorcad` (sympy); `pip install pyleecan` computes and plots with matplotlib. Every module
      imports without them but the GUI, FEMM and PyVista ones, whose error names the extra (tested).
- [ ] Executables for Windows, Ubuntu and macOS: to discuss.

### Step 9: documentation, migration tool, release

- [ ] User documentation, tutorials (`load_machine`: today `join(DATA_DIR, "Machine", ...)`, wrong on
      Linux) and release note with the v2 imports. The website and the tutorials of v1 are outdated or offline;
      proposals of the maintainer (2026-12-02), recommendations to decide:
  - **Kinds of pages**: knowledge base / how-to / hands-on (tutorials). It is the Diátaxis classification
    (tutorials, how-to guides, reference, explanation): the knowledge base splits into *explanation* (the
    physics: models, algorithms, their references) and *reference* (the API, generated from the docstrings).
    The tutorials show the main use cases in detail (Step 14) and link to the how-tos and the knowledge base.
  - **Readers** (one entry per persona, the same pages behind): the *engineer* (use cases, physics, how-tos),
    the *developer* (package layout, UML diagrams, template of a new class, rules of the tests, setup, how to
    contribute, enriched with the issues), the *AI agent* (`llms.txt`: an index of the pages in Markdown,
    `CLAUDE.md` / `AGENTS.md` for the code, the migration guide already written for agents).
  - **Format and site**: Markdown in `docs/`, built and published by a GitHub Actions job on GitHub Pages at each
    release, the API pages generated from the numpy docstrings (complete since the convention test), the
    notebooks rendered as pages. MkDocs Material with mkdocstrings accepted by the maintainer (2026-12-02), but
    its future is unsure: Material for MkDocs is in maintenance mode (fixes only, until 2026-11 or 2027-05
    depending on the source), MkDocs 2.0 drops the plugins (mkdocstrings) and the `mkdocs.yml`, and its team moves
    to Zensical (reads `mkdocs.yml`; support of mkdocstrings not confirmed). Alternative proposed: Sphinx with the
    PyData theme, MyST (pages in Markdown), numpydoc and autosummary (the standard of NumPy, SciPy, pandas;
    stable). Hugo: no reading of the Python code, not recommended. **Decided (maintainer, 2026-12-02): Sphinx**,
    the easiest to generate and keep up to date by itself (Markdown not required): `autosummary` with
    `autosummary_generate` and `:recursive:` (one API page per module and class, nothing written by hand),
    `napoleon` (built in, reads the numpy docstrings; `numpydoc` only if its stricter checks are wanted),
    `pydata-sphinx-theme`; MyST (`myst-parser`) optional, to include the Markdown files already written
    (`CHANGELOG.md`, the migration guide) instead of rewriting them, and `myst-nb` or the HTML export of marimo
    for the notebooks.
  - [x] Site (2026-12-02): Sphinx in `docs/` (`conf.py`, Markdown pages: home, migration guide, changelog), the
        API generated (`autosummary`, 360 modules, a page per module and class; the fields from the
        `Attributes` section of the class docstring, not twice), no warning (`-W`: 5 docstrings fixed, `
`
        escapes forbidden by `tests/conventions/test_docstrings.py`), CI job `docs.yml` building at each push
        and publishing on GitHub Pages at a release (to enable in the settings of the repository).
  - [x] First pages written by hand (2026-12-02): user guide (concepts, first simulation), how-tos (change a
        machine, sweep operating points, FEMM settings), developer guide (setup, package, writing a class,
        tests); their code runs in `tests/docs/test_pages.py` (FEMM pages marked `femm`). Left: tutorials
        (marimo, Step 14), more how-tos (electrical model, losses, forces, GUI, own materials), the physics
        (inventory of the models and their references first), `CONTRIBUTING.md`, the notebooks in the site,
        `llms.txt`.
  - **Notebooks**: marimo recommended for the new tutorials: plain `.py` files (readable diffs, `ruff`, run by
    `pytest` as the tests of `tests/tutorials`), reactive, exported to HTML for the site. The Jupyter notebooks
    of v1 (`tutorials/*.ipynb`) rewritten, not converted.
  - **Physics**: the main algorithms (air gap flux, flux linkage, torque, AGSF, losses, EEC...) linked to their
    references (articles, books, online), in Markdown or notebooks; first an inventory of what exists (docstrings,
    v1 website, publications of the validation cases), then the base for the roadmap.
  - **Software**: description of the package (the table of `CLAUDE.md`), UML diagrams generated from the classes
    (`ClassInfo`: Mermaid, so no image to keep up to date), template of a new class (the conventions checked by
    `tests/conventions`), rules of the tests (Step 12), setup (`uv`), `CONTRIBUTING.md`.
- [ ] Migration from v1 (no import fallback in the code, decided 2026-11-29):
  - [x] map old -> new of every class, function and method (data file): new
        location, new arguments, renamed or removed (2026-11-29);
  - [x] conversion tool (`tools/migration/pyleecan_migration`, 2026-11-29):
        imports, class names, keyword calls, containers; without AI;
  - [x] CSV classes of the users in the tool (`pyleecan-migrate classes`,
        2026-11-29); `.h5` files (`pyleecan-migrate files`, 2026-11-30);
  - [x] guide for AI agents and people (`GUIDE.md` of the tool,
        `pyleecan-migrate --guide`, 2026-11-29); [ ] shipped in the package and
        in `docs/` (at the switch);
  - [x] clear error on an old import, read from the map (2026-11-30);
  - [x] tested on the legacy tests and tutorials (2026-11-29): 426 files
        converted; the converted tests run on the pydantic classes, 2457 of 2544
        pass without editing (97 %).
  - [x] tutorial (2026-12-02, `tutorials/tuto_migration_v1.ipynb`): `.h5` files, user classes (a grid
        look-up table and a magnetic model reading it) and the scripts using them, on synthetic data. Found and
        fixed: the module of a class named after a v2 class (`LUTdqGrid`: `lut_dq_grid`, not `lu_tdq_grid`),
        the scripts importing the user classes (`--classes`), `--diff` of files with Windows line ends. A
        Jupyter notebook like the other tutorials (marimo is not a dependency yet): converted with them.
- [ ] Release note, first: save the `.pkl` files as `.json` or `.h5` with v1
      before upgrading; `pip install "pyleecan<2"` to stay on v1.
- [x] `CONTRIBUTING.md` at the root (decided and written 2026-12-05): shown by GitHub to the contributors (new issue, pull
      request); short, it points to the developer guide (`docs/developer/`: setup with `uv`, tests, conventions,
      writing a class) and says how to report a bug, propose a change (branch, tests, CHANGELOG entry, CI green)
      and use an AI agent (`CLAUDE.md`).
- [x] `CITATION.cff` at the root (decided and written 2026-12-05; authors, ORCID and DOI left: backlog): "Cite this repository" button of GitHub, read by Zenodo for
      the DOI of each release; title, version and date of the release, license, repository, authors (names and
      ORCID to ask the maintainer), the reference article of pyleecan as `preferred-citation`. Checked by
      `cffconvert --validate` (a test or the CI), the version kept equal to the one of `pyproject.toml` (test).
- [x] Release workflow (tag `v*`, 2026-12-05, `docs/developer/release.md`): sdist and wheel built, wheel installed in a clean environment and imported
      without the extras, published on PyPI by Trusted Publishing (OIDC), GitHub release with the section of the
      CHANGELOG, archived by Zenodo (`CITATION.cff`); version of the tag equal to the one of `pyproject.toml`.
      Left to the maintainer: the trusted publisher on PyPI, the environment `pypi`, Zenodo (once).
- [x] Metadata of `pyproject.toml` (2026-12-05): `keywords`, URLs `Documentation` and `Changelog`, classifiers
      `Typing :: Typed` and `Operating System` (Windows, Linux; macOS once its CI ran); tested
      (`tests/packaging/test_packaging.py`).
- [x] Dependabot (2026-12-05, `.github/dependabot.yml`): GitHub Actions and `uv.lock` every week (the job `lowest` keeps the minimum versions tested).
- [x] GitHub files with `CONTRIBUTING.md` (2026-12-05): issue template for the bugs (versions, a reproducing script or file),
      template of pull request (test, CHANGELOG, CI), `SECURITY.md` (a file loaded can run a function given by its
      source).
- [ ] Code comments naming the migration ("PLAN.md Step N", legacy paths)
      cleaned up.
- [ ] Pull request to upstream from [roadmap.md](roadmap.md): merge commit, no
      squash.

### Step 10: performance

Asked by the maintainer (2026-11-30). Baseline measured the same day against `legacy` (table of
the CHANGELOG; Windows 11, Python 3.14). Objectives agreed (2026-11-30):

Objectives met (2026-12-01, `tools/benchmark/benchmark.py`, median of 5 runs, one version after the other):

| | v1 | v2 before | v2 | objective |
|---|---:|---:|---:|---:|
| import of one slot class | 0.55 s | 0.80 s | 0.32 s | 0.4 s |
| import and load of a machine | 2.2 s (1) | 1.17 s | 0.47 s | 0.6 s |
| import of the simulation classes | 2.9 s (1) | 2.2 s | 0.65 s | 1.0 s |
| load 37 machine files | 38 ms | 62 ms | 38 ms | 38 ms |
| `build_geometry` (Toyota Prius) | 6.3 ms | 10.5 ms | 4.5 ms | 6.0 ms |
| `Segment()` | 1.25 us | 1.5 us | 0.54 us | 1.5 us |
| `==` of two machines | 32 us | 173 us | 33 us | 30 us |
| simulations without FEMM | 1 | 1.0 | 0.9 to 1.0 | not slower than v1 |
| plot of a machine | 185 ms | 200 ms | 34 ms | |
| start of the GUI (window of a machine) | 4.3 s | 4.0 s | 2.1 s | not slower than v1 |
| every page of the GUI | 480 ms | 543 ms | 235 ms | not slower than v1 |
| save and load of an output | 87 ms | 10.7 ms | 9.4 ms | |
| FEMM simulation with losses (test) | | 31 s | 21 s (FEMM 4.2) | FEMM 5.0: see Step 11 |

(1) New environment; 1.04 s and 2.3 s on 2026-11-30 in another one (other versions of the libraries).

- [x] Benchmark script (`tools/benchmark`), run on v1 and v2.
- [x] Imports: libraries loaded when they are used (`_core/lazy_modules.py`: `plt`, `pv`, `scipy_optimize`...).
      Test: `tests/conventions/test_imports.py`.
- [x] Geometry: the usual values are checked without pydantic (`_core/fast_fields.py`), with the same result:
      nothing is skipped (no `model_construct` of unchecked values). Test: each field of each class, compared
      with pydantic (`tests/src_pyleecan/core/test_fast_fields.py`). A user class with its own validators only uses pydantic.
- [x] `==`: numbers and texts of an object compared together. NaN are equal, as those of the arrays were.
- [x] Loading: class lookup and names of the fields computed once.
- [x] Plots: limits of the polygons from their vertices (`add_patch`).
- [x] FEMM (4.2): air gap read by one Lua script for each time step instead of one call for each point; results
      read without `eval`. The rest of a simulation is FEMM itself (80 %): Step 11.
- [x] Memory: 451 MB for a simulation (imports included; 1045 MB in v1), 2.4 GB for a full test run. The
      simulation was not recorded: measured again on named use cases before the release (backlog, Release).
- [ ] Left, not needed for the objectives: `NodeMat.get_coord` (1.5 s of the FEMM simulation with losses),
      `mo_getb` without sliding band (one call for each point), retrocompatibility of the old files.

### Step 11: FEMM 5.0

Asked by the maintainer before the release (2026-11-30): speed, and FEMM tests which can run
everywhere. Background: [Challenges](#challenges).

- [ ] Trial on one machine: API used (`femm_pyleecan.handler`, the only place which knows FEMM), installation,
      Windows and Linux (without wine), results against FEMM 4.2. Sets the objective of Step 10.
  - [x] (2026-12-01) Read in the sources of FEMM 5.0 (`github.com/dcm3c/femm-qt`):
    - Side by side with FEMM 4.2: `c:/femm-qt` and `c:/femm42`; TCP and `FEMM_DIR` for 5.0, COM
      (`femm.ActiveFEMM`) for 4.2. Two collisions: both installers use the key `FEMM_is1` of the uninstall
      entries (5.0 installed for all users may replace the entry of 4.2: install it for the user only,
      `/CURRENTUSER`), both Python packages define the module `femm` (pyleecan has its own handler: not installed).
    - All the commands used by pyleecan are in the Python binding. Not on PyPI yet.
    - Commands run as Python, not Lua: the lua scripts called with `dofile` to replace by `mo_getallnodes`,
      `mo_getallelements`, `mo_getallb`, `mo_getalla` (H and mu to compute or read another way; check the
      node values of A).
    - One process (`femm_headlessw --port`) for each session: the handler has to choose a free port (the binding
      connects to the program already on the port) and to stop its process.
  - [x] (2026-12-01) Trial on Windows, Python 3.14 (`femm-5.0.20261112-1157`):
    - 3 to 4.6 times faster than FEMM 4.2 (5 machines; Prius, 48 steps: 18.4 s -> 5.0 s; 5 to 6 times with a fine mesh);
    - results: other meshes, so torque up to 1.7 % and winding flux up to 0.5 % apart; with a fine mesh (`Kmesh_fineness=6`)
      the torque is within 0.2 % (Zoe 0.05 %, Prius 0.11 %, SynRM 0.17 %);
      losses of the Prius: up to 2.7 % apart with the default mesh, 0.5 % with `Kmesh_fineness=4`;
    - all the short FEMM tests pass with both, the slow ones too (tolerance of `test_mmf_dir` widened to 1 %) but the
      optimization tests, which also fail with 4.2 (backlog). The `very_slow` ones are not run, but the losses of the Prius:
  - [ ] `test_LossFEMM_Prius` fails with 5.0 (tolerance of 1 % on values of 4.2): tolerance or values to decide.
  - [ ] Trial on Linux and macOS, with Python 3.11 to 3.13. Linux done (2026-12-02): CI job `femm`, Python 3.11
        and 3.14; wine path of FEMM 4.2 deleted. Left: macOS.
    - (2026-12-02) No package of FEMM 5.0 for Linux: `tools/femm/build_femm5_linux.sh` builds a release from its sources
      (`linux_build.sh` of FEMM, without Qt: `femm_headless` only) into `~/.local/opt/femm-qt`, as the installer of
      FEMM, where `find_femm5` looks. No WSL on the computer of the trial: tried in the CI job only (below).
- [x] (2026-12-01) Handler of FEMM 5.0: `interfaces/femm/femm5_handler.py`, without window (`femm_headless`). FEMM 4.2
      is kept for now (maintainer: benchmark): version chosen by `PYLEECAN_FEMM` or
      `config_dict["MAIN"]["FEMM_VERSION"]`, else the installed one (5.0 when both are, decided 2026-12-01).
  - [ ] FEMM 4.2 is replaced entirely if FEMM 5.0 works without problem on Windows, Linux and macOS, with
      Python 3.11 to 3.14 (decided 2026-11-30; expected): to check in the trial, before the handler.
      FEMM 4.2 is kept until then only to check that both give the same outputs; removed for the release
      (maintainer, 2026-12-02).
- [x] (2026-12-01) Mesh and solution read in memory, instead of the lua scripts and files (FEMM 5.0).
- [x] (2026-12-01) Parallel runs (`MagFEMM.solve_FEMM_parallel`): threads kept, not processes. FEMM already has one
      process for each worker; Python uses 2 % of the time of the solve (10 % with the mesh). Prius, 96 steps with the
      mesh, 12 cores: 11.9 s, 4.6 s with 4 workers, 3.6 s with 8 (4.2: 39.7 s, 15.3 s, 15.4 s); independent Python processes:
      4.3 s and 3.4 s, without the 1.1 s of their imports, and they need `if __name__ == "__main__":` in the scripts.
      Fixed: field shifted once for each worker (`angle_stator_shift`), one common temporary file without sliding band,
      handlers left open after an error, file given by the user replaced (no sliding band).
  - [x] (2026-12-02) Slices solved together when there are more workers than time steps (skew with few time
        steps): `MagFEMM.solve_slices`, each slice on a copy of the file of the first one.
- [ ] Tests: the FEMM tests on Windows and Linux, the short ones in the CI, the
      long ones on demand (Step 7). Done: tests of the parallel runs (`tests/src_pyleecan/magnetics/test_mag_femm_parallel.py`).
  - [x] (2026-12-02) Short FEMM tests (27) pass with 5.0 on Windows, after fixes found with them: plots of one
        time step, `plot_pareto` (needs `solver=`). CI job `femm` (Ubuntu, Python 3.11 and 3.14): FEMM 5.0 built by
        the tool, kept in the cache of the CI until the script changes.
- [ ] Guide of the users: installation of FEMM 5.0, files of FEMM 4.2.
- [ ] Benchmark v1 (FEMM 4.2) against v2 (FEMM 5.0) for the release, the time gained on use cases (maintainer,
      2026-12-02): air gap flux density, flux linkage, mesh import (read in one Python command with 5.0: 0.03 s for
      the Prius, 4499 elements; the Lua script through the Lua client of 5.0 takes 2.3 s, 4.2 not measured), and
      above all the look-up tables with losses (Step 13). In `tools/benchmark` (run on v1 and v2).

### Step 12: tests, non-regression and validation

Asked by the maintainer (2026-12-02), before the look-up tables. Two kinds of tests, apart:

- **non-regression**: a feature keeps working and gives the same values (periodicity, slices and skew,
  mesh fineness, parallel runs, import of a model, drawing of each lamination type...): the smallest
  simulation which shows the feature (few time steps and angles, coarse mesh, symmetries), a check of a
  value in each test (a value recorded from a run when nothing analytical exists), all of them short (no
  `slow` / `very_slow` marker), run in the CI with FEMM 5.0;
- **validation**: a use case gives the expected values (analytical, another code, measures, a
  publication): long allowed, run on demand; dealt with later, apart.

Today (inventory of 2026-12-02, 87 files in `tests/validation` and `tests/src_pyleecan/simulation`):

- `tests/validation/scidatatool` (18 files) holds unit tests of SciDataTool, fast, without simulation;
- most FEMM tests of `tests/validation/magnetics` are non-regression (periodicity, fast draw, DXF and model
  import, non-salient laminations, multi-winding lamination, closed slot, slotless, notches and keys,
  parallelization, `set_previous`, mesh solution plots, air gap winding, skew); magnetics, force and
  structural tests are also in `tests/src_pyleecan/simulation` (`mag_elmer`, `struct_elmer`, `force_tensor_compforce`,
  `mmf_dir`, `femm_clean`, `femm_parallel`);
- about 20 FEMM tests assert nothing (figures only: the AGSF transfer comparisons, closed slot, fast draw,
  slotless, multi-winding lamination...);
- simulations larger than their check needs (`Nt_tot` up to 96, `Na_tot` up to 4096): the long FEMM tests
  take up to 23 s each with FEMM 5.0;
- in the other folders, 23 files with FEMM, Elmer, GMSH or long tests: `plot` (contour, axis, `icem_2020`,
  `post_plot`), `gui` (new machines, preview, simulation, notch addition), `core` (4), `interfaces` (GMSH,
  Elmer), `electrical`, `import_data`, `slot`; `tutorials` left out (rewritten for the release).

- [x] Classify each file of `tests/validation`, `tests/src_pyleecan/simulation` and of the other folders with FEMM, Elmer,
      GMSH or long tests: non-regression or validation, a file mixing both split; durations measured with
      FEMM 5.0.
- [x] Layout: the non-regression tests in `tests/<package>` next to the unit tests (`magnetics`, `force`,
      `loss`, `electrical`, `simulation`...), `tests/validation` for the validation cases only; SciDataTool
      tests to `tests/src_pyleecan/scidatatool`. Moves in commits apart (`.git-blame-ignore-revs`).
- [x] Non-regression tests made short (a few seconds each with FEMM 5.0, marker `femm` only), each with a
      check of a value. Done 2026-12-02: `tests/` mirrors the repository (`conventions`, `data`, `packaging`,
      `src_pyleecan/<package>`, `tools`, `tutorials`; apart `validation` and `to_check`); no `slow` / `very_slow`
      marker left in `tests/src_pyleecan`; the longest FEMM test 6 s (30 s before: `test_opti_varopti`, AGSF
      spectrum 22 s, `plot_contour` 19 s, `multi_multi` 17 s, `mag_elmer` 27 s); a checked value added to about
      20 tests (recorded values, `rel` 0.02 to 0.05, or equality of two runs). Found on the way: FFT Nyquist
      amplitude doubled (v1), `PostPlot` of `elec.get_Is` (v2).
- [ ] Gaps found by [coverage.md](coverage.md): loss models (`comp_loss` only run by long tests), the
      machine types without a library machine (`MachineDFIM`, `MachineSRM`, `MachineUD`), common checks on
      the minimum list of machines (Toyota_Prius, Benchmark, SPMSM_015 external rotor, Railway_Traction,
      SynRM_001, Renault_Zoe, LSPM_001).
- [ ] CI: the job `femm` runs all the non-regression tests; its duration measured.
- [ ] Validation cases listed with what they compare to (their rework: later, maintainer).

### Step 13: look-up tables

Asked by the maintainer before the release (2026-11-30). The LUT tests failed or were not
finished in v1, so they are skipped: `LUTdq` and `ElecLUTdq` are today checked by reading and
by the types only.

- [x] (2026-12-02) `LUTdqGrid` and `MagLUT`, written for v2 from the v1 work of the maintainer (not
      converted by the tool: the v1 classes depend on other private changes). `LUTdqGrid` (`output`): the grid
      reduced from a `LUTdq` (`set_from_LUTdq`): flux linkages, secant and incremental inductances, torque;
      `interp(name, Id, Iq)` replaces the v1 interpolants (`set_interpolant`, `*_interp`, never saved, ignored when a
      v1 file loads). `MagLUT` (`magnetics`): the magnetic outputs of the operating point read in a `LUTdq`
      with its outputs (`is_keep_all_output`), at another speed (time axes and power scaled), mesh solutions
      for the losses (`type_meshsolution=1`, since replaced by `solution_list`); one table shared by the simulations of a `VarSimu`.
      `Electrical(LUT_enforced=LUTdqGrid)`: `EEC_PMSM.update_from_grid` (flux linkages, secant inductances `Ld`,
      `Lq`, incremental `Ld_inc`, `Lq_inc`). Migration map: imports and classes (`MagLUT` removed from it on 2026-12-04: a new class of v2). Tests: `output/test_lut_dq_grid`,
      `electrical/test_eec_pmsm_grid` (a linear machine, exact values), `magnetics/test_mag_lut` (FEMM, 3 x 3).
- [x] (2026-12-03) `LUTdqGrid` merged into `LUTdq` (maintainer: a new class, no file to load, removed from the
      migration map): a `LUTdq` is computed on a rectangular grid of (Id, Iq) and reduced to it (`comp_grid`, when
      first needed; `get_grid()`: without the outputs of its simulations); every quantity is interpolated
      linearly on the grid (`interp`, scipy `RegularGridInterpolator`, NaN outside). Removed: the v1
      interpolations (`get_L_dqh`, `get_Lm_dqh`, `interp_Phi_dqh`, `interp_Ploss_dqh`, `interp_Tem_rip_dqh`: they
      depended on the Id/Iq values given) and the tables on a cross of currents (`is_grid_dq=False`, completed by
      superposition; `test_lut_dq_grid_vect.py` deleted). `EEC_PMSM.update_from_ref` reads the grid. `ElecLUTdq`
      computes no table (`comp_LUTdq`, `LUT_simu`, `is_grid_dq`, `n_Id`, `n_Iq`, `Id_min`... removed): the table is
      given (`LUT_enforced`, required), computed by `UseCaseLUTdq` (Step 14); its search grid follows the currents
      of the table; the losses of the table are put on the grid and interpolated (`_interp_losses`). The
      validation tests of `ElecLUTdq` (`test_elec_lut_dq_solve_mtpa`, `test_elec_lut_dq_solve_power`,
      `test_mtpa_stel`, `test_mtpa_stel_2v`, `test_efficiency_map`) are left as they are (skipped, the API of
      before), to be handled differently (maintainer, 2026-12-03). Tests:
      `output/test_lut_dq`, `electrical/test_elec_lut_dq`.
- [x] (2026-12-03) Electrical models of the tables (maintainer): `Electrical` has no table (`LUT_enforced` removed),
      its parameters given or computed; `Electrical.run` calls `set_eec_parameters`, which the models of a table
      replace: `ElecLUTdq` (the parameters interpolated in the `LUTdq` at the operating point, the resistance given
      or computed, not from the table) and `ElecLUTslip` (new: the SCIM tables, `EEC_SCIM.update_from_ref`, the
      skin effect of the table as before). Same outputs as `Electrical`; `ElecLUTdq` no longer searches the
      currents (`InputCurrent` without currents is an error), its Tem ripple and losses not stored any more. The
      MTPA and the power search moved to the table: `LUTdq.comp_MTPA(N0, Rs, Urms_max, Irms_max, load_rate,
      n_interp)`, `LUTdq.comp_power(..., Pem_av_ref, Pem_av_in, is_generator)` (the code of `solve_MTPA` and
      `solve_power`, unchanged; no compatibility: the validation tests of `ElecLUTdq` left as they are). Tests:
      `electrical/test_elec_lut_dq` (same outputs as `Electrical` given the interpolated parameters),
      `electrical/test_elec_lut_slip`, `electrical/test_eec_pmsm_grid` (resistance), `output/test_lut_dq` (MTPA of
      the linear machine: exact point; voltage limit; power).
- [x] (2026-12-03, written, not tested yet) Magnetic models of the tables (maintainer): `MagLUT` (generic) and
      `MagLUTdq` (new). The quantities of the table are interpolated, the outputs computed from them as by
      `Magnetics.run` (`OutMag.store`, `comp_power`): the air gap flux density (`B_{rad}`, `B_{circ}`, `B_{ax}`),
      the winding flux linkage by lamination and slice (`Phi_wind`), the mesh solutions with `is_get_meshsolution`
      (frames `_S`, `_R`; the labels of `solution_list`), `Rag` of the table; the torque by Maxwell
      stress tensor from the interpolated flux density (`comp_torque_MT`), at the points of the table too
      (2026-12-04, below). `MagLUT.comp_weights`: the simulation of the table at the operating
      point (`LUT.get_index_OP`), weight 1; `MagLUTdq.comp_weights`: the dq currents of each time step
      (`OutElec.get_Is(is_dqh=True)`, PWM included); constant currents of an operating point of the table: that
      simulation, else bilinear weights on the grid (`LUTdq.get_interp_weights`: the at most 4 corners of the cell
      of each time step, error out of the grid). The weights times the arrays rather than scipy
      `RegularGridInterpolator` on the 4 points: 0.07 ms against 0.81 ms (60 x 1024), 13 ms against 39 ms
      (60 x 20000 x 2), and they change with the time step (PWM). Time: the times of the simulation are mapped to
      the times of the table at the same electrical angles (`angle_elec` normalization, the ratio of the references;
      errors if the rotor direction or initial angle, or the current direction, differ); the target is the smallest
      period of the axes of the simulation, the source one period of the table (antiperiodicity rebuilt by
      SciDataTool, `time[oneperiod]`), interpolated linearly and periodically (`_interp_periodic`; no interpolation
      on the same samples). Not SciDataTool's `time=axis_data`: it extrapolates linearly between the last sample
      and the end of the period, and checks the range of the values in SI, not in the normalization asked. Angle:
      the same, periodic. Other axes (slices, phases, elements) as stored; quantities of different sizes (meshes):
      error. `OP.is_same_OP(OP, is_speed, rtol, atol)` (new; none in v1 or in the private branch): same class,
      speed, load (`_get_load`: currents, `If`, slip, or voltages without currents; not the references or results);
      `LUT.get_index_OP(OP)` and `LUT.is_same_OP(OP)` (speed not compared by default). `angle_elec_deg`
      normalization of the time axis (from the private branch, for the plots), signed by `current_dir` as
      `angle_elec`. To do: tests (a synthetic table without FEMM: exact at the nodes and linear between them, torque
      by MT, mesh; FEMM: between the nodes against `MagFEMM`, gap of the MT torque to the FEMM torque at a node),
      `test_mag_lut` updated, a convention run (layout, docstrings, ty).
- [x] (2026-12-04, written, not tested yet) Torque of the magnetic models (maintainer): `Magnetics.type_torque`
      (`"MST"` default: Maxwell stress tensor in the air gap, `OutMag.comp_torque_MT`; `"model"`: the torque of the
      solver, FEMM block integral 22, the weighted stress tensor on the rotor, misnamed "energy" in v1; Elmer
      group torque) replaces `MagFEMM.is_calc_torque_energy` (`Magnetics.run` drops the torque of the solver with
      `"MST"`). The tables are computed and interpolated with the Maxwell stress tensor only: `MagLUT` recomputes
      the torque from the interpolated flux density, also at a point of the table (no copy of its torque; error
      with `type_torque="model"`), so the torque is continuous between the points of the grid. Migration: field
      removed, behaviour note (True -> `"model"`, False -> `"MST"`); v1 files load without it. The validation tests
      and tutorials which set it to False lose it; `02_tuto_simulation_femm` sets `type_torque="model"`. To do when
      the FEMM tests run: the tests with absolute FEMM torques computed with the default of before (magnetics,
      `test_var_load_current*`, `test_use_case_lut_dq` reference 230.7 N.m...) get `type_torque="model"` or
      new values (the tests comparing two runs are unchanged); a test of `type_torque`.
- [x] (2026-12-04, written, not tested yet) Solutions of the mesh (maintainer): `solution_list`
      (labels kept in the mesh solution, default `["B", "A_z^{element}"]`, the ones of the loss models) replaces
      `type_meshsolution` (new in v2: not in the migration map). MagFEMM: `SOLUTIONS` (label: name, unit), every
      quantity FEMM gives at the center of an element (`mo_getelement`, then `mo_getpointvalues`): B, H, `\mu`
      (relative, x and y: a SolutionVector; before mu_x only, unit H/m by mistake), `w_{mag}` (energy density,
      new), `A_z^{element}`, and `A_z` at the nodes. The labels are a `Literal` (user, 2026-12-04, as `type_torque`):
      the field is in each model with its labels and its default list (user, 2026-12-04; not on `Magnetics`):
      `MagFEMM` `list[FEMMSolutionLabel]` (`mag_femm.py`, keys of `MagFEMM.SOLUTIONS`), `MagElmer`
      `list[ElmerSolutionLabel]`; checked by pydantic when the field is set. A list default (copied by pydantic for
      each object; a lambda factory is typed `list[str]` by ty) leaves these two classes without the fast build (`_core/fast_fields._plan`: defaults other than scalars). The FEMM 5.0 call reads
      the 8 values (`read_mesh_solution`); the Lua script of FEMM 4.2 unchanged (maintainer: removed at the
      release), its mu_y and energy density NaN. The arrays go by label through the workers (`get_mesh_results`,
      `solve_timestep`, `solve_worker`, `solve_timesteps`: a dict, only the labels asked kept over the time steps),
      `build_meshsolution` builds each label in both frames. `MagLUT` has no `solution_list` (user, 2026-12-04): it
      interpolates all the solutions of the mesh of the table, the ones its model computed. `ForceTensor`: mu_x of the vector, a message naming `solution_list` when B, H or
      `\mu` is missing. Tests and tutorials using H or `\mu` give their `solution_list`
      (`test_mag_femm_meshsolution_plots`, `test_mag_femm_parallelization`, `test_force_tensor`,
      `test_femm_loss_pmsm_prius`: the old full set, `tuto_mesh_solution`, `tuto_magnetostrictive_forces`);
      `test_mag_femm_parallel` mocks the new returns. `MagElmer` (maintainer): `SOLUTIONS` with its labels "B", "A",
      "H", "J" (values of the elements, Elmer key in the tuple), `solution_list` default all four (as before), a label
      missing from the Elmer results: error naming the file. Open:
      `OutMag.get_demag` needs "H" (not in the default of MagFEMM). To do: tests (a label
      of each kind, the energy density, an unknown label).
- [ ] MTPA and power: who calls `LUTdq.comp_MTPA` / `comp_power` (an MTPA use case, the efficiency maps), their
      settings (`Irms_max` from `Jrms_max`), the losses of the table (`_interp_losses`, its names).
- [ ] Tolerance of `test_LossFEMM_Prius` with FEMM 5.0 (maintainer, 2026-12-02): it fails with the values of
      FEMM 4.2 and a tolerance of 1 % (other meshes; 2.7 % apart with the default mesh, 0.5 % with
      `Kmesh_fineness=4`); proposed: 1 % with FEMM 4.2, 4 % with 5.0.
- [ ] Loss names aligned (maintainer, 2026-12-02): `LossFEA.run` and `VarSimu.get_loss_datakeeper` use
      `"stator joule"`, `"rotor magnets"`, `"stator proximity"`...; `_interp_losses` of `LUTdq` (its MTPA and power search) uses
      `"joule"`, `"magnets"`, `"proximity"`... (found with the merge of #751).
- [ ] Tests, skipped today, run again, the LUT first validated against direct
      calculations (FEMM at the operating points); FEMM and Elmer compared later:
      `test_elec_lut_dq_solve_mtpa.py`, `test_elec_lut_dq_solve_power.py`,
      `test_mtpa_stel.py`, `test_mtpa_stel_2v.py`, `test_efficiency_map.py`,
      `test_femm_loss_scim_lut_univ.py` (2). A LUT small enough for the fast tests, without FEMM.
- [ ] Tutorials of the LUT and of the efficiency map (with Step 9).
- [ ] Losses split by the model which computes them (maintainer, 2026-12-02): electrical (Joule, proximity: the
      currents), magnetic (iron, magnets: the fields of `MagFEMM`, the look-up tables), mechanical (windage,
      bearings: Step 15). `Loss` / `LossFEA` reworked: each model gives its losses, `OutLoss` gathers them with the
      same names (the names of `LossFEA` and of the look-up tables aligned at the same time).
      Magnetic part done (2026-12-04): `Magnetics.loss_dict` (`LossName`), `comp_losses` run by `Simu1` after the
      models, `OutLoss.comp_power` without `simu.loss` (`Loss` and `LossFEA` unchanged), `MagLUT.type_loss_interp`
      ("mesh", "coeff"); the loss models take the temperatures (`Tsta`, `Trot`) in place of the `Loss` object. Left:
      `Electrical.loss_dict` ("stator joule" by `LossModelJoule`, `OutElec.Pj_losses`, `P_in`, `P_out` removed with
      an entry of the migration tool), `Mechanics.loss_dict` (windage, bearings later), the names of `LossFEA` and
      of the look-up tables.
      The loss models of each physical model (2026-12-05): `get_loss_models` of `Magnetics`, `Electrical` and
      `Mechanics` (`pyleecan.loss.utils.models`: `get_loss_models_elec`, `_mag`, `_mech`, used by `LossFEA`), the
      loss axes in `Magnetics.comp_axes` (`time_loss`, `freqs_loss`, as `LossFEA.comp_axes`), `UseCaseMTPA.is_loss`
      (`MagLUTdq` with the magnetic losses).

### Step 14: use cases

Proposed by the maintainer (2026-12-02). A use case describes a physical study once: the machine, the
simulation(s), the inputs asked, the outputs asked; the validation, the non-regression tests and the tutorials use
the same definitions.

- [ ] Use cases as callable Python objects (maintainer, 2026-12-02), built on generic use case classes: a base
      class `UseCase` (package `use_case`, done) and generic ones by kind of study (one operating point, a sweep of
      operating points, a parameter study, a look-up table...). A use case holds its name, description, machine
      (library name or object), simulation(s) (`Simu1`, multi-simulation), the inputs and outputs asked (data
      keepers), the expected values with their source and tolerance (publication, other code, measures,
      analytical), and a *fidelity*: `full` (the validation: time steps, angles, mesh of the publication) or `fast`
      (the non-regression: fewest steps, coarse mesh, symmetries, as reduced by hand in Step 12). Calling it,
      `use_case(fidelity="fast")`, gives the outputs and their comparison with the expected values.
- [x] (2026-12-02) Base classes, package `use_case`: `UseCase` (the objects of the simulation given as fields:
      `machine` or `machine_name`, `simu`, `input`, `elec`, `mag`, `force`, `loss`, `var_simu`; `fast`: the settings
      of the fidelity "fast" by their path in the use case; `results`: values asked by their path in the output;
      `references`: `Reference` with tolerance, source and fidelity), called, it gives a `UseCaseResult` (output,
      values, `check()`, `compare(other)`: a simulation compared with a reference or with another one). Children
      override `run_simu` and `get_values`; first child `UseCaseLUT` (grid of dq currents, a `LUTdq` reduced to a
      `LUTdqGrid`). Tests: `tests/src_pyleecan/use_case` (FEMM: the LUT at "fast").
- [x] (2026-12-03) Template of the use cases (maintainer): three levels.
      - `UseCase`, the engine shared by all: `machines` (objects or library names), the variants compared (the
        product of the axes: several machines, the axes of the study, `axes` of changes of the simulation by
        label), `simu_changes` (every variant), `fast` (changes of the use case at the fidelity "fast"), `results`,
        `references`, `save_path` (a file by fidelity, `_fast`) and `is_reuse_output`. A change is a dict of
        keyword arguments by field, nested for the objects held (`use_case/utils/changes.py`; `set_path` and the
        dotted paths removed). Called: a copy at the fidelity; the use cases held in its fields run first and are
        replaced by their outputs (a table computed when a study needs one); `run_simu()` (no argument: the
        simulation is built by `get_simu`) runs one simulation, or a `VarParamSweep` of the variants around the
        multi-simulation of the study (first variant = reference simulation, run once; no FEMM file nor table
        shared between variants; the setter, `apply_changes`, saved by its source); `convert_output` gives the
        output of each variant as the study gives it; `map_variants` reads a value for each.
      - A kind of study: a child which corners its simulation in its body and exposes its choices as fields.
        `UseCaseLUTdq` (`UseCaseLUT` renamed): `Simu1`, `InputCurrent`, `VarLoadCurrent` (all outputs kept), the
        grid of currents by values (`Id`) or bounds and number (`Id_min`, `Id_max`, `n_Id`), `N0`, `Nt_tot`,
        `Na_tot`, periodicities, `magnetic_models` (`["MagFEMM", "MagElmer"]`: compared), `Kmesh_fineness`,
        `nb_worker`, `is_get_meshsolution` (the `loss` field removed, 2026-12-05);
        its output a `LUTdq` with its grid, ready for `LUT_enforced`. `UseCaseSimu`: the objects given, for the
        studies without a class.
      - A use case: an object of a kind of study (the validation cases: one definition, `full` and `fast`).
      Tests: `use_case/test_use_case` (variants, dependencies, files, without FEMM), `use_case/test_use_case_lut_dq`,
      `use_case/test_use_case_mtpa` (a linear table, no FEMM).
      Names of functions, arguments and variables in lowercase (PEP 8, ruff N802, N803, N806) in the modules new in v2
      (2026-12-05: `use_case` and its tests, `per-file-ignores` of `pyproject.toml`); the modules of v1 keep theirs
      in 2.0 (not to differ too much from v1), and so do the fields named after the quantities of v1 (`N0`, `Id`,
      `n_Id`, `Urms_max`: the names of `OPdq`, `InputCurrent`, `LUTdq.comp_MTPA`).
- [ ] Children of the studies of the maintainer (2026-12-02): losses at operating points (`MagLUT` and `LossFEA`
      on a table, sine currents), losses with PWM currents (after the port of the PWM model), a look-up table
      compared with a reference table, simulations compared between them (variants of one use case, done), the
      MTPA (`UseCaseMTPA`: its table given by `lut_case`, a `UseCaseLUTdq` run first, `lut_path`, its file, or
      `lut_dq`, the table).
      Validated locally on the private data first, nothing of it public.
  - [ ] `UseCaseMTPA` (2026-12-05): MTPA by load rate and speed from the table (`LUTdq.comp_MTPA`, `n_interp`
        100: 10 misses the limit circle), then `ElecLUTdq` at these points (a `VarLoadCurrent` without magnetic
        model; the same resistance as the search). Shown in the marimo tutorial `tutorials/tuto_mtpa_pmsm.py`
        (Toyota Prius, 400 Vrms, 200 Arms; run by the maintainer first). Tests: `use_case/test_use_case_mtpa` (the
        three forms of the table on a linear table, no FEMM). To do: the v1 validation `test_elec_lut_dq_solve_mtpa.py` as a use case at
        "full", marimo notebooks in `tests/tutorials`.
- [ ] Each validation case of `tests/validation` becomes a use case (with its reference); its test runs it at
      `full`; the non-regression test of the same feature runs it at `fast` (one definition instead of two copies).
- [ ] New physical validations: new use cases.
- [ ] The main use cases shown in notebooks (marimo, Step 9), which link to the how-tos and the knowledge base.
- [ ] The use cases ship with the package (maintainer, 2026-12-02): users run them, the GUI could list them; a
      file format (JSON, as the other objects) later, if needed.

### Step 15: mechanical model

Proposed by the maintainer (2026-12-02), with the integration of the modal analysis, the vibrations and the noise.
Before the release (maintainer, 2026-12-02): the names change once.

- [x] (2026-12-04) Package `structural` -> `mechanics` (maintainer, 2026-12-04): `Mechanics` (`mechanics.py`) holds
      `stress: Stress | None` (`Stress`, the former `Structural`; `StressElmer`, the former `StructElmer`, a child of
      `Stress`), and its losses (`loss_dict`, Step 13); `Mode` moved to `mechanics`. `Simu1.mech`, `UseCaseSimu.mech`,
      `Output.mech` (`OutMech`, the fields of `OutStruct`), logger `Pyleecan.Mechanics`. Files renamed in a commit of
      their own (`.git-blame-ignore-revs`). Old files: `_core/io/retrocompatibility.py` (`Mechanics_VERSION`
      "2.0.0": a `struct` field of a simulation or an output -> `mech`, `StructElmer` -> `Mechanics(stress=StressElmer)`,
      the `struct` of a material kept). Migration tool: classes, imports, `struct` -> `mech` in the `renamed` of
      `Simu1`, `Output`, `XOutput` and the LUTs, applied to the attributes of the known objects (`renamed_fields` of
      `MigrationMap`; the other `.struct` reported, "unchanged in Material"), a `note` of a class reported at its
      constructor (`StressElmer` in a `Mechanics`); the `methods` keys are the v2 class names. Tests:
      `mechanics/test_mechanics`, `core/test_retrocompatibility` (`test_struct_to_mech`, `test_load_struct_to_mech`),
      `tools/migration/test_migration_tool`.
- [ ] Modal analysis (`Mode`), vibrations and noise in `Mechanics`, with the bearing losses.
- [ ] Modal analysis, vibration and noise: models and their validation cases (Step 14), with the references
      (knowledge base, Step 9).
- [ ] `StressElmer` (skipped tests, see the backlog) finished or replaced in this step.

### Step 16: unused code

Decided by the maintainer (2026-12-05): the code noticed as unused (methods, fields, tests, parameters never read)
is gathered in one step, each item deleted, or wired and tested when it is a feature to keep. The list is in the
backlog (Step 16).

### Step 17: variables possibly unbound

Decided by the maintainer (2026-12-05). ty is the only type checker of the project (CI, zero error); pyright, behind
Pylance, is not a requirement (its type checking is turned off in the editor: hovers and completion only). Pylance
found two bugs of a kind ty does not report by default, a variable set in some branches only
(`LamSquirrelCageMag.build_geometry`, the holes of the last set only; `OutMag.store`): ty's rule
`possibly-unresolved-reference` reports the same ones (819 against 825 for pyright) and is an error since
2026-12-05, ignored in the packages not cleaned yet (`[[tool.ty.overrides]]` of `pyproject.toml`). Each package
leaves the list when it is clean (`else` or a value before the branches, an explicit error for a case not handled,
a test for each bug found). The counts are in the backlog.

### Step 18: conventions and standards

Suggested after the review of the conventions (2026-12-05; done the same day: ruff rules widened from syntax only to
`F`, `E7`, `B006`..., listed in the CHANGELOG; minimum versions tested; optional extras; `__version__` read from the
package; numpydoc without `self`; class summaries on one line). Left, details and counts in the backlog
(Conventions and standards):

- [x] Lint rules, one commit each (2026-12-05): `B904`, `B007` (a bug: the centers of `VentilationPolar`), `B905`,
      `PLW2901`, `RUF012`, `T201` (the package writes through its logger), `BLE001` out of the GUI (a test which caught
      its own assertion), then `I` and `UP` (automatic, commits listed in `.git-blame-ignore-revs`). Not planned:
      `PTH`, complexity, `E501`, `ERA001` (with the cleanup of Steps 16 and 17); `BLE001` of the GUI in the backlog.
- [x] pre-commit hooks in step with the dev group (2026-12-05): ruff of `uv.lock` in pre-commit and the CI (tested),
      `check-toml`, `check-yaml`, `check-merge-conflict`, `end-of-file-fixer` (its fixes in a commit of
      `.git-blame-ignore-revs`), the convention tests in the manual stage.
- [x] Coverage floor (2026-12-05): `fail_under = 72` (fast tests: 74 %), checked by the CI on Ubuntu, Python 3.14.
- [x] Public API recorded by a test (`tests/data/public_api.txt`, `tools/api/public_api.py`), semantic versioning
      on it, deprecation (`_core/deprecation.py`) for at least one minor version, removal at the next major version;
      the policy in `docs/developer/api_policy.md` (2026-12-05).
- [x] Support policy of the Python versions (2026-12-05, README and API policy): until their end of life, against
      SPEC 0, dropped in a minor version announced one version before.
- [ ] Summaries of the functions on one line (456), then checked as those of the classes.
- [ ] Second review (2026-12-05, details in the backlog): before the release, `TRY002` (128 `raise Exception`),
      `PLW1514` (`open` without encoding), `S307` (`eval` of file contents), hygiene rules (`RUF100`, numpy sections
      `D4xx`, `D104`, `RUF059`, `W605`); then `ruff format` of the tests and tools, CI permissions and pinned actions,
      Sphinx `intersphinx` / `nitpicky` / `linkcheck`, type hints of the public API, `pytest-xdist` and
      `xfail_strict`, the `TODO` comments, spelling.

### Private material of the maintainer

The maintainer has v1 work which is not public (2026-12-02): an updated `LUTdqGrid`, loss calculations, the
EEC with PWM, a structural modal analysis, a 5-phase winding machine (not tested yet), notebooks (a base for the
use cases of Step 14) and many `.h5` result files (to check the migration tool). It feeds Steps 13 to 15, carefully:

- **Nothing private is pushed**: no file, value, name or path of it in the public repository, its history, the
  commit messages, the tests or these plan files. The private checkout is never added as a remote of the public
  one (its objects would come with the branches), and is read from its folder only.
- **Use at first**: to build and validate the new features locally; the tests which read it are local only
  (a folder ignored by git, skipped without it), their files named anonymously.
- **What becomes public**, decided by the maintainer for each item: the code (models, methods) rewritten in v2
  with the migration tool (which is tested this way, Step 9); public data in place of the private one (a library
  machine, synthetic values) for the tests and the use cases.
- **Guard**: a local `pre-push` hook (not versioned) which refuses a push whose changes hold a word of a deny
  list kept outside the repository (machine and project names, the private paths).

- [x] Guard installed and checked on a dry run (2026-12-02).
- [x] EEC with PWM made public (maintainer, 2026-12-03): `solve_PWM` in the dqh frame with the incremental
      inductances, the PWM voltage on the time axis of the simulation, the theoretical frequencies of the
      continuous PWM. Checked against the circuit of a phase (Ld = Lq: exact for every harmonic, both directions of
      the currents), which found the sign of the harmonics with `current_dir=-1` and the last multiple of the
      switching frequency left out of the theoretical frequencies. Not taken: the dqh axes of the machines with
      more than 3 phases (with the 5-phase machine), `Irms_max` of the MTPA (with Step 13).
- [ ] Migration tool on the private `.h5` files and notebooks (local report only: failures fixed in the tool).
      `.h5` (2026-12-02): 126 converted, 104 loaded by v2; the 22 others hold classes of the private work not in
      v2 yet (`LUTdqGrid`: 19, a time-domain loss model: 3), so with Step 13. Found: an unknown class in a field
      typed `X | None` gave a type error ("dict given") instead of naming the class (fixed). Notebooks
      (2026-12-02, dry run): 40 of 42 converted (498 changes; 1 cell with a syntax error left as it is); left to
      check by hand: 88 imports (mostly functions of the private work, to port; the names removed during v1 now
      get their replacement from the map: old windings, `PointMat`, `CellMat`, `FluxLinkFEMM`, `plot_A_2D`...),
      72 calls on objects which may need a container, 7 containers to give.
- [ ] Items of Steps 13 to 15 taken one by one: code ported, public test data, private validation run locally.

## Decisions

Decisions shared with Phase 1: [phase1_benchmark.md](phase1_benchmark.md#decisions).

| Decision | Choice |
|---|---|
| Repository layout | Python packaging standards, applied in Phase 2 (see below), snake_case package and module names included; class sub-packages at the root of `pyleecan`, `_core/`, `interfaces/` (decided 2026-11-29) |
| Imports | absolute in `src/pyleecan` (relative in `_vendor/` only), done after increment (E), before the switch (decided 2026-11-29) |
| File format | `.json` with orjson, large arrays in base64; folder mode kept (decided 2026-11-29) |
| Compatibility with v1 | files only (`.json`); no import or function fallback: migration map, tool, agent guide and clear errors (decided 2026-11-29) |
| Legacy code | branch `legacy` (decided 2026-11-29) |
| Python versions | 3.11 to 3.14, tested with tox (decided 2026-11-29; 3.14 only in Phase 1) |
| Data | in the package (`src/pyleecan/data/`), read-only; the user folder holds the files of the user only (decided 2026-11-29) |
| smoot, swat_em | vendored unmodified under `pyleecan/_vendor/` (Phase 2) |
| SciDataTool | a pyleecan subpackage sharing the class system; no longer a separate library (Phase 2) |
| Executable | `Exe_gen` replaced by a uv-based release script (Phase 2); Windows, Ubuntu and macOS for v2 (how: to discuss) |
| Documentation | Sphinx: `autosummary` (API generated), `napoleon` (numpy docstrings), PyData theme, MyST optional; notebooks in marimo (decided 2026-12-02) |
| Use cases | callable Python objects on generic use case classes, shipped with the package (decided 2026-12-02) |

## Repository layout

Target tree (decided 2026-11-29):

```
src/ tests/ docs/ tutorials/
tools/migration/           contributors' migration tool, outside the wheel
tools/exe/                 from Exe_gen

src/pyleecan/
    slot/ machine/ magnetics/ ...   class sub-packages, at the root of the package
        utils/                      functions of that package only
    _core/            class bases, class lookup, ClassInfo, errors, load / save, config
    interfaces/       femm, gmsh, pyvista, elmer, motorcad (the last two hold classes)
    gui/
    library/          machines and materials
    _vendor/          smoot, swat_em
```

- No `pyleecan/utils` nor `pyleecan/plot` (2026-12-01): a shared function is in `_core` or in
  the `utils` of the lowest package which uses it.
- No `classes/` nor `functions/` package, and no alias of the old ones.

| Today | Target | Note |
|---|---|---|
| `Tests/`, with `Tests/New` | `tests/` at the repository root | `Tests/New` becomes `tests/` once legacy is removed; every folder and module below in lowercase (`tests/methods/slot/test_slot_w11.py`) |
| `Classes_pydantic/<sub-package>` | `src/pyleecan/<sub-package>` | breaks user imports: migration map, guide and tool; the class lookup gets the explicit list of the class packages |
| `classes_common`, the class bases, `load` / `save`, `classes_common.retrocompatibility` | `src/pyleecan/_core/` | one class to load the pyleecan objects (retrocompatibility included) and one class to save them (decided 2026-11-21) |
| `femm_pyleecan`, `gmsh_pyleecan`, `pv_plotter_pyleecan` | `src/pyleecan/interfaces/` | each used by several packages; isolates FEMM 5.0 |
| functions of one package | `src/pyleecan/<sub-package>/utils/` | e.g. the Motor-CAD rules in `interfaces/motorcad/utils/` |
| functions shared by the packages | `utils/` of the lowest package using them, `_core/` | no `pyleecan/utils` (2026-12-01) |
| CamelCase sub-packages and modules (`Functions/FEMM`, `GUI/Dialog/DMachineSetup/SWinding/SWinding.py`, `Methods_new/slot/SlotW10/`) | snake_case names (`gui/dialog/d_machine_setup/s_winding/s_winding.py`) | PEP 8, the rule of the class modules (`lam_slot_wind.py`); class names stay CamelCase; the Qt Designer `.ui` files and the generated `Ui_*` modules follow |
| `Methods_new` | inlined in the class modules | history kept by the octopus merge (Challenges) |
| `src/pyleecan/Generator` | `tools/migration/`: contributors' migration tool, out of the package | pyleecan is no longer generated: the classes become the source; details in the backlog |
| `Classes/_smoot`, `Classes/_swat_em`, their `Functions` parts and copies | `src/pyleecan/_vendor/smoot/`, `src/pyleecan/_vendor/swat_em/` | unmodified, with `LICENSE` (BSD-3, MIT) and a `VENDORED.md` (source fork, commit, local patches); imported, not generated |
| SciDataTool classes, methods and functions | `src/pyleecan/scidatatool/` | a pyleecan subpackage sharing the class system |
| `src/pyleecan/Results` (104 MB), `src/pyleecan/tmp` | outside the package (user folder; `tmp_path` in tests) | could be done earlier: cheap and independent |
| `src/pyleecan/Data` | `src/pyleecan/library/` (`machine/`, `material/`), read with `importlib.resources` | package data (decided 2026-11-29); library and user files separated, see below |
| `Doc`, `Tutorials` | `docs/`, `tutorials/` | sub-folders in lowercase; the v2 plan is already in `docs/v2/` |
| `pytest.ini`, `.pylintrc`, `tox.toml` | `pyproject.toml`, single configuration file (pytest, coverage, tox, ruff, `ty`) | ruff replaces pylint and black (also in `.pre-commit-config.yaml`); see Step 7 |
| `MANIFEST.in` | deleted | setuptools file, not read by `uv_build`; replaced by `[tool.uv.build-backend]` |
| `Exe_gen/` | `tools/exe/` | uv-based release script; Windows, Ubuntu and macOS executables (to discuss) |
| none | `CONTRIBUTING.md` | `CHANGELOG.md` carries the release notes |
| none | `CITATION.cff` | citation of the release (GitHub, Zenodo) |

Vendored code is installed under the `pyleecan` namespace, not as top-level
packages: top-level `smoot`, `swat_em` or `scidatatool` packages would clash with
the original projects installed in the same environment.

## Challenges

- **FEMM 5.0 in Phase 2** (next release, to plan). FEMM 4.2 is replaced
  by FEMM 5.0: the FEMM handler (`_FEMMHandler`, now
  `classes_common/femm_handler.py` behind `femm_pyleecan.handler`) changes,
  and the Windows / Linux support evolves (Linux runs FEMM through wine
  today; FEMM 5.0 should allow parallel runs on Linux too). The parallel
  solve (`MagFEMM.solve_FEMM_parallel`) uses threads
  (`multiprocessing.dummy.Pool`, one handler per thread): investigate
  processes (`multiprocessing` / `concurrent.futures.ProcessPoolExecutor`)
  instead.
- **Keep as much git history as possible in Phase 2** (decided 2026-11-29:
  inlined methods, octopus merge; procedure in the backlog). When
  the next major release keeps only the chosen backend, the code must keep
  its history (`git log --follow`, `git blame`) from the legacy `Methods`,
  `Functions` and `GUI` modules. Difficult because the methods are inlined
  into the generated class modules: one class module gathers many method
  files, which git sees as new code. The switch renames the legacy files to the
  final paths in rename-only commits, joined by an octopus merge, before the
  final content (prototype: 60 % of the class lines blamed on legacy
  commits, 38 % on the migration ones).
- **Nullable fields.** The CSV files do not say which fields can really be `None`,
  so "None everywhere" stays in the legacy layer until Phase 2 types fields as
  `X | None` where needed. Many `ty` diagnostics (optional fields used without
  check) come from this.
