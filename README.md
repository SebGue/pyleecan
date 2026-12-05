# <img alt="Pyleecan" src="src/pyleecan/gui/resources/images/icon/pyleecan_64.png" height="24"> PYLEECAN

[![License](https://img.shields.io/badge/License-Apache%202.0-blue.svg)](https://opensource.org/licenses/Apache-2.0)
[![Ruff](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/astral-sh/ruff/main/assets/badge/v2.json)](https://github.com/astral-sh/ruff)

**Version 2.0.0 (pre-release, 2.0.0a1).** Pyleecan 2 is not released yet: its changes compared with v1.5.2 are in
the [CHANGELOG](CHANGELOG.md), and v1 code can be migrated with the tool of [tools/migration](tools/migration).

## Presentation
PYLEECAN project provides a **user-friendly, unified, flexible simulation framework for the multiphysic design and optimization of electrical machines and drives**.

The main objective of PYLEECAN is to boost **reproducible research** and **open-science** in electrical engineering. Thus, it is intended for researchers, R&D engineers and teachers in electrical engineering, both on standard and novel topologies of electrical machines. 

For example, PhD students should start with PYLEECAN:

- You can save a lot of time by using existing algorithms dedicated to electrical engineering (e.g. coupling Scilab or Matlab with Femm),
- You can benefit from the community expertise for your research.
- You can contribute to the project to make sure your code is maintained and to enable other researchers to easily reproduce your results.

To achieve all of that, Pyleecan is **open source** with a very permissive license (Apache V2 license).

## Getting Started

Pyleecan runs on Python 3.11 to 3.14, on Windows, Linux and macOS (tested by the CI on Windows and Ubuntu at each
change, on macOS every week). The project is managed with [uv](https://docs.astral.sh/uv/), which installs Python,
the packages and the tools. Three steps: the tools of your system, pyleecan, then VS Code (optional).

### 1. Install the tools

#### Windows 11

In a terminal (PowerShell):

```
winget install --id=astral-sh.uv -e                 # uv
winget install --id=Git.Git -e                      # Git (to develop pyleecan or install it from the repository)
winget install --id=Microsoft.VisualStudioCode -e   # VS Code (optional)
```

Open a new terminal (to get the new `PATH`), then:

```
uv --version
uv python install 3.13                              # Optional: uv downloads Python when it needs it
```

FEMM (for the magnetic model `MagFEMM`): FEMM 5.0 from its [releases](https://github.com/dcm3c/femm-qt/releases)
(installer), or FEMM 4.2 from [femm.info](https://www.femm.info); see [docs/how_to/femm.md](docs/how_to/femm.md).

#### Linux: Ubuntu, Debian and their derivatives

Ubuntu 22.04 or later, Debian 12 or later:

```
sudo apt update
sudo apt install -y curl git
curl -LsSf https://astral.sh/uv/install.sh | sh     # uv, in ~/.local/bin
```

Libraries of Qt (graphical interface, plots) and of gmsh, as in the CI:

```
sudo apt install -y libegl1 libgl1 libglu1-mesa libxkbcommon0 libdbus-1-3 libxcb-cursor0 libxft2 libxcursor1 libxinerama1
```

Open a new terminal, then `uv --version` and, optionally, `uv python install 3.13`.

VS Code (optional): download the `.deb` package from [code.visualstudio.com](https://code.visualstudio.com/download),
then `sudo apt install ./code_*.deb` (it adds the repository of Microsoft for the updates); on Ubuntu,
`sudo snap install code --classic` also works.

FEMM: FEMM 5.0 has no Linux package yet; build it from its sources with the script of the repository (step 2,
"Develop pyleecan", for the clone): `bash tools/femm/build_femm5_linux.sh --deps` (the programs go to
`~/.local/opt/femm-qt`, where pyleecan finds them). FEMM 4.2 is Windows only.

#### macOS

In the Terminal:

```
xcode-select --install                              # Git (Command Line Tools of Apple)
curl -LsSf https://astral.sh/uv/install.sh | sh     # uv (or: brew install uv)
```

Open a new terminal, then `uv --version` and, optionally, `uv python install 3.13`.

VS Code (optional): from [code.visualstudio.com](https://code.visualstudio.com/download), or
`brew install --cask visual-studio-code`.

FEMM: FEMM 5.0 from its [releases](https://github.com/dcm3c/femm-qt/releases); see
[docs/how_to/femm.md](docs/how_to/femm.md). FEMM 4.2 is Windows only.

### 2. Set up pyleecan

The commands are the same on the three systems.

#### Use pyleecan in a project

Until its release, pyleecan 2 is installed from its repository; `<repository>` is its URL, to be defined.

```
uv init my_study
cd my_study
uv add "git+<repository>"                # pyleecan 2, for scripts
uv add "git+<repository>" --extra all    # or: with all the optional parts (GUI, FEMM...)
```

The plain install computes and plots (matplotlib); the other parts are extras (`--extra`, several allowed;
a missing one is named by the error):

| Extra | Installs | For |
|---|---|---|
| `gui` | PySide6, openpyxl, xlrd | the graphical interface (`pyleecan` command) |
| `femm` | pyfemm | the magnetic simulations with FEMM (`MagFEMM`) |
| `mesh` | PyVista (VTK), meshio, pyuff | the plots of the meshes and fields, VTK and UNV files, Elmer |
| `excel` | openpyxl, xlrd | the Excel inputs (`ImportMatrixXls`) |
| `gif` | imageio | the animated plots saved as GIF |
| `motorcad` | sympy | the conversion of Motor-CAD files |
| `gmsh` | gmsh | the meshes made with GMSH |
| `optimization` | deap, pymoo, smt | the optimizations |
| `omp` | scikit-learn | the orthogonal matching pursuit of the data |
| `all` | all of them | |

Versions: semantic versioning from 2.0.0 on the public API (the classes and functions imported from the packages:
`from pyleecan.slot import SlotW11`). A minor version adds and deprecates (the old names keep working and warn), a
major version removes; the files saved by a version load in the later ones. Details: `docs/developer/api_policy.md`.

Python: 3.11 to 3.14, each tested on Windows and Linux. A Python version is supported until its end of life
(3.11: October 2027), longer than the scientific Python ecosystem does ([SPEC 0](https://scientific-python.org/specs/spec-0000/):
three years after its release), for the industrial computers which upgrade late. It is dropped in a minor version,
announced in the CHANGELOG one version before; a new Python version is added once the dependencies support it.

uv creates the environment of the project in `my_study/.venv`. A first script, `my_study/main.py`:

```python
from pyleecan import load_machine

machine = load_machine("Toyota_Prius")
machine.plot()
```

Run it with `uv run python main.py`; the graphical interface with `uv run pyleecan` (extra `gui`).

#### Develop pyleecan

```
git clone <repository>                                                       # URL to be defined (see above)
cd pyleecan
uv sync --all-extras                                                         # Environment in .venv, with the test tools
uv run pytest -m "not slow and not very_slow and not femm and not elmer"    # Fast tests, as the CI
uv run ruff check                                                            # Lint
uv run ruff format                                                           # Format (GUI and vendored code excluded)
uv run ty check                                                              # Types
```

The rules are in `pyproject.toml` and checked by the CI, whatever the editor. More:
[docs/developer/setup.md](docs/developer/setup.md); the changes of pyleecan 2 in the [CHANGELOG](CHANGELOG.md); to
migrate v1 code, the `pyleecan-migrate` tool of [tools/migration](tools/migration) and
[docs/migration.md](docs/migration.md).

### 3. Set up VS Code

1. **Open the folder** of your project or of the clone: `code .` in the terminal, or File > Open Folder. Or, to see
   the folder of the user of pyleecan as well (results, configuration, log; `pyleecan.USER_DIR`), its workspace:

   ```
   uv run pyleecan workspace                # Writes <folder name>.code-workspace: the folder and the user folder
   code my_study.code-workspace             # (or File > Open Workspace from File)
   ```

   In your project, the folder is the one of your study (pyleecan is in its `.venv`); in the clone, the one of the
   repository. The path of the user folder depends on the system and on the user (`%APPDATA%/pyleecan` on Windows,
   `~/.local/share/pyleecan` on Linux, `~/Library/Application Support/pyleecan` on macOS), and VS Code expands no
   variable in the folders of a workspace: the file is written on each computer and not committed (`*.code-workspace`
   is ignored by Git in the repository). `--force` replaces it.
2. **Install the extensions**: VS Code proposes the ones recommended by the repository (`.vscode/extensions.json`:
   Ruff, ty, Python, and marimo for the notebooks of the tutorials, opened as notebooks in the editor); otherwise type
   `@recommended` in the Extensions view. For your own project, install them by name.
3. **Select the Python of the project**: Ctrl+Shift+P (Cmd+Shift+P on macOS) > "Python: Select Interpreter" > the one
   of `.venv` (created by `uv sync` or `uv add`).
4. **Settings** (yours, not committed: Ctrl+Shift+P > "Preferences: Open User Settings (JSON)", or
   `.vscode/settings.json` of the folder, which Git ignores in the repository):

   ```jsonc
   {
       "[python]": {
           "editor.formatOnSave": true,
           "editor.defaultFormatter": "charliermarsh.ruff",
           "editor.codeActionsOnSave": {
               "source.fixAll.ruff": "explicit",
               "source.organizeImports.ruff": "explicit"
           }
       },
       // Types checked by ty, as the CI; Pylance for the hovers, completion and navigation
       "python.analysis.typeCheckingMode": "off",
       // Testing view: the tests of pytest (configured in pyproject.toml)
       "python.testing.pytestEnabled": true
   }
   ```

## Documentation / Website
Website and documentation: to be defined. Meanwhile the documentation can be built from [docs](docs) (see
[docs/developer/setup.md](docs/developer/setup.md)), and the [tutorials](tutorials) show the main features.

## Contact
You can contact us:
* By opening an [issue](https://github.com/Eomys/pyleecan/issues) on Github (to request a feature, ask a question or report a bug) 
* By starting a [discussion](https://github.com/Eomys/pyleecan/discussions)
* By sending an email at pyleecan(at)framalistes.org that redirect to all the maintainers.
