# <img alt="Pyleecan" src="src/pyleecan/gui/resources/images/icon/pyleecan_64.png" height="24"> PYLEECAN

[![PyPI version](https://badge.fury.io/py/pyleecan.svg)](https://badge.fury.io/py/pyleecan)
[![License](https://img.shields.io/badge/License-Apache%202.0-blue.svg)](https://opensource.org/licenses/Apache-2.0)
[![Ruff](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/astral-sh/ruff/main/assets/badge/v2.json)](https://github.com/astral-sh/ruff)

## ⚠️ Maintenance Notice ⚠️

**Pyleecan is undergoing some maintenance.**

The ~~[pyleecan.org](https://pyleecan.org)~~ website is currently unavailable. We are in the process of migrating and reorganizing the project documentation, which will be made available at a new location in the near future.

**This is not the end of the Pyleecan project.** Once the migration is complete, Pyleecan will continue to be actively maintained and further developed. We are using this transition as an opportunity to improve the project infrastructure, documentation, and long-term maintainability.

We appreciate your patience and understanding during this transition. Further information about the new documentation location and the next steps for the project will be announced here soon.

## Presentation
PYLEECAN project provides a **user-friendly, unified, flexible simulation framework for the multiphysic design and optimization of electrical machines and drives**.

The main objective of PYLEECAN is to boost **reproducible research** and **open-science** in electrical engineering. Thus, it is intended for researchers, R&D engineers and teachers in electrical engineering, both on standard and novel topologies of electrical machines. 

For example, PhD students should start with PYLEECAN:

- You can save a lot of time by using existing algorithms dedicated to electrical engineering (e.g. coupling Scilab or Matlab with Femm),
- You can benefit from the community expertise for your research.
- You can contribute to the project to make sure your code is maintained and to enable other researchers to easily reproduce your results.

To achieve all of that, Pyleecan is **open source** with a very permissive license (Apache V2 license).

## Getting Started

Pyleecan runs on Python 3.11 to 3.14 (Windows, Linux, macOS). The project is managed with
[uv](https://docs.astral.sh/uv/), which installs Python, the packages and the tools.

### 1. Install uv

- Windows (PowerShell): `powershell -ExecutionPolicy ByPass -c "irm https://astral.sh/uv/install.ps1 | iex"`
  (or `winget install --id=astral-sh.uv -e`)
- Linux, macOS: `curl -LsSf https://astral.sh/uv/install.sh | sh`

Open a new terminal, then check: `uv --version`. Other ways to install it:
[uv documentation](https://docs.astral.sh/uv/getting-started/installation/).

### 2. Install Python

uv downloads the Python it needs by itself; to install one beforehand:

```
uv python install 3.13
```

A Python already installed (3.11 to 3.14) is used too.

### 3. Use pyleecan in a project

```
uv init my_study
cd my_study
uv add "git+https://github.com/Eomys/pyleecan"                # pyleecan 2, from the repository until its release
uv add "git+https://github.com/Eomys/pyleecan" --extra all    # with the optional models (gmsh, optimization...)
uv run python my_script.py
```

Optional parts (`--extra`): `gmsh` (mesh), `optimization` (deap, pymoo, smt), `omp` (scikit-learn), `all`. Then in
Python:

```python
from pyleecan import load_machine

machine = load_machine("Toyota_Prius")
machine.plot()
```

The graphical interface: `uv run pyleecan`.

### 4. FEMM

The magnetic model `MagFEMM` needs [FEMM](https://www.femm.info): FEMM 5.0 (Windows, Linux, macOS) or FEMM 4.2
(Windows). See [docs/how_to/femm.md](docs/how_to/femm.md).

### 5. Develop pyleecan

```
git clone https://github.com/Eomys/pyleecan
cd pyleecan
uv sync --all-extras                                                # Environment in .venv, with the test tools
uv run pytest -m "not slow and not very_slow and not femm and not elmer"   # Fast tests (as the CI)
uvx ruff check                                                      # Lint
uvx ruff format                                                     # Format (the GUI and vendored code excluded)
uv run ty check                                                     # Types
```

In VS Code, open the folder and install the recommended extensions (`.vscode/extensions.json`: Ruff, ty, Python).
The rules are in `pyproject.toml` and checked by the CI, whatever the editor. More: [docs/developer/setup.md](docs/developer/setup.md),
and the changes of pyleecan 2 in the [CHANGELOG](CHANGELOG.md) (to migrate v1 code: the `pyleecan-migrate` tool of [tools/migration](tools/migration),
[docs/migration.md](docs/migration.md)).

## Origin and Current Status of the Project
[EOMYS ENGINEERING](https://eomys.com/?lang=en) initiated this open-source project in 2018 for the study of electric motors. The project is now backed by [Green Forge Coop](https://www.linkedin.com/company/greenforgecoop/) non profit organization, who also supports the development of [Mosqito](https://github.com/Eomys/MoSQITo) for sound quality and [SciDataTool](https://github.com/Eomys/SciDataTool) for efficient scientific data exploitation. 

**Main Models and Couplings:**

- PYLEECAN is fully coupled to [FEMM](http://www.femm.info) to carry **non-linear magnetostatic** analysis including sliding band and symmetries. For now this coupling is available only on Windows OS. 
- PYLEECAN includes several losses model (based on FEMM coupling output).
- PYLEECAN includes an electrical model to solve the equivalent circuit of PMSM and SCIM machines.
- PYLEECAN is coupled to [GMSH](http://gmsh.info/) **2D/3D finite element mesh generator** to run third-party multiphysic solvers. 
- PYLEECAN is coupled to two different **multiobjective optimization** libraries to carry design optimization of electrical machines.
- PYLEECAN enables to define **Parameter Sweep** of variable speed simulations.

**Main Topologies Features:**

- PYLEECAN includes a **Graphical User Interface** to define main 2D radial flux topologies parametrized geometries (**SPMSM, IPMSM, SCIM, DFIM, WRSM, SRM, SynRM**) including material library and automatic single speed current driven Magnetic FEMM simulations.
- Possibility to import Slot or Hole from DXF files
- Star of Slot Winding (with [swat-em](https://swat-em.readthedocs.io/en/latest/)) and User Defined Winding
- Generic Geometry modeler to draw complex machines in the software coupled with PYLEECAN
- Notches (Yoke and Bore) / Uneven Bore or Yoke shape (compatible with slot/notches) / Machine with more than 2 laminations
Examples can be found in the ~~[gallery](https://pyleecan.org/gallery.html)~~.

If you are interested by a topology or a specific model, you can [open an issue](https://github.com/Eomys/pyleecan/issues) or a [discussion](https://github.com/Eomys/pyleecan/discussions) on this Github repository to talk about it. We will gladly explain how to develop it yourself or we will add it to the development list. We are always looking for experimental data and model validation based on the last scientific research work. 
Even if you don't have time to work on pyleecan, sharing your expertise will be valued by the community. 

## RoadMap
The mid/long term roadmap of the project is detailed [here](https://github.com/Eomys/pyleecan/issues/214)

## Documentation / Website
All the information on the project are available at ~~[www.pyleecan.org](http://www.pyleecan.org)~~. In particular, the ~~[media page](https://pyleecan.org/media.html)~~ gathers the publications, video and screenshots of the project.

## Contact
You can contact us:
* By opening an [issue](https://github.com/Eomys/pyleecan/issues) on Github (to request a feature, ask a question or report a bug) or starting a [discussion](https://github.com/Eomys/pyleecan/discussions)
* By sending an email at pyleecan(at)framalistes.org that redirect to all the maintainers.

You can follow us:
* On our ~~[newsletter](https://pyleecan.org/)~~
* On [GFC youtube channel](https://www.youtube.com/channel/UCfp83IQbz9znqsU28keMjZw) (with webinars and tutorials video)
* On [GFC Linkedin page](https://www.linkedin.com/company/greenforgecoop/)
