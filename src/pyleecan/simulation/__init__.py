"""Generated classes of the simulation sub-package.

The classes are imported from their module on first access, to avoid import
cycles: ``from pyleecan.simulation import DXFImport``.
"""

from typing import TYPE_CHECKING

from pyleecan._core.lazy_classes import lazy_classes

if TYPE_CHECKING:
    from pyleecan.simulation.data_keeper import DataKeeper
    from pyleecan.simulation.dxf_import import DXFImport
    from pyleecan.simulation.input import Input
    from pyleecan.simulation.input_current import InputCurrent
    from pyleecan.simulation.input_flux import InputFlux
    from pyleecan.simulation.input_force import InputForce
    from pyleecan.simulation.input_voltage import InputVoltage
    from pyleecan.simulation.op import OP
    from pyleecan.simulation.op_dq import OPdq
    from pyleecan.simulation.op_dqf import OPdqf
    from pyleecan.simulation.op_matrix import OPMatrix
    from pyleecan.simulation.op_slip import OPslip
    from pyleecan.simulation.param_explorer import ParamExplorer
    from pyleecan.simulation.param_explorer_interval import ParamExplorerInterval
    from pyleecan.simulation.param_explorer_set import ParamExplorerSet
    from pyleecan.simulation.simu1 import Simu1
    from pyleecan.simulation.simulation import Simulation
    from pyleecan.simulation.slice_model import SliceModel
    from pyleecan.simulation.var_load import VarLoad
    from pyleecan.simulation.var_load_current import VarLoadCurrent
    from pyleecan.simulation.var_load_voltage import VarLoadVoltage
    from pyleecan.simulation.var_opti import VarOpti
    from pyleecan.simulation.var_param import VarParam
    from pyleecan.simulation.var_param_sweep import VarParamSweep
    from pyleecan.simulation.var_simu import VarSimu

__all__ = [
    "DXFImport",
    "DataKeeper",
    "Input",
    "InputCurrent",
    "InputFlux",
    "InputForce",
    "InputVoltage",
    "OP",
    "OPMatrix",
    "OPdq",
    "OPdqf",
    "OPslip",
    "ParamExplorer",
    "ParamExplorerInterval",
    "ParamExplorerSet",
    "Simu1",
    "Simulation",
    "SliceModel",
    "VarLoad",
    "VarLoadCurrent",
    "VarLoadVoltage",
    "VarOpti",
    "VarParam",
    "VarParamSweep",
    "VarSimu",
]

__getattr__, __dir__ = lazy_classes(
    __name__,
    {
        "DataKeeper": "data_keeper",
        "DXFImport": "dxf_import",
        "Input": "input",
        "InputCurrent": "input_current",
        "InputFlux": "input_flux",
        "InputForce": "input_force",
        "InputVoltage": "input_voltage",
        "OP": "op",
        "OPdq": "op_dq",
        "OPdqf": "op_dqf",
        "OPMatrix": "op_matrix",
        "OPslip": "op_slip",
        "ParamExplorer": "param_explorer",
        "ParamExplorerInterval": "param_explorer_interval",
        "ParamExplorerSet": "param_explorer_set",
        "Simu1": "simu1",
        "Simulation": "simulation",
        "SliceModel": "slice_model",
        "VarLoad": "var_load",
        "VarLoadCurrent": "var_load_current",
        "VarLoadVoltage": "var_load_voltage",
        "VarOpti": "var_opti",
        "VarParam": "var_param",
        "VarParamSweep": "var_param_sweep",
        "VarSimu": "var_simu",
    },
)
