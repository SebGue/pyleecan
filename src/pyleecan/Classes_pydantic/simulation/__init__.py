"""Generated classes of the simulation sub-package.

The classes are imported from their module on first access, to avoid import
cycles: ``from pyleecan.Classes_pydantic.simulation import DXFImport``.
"""

from typing import TYPE_CHECKING

from ...classes_common.lazy_classes import lazy_classes

if TYPE_CHECKING:
    from .data_keeper import DataKeeper as DataKeeper
    from .dxf_import import DXFImport as DXFImport
    from .input import Input as Input
    from .input_current import InputCurrent as InputCurrent
    from .input_flux import InputFlux as InputFlux
    from .input_force import InputForce as InputForce
    from .input_voltage import InputVoltage as InputVoltage
    from .op import OP as OP
    from .op_dq import OPdq as OPdq
    from .op_dqf import OPdqf as OPdqf
    from .op_matrix import OPMatrix as OPMatrix
    from .op_slip import OPslip as OPslip
    from .param_explorer import ParamExplorer as ParamExplorer
    from .param_explorer_interval import ParamExplorerInterval as ParamExplorerInterval
    from .param_explorer_set import ParamExplorerSet as ParamExplorerSet
    from .simu_1 import Simu1 as Simu1
    from .simulation import Simulation as Simulation
    from .slice_model import SliceModel as SliceModel
    from .var_load import VarLoad as VarLoad
    from .var_load_current import VarLoadCurrent as VarLoadCurrent
    from .var_load_voltage import VarLoadVoltage as VarLoadVoltage
    from .var_opti import VarOpti as VarOpti
    from .var_param import VarParam as VarParam
    from .var_param_sweep import VarParamSweep as VarParamSweep
    from .var_simu import VarSimu as VarSimu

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
        "Simu1": "simu_1",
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
