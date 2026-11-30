"""Generated classes of the simulation sub-package.

The classes are imported from their module on first access, to avoid import
cycles: ``from pyleecan.Classes_pydantic.simulation import DXFImport``.
"""

from typing import TYPE_CHECKING

from pyleecan.classes_common.lazy_classes import lazy_classes

if TYPE_CHECKING:
    from pyleecan.Classes_pydantic.simulation.data_keeper import DataKeeper as DataKeeper
    from pyleecan.Classes_pydantic.simulation.dxf_import import DXFImport as DXFImport
    from pyleecan.Classes_pydantic.simulation.input import Input as Input
    from pyleecan.Classes_pydantic.simulation.input_current import InputCurrent as InputCurrent
    from pyleecan.Classes_pydantic.simulation.input_flux import InputFlux as InputFlux
    from pyleecan.Classes_pydantic.simulation.input_force import InputForce as InputForce
    from pyleecan.Classes_pydantic.simulation.input_voltage import InputVoltage as InputVoltage
    from pyleecan.Classes_pydantic.simulation.op import OP as OP
    from pyleecan.Classes_pydantic.simulation.op_dq import OPdq as OPdq
    from pyleecan.Classes_pydantic.simulation.op_dqf import OPdqf as OPdqf
    from pyleecan.Classes_pydantic.simulation.op_matrix import OPMatrix as OPMatrix
    from pyleecan.Classes_pydantic.simulation.op_slip import OPslip as OPslip
    from pyleecan.Classes_pydantic.simulation.param_explorer import ParamExplorer as ParamExplorer
    from pyleecan.Classes_pydantic.simulation.param_explorer_interval import ParamExplorerInterval as ParamExplorerInterval
    from pyleecan.Classes_pydantic.simulation.param_explorer_set import ParamExplorerSet as ParamExplorerSet
    from pyleecan.Classes_pydantic.simulation.simu1 import Simu1 as Simu1
    from pyleecan.Classes_pydantic.simulation.simulation import Simulation as Simulation
    from pyleecan.Classes_pydantic.simulation.slice_model import SliceModel as SliceModel
    from pyleecan.Classes_pydantic.simulation.var_load import VarLoad as VarLoad
    from pyleecan.Classes_pydantic.simulation.var_load_current import VarLoadCurrent as VarLoadCurrent
    from pyleecan.Classes_pydantic.simulation.var_load_voltage import VarLoadVoltage as VarLoadVoltage
    from pyleecan.Classes_pydantic.simulation.var_opti import VarOpti as VarOpti
    from pyleecan.Classes_pydantic.simulation.var_param import VarParam as VarParam
    from pyleecan.Classes_pydantic.simulation.var_param_sweep import VarParamSweep as VarParamSweep
    from pyleecan.Classes_pydantic.simulation.var_simu import VarSimu as VarSimu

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
