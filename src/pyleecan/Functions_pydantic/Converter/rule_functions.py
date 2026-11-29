"""Registry of the functions of the complex conversion rules.

``RuleComplex.fct_name`` names a module of this registry, whose
``other_to_P`` / ``P_to_other`` functions convert the parameters (the
first argument is the rule).
"""

from importlib import import_module

from pyleecan.Functions_pydantic.Converter.MotorCAD import (
    add_notch_slotm19,
    arc_duct_polar,
    curve_bh,
    embedded_breadloaf_holem63,
    embedded_parallel_holem62,
    end_winding_lenght,
    inset_breadloaf_slotm12,
    inset_parallel_slotm15,
    interior_u_shape_holem61,
    interior_v_web_holem57,
    rotor_bar,
    rotor_slotw11_h1,
    salient_pole_slotw62,
    set_pole_pair_number,
    skew,
    slotw11_h1,
    slotw14_h1,
    slotw21_h1,
    surface_breadloaf_slotm13,
    surface_parallel_slotm15,
    surface_radial_slotm14,
    winding_layer,
)

RULE_FUNCTIONS = {
    "add_notch_slotM19": add_notch_slotm19,
    "arc_duct_polar": arc_duct_polar,
    "curve_B(H)": curve_bh,
    "embedded_breadloaf_holeM63": embedded_breadloaf_holem63,
    "embedded_parallel_holeM62": embedded_parallel_holem62,
    "end_winding_lenght": end_winding_lenght,
    "inset_breadloaf_slotM12": inset_breadloaf_slotm12,
    "inset_parallel_slotM15": inset_parallel_slotm15,
    "interior_U_shape_holeM61": interior_u_shape_holem61,
    "interior_V_web_holeM57": interior_v_web_holem57,
    "rotor_bar": rotor_bar,
    "rotor_slotW11_H1": rotor_slotw11_h1,
    "salient_pole_slotW62": salient_pole_slotw62,
    "set_pole_pair_number": set_pole_pair_number,
    "skew": skew,
    "slotW11_H1": slotw11_h1,
    "slotW14_H1": slotw14_h1,
    "slotW21_H1": slotw21_h1,
    "surface_breadloaf_slotM13": surface_breadloaf_slotm13,
    "surface_parallel_slotM15": surface_parallel_slotm15,
    "surface_radial_slotM14": surface_radial_slotm14,
    "winding_layer": winding_layer,
}
"""{rule name (RuleComplex.fct_name): module of its functions}"""

DEPRECATED_RULE_FUNCTIONS = {
    "slotW23_H1": "slotw23_h1",
}
"""{rule name: module name} of the deprecated rule modules (loaded on
request, they warn)"""


def rule_function_module(fct_name):
    """Module of the functions of a complex rule

    Parameters
    ----------
    fct_name : str
        Name of the rule functions (RuleComplex.fct_name)

    Returns
    -------
    module : module
        Module with the other_to_P and P_to_other functions
    """
    if fct_name in RULE_FUNCTIONS:
        return RULE_FUNCTIONS[fct_name]
    if fct_name in DEPRECATED_RULE_FUNCTIONS:
        return import_module(
            f".MotorCAD.{DEPRECATED_RULE_FUNCTIONS[fct_name]}", __package__
        )
    raise KeyError(f"Unknown complex rule functions: {fct_name!r}")
