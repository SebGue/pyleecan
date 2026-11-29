"""Deprecated aliases of femm_pyleecan methods (removed in Phase 2)."""

from warnings import warn


def comp_FEMM_dict(*args, **kwargs):
    """Deprecated: use femm_pyleecan.comp_FEMM_dict"""
    from pyleecan.Functions_pydantic.FEMM.femm_pyleecan import femm_pyleecan

    warn(
        "comp_FEMM_dict is deprecated, use femm_pyleecan.comp_FEMM_dict (removed in Phase 2)",
        DeprecationWarning,
        stacklevel=2,
    )
    return femm_pyleecan.comp_FEMM_dict(*args, **kwargs)
