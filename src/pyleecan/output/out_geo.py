"""Gather the geometrical and the global outputs."""

from __future__ import annotations

from pydantic import Field

from pyleecan._core.pyleecan_model import PyleecanModel
from pyleecan.output.out_geo_lam import OutGeoLam
from pyleecan.scidatatool.data import Data


class OutGeo(PyleecanModel):
    """Gather the geometrical and the global outputs

    Attributes
    ----------
    stator : OutGeoLam or None, default None
        Geometry output of the stator
    rotor : OutGeoLam or None, default None
        Geometry output of the rotor
    Wgap_mec : float or None, unit m, default None
        mechanical airgap width (minimal distance between the lamination including magnet)
    Wgap_mag : float or None, unit m, default None
        the magnetic airgap width (distance beetween the two Laminations bore radius)
    Rgap_mec : float or None, unit m, default None
        radius of the center of the mecanical airgap
    Lgap : float or None, unit m, default None
        Airgap active length
    logger_name : str, default "Pyleecan.OutGeo"
        Name of the logger to use
    angle_rotor_initial : float or None, unit rad, default None
        Difference between the d axis angle of the stator and the rotor
    rot_dir : int or None, default None, minimum -1, maximum 1
        Rotation direction of the rotor (rot_dir*N0, default value given by ROT_DIR_REF)
    per_a : int or None, default None
        Number of spatial periodicities of the machine
    is_antiper_a : bool or None, default None
        True if an spatial anti-periodicity is possible after the periodicities
    per_t_S : int or None, default None
        Number of time periodicities of the machine in static referential
    is_antiper_t_S : bool or None, default None
        True if an time anti-periodicity is possible after the periodicities in static referential
    axes_dict : {Data} or None, default None
        Dict containing axes data without periodicities used for plots and to have simulation full time/angle vectors
    per_t_R : int or None, default None
        Number of time periodicities of the machine in rotating referential
    is_antiper_t_R : bool or None, default None
        True if an time anti-periodicity is possible after the periodicities in rotating referential
    """

    stator: OutGeoLam | None = None
    """Geometry output of the stator"""
    rotor: OutGeoLam | None = None
    """Geometry output of the rotor"""
    Wgap_mec: float | None = Field(default=None, json_schema_extra={"unit": "m"})
    """mechanical airgap width (minimal distance between the lamination including magnet)"""
    Wgap_mag: float | None = Field(default=None, json_schema_extra={"unit": "m"})
    """the magnetic airgap width (distance beetween the two Laminations bore radius)"""
    Rgap_mec: float | None = Field(default=None, json_schema_extra={"unit": "m"})
    """radius of the center of the mecanical airgap"""
    Lgap: float | None = Field(default=None, json_schema_extra={"unit": "m"})
    """Airgap active length"""
    logger_name: str = "Pyleecan.OutGeo"
    """Name of the logger to use"""
    angle_rotor_initial: float | None = Field(
        default=None, json_schema_extra={"unit": "rad"}
    )
    """Difference between the d axis angle of the stator and the rotor"""
    rot_dir: int | None = Field(default=None, ge=-1, le=1)
    """Rotation direction of the rotor (rot_dir*N0, default value given by ROT_DIR_REF)"""
    per_a: int | None = None
    """Number of spatial periodicities of the machine"""
    is_antiper_a: bool | None = None
    """True if an spatial anti-periodicity is possible after the periodicities"""
    per_t_S: int | None = None
    """Number of time periodicities of the machine in static referential"""
    is_antiper_t_S: bool | None = None
    """True if an time anti-periodicity is possible after the periodicities in static referential"""
    axes_dict: dict[str, Data] | None = None
    """Dict containing axes data without periodicities used for plots and to have simulation full time/angle vectors"""
    per_t_R: int | None = None
    """Number of time periodicities of the machine in rotating referential"""
    is_antiper_t_R: bool | None = None
    """True if an time anti-periodicity is possible after the periodicities in rotating referential"""
