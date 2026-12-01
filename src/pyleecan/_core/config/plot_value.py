"""Class constants read from the configuration of the plots."""

from typing import Any

from pyleecan.definitions import config_dict


class PlotValue:
    """Class constant read when it is used: a change of the configuration is seen.

    ``ROTOR_COLOR: ClassVar = PlotValue("COLOR_DICT", "ROTOR_COLOR")`` is
    ``config_dict["PLOT"]["COLOR_DICT"]["ROTOR_COLOR"]``.

    Parameters
    ----------
    keys : str or int
        Keys of the value in ``config_dict["PLOT"]``
    default : Any
        Value when the last key is missing
    """

    def __init__(self, *keys: str | int, default: Any = None):
        self.keys = keys
        self.default = default

    def __get__(self, instance: object, owner: type | None = None) -> Any:
        value = config_dict["PLOT"]
        for key in self.keys[:-1]:
            value = value[key]
        if self.default is not None:
            return value.get(self.keys[-1], self.default)
        return value[self.keys[-1]]
