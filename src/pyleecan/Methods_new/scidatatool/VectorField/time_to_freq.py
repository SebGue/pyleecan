from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from ....Classes_pydantic.scidatatool.data_nd import DataND


def time_to_freq(self):
    """Performs the Fourier Transform and stores the resulting field in a VectorField of DataFreq objects.
    Parameters
    ----------
    self : VectorField
        a VectorField object
    Returns
    -------
    a VectorField object
    """


    comp_dict: dict[str, DataND] = dict()
    for key, comp in self.components.items():
        comp_dict[key] = comp.time_to_freq()

    return type(self)(name=self.name, symbol=self.symbol, components=comp_dict)
