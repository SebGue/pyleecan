from ....classes_common.logger_context import get_logger
from ....Functions_pydantic.load import load_init_dict
from ....Classes_pydantic._import import import_class
import numpy as np


def _set_OP_matrix(self, value) -> None:
    """setter of OP_matrix"""
    if isinstance(value, list):
        value = np.array(value)
    if isinstance(value, str):  # Load from file
        try:
            value = load_init_dict(value)[1]
        except Exception as e:
            get_logger(self).error(
                "Error while loading " + value + ", setting None instead"
            )
            value = None
    if isinstance(value, dict) and "__class__" in value:
        class_obj = import_class(value.get('__class__'), 'OP_matrix')
        value = class_obj(init_dict=value)
    elif isinstance(value, np.ndarray):
        # Conver matrix to OP_matrix object
        # Local import: avoids circular imports
        from ....Classes_pydantic.simulation.op_matrix import OPMatrix as class_obj
        value_obj = class_obj()
        value_obj._set_None()
        # N0, Id, Iq, Tem, Pem is the most commun OP_matrix format
        if value.shape[1] == 5:
            value_obj.set_OP_array(value, "N0", "Id", "Iq", "Tem", "Pem")
        elif value.shape[1] == 4:
            value_obj.set_OP_array(value, "N0", "Id", "Iq", "Tem")
        else:
            value_obj.set_OP_array(value, "N0", "Id", "Iq")
        value = value_obj
    elif type(value) is int and value == -1:  # Default constructor
        # Local import: avoids circular imports
        from ....Classes_pydantic.simulation.op_matrix import OPMatrix as OP_matrix
        value = OP_matrix()
    # Validated and stored by the field (the legacy layer sets the parent)
    self.OP_matrix = value
