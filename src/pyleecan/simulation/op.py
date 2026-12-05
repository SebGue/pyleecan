"""Define the Operating Point of the simulation."""

from __future__ import annotations

from typing import TYPE_CHECKING, Any

import numpy as np
from pydantic import Field

from pyleecan._core.errors import OPMatrixException
from pyleecan._core.pyleecan_model import PyleecanModel


class OP(PyleecanModel):
    """Define the Operating Point of the simulation

    Attributes
    ----------
    N0 : float or None
        Rotor speed
        Unit: rpm; Default: None
    felec : float or None
        Electrical Frequency
        Unit: Hz; Default: None
    Tem_av_ref : float or None
        Output average electromagnetic torque
        Unit: N.m; Default: None
    Pem_av_ref : float or None
        Output average Electromagnetic Power
        Unit: W; Default: None
    Pem_av_in : float or None
        Input average power (e.g. for generator mode)
        Unit: W; Default: None
    efficiency : float or None
        Efficiency
        Default: None
    """

    N0: float | None = Field(default=None, json_schema_extra={"unit": "rpm"})
    """Rotor speed"""
    felec: float | None = Field(default=None, json_schema_extra={"unit": "Hz"})
    """Electrical Frequency"""
    Tem_av_ref: float | None = Field(default=None, json_schema_extra={"unit": "N.m"})
    """Output average electromagnetic torque"""
    Pem_av_ref: float | None = Field(default=None, json_schema_extra={"unit": "W"})
    """Output average Electromagnetic Power"""
    Pem_av_in: float | None = Field(default=None, json_schema_extra={"unit": "W"})
    """Input average power (e.g. for generator mode)"""
    efficiency: float | None = None
    """Efficiency"""

    if TYPE_CHECKING:
        # Members of the daughter classes, for the type checkers
        # (not defined at runtime: no field, no method)

        def get_N0(self, *args: Any, **kwargs: Any) -> float: ...

        @property
        def Id_ref(self) -> Any: ...
        @Id_ref.setter
        def Id_ref(self, value: Any) -> None: ...

        @property
        def Iq_ref(self) -> Any: ...
        @Iq_ref.setter
        def Iq_ref(self, value: Any) -> None: ...

        @property
        def Ud_ref(self) -> Any: ...
        @Ud_ref.setter
        def Ud_ref(self, value: Any) -> None: ...

        @property
        def Uq_ref(self) -> Any: ...
        @Uq_ref.setter
        def Uq_ref(self, value: Any) -> None: ...

        @property
        def If_ref(self) -> Any: ...
        @If_ref.setter
        def If_ref(self, value: Any) -> None: ...

        def get_felec(self, *args: Any, **kwargs: Any) -> float: ...

        def get_Id_Iq(self, *args: Any, **kwargs: Any) -> dict: ...

        def get_I0_Phi0(self, *args: Any, **kwargs: Any) -> dict: ...

        def get_Ud_Uq(self, *args: Any, **kwargs: Any) -> dict: ...

        def get_U0_UPhi0(self, *args: Any, **kwargs: Any) -> dict: ...

        def set_Id_Iq(self, *args: Any, **kwargs: Any) -> None: ...

        def set_Ud_Uq(self, *args: Any, **kwargs: Any) -> None: ...

        def get_slip(self, *args: Any, **kwargs: Any) -> float: ...

    def _get_load(self) -> dict[str, float | None]:
        """Quantities defining the load of the operating point (currents, or voltages when they are not given), the
        speed apart"""
        return {}

    def get_OP_array(self, *arg_list) -> np.ndarray:
        """get the OP_matrix by identifying the columns
        Ex: get_OP_array("N0", "Iq", "Iq", "Tem")
        get_OP_array(OP_matrix) calls get_OP_array("N0", "Id", "Iq", "Tem", "Pem")

        Parameters
        ----------
        self : OP
            Operating Point object to convert to a matrix
        *arg_list : list of str
            arguments to specify the OP_matrix columns name

        Returns
        -------
        OP_matrix: ndarray
            Single line OP_matrix with the selected columns
        """

        # Extract arg_list it the function called from another script with *arg_list
        if len(arg_list) == 1 and type(arg_list[0]) == tuple:
            arg_list = arg_list[0]
        arg_list = list(arg_list)

        # Setup default argument (N0, Id, Iq, Tem, Pem)
        Idq_dict = self.get_Id_Iq()
        if len(arg_list) == 0:
            if self.N0 is not None:
                arg_list.append("N0")
            if Idq_dict["Id"] is not None:
                arg_list.append("Id")
            if Idq_dict["Iq"] is not None:
                arg_list.append("Iq")
            if self.Tem_av_ref is not None:
                arg_list.append("Tem")
            if self.Pem_av_ref is not None:
                arg_list.append("Pem")

        # Init OP_matrix
        OP_matrix = np.zeros((1, len(arg_list)))

        # Set column by column according to arg_list
        I0_dict = self.get_I0_Phi0()
        Udq_dict = self.get_Ud_Uq()
        U0_dict = self.get_U0_UPhi0()
        for ii in range(len(arg_list)):
            # N0
            if arg_list[ii].lower() in ["n0", "no", "0n", "on"]:
                OP_matrix[0, ii] = self.N0
            # Id/Iq
            elif arg_list[ii].lower() in ["id", "di", "id_ref"]:
                OP_matrix[0, ii] = Idq_dict["Id"]
            elif arg_list[ii].lower() in ["iq", "qi", "iq_ref"]:
                OP_matrix[0, ii] = Idq_dict["Iq"]
            # I0/Phi0
            elif arg_list[ii].lower() in ["i0", "0i", "i0_ref"]:
                OP_matrix[0, ii] = I0_dict["I0"]
            elif arg_list[ii].lower() in ["iphi0", "phi0", "phio"]:
                OP_matrix[0, ii] = I0_dict["Phi0"]
            # Tem
            elif arg_list[ii].lower() in ["tem", "t", "tem_av", "tem_av_ref"]:
                OP_matrix[0, ii] = self.Tem_av_ref
            # Pem
            elif arg_list[ii].lower() in ["pem", "p", "pem_av", "pem_av_ref"]:
                OP_matrix[0, ii] = self.Pem_av_ref
            # Ud/Uq
            elif arg_list[ii].lower() in ["ud", "du", "ud_ref"]:
                OP_matrix[0, ii] = Udq_dict["Ud"]
            elif arg_list[ii].lower() in ["uq", "qu", "uq_ref"]:
                OP_matrix[0, ii] = Udq_dict["Uq"]
            # U0/UPhi0
            elif arg_list[ii].lower() in ["u0", "0u", "u0_ref"]:
                OP_matrix[0, ii] = U0_dict["U0"]
            elif arg_list[ii].lower() in ["uphi0", "uphio"]:
                OP_matrix[0, ii] = U0_dict["UPhi0"]
            # If
            elif arg_list[ii].lower() in ["if", "fi"]:
                OP_matrix[0, ii] = self.If_ref
            else:
                raise OPMatrixException(
                    "Error in OP_matrix.get_OP_array, unknow column name for index "
                    + str(ii)
                    + " in "
                    + str(arg_list)
                )

        return OP_matrix

    def is_same_OP(
        self,
        OP: OP,
        *,
        is_speed: bool = True,
        rtol: float = 1e-6,
        atol: float = 1e-6,
    ) -> bool:
        """Whether another operating point is the same: same class, speed, and load (currents, rotor current and slip
        included, or voltages when the currents are not given); the references of torque and power, and the values
        computed (efficiency), are not compared

        Parameters
        ----------
        self : OP
            an OP object
        OP : OP
            Operating point to compare
        is_speed : bool
            True to compare the speeds (N0)
        rtol : float
            Relative tolerance on the values
        atol : float
            Absolute tolerance on the values (A, V, rpm)

        Returns
        -------
        is_same : bool
            True if the operating points are the same
        """
        if type(OP) is not type(self):
            return False
        values, values_OP = self._get_load(), OP._get_load()
        if is_speed:
            values["N0"], values_OP["N0"] = self.N0, OP.N0
        if values.keys() != values_OP.keys():
            return False
        for name, value in values.items():
            value_OP = values_OP[name]
            if value is None or value_OP is None:
                if value is not value_OP:
                    return False
            elif not np.isclose(value, value_OP, rtol=rtol, atol=atol):
                return False
        return True
