"""Abstract class for Look Up Table (LUT)."""

from __future__ import annotations

from typing import TYPE_CHECKING

from pyleecan.output.xoutput import XOutput

if TYPE_CHECKING:
    import numpy as np

    from pyleecan.electrical.eec import EEC
    from pyleecan.machine.machine import Machine
    from pyleecan.simulation.op import OP
    from pyleecan.simulation.op_matrix import OPMatrix


class LUT(XOutput):
    """Abstract class for Look Up Table (LUT)

    Attributes
    ----------
    """

    def get_eec(self) -> EEC | None:
        """Get the Electrical Equivalent Circuit

        Parameters
        ----------
        self : LUT
            a LUT object

        Returns
        ----------
        eec : EEC
            Electrical Equivalent Circuit
        """

        # The base Simulation (a table reduced to its grid) has no electrical model
        elec = getattr(self.simu, "elec", None)
        return None if elec is None else elec.eec

    def get_index_OP(self, OP: OP, *, is_speed: bool = False) -> int | None:
        """Index of the simulation of the table at an operating point (``OP.is_same_OP``)

        Parameters
        ----------
        self : LUT
            a LUT object
        OP : OP
            Operating point to find
        is_speed : bool
            True to compare the speeds too (the magnetic outputs of the table hold at any speed)

        Returns
        -------
        index : int or None
            Index of the simulation in the table (None: the operating point is not in the table)
        """
        OPM = self.get_OP_matrix_obj()
        if OPM is None:
            raise ValueError(
                "The look-up table has no operating points (VarLoad.OP_matrix of its simulation)"
            )
        for index in range(OPM.get_N_OP()):
            if OPM.get_OP(index).is_same_OP(OP, is_speed=is_speed):
                return index
        return None

    def get_OP_array(self, *arg_list) -> np.ndarray:
        """Get the Operating Point array

        Parameters
        ----------
        self : LUT
            a LUT object
        *arg_list : list
            Names of the columns ("N0", "Id", "Iq"...)

        Returns
        ----------
        OP_array : ndarray
            Operating Point Matrix object
        """

        OPM = self.get_OP_matrix_obj()
        if OPM is None:
            raise ValueError(
                "The look-up table has no operating points (VarLoad.OP_matrix of its simulation)"
            )
        return OPM.get_OP_array(*arg_list)

    def get_OP_matrix_obj(self) -> OPMatrix | None:
        """Get the Operating Point Matrix

        Parameters
        ----------
        self : LUT
            a LUT object

        Returns
        ----------
        OP_matrix : OPMatrix
            Operating Point Matrix object
        """

        if self.simu is None:
            return None
        var_load = self.simu.get_var_load()
        if var_load is None:
            return None
        return var_load.OP_matrix

    def get_phase_dir(self) -> int | None:
        """Return the Rotation direction of the stator phases

        Parameters
        ----------
        self : LUT
            A LUT object

        Returns
        -------
        phase_dir : int
            Rotation direction of the stator phase
        """

        return self.get_output(0).elec.phase_dir

    def is_same_OP(self, OP: OP, *, is_speed: bool = False) -> bool:
        """Whether an operating point is one of the simulations of the table (``OP.is_same_OP``)

        Parameters
        ----------
        self : LUT
            a LUT object
        OP : OP
            Operating point to find
        is_speed : bool
            True to compare the speeds too (the magnetic outputs of the table hold at any speed)

        Returns
        -------
        is_same : bool
            True if the table has a simulation at the operating point
        """
        return self.get_index_OP(OP, is_speed=is_speed) is not None

    def set_default_simulation(
        self,
        machine: Machine,
        OP_matrix: OPMatrix | np.ndarray | None = None,
        name: str | None = None,
    ) -> None:
        """Set the default simulation to compute the LUT

        Parameters
        ----------
        self : LUT
            A LUT object
        machine : Machine
            The machine to use in the simulation
        OP_matrix : OP_matrix/ndarray
            OP_matrix to use for VarLoadCurrent
        name : str
            Name of the simulation
        """

        # Local import: avoids circular imports
        from pyleecan.magnetics.mag_femm import MagFEMM
        from pyleecan.post.post_lut import PostLUT
        from pyleecan.simulation.input_current import InputCurrent
        from pyleecan.simulation.op_dq import OPdq
        from pyleecan.simulation.simu1 import Simu1
        from pyleecan.simulation.var_load_current import VarLoadCurrent

        if name is None:
            name = "comp_LUT_" + machine.name
        simu = Simu1(name=name, machine=machine)

        # Definition of the input
        simu.input = InputCurrent(
            Nt_tot=8 * 12,
            Na_tot=8 * 200,
            OP=OPdq(N0=1000, Id_ref=0, Iq_ref=0),  # Will be overwritten
        )

        # Set varspeed simulation
        simu.var_simu = VarLoadCurrent(
            is_keep_all_output=True,
            stop_if_error=True,
        )
        if OP_matrix is not None:
            # Explicit conversion of an ndarray to an OPMatrix (Step 13)
            simu.var_simu._set_OP_matrix(OP_matrix)

        # Define second simu for FEMM comparison
        simu.mag = MagFEMM(is_periodicity_a=True, is_periodicity_t=True, nb_worker=4)

        # Postprocessing
        simu.var_simu.postproc_list = [PostLUT(is_save_LUT=True)]

        # Set simu in LUT
        self.simu = simu
