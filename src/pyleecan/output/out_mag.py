    # -*- coding: utf-8 -*-


    def clean(self, clean_level=1):
        """Clean Magnetics standard outputs depending on cleaning level

        Parameters
        ----------
        self : OutMag
            the OutMag object to update
        clean_level : int
            Value to indicate which fields to clean in OutMag (default=1/min=0/max=4/5=LUT)

        """

        # if clean_level = 0:
        # keep all outputs

        if clean_level == 5:  # LUT
            # Keep B, Tem_slice, Phi_wind_slice
            self.meshsolution = None
            self.Tem = None
            self.Phi_wind = None
            self.Phi_wind_stator = None
            self.emf = None
            self.internal = None
            self.axes_dict = None
            return

        if clean_level > 0:
            # clean meshsolution
            self.meshsolution = None

        if clean_level > 1:
            # clean airgap flux density
            self.B = None

        if clean_level > 2:
            # clean Tem/Phi_wind quantities
            self.Tem = None
            self.Tem_slice = None
            self.Phi_wind_slice = None
            self.Phi_wind_stator = None
            self.Phi_wind = None
            self.emf = None

        if clean_level > 3:
            # clean all internal outputs
            self.internal = None
            self.axes_dict = None

        else:
            # clean internal depending on log_level
            self.internal.clean(clean_level)
    def comp_emf(self):
        """Compute the Electromotive force [V]

        Parameters
        ----------
        self : OutMag
            an OutMag object

        """

        # Get stator winding flux
        Phi_wind = self.Phi_wind[self.parent.simu.machine.stator.get_label()]

        EMF = Phi_wind.get_data_along("time=derivate", "phase")

        EMF.name = "Stator Winding Electromotive Force"
        EMF.unit = "V"
        EMF.symbol = "EMF"

        self.emf = EMF
    from numpy import pi


    def comp_power(self):
        """Compute the Ouput power

        Parameters
        ----------
        self : OutMag
            An OutMag object
        """

        if (
            self.parent is not None
            and self.parent.elec is not None
            and self.parent.elec.OP.get_N0() is not None
            and self.Tem_av is not None
        ):
            self.Pem_av = 2 * pi * self.parent.elec.OP.get_N0() / 60 * self.Tem_av
        else:
            self.Pem_av = None
    from numpy import pi

    from ....Functions.SciDataTool.derivation_integration import integrate


    def comp_torque_MT(self):
        """Compute the rotor electromagnetic torque from Maxwell Stress Tensor.

        Parameters
        ----------
        self : OutMag
            an OutMag object

        Returns
        -------
        Tem_slice : ndarray
            Rotor electromagnetic torque per slice [N]

        """
        Tem_slice = None
        B = self.B

        if (
            B is not None
            and "radial" in B.components.keys()
            and "tangential" in B.components.keys()
        ):
            machine = self.parent.simu.machine

            # Load airgap Maxwell Stress Tensor
            Brphiz = B.get_rphiz_along(
                "time[smallestperiod]",
                "angle[smallestperiod]",
                "z[smallestpattern]",
                is_squeeze=False,
            )

            Br = Brphiz["radial"]
            Bt = Brphiz["tangential"]

            if self.Rag is None:
                R = machine.comp_Rgap_mec()
            else:
                R = self.Rag

            # Magnetic void permeability
            mu_0 = 4 * pi * 1e-7

            # Integrate over angle to get the electromagnetic torque per slice
            Nper, _ = B.get_axes()[1].get_periodicity()
            Tem_slice = (
                R**2
                / mu_0
                * integrate(
                    values=Br * Bt,
                    ax_val=Brphiz["angle"],
                    index=1,
                    Nper=Nper,
                    is_aper=False,
                    is_phys=True,
                )[:, 0, :]
            )

            if Tem_slice.ndim == 1:
                Tem_slice = Tem_slice[:, None]

        return Tem_slice
    # -*- coding: utf-8 -*-
    from ....Functions.MeshSolution.get_area import get_area
    from ....Functions.MeshSolution.get_indices_limited import get_indices_limited


    def get_demag(self, Hmax, group_name=None):
        """Get the surface area of the magnets that exceed a given field strenght H

        Parameters
        ----------
        Hmax : float
            demagnetization field strenght

        group_name : str
            optional name of the group, default group is 'rotor magnets'

        Return
        ------
        area : float
            surface area that exceed the max. field strength

        area_ref : float
            total magnets surface area as a reference

        indices : list
            list of elements indices that exceed the max. field strength

        """
        if group_name is None:
            group_name = "rotor magnets"
        if group_name in self.meshsolution.group.keys():
            inds = get_indices_limited(
                self.meshsolution, label="H", group_names=group_name, max_value=Hmax
            )

            area_ref = get_area(self.meshsolution, group_names=group_name)
            area = get_area(self.meshsolution, group_names=group_name, indices=inds)
        else:
            area, area_ref, inds = None, None, []

        return area, area_ref, inds
    import numpy as np

    from ....Classes.MeshSolution import MeshSolution
    from ....Classes.SolutionData import SolutionData
    from ....Classes.SolutionVector import SolutionVector
    from ....Functions.MeshSolution.build_solution_data import build_solution_data
    from ....Functions.MeshSolution.build_solution_vector import build_solution_vector


    def get_meshsolution(self, Time=None):
        """Get magnetic meshsolution with solutions of stator and rotor frames merged on the same Time axis.

        OutMag.meshsolution stores solutions in stator frame (e.g. "B_S") and in rotor frame (e.g. "B_R"),
        each one defined on the elements of its frame with its own time axis.
        The returned meshsolution contains one solution per quantity (e.g. "B") defined on all elements.
        It is not stored in OutMag.

        Parameters
        ----------
        self : OutMag
            a OutMag object
        Time : Data1D
            Time axis on which to merge stator and rotor solutions (default: full time axis without periodicity)

        Returns
        -------
        meshsol : MeshSolution
            MeshSolution containing magnetic quantities for both stator and rotor elements
        """

        if self.meshsolution is None:
            return None

        # Pairs of stator / rotor frame solutions
        label_list = [
            key[:-2]
            for key in self.meshsolution
            if key.endswith("_S") and key[:-2] + "_R" in self.meshsolution
        ]

        if len(label_list) == 0:
            # Meshsolution is not split in stator and rotor frames
            return self.meshsolution

        if Time is None:
            Time = self.axes_dict["time"].get_axis_periodic(Nper=1, is_aper=False)

        time_val = Time.get_values(is_smallestperiod=True)

        Indice_Element = self.axes_dict["indice_element"]
        indice_element_S = self.axes_dict["indice_element_S"].values
        indice_element_R = self.axes_dict["indice_element_R"].values
        Nelem = Indice_Element.get_length()

        if "indice_node" in self.axes_dict:
            Indice_Node = self.axes_dict["indice_node"]
            indice_node_S = self.axes_dict["indice_node_S"].values
            indice_node_R = self.axes_dict["indice_node_R"].values
            Nnode = Indice_Node.get_length()

        Nt = time_val.size
        Nz = self.axes_dict["z"].get_length(is_pattern=True)

        # Rebuild solution dict containing both stator and rotor values
        solution_dict = {}
        for label in label_list:
            sol_S = self.meshsolution[label + "_S"]
            sol_R = self.meshsolution[label + "_R"]

            if sol_S.type_element == "node":
                Nval = Nnode
                ind_S = indice_node_S
                ind_R = indice_node_R
                Indice = Indice_Node
            else:
                Nval = Nelem
                ind_S = indice_element_S
                ind_R = indice_element_R
                Indice = Indice_Element

            axis_list = [Time.copy(), Indice.copy(), self.axes_dict["z"].copy()]

            if isinstance(sol_S, SolutionVector):
                # Case for B, H

                # Calculate stator and rotor VectorField on time values
                vf_S = sol_S.field.get_vectorfield_along(
                    "time=axis_data",
                    "indice",
                    "z[smallestpattern]",
                    axis_data={"time": time_val},
                )
                vf_R = sol_R.field.get_vectorfield_along(
                    "time=axis_data",
                    "indice",
                    "z[smallestpattern]",
                    axis_data={"time": time_val},
                )

                # Rebuild values array in initial mesh format for each component
                sol_val = np.zeros((Nt, Nval, Nz, 2), dtype=float)
                for ii, (comp_S, comp_R) in enumerate(
                    zip(vf_S.components.values(), vf_R.components.values())
                ):
                    if comp_S.values.ndim == 2:  # No slices
                        sol_val[:, ind_S, :, ii] = comp_S.values.T[:, :, None]
                        sol_val[:, ind_R, :, ii] = comp_R.values.T[:, :, None]
                    else:
                        sol_val[:, ind_S, :, ii] = comp_S.values.swapaxes(0, 1)
                        sol_val[:, ind_R, :, ii] = comp_R.values.swapaxes(0, 1)

                solution_dict[label] = build_solution_vector(
                    field=sol_val,
                    axis_list=axis_list,
                    name=vf_S.name,
                    symbol=sol_S.label,
                    unit=comp_S.unit,
                    type_element=sol_S.type_element,
                )

            elif isinstance(sol_S, SolutionData):
                # Case for Az_elem, Az_node, mu

                # Calculate stator and rotor DataTime on time values
                dt_S = sol_S.field.get_data_along(
                    "time=axis_data",
                    "indice",
                    "z[smallestpattern]",
                    axis_data={"time": time_val},
                )
                dt_R = sol_R.field.get_data_along(
                    "time=axis_data",
                    "indice",
                    "z[smallestpattern]",
                    axis_data={"time": time_val},
                )

                # Rebuild values array in initial mesh format
                sol_val = np.zeros((Nt, Nval, Nz), dtype=float)
                if dt_S.values.ndim == 2:  # No slices
                    sol_val[:, ind_S, :] = dt_S.values[:, :, None]
                    sol_val[:, ind_R, :] = dt_R.values[:, :, None]
                else:
                    sol_val[:, ind_S, :] = dt_S.values
                    sol_val[:, ind_R, :] = dt_R.values

                solution_dict[label] = build_solution_data(
                    field=sol_val,
                    axis_list=axis_list,
                    name=dt_S.name,
                    symbol=sol_S.label,
                    unit=dt_S.unit,
                    type_element=sol_S.type_element,
                )

            else:
                raise TypeError("Expecting SolutionVector or SolutionData as field")

        return MeshSolution(
            label=self.meshsolution.label,
            mesh=self.meshsolution.mesh,
            solution_dict=solution_dict,
            dimension=self.meshsolution.dimension,
            group=self.meshsolution.group,
        )
    from numpy import max as np_max
    from numpy import mean as np_mean
    from numpy import min as np_min

    from ....Classes.DataTime import DataTime
    from ....Classes.Norm_ref import Norm_ref
    from ....Classes.VectorField import VectorField
    from ....Functions.labels import STATOR_LAB


    def store(self, out_dict, axes_dict):
        """Store the standard outputs of Magnetics that are temporarily in out_dict as arrays into OutMag as Data object

        Parameters
        ----------
        self : OutMag
            the OutMag object to update
        out_dict : dict
            Dict containing all magnetic quantities that have been calculated in comp_flux_airgap
        axes_dict: {Data}
            Dict of axes used for magnetic calculation

        """

        # Store axes dict
        self.axes_dict = axes_dict

        # Get time/frequency axis
        if "freqs" in axes_dict:
            ax1 = axes_dict["freqs"]
            if "freqs_Tem" in axes_dict:
                ax1_Tem = axes_dict["freqs_Tem"]
            else:
                ax1_Tem = None
        else:
            ax1 = axes_dict["time"]
            if "time_Tem" in axes_dict:
                ax1_Tem = axes_dict["time_Tem"]
            else:
                ax1_Tem = None

        # Get angle/wavenumber axis
        if "wavenumber" in axes_dict:
            ax2 = axes_dict["wavenumber"]
        else:
            ax2 = axes_dict["angle"]

        # Store airgap flux as VectorField object
        # Axes for each airgap flux component
        axis_list = [ax1, ax2, axes_dict["z"]]

        # Create VectorField with empty components
        if "B_{rad}" in out_dict or "B_{circ}" in out_dict or "B_{ax}" in out_dict:
            self.B = VectorField(
                name="Air gap flux density",
                symbol="B",
            )

        # Radial flux component
        if "B_{rad}" in out_dict:
            self.B.components["radial"] = DataTime(
                name="Air gap radial flux density",
                unit="T",
                symbol="B_{rad}",
                axes=axis_list,
                values=out_dict.pop("B_{rad}"),
            )
        # Tangential flux component
        if "B_{circ}" in out_dict:
            self.B.components["tangential"] = DataTime(
                name="Air gap circumferential flux density",
                unit="T",
                symbol="B_{circ}",
                axes=axis_list,
                values=out_dict.pop("B_{circ}"),
            )
        # Axial flux component
        if "B_{ax}" in out_dict:
            self.B.components["axial"] = DataTime(
                name="Air gap axial flux density",
                unit="T",
                symbol="B_{ax}",
                axes=axis_list,
                values=out_dict.pop("B_{ax}"),
            )

        # Store electromagnetic torque over time, and global values: average, peak to peak and ripple
        if (
            "Tem" in out_dict
            or (
                self.parent is not None
                and self.parent.simu is not None
                and self.parent.simu.machine is not None
                and self.B is not None
                and "radial" in self.B.components.keys()
                and "tangential" in self.B.components.keys()
            )
            and ax1_Tem is not None
        ):
            if "Tem" in out_dict:
                Tem_slice = out_dict.pop("Tem")
            else:
                Tem_slice = self.comp_torque_MT()

            # Store electromagnetic torque per slice (in Newton)
            self.Tem_slice = DataTime(
                name="Electromagnetic torque (axial density)",
                unit="N",
                symbol="T_{em}",
                axes=[ax1_Tem, axes_dict["z"]],
                values=Tem_slice,
                normalizations={"ref": Norm_ref(ref=self.Tem_norm)},
            )

            # Integrate over slice axis to get overall torque (in Newton meter)
            self.Tem = self.Tem_slice.get_data_along("time[smallestperiod]", "z=integrate")
            self.Tem.name = "Electromagnetic torque"

            # Calculate average torque in Nm
            self.Tem_av = np_mean(self.Tem.values)
            # self.Tem_av = float(self.Tem.get_along("time=mean")[self.Tem.symbol])

            # Calculate peak to peak torque in absolute value [N.m]
            self.Tem_rip_pp = abs(np_max(self.Tem.values) - np_min(self.Tem.values))

            # Calculate torque ripple in percentage [%]
            if self.Tem_av != 0:
                self.Tem_rip_norm = self.Tem_rip_pp / self.Tem_av
            else:
                self.Tem_rip_norm = None

        # Store list of winding flux linkage, stator winding fluxlinkage
        # and calculate electromotive force
        if "Phi_wind" in out_dict:
            machine = self.parent.simu.machine
            self.Phi_wind_slice = dict()
            self.Phi_wind = dict()
            for key, phi_wind in out_dict["Phi_wind"].items():
                # Store stator winding flux
                lam = machine.get_lam_by_label(key)

                Phase = self.parent.elec.axes_dict["phase_" + key]
                prefix = "Stator" if lam.is_stator else "Rotor"

                # Store winding flux linkage per phase and per slice (in Weber per meter)
                self.Phi_wind_slice[key] = DataTime(
                    name=prefix + " Winding Flux (axial density)",
                    unit="Wb/m",
                    symbol="Phi_{wind}",
                    axes=[ax1, Phase, axes_dict["z"]],
                    values=phi_wind,
                )
                # Integrate over slice axis to get overall winding flux linkage (in Weber)
                self.Phi_wind[key] = self.Phi_wind_slice[key].get_data_along(
                    "time[smallestperiod]", "phase", "z=integrate"
                )
                self.Phi_wind[key].name = prefix + " Winding Flux"

            # Particular case: Phi_wind for stator-0 has its own property
            if STATOR_LAB + "-0" in out_dict["Phi_wind"].keys():
                # TODO fix for multi stator/lamination
                self.Phi_wind_stator = self.Phi_wind[STATOR_LAB + "-0"]

            # Electromotive force computation
            # self.comp_emf()

        # Store MeshSolution object
        if "meshsolution" in out_dict:
            self.meshsolution = out_dict.pop("meshsolution")

        if "Rag" in out_dict:
            self.Rag = out_dict.pop("Rag")
