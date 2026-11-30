    def get_machine_periodicity(self, is_rotor_ref=False):
        """Return / Compute the (anti)-periodicities of the machine in time and space domain

        Parameters
        ----------
        self : Output
            An Output object

        Returns
        -------
        per_a : int
            Number of space periodicities of the machine over 2*pi
        is_antisym_a : bool
            True if an anti-periodicity is possible after the space periodicities
        per_t : int
            Number of time periodicities of the machine over time period (p/felec by default if Nrev is None) in static or rotating referential
        is_antisym_t : bool
            True if an anti-periodicity is possible after the time periodicities (in static or rotating referential)
        """

        if (
            self.geo.per_a is None
            or self.geo.is_antiper_a is None
            or self.geo.per_t_S is None
            or self.geo.is_antiper_t_S is None
            or self.geo.per_t_R is None
            or self.geo.is_antiper_t_R is None
        ):
            # Spatial periodicities
            (
                self.geo.per_a,
                self.geo.is_antiper_a,
            ) = self.simu.machine.comp_periodicity_spatial()

            # Time periodicities in both static and rotating referentials
            (
                self.geo.per_t_S,
                self.geo.is_antiper_t_S,
                self.geo.per_t_R,
                self.geo.is_antiper_t_R,
            ) = self.simu.machine.comp_periodicity_time(slip=self.elec.OP.get_slip())

        if is_rotor_ref:
            return (
                self.geo.per_a,
                self.geo.is_antiper_a,
                self.geo.per_t_R,
                self.geo.is_antiper_t_R,
            )

        else:
            return (
                self.geo.per_a,
                self.geo.is_antiper_a,
                self.geo.per_t_S,
                self.geo.is_antiper_t_S,
            )
    # -*- coding: utf-8 -*-

    from os.path import join, abspath, isdir
    from os import makedirs
    from .....definitions import RESULT_DIR


    def get_path_result(self):
        """Return the path to the result folder. If there is a name for the simulation, the path leads to a sub-folder of
        'Results' folder which has the same name. If this sub-folder does not exist, it creates it.

        Parameters
        ----------
        self : Output
            an Output object

        Returns
        -------
        res_path: str
            path to the result folder
        """

        if self.path_result in [None, ""]:
            if self.simu.path_result is not None:
                self.path_result = self.simu.path_result.replace("\\", "/")
            else:
                # If the path doesn't exist, set the default one
                self.path_result = abspath(join(RESULT_DIR, self.simu.name))
            if not isdir(self.path_result):
                makedirs(self.path_result)  # Make sure that the folder exist
        return self.path_result
    # -*- coding: utf-8 -*-

    from numpy import abs as np_abs
    from numpy import exp, linspace, pi, real
    from numpy import max as np_max
    from numpy import min as np_min
    from numpy.linalg import norm

    from pyleecan.definitions import config_dict
    from pyleecan.Functions.Plot.Pyvista.configure_plot import configure_plot
    from pyleecan.Functions.Plot.Pyvista.plot_mesh_field import plot_mesh_field

    COLOR_MAP = config_dict["PLOT"]["COLOR_DICT"]["COLOR_MAP"]
    FONT_FAMILY_PYVISTA = config_dict["PLOT"]["FONT_FAMILY_PYVISTA"]


    def plot_B_mesh(
        self,
        *args,
        indices=None,
        is_surf=False,
        is_radial=False,
        is_center=False,
        clim=None,
        field_name=None,
        group_names=None,
        save_path=None,
        is_show_fig=True,
        win_title=None,
        is_animated=False,
        title="",
        pv_plotter=None,
        is_contour=True,
        is_2D=False
    ):
        """Plot the contour of a field on a mesh using pyvista plotter.

        Parameters
        ----------
        self : MeshSolution
            a MeshSolution object
        *args: list of strings
            List of axes requested by the user, their units and values (optional)
        label : str
            a label
        index : int
            an index
        indices : list
            list of the points to extract (optional)
        is_surf : bool
            field over outer surface
        is_radial : bool
            radial component only
        is_center : bool
            field at element-centers
        clim : list
            a list of 2 elements for the limits of the colorbar
        field_name : str
            title of the field to display on plot
        group_names : list
            a list of str corresponding to group name(s)
        save_path : str
            path to save the figure
        is_show_fig : bool
            To call show at the end of the method
        is_animated : True to animate magnetic flux density
        is_2D : bool
            True plot in 2 dimensions (view on XY)

        Returns
        -------

        """
        MS_B = self.mag.get_meshsolution()

        if group_names is not None:
            MS_B_plot = MS_B.get_group(group_names)
        else:
            MS_B_plot = MS_B

        # Init figure
        if pv_plotter is None:
            if title != "" and win_title == "":
                win_title = title
            elif win_title != "" and title == "":
                title = win_title

            pv_plotter, sargs = configure_plot(
                pv_plotter=pv_plotter,
                win_title=win_title,
            )

            pv_plotter.add_text(
                title,
                position="upper_edge",
                color="black",
                font_size=10,
                font=FONT_FAMILY_PYVISTA,
            )

        # Get the mesh_pv and field
        mesh_pv, field, field_name = MS_B_plot.get_mesh_field_pv(
            *args,
            label="B",
            indices=indices,
            is_surf=is_surf,
            is_radial=is_radial,
            is_center=is_center,
            field_name=field_name,
        )

        # Add field to mesh
        # if is_surf:
        #     surf = mesh_pv.get_surf(indices=indices)
        #     surf[field_name] = real(field)
        #     mesh_field = surf
        # else:
        #     mesh_pv[field_name] = real(field)
        #     mesh_field = mesh_pv
        if clim is None:
            clim = [np_min(real(field)), np_max(real(field))]
            if (clim[1] - clim[0]) / clim[1] < 0.01:
                clim[0] = -abs(clim[1])
                clim[1] = abs(clim[1])

        if is_2D:
            # 2D view
            pv_plotter.view_xy()

        plot_mesh_field(
            pv_plotter,
            sargs,
            field_name,
            clim=clim,
            mesh_pv=mesh_pv,
            field=field,
        )

        if is_contour:
            if MS_B_plot["A_z"].type_element != "node":
                raise Exception(
                    "Cannot field lines if A_z calculated on nodes is not in meshsolution"
                )
            mesh_pv_Az, field_A, field_name_A = MS_B_plot.get_mesh_field_pv(
                *args,
                label="A_z",
                indices=indices,
                is_surf=is_surf,
                is_radial=is_radial,
                is_center=is_center,
                field_name=field_name,
            )
            mesh_pv_Az[field_name_A] = field_A
            contours = mesh_pv_Az.contour()
            pv_plotter.add_mesh(contours, color="black", line_width=5)

        ###########
        # Internal animation (cannot be combined with other plots)
        if is_animated:
            pv_plotter.add_text(
                'Adjust 3D view and press "Q"',
                position="lower_edge",
                color="gray",
                font_size=10,
                font="arial",
            )
            pv_plotter.show(auto_close=False)

            pv_plotter.open_gif(save_path)
            pv_plotter.clear()

            if len(args) == 0 or "time" in args:
                mesh_pv_B, field_B, field_name_B = MS_B_plot.get_mesh_field_pv(
                    "time",
                    label="B",
                    indices=indices,
                )
                nframe = len(field_B)
                is_time = True

                if is_contour:
                    mesh_pv_Az, field_A, field_name_A = MS_B_plot.get_mesh_field_pv(
                        "time",
                        label="A_z",
                        indices=indices,
                    )
            else:
                nframe = 25
                mesh_pv_B, field_B, field_name_B = MS_B_plot.get_mesh_field_pv(args)
                is_time = False
                t = linspace(0.0, 1.0, nframe + 1)[:nframe]

            for i in range(nframe):
                # Compute colorbar boundaries

                if is_time:
                    field = field_B[i, :]
                    phase = 1
                    if is_contour:
                        field_At = field_A[i, :]
                else:
                    field = field_B
                    phase = exp(1j * 2 * pi * t[i])

                    if is_contour:
                        field_At = field_A
                # Compute pyvista object
                plot_mesh_field(
                    pv_plotter,
                    sargs,
                    field_name_B,
                    clim=clim,
                    mesh_pv=mesh_pv_B,
                    field=field,
                    phase=phase,
                )

                if is_contour:
                    mesh_pv_Az[field_name_A] = real(field_At * phase)
                    contours = mesh_pv_Az.contour()
                    pv_plotter.add_mesh(contours, color="black", line_width=5)

                pv_plotter.add_text(
                    title,
                    position="upper_edge",
                    color="black",
                    font_size=10,
                    font="arial",
                )
                pv_plotter.write_frame()
                pv_plotter.clear()
            pv_plotter.close()

        else:
            # Save figure
            if save_path is None and is_show_fig:
                pv_plotter.show()
            elif save_path is not None:
                pv_plotter.reset_camera()
                pv_plotter.show(interactive=False, screenshot=save_path)
    from sys import getsizeof
    from ....Functions.Load.import_class import import_class


    def print_memory(self, tab_level=0, detail_level=1, is_print=True):
        """Print an estimation of the memory usage for each property of the object

        Parameters
        ----------
        self : Output
            An Output object
        tab_level : int
            Number of tab ("    ") to add before each line
        detail_level : int
            Select how many data to display (0: only object size, 1: object + properties, 2:object + detailed properties)
        is_print: bool
            True print, else return str

        Returns
        -------
        mem_str: str
            if is_print == False, return the string that descibe the memory usage of the object
        """

        tab = ""
        for _ in range(tab_level):
            tab += "    "

        Output = import_class("pyleecan.Classes", "Output")
        if type(self) is Output:
            mem_str = tab + "Total Output size: " + str(getsizeof(self)) + " o\n"
        else:  # XOutput (print only the Output part of the size)
            mem_str = tab + "Total Output size: " + str(Output.__sizeof__(self)) + " o\n"
        if detail_level == 0:
            print(mem_str)
            return
        mem_str += tab + "path_result: " + str(getsizeof(self.path_result)) + " o\n"
        mem_str += tab + "logger_name: " + str(getsizeof(self.logger_name)) + " o\n"

        mem_str += tab + "simu: " + str(getsizeof(self.simu)) + " o\n"
        if detail_level > 1:
            mem_str += detail_prop(self, "simu", tab_level=tab_level + 1)

        mem_str += tab + "geo: " + str(getsizeof(self.geo)) + " o\n"
        if detail_level > 1:
            mem_str += detail_prop(self, "geo", tab_level=tab_level + 1)

        mem_str += tab + "elec: " + str(getsizeof(self.elec)) + " o\n"
        if detail_level > 1:
            mem_str += detail_prop(self, "elec", tab_level=tab_level + 1)

        mem_str += tab + "mag: " + str(getsizeof(self.mag)) + " o\n"
        if detail_level > 1:
            mem_str += detail_prop(self, "mag", tab_level=tab_level + 1)

        mem_str += tab + "force: " + str(getsizeof(self.force)) + " o\n"
        if detail_level > 1:
            mem_str += detail_prop(self, "force", tab_level=tab_level + 1)

        mem_str += tab + "struct: " + str(getsizeof(self.struct)) + " o\n"
        if detail_level > 1:
            mem_str += detail_prop(self, "struct", tab_level=tab_level + 1)

        mem_str += tab + "post: " + str(getsizeof(self.post)) + " o\n"

        if is_print:
            print(mem_str)
        else:
            return mem_str


    def detail_prop(self, prop_name, tab_level=1):
        """Detail the content of the property"""

        tab = ""
        for _ in range(tab_level):
            tab += "    "

        mem_str = ""
        prop = getattr(self, prop_name)
        for attr in dir(prop):
            if (
                # Not method
                not callable(getattr(prop, attr))
                # Not private properties
                and not attr.startswith("_")
                # Not following properties
                and attr not in ["VERSION", "logger_name", "parent"]
            ):
                mem_str += (
                    tab
                    + prop_name
                    + "."
                    + attr
                    + ": "
                    + str(getsizeof(getattr(prop, attr)))
                    + " o\n"
                )
        return mem_str
    def get_frame_meshsolution(output, group, loss_name="losses"):
        """Get the magnetic meshsolution and the label suffix of the frame (stator or rotor)
        in which the magnetic quantities of the group are calculated.

        Magnetic meshsolution contains solutions in stator frame (e.g. "B_S") and in rotor frame (e.g. "B_R"),
        each one defined on the elements of its frame and on its own time axis.

        Parameters
        ----------
        output : Output
            an Output object containing a magnetic meshsolution
        group : str
            name of the mesh group (e.g. "stator core", "rotor magnets")
        loss_name : str
            name of the losses to calculate (for error messages)

        Returns
        -------
        meshsol : MeshSolution
            magnetic meshsolution
        suffix : str
            "_S" for stator frame solutions, "_R" for rotor frame solutions
        """

        if output.mag is None:
            raise ValueError("Cannot calculate " + loss_name + " if OutMag is None")

        meshsol = output.mag.meshsolution

        if meshsol is None:
            raise ValueError(
                "Cannot calculate " + loss_name + " if OutMag.meshsolution is None"
            )

        if group not in meshsol.group:
            raise ValueError("Cannot calculate " + loss_name + " for group=" + group)

        suffix = "_S" if "stator" in group else "_R"

        return meshsol, suffix
