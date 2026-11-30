    from numpy import pi

    from ....Classes.LamSlot import LamSlot
    from ....Functions.labels import update_RTS_index
    from ....Functions.labels import (
        BOUNDARY_PROP_LAB,
        COND_BOUNDARY_PROP_LAB,
        WIND_LAB,
        YSMR_LAB,
        YSML_LAB,
        decode_label,
    )


    def build_geometry(self, sym=1, alpha=0, delta=0, is_circular_radius=False):
        """Build the geometry of the Lamination with winding in slots

        Parameters
        ----------
        self : LamSlotWind
            A LamSlotWind object
        sym : int
            Symmetry factor (1= full machine, 2= half of the machine...)
        alpha : float
            Angle for rotation [rad]
        delta : complex
            Complex value for translation
        is_circular_radius : bool
            True to add surfaces to "close" the Lamination radii

        Returns
        -------
        surf_list : list
            list of surfaces needed to draw the lamination

        """
        # getting the Lamination surface
        surf_lam = LamSlot.build_geometry(
            self, sym=sym, alpha=alpha, delta=delta, is_circular_radius=is_circular_radius
        )
        surf_list = list()
        if self.slot is not None and self.slot.Zs != 0:
            # getting number of slot
            Zs = self.slot.Zs
            # getting angle between Slot
            slot_pitch = 2 * pi / Zs
            # getting Nrad and Ntan
            if self.winding is None or self.winding.conductor is None:
                Nrad, Ntan = 1, 1
                surf_Wind = list()
            else:
                try:
                    Nrad, Ntan = self.winding.get_dim_wind()
                except Exception:
                    Nrad, Ntan = 1, 1

                surf_Wind = self.slot.build_geometry_active(
                    Nrad=Nrad,
                    Ntan=Ntan,
                    alpha=alpha,
                    delta=delta,
                )

            st = self.get_label()
            assert (self.slot.Zs % sym) == 0, (
                "ERROR, Wrong symmetry for "
                + st
                + " "
                + str(self.slot.Zs)
                + " slots and sym="
                + str(sym)
            )
            for ii in range(Zs // sym):  # for each slot
                # for each part of the winding surface in the slot
                for surf in surf_Wind:
                    new_surf = surf.copy()
                    # changing the slot reference number
                    new_surf.label = update_RTS_index(
                        label=surf.label, S_id=ii, surf_type_label=WIND_LAB
                    )
                    new_surf.rotate(ii * slot_pitch)
                    surf_list.append(new_surf)
            # Update the winding BC (if winding side matches sym lines ex: SlotM18)
            if self.slot.is_full_pitch_active() and sym > 1:
                for surf in surf_list:
                    label_dict = decode_label(surf.label)
                    # Set BC on Right side / Ox
                    if label_dict["S_id"] == 0:
                        # Find the lines to add the BC
                        for line in surf.get_lines():
                            if (
                                line.prop_dict is not None
                                and COND_BOUNDARY_PROP_LAB in line.prop_dict
                                and line.prop_dict[COND_BOUNDARY_PROP_LAB] == YSMR_LAB
                            ):
                                line.prop_dict.update(
                                    {
                                        BOUNDARY_PROP_LAB: st
                                        + "_"
                                        + YSMR_LAB
                                        + "-"
                                        + str(label_dict["R_id"])
                                    }
                                )
                    # Set BC on Left side / last active surface
                    if label_dict["S_id"] == Zs // sym - 1:
                        # Find the lines to add the BC
                        for line in surf.get_lines():
                            if (
                                line.prop_dict is not None
                                and COND_BOUNDARY_PROP_LAB in line.prop_dict
                                and line.prop_dict[COND_BOUNDARY_PROP_LAB] == YSML_LAB
                            ):
                                line.prop_dict.update(
                                    {
                                        BOUNDARY_PROP_LAB: st
                                        + "_"
                                        + YSML_LAB
                                        + "-"
                                        + str(label_dict["R_id"])
                                    }
                                )
            # Add wedges if any
            if self.slot.wedge_mat is not None:
                wedge_list = self.slot.get_surface_wedges()
                for ii in range(Zs // sym):  # for each slot
                    # for each wedges surface in the slot
                    for surf in wedge_list:
                        new_surf = type(surf)(init_dict=surf.as_dict())
                        # changing the slot reference number
                        new_surf.label = update_RTS_index(label=surf.label, S_id=ii)
                        new_surf.rotate(ii * slot_pitch)
                        surf_list.append(new_surf)
            # Shift to have a tooth center on Ox
            for surf in surf_list:
                surf.rotate(pi / Zs)

        surf_list = surf_lam + surf_list

        return surf_list
    # -*- coding: utf-8 -*-

    from ....Classes.Lamination import Lamination
    from ....Methods.Machine.LamSlotWind import *


    def check(self):
        """Check that the Lamination object is correct

        Parameters
        ----------
        self :
            A LamSlotWind object

        Returns
        -------
        None

        Raises
        _______
        LWC_SlotTooLong
            The Slot is too long for the lamination (HYoke <0)
        LWC_MismatchPhase
            The Winding and the Converter don't have the same number of phase
        LWC_OverlappingSlot
            The Lamination has overlapping slot
        """

        Lamination.check(self)

        self.winding.conductor.check()
        self.slot.check()

        if self.comp_height_yoke() < 0:
            raise LWC_SlotTooLong("The Slot is too long for the lamination " "(HYoke <0)")

        """
        Wt = self.slot.comp_tooth_widths()["WTooth_min"]

        if Wt < 0:
            raise LWC_OverlappingSlot("The Lamination has overlapping slot")
        """
    from numpy import abs as np_abs, angle as np_angle, pi


    def comp_angle_d_axis(self, is_plot=False):
        """Compute the angle between the X axis and the first d+ axis
        By convention a "Tooth" is centered on the X axis
        Parameters
        ----------
        self : LamSlotWind
            A LamSlotWind object
        is_plot : bool
            True to plot d axis position regarding unit mmf
        Returns
        -------
        d_angle : float
            angle between the X axis and the first d+ axis
        """

        if self.winding is None or self.winding.qs == 0 or self.winding.conductor is None:
            return 0

        p = self.get_pole_pair_number()

        MMF, _ = self.comp_mmf_unit(Nt=100, Na=400 * p)

        # Get angle values
        results1 = MMF.get_along("angle[oneperiod]")
        angle_stator = results1["angle"]

        # Get the unit mmf FFT and wavenumbers
        results = MMF.get_along("wavenumber")
        wavenumber = results["wavenumber"]
        mmf_ft = results[MMF.symbol]

        # Find the fundamental harmonic of MMF
        indr_fund = np_abs(wavenumber - p).argmin()
        phimax = np_angle(mmf_ft[indr_fund])

        # Get the angle for which mmf is max
        # MMF_max = A*cos(p*d_angle + phimax) which is maximum for p*d_angle + phimax = 2*pi
        d_angle = ((2 * pi - phimax) / p) % (2 * pi / p)

        if is_plot:
            import matplotlib.pyplot as plt
            from numpy import squeeze, argmax, cos

            # Reconstruct fundamental MMF wave
            magmax = np_abs(mmf_ft[indr_fund])
            mmf_waveform = magmax * cos(p * angle_stator + phimax)

            # Get the first angle where mmf is max
            I_max = argmax(mmf_waveform)
            d_angle0 = angle_stator[I_max]  # d_angle0->d_angle when Na->inf

            fig, ax = plt.subplots()
            ax.plot(
                angle_stator, squeeze(MMF.get_along("angle[oneperiod]")[MMF.symbol]), "k"
            )
            ax.plot(angle_stator, mmf_waveform, "r")
            ax.plot([d_angle, d_angle], [-magmax, magmax], "--k")
            ax.plot([d_angle0, d_angle0], [-magmax, magmax], "--b")
            plt.show()

        return d_angle
    def comp_fill_factor(self):
        """Compute the fill factor of the winding

        Parameters
        ----------
        self : LamSlotWind
            a LamSlotWind object

        Returns
        -------
        Kfill : float
            fill factor of the winding
        """

        if self.winding is None or self.winding.qs == 0 or self.winding.conductor is None:
            return 0
        else:
            # compute the number of conductors per slot
            Ncps = self.winding.comp_Ncps()

            # compute the winding surfaces
            S_slot_wind = self.slot.comp_surface_active()
            S_wind_act = self.winding.conductor.comp_surface_active() * Ncps

            return S_wind_act / S_slot_wind
    def comp_lengths_winding(self):
        """Compute the lengths of the Lamination's Winding.
        - Lwtot : total length of lamination winding incl. end-windings and
        radial ventilation ducts [m].
        - Lwact : active length of lamination winding excl. end-windings and
        radial ventilation ducts [m].
        - Lewt : total end-winding length [m].
        - Lew : end-winding length on one side for a half-turn
        - Lwvent : length of lamination winding in the radial ventilation ducts [m]
        Parameters
        ----------
        self: LamSlotWind
            a LamSlotWind object
        Returns
        -------
        L_dict: dict
            Dictionary of the length (Lwtot, Lwact, Lew, Lwvent)
        """

        # length of the stack including ventilation ducts
        L1vd = self.comp_length()

        # end-winding length on one side for a half-turn
        Lew = self.winding.comp_length_endwinding()

        # total end-winding length
        Ntspc = self.winding.comp_Ntsp(self.get_Zs())
        qb = self.comp_number_phase_eq()
        Lewt = qb * Ntspc * self.winding.Npcp * 4 * Lew

        # average length of a lamination winding half-turn (one "go" conductor
        # without "return" conductor)
        Lwht = L1vd + 2 * Lew

        # total length of lamination winding incl. end windings [m]
        Lwtot = qb * Ntspc * self.winding.Npcp * 2 * Lwht

        # Active length of lamination winding excl. end windings and radial
        # ventilation duct [m]
        Lwact = qb * Ntspc * self.winding.Npcp * 2 * self.L1

        # length of lamination winding in the radial ventilation duct [m]
        if self.Nrvd is None or self.Wrvd is None:
            Lwvent = 0
        else:
            Lwvent = qb * Ntspc * self.winding.Npcp * 2 * self.Nrvd * self.Wrvd

        return {
            "Lwtot": Lwtot,
            "Lwht": Lwht,
            "Lwact": Lwact,
            "Lewt": Lewt,
            "Lwvent": Lwvent,
            "Lew": Lew,
            "MLT": Lwht * 2,
        }
    # -*- coding: utf-8 -*-

    from ....Classes.LamSlot import LamSlot


    def comp_masses(self):
        """Compute the Lamination masses

        Parameters
        ----------
        self : LamSlotWind
            A LamSlotWind object

        Returns
        -------
        M_dict: dict
            Lamination mass dictionary (Mtot, Mlam, Mwind) [kg]
        """

        M_dict = LamSlot.comp_masses(self)

        if self.winding is not None:
            # Check
            if self.winding.conductor.cond_mat.struct.rho is None:
                if self.is_stator:
                    lam_name = "Stator"
                else:
                    lam_name = "Rotor"
                mat_name = str(self.winding.conductor.cond_mat.name)
                raise Exception(
                    "Error: The "
                    + lam_name
                    + " winding conductor material ("
                    + mat_name
                    + ") is not fully defined. Please set struct.rho"
                )
            # Compute
            L_dict = self.comp_lengths_winding()
            Mwind = (
                self.winding.conductor.comp_surface_active()
                * self.winding.conductor.cond_mat.struct.rho
                * L_dict["Lwtot"]
            )
        else:
            Mwind = 0
        if self.slot is None or self.slot.wedge_mat is None:
            M_dict["Mwedge"] = 0
        else:
            Lf = self.comp_length()  # Include radial ventilation ducts
            M_dict["Mwedge"] = (
                self.slot.wedge_mat.struct.rho
                * Lf
                * self.get_Zs()
                * self.slot.comp_surface_wedges()
            )

        M_dict["Mtot"] += Mwind + M_dict["Mwedge"]
        M_dict["Mwind"] = Mwind

        return M_dict
    from numpy import sign


    def comp_mmf_dir(self, current_dir=None, phase_dir=None, is_plot=False):
        """Compute the rotation direction of the fundamental magnetomotive force induced by the winding

        Parameters
        ----------
        self : LamSlotWind
            A LamSlotWind object
        current_dir: int
            Stator current rotation direction +/-1
        phase_dir: int
            Stator winding phasor rotation direction +/-1
        is_plot: bool
            True to plot fft2 of stator MMF

        Returns
        -------
        mmf_dir : int
            -1 or +1
        """
        p = self.get_pole_pair_number()

        # Compute unit mmf
        # 20 points per pole over time and space is enough to capture rotating direction of fundamental mmf
        MMF, _ = self.comp_mmf_unit(
            Nt=20 * p, Na=20 * p, current_dir=current_dir, phase_dir=phase_dir
        )

        # Extract fundamental from unit mmf
        result_p = MMF.get_harmonics(1, "freqs>0", "wavenumber=" + str(p))
        result_n = MMF.get_harmonics(1, "freqs>0", "wavenumber=" + str(-p))

        if result_p[MMF.symbol][0] > result_n[MMF.symbol][0]:
            result = result_p
        else:
            result = result_n

        # Get frequency and wavenumber of fundamental
        f = result["freqs"][0]
        r = result["wavenumber"][0]

        # Rotating direction is the sign of the mechanical speed of the magnetomotive force fundamental,
        # i.e frequency over wavenumber
        mmf_dir = int(sign(f / r))

        if is_plot:
            MMF.plot_3D_Data("freqs", "wavenumber")

        return mmf_dir
    from numpy import dot, exp, ones, pi, sqrt, squeeze, zeros

    from ....Classes.Data1D import Data1D
    from ....Classes.DataFreq import DataFreq
    from ....Classes.DataTime import DataTime
    from ....Classes.OPdq import OPdq
    from ....Functions.Electrical.dqh_transformation import dqh2n
    from ....Functions.Load.import_class import import_class
    from ....Methods.Simulation.Input import CURRENT_DIR_REF, PHASE_DIR_REF, ROT_DIR_REF


    def comp_mmf_unit(self, Na=None, Nt=None, felec=1, current_dir=None, phase_dir=None):
        """Compute the winding unit magnetomotive force for given inputs

        Parameters
        ----------
        self : LamSlotWind
            an LamSlotWind object
        Na : int
            Space discretization for offline computation
        Nt : int
            Time discretization for offline computation
        felec : float
            Stator current frequency to consider
        current_dir: int
            Stator current rotation direction +/-1
        phase_dir: int
            Stator winding phasor rotation direction +/-1

        Returns
        -------
        MMF_U : DataTime
            Unit magnetomotive force (Na,Nt)
        WF : DataTime
            Winding functions (qs,Na)

        """

        # Check that parent machine is not None
        if self.parent is None:
            raise Exception("Cannot calculate mmf unit if parent machine is None")
        else:
            machine = self.parent

        # Compute the winding function and mmf
        if self.winding is None:
            raise Exception("Cannot calculate mmf unit if winding is None")
        else:
            # Get stator winding number of phases
            qs = self.winding.qs

        if current_dir is None:
            current_dir = CURRENT_DIR_REF
        elif current_dir not in [-1, 1]:
            raise Exception("Cannot enforce current_dir other than +1 or -1")

        if phase_dir is None:
            phase_dir = PHASE_DIR_REF
        elif phase_dir not in [-1, 1]:
            raise Exception("Cannot enforce phase_dir other than +1 or -1")

        InputVoltage = import_class("pyleecan.Classes", "InputVoltage")
        input = InputVoltage(
            Na_tot=Na,
            Nt_tot=Nt,
            OP=OPdq(felec=felec),
            current_dir=current_dir,
            rot_dir=ROT_DIR_REF,  # rotor rotating dir has not impact on unit mmf
        )

        axes_dict = input.comp_axes(
            axes_list=["time", "angle", "phase_S", "phase_R"],
            machine=machine,
            is_periodicity_t=False,
            is_periodicity_a=False,
            is_antiper_t=False,
            is_antiper_a=False,
        )

        # Compute winding function
        angle = axes_dict["angle"].get_values(is_oneperiod=True)
        per_a, _ = axes_dict["angle"].get_periodicity()
        wf = self.comp_wind_function(angle=angle, per_a=per_a)

        # Compute unit current function of time applying constant Id=1 Arms, Iq=Ih=0
        angle_elec = axes_dict["time"].get_values(
            is_oneperiod=True, normalization="angle_elec"
        )

        if qs == 6 and self.winding.dual_tri_phase_shift is not None:
            Is_val = zeros((1, 6), dtype=complex)
            Id = 1
            Iq = 0
            I0 = sqrt(Id**2 + Iq**2) * sqrt(2)
            phi0 = 0
            if not self.winding.is_wye:
                I0 = I0 / sqrt(3)
                phi0 = phi0 + pi / 6
            Is_val[0, 0] = I0 * exp(1j * phi0)
            Is_val[0, 1] = I0 * exp(1j * (phi0 + self.winding.dual_tri_phase_shift))
            Is_val[0, 2] = I0 * exp(1j * (phi0 + 2 * pi / 3))
            Is_val[0, 3] = I0 * exp(
                1j * (phi0 + 2 * pi / 3 + self.winding.dual_tri_phase_shift)
            )
            Is_val[0, 4] = I0 * exp(1j * (phi0 + 4 * pi / 3))
            Is_val[0, 5] = I0 * exp(
                1j * (phi0 + 4 * pi / 3 + self.winding.dual_tri_phase_shift)
            )
            # Create Data object
            Phases = Data1D(
                name="phase",
                unit="",
                values=["A1", "A2", "B1", "B2", "C1", "C2"],
                is_components=True,
            )
            Freqs = Data1D(
                values=[felec],
                unit="Hz",
                name="freqs",
                normalizations=axes_dict["time"].normalizations.copy(),
            )
            Is = DataFreq(
                name="Stator current",
                unit="A",
                symbol="I_s",
                axes=[Freqs, Phases],
                values=Is_val,
            )
            I = Is.get_along(
                "time=axis_data",
                "phase",
                axis_data={"time": axes_dict["time"].get_values(is_oneperiod=True)},
            )["I_s"]
        else:
            Idq = zeros((angle_elec.size, 3))
            Idq[:, 0] = ones(angle_elec.size)
            I = dqh2n(Idq, angle_elec, n=qs, is_n_rms=False, phase_dir=phase_dir)

        # Compute unit mmf
        mmf_u = squeeze(dot(I, wf))

        # Create a Data object

        MMF_U = DataTime(
            name="Overall MMF",
            unit="A",
            symbol="MMF",
            axes=[axes_dict["time"], axes_dict["angle"]],
            values=mmf_u,
        )

        WF = DataTime(
            name="Phase MMF",
            unit="A",
            symbol="MMF",
            axes=[axes_dict["angle"], axes_dict["phase_" + self.get_label()]],
            values=wf.T,
        )

        return MMF_U, WF
