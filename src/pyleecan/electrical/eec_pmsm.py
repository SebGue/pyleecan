    def clear_parameters(self):
        """Clear all the parameters of an EEC_PMSM

        Parameters
        ----------
        self : EEC_PMSM
            An EEC_PMSM object
        """

        self.R1 = None
        self.Phid = None
        self.Phiq = None
        self.Phid_mag = None
        self.Phiq_mag = None
        self.Ld = None
        self.Lq = None
        self.Xkr_skinS, self.Xke_skinS = 1, 1
        self.Xkr_skinR, self.Xke_skinR = 1, 1
    import matplotlib.pyplot as plt
    import numpy as np
    from numpy import cos, pi, sin
    from pylab import False_

    from ....Classes.DataLinspace import DataLinspace
    from ....Classes.DataTime import DataTime


    def comp_BEMF_harmonics(Phi_A, Phi_B, Phi_C, delta, time, is_test=False_):
        """
        Compute the back electromotive force harmonics from magnet fluxes (PMSM)

        Parameters
        ----------
        Phi_A: Magnetic flux of phase A
        Phi_B: Magnetic flux of phase B
        Phi_C: Magnetic flux of phase C
        delta: Rotor angular position
        time: time vector

        """

        # Park transformation (keep the amplitude factor=2/3)
        Phi_d = (
            2
            / 3
            * (
                Phi_A * cos(delta)
                + Phi_B * cos(delta - 2 * pi / 3)
                + Phi_C * cos(delta + 2 * pi / 3)
            )
        )
        Phi_q = (
            2
            / 3
            * (
                -Phi_A * sin(delta)
                - Phi_B * sin(delta - 2 * pi / 3)
                - Phi_C * sin(delta + 2 * pi / 3)
            )
        )
        Phi_h = 2 / 3 * 1 / 2 * (Phi_A + Phi_B + Phi_C)

        # Create time vector in form of DataLinspace
        time_axis = DataLinspace(
            name="time",
            unit="s",
            initial=0,
            final=time[-1],
            number=len(time),
            include_endpoint=True,
        )

        # Load Phi into DataTime
        # Phi_A_data = DataTime(
        #     name="Phi_A",
        #     symbol="Phi_A",
        #     unit="Wb",
        #     normalizations=None,
        #     axes=[time_axis],
        #     values=Phi_A,
        # )

        # Phi_B_data = DataTime(
        #     name="Phi_B",
        #     symbol="Phi_B",
        #     unit="Wb",
        #     normalizations=None,
        #     axes=[time_axis],
        #     values=Phi_B,
        # )
        # Phi_C_data = DataTime(
        #     name="Phi_C",
        #     symbol="Phi_C",
        #     unit="Wb",
        #     normalizations=None,
        #     axes=[time_axis],
        #     values=Phi_C,
        # )

        Phi_d_data = DataTime(
            name="Phi_d",
            symbol="Phi_d",
            unit="Wb",
            normalizations=None,
            axes=[time_axis],
            values=Phi_d,
        )

        Phi_q_data = DataTime(
            name="Phi_q",
            symbol="Phi_q",
            unit="Wb",
            normalizations=None,
            axes=[time_axis],
            values=Phi_q,
        )
        Phi_h_data = DataTime(
            name="Phi_h",
            symbol="Phi_h",
            unit="Wb",
            normalizations=None,
            axes=[time_axis],
            values=Phi_h,
        )

        # Phi_q_data.plot_2D_Data("time")
        # Phi_q_data.plot_2D_Data("freqs", type_plot='curve')
        # plt.show()

        # Calculate FFT for Phi on the dq0 frame
        d = Phi_d_data.get_along("freqs")
        freqs_d = d["freqs"]
        complx_d = d["Phi_d"]

        q = Phi_q_data.get_along("freqs")
        freqs_q = q["freqs"]
        complx_q = q["Phi_q"]

        h = Phi_h_data.get_along("freqs")
        freqs_h = h["freqs"]
        complx_h = h["Phi_h"]

        # Calculate back-emf (E) on dq0 frame
        E_d = -2 * pi * freqs_q * complx_q + 2 * pi * freqs_d * complx_d * 1j
        E_q = 2 * pi * freqs_d * complx_d + 2 * pi * freqs_q * complx_q * 1j
        E_h = 2 * pi * freqs_h * complx_h * 1j

        if is_test:
            # Example:
            N = 10000
            # sample spacing
            T = 1.0 / 20000
            time = np.linspace(0.0, N * T, N, endpoint=False)
            Phi_A = (
                0.5 * np.cos(50.0 * 2.0 * np.pi * time)
                + 0.001 * np.cos(100 * 2.0 * np.pi * time)
                + 0.0009 * np.cos(150 * 2.0 * np.pi * time)
            )
            Phi_B = (
                0.5 * np.cos(50.0 * 2.0 * np.pi * time - 2 * pi / 3)
                + 0.001 * np.cos(100 * 2.0 * np.pi * time - 2 * pi / 3)
                + 0.0009 * np.cos(150 * 2.0 * np.pi * time - 2 * pi / 3)
            )
            Phi_C = (
                0.5 * np.cos(50.0 * 2.0 * np.pi * time + 2 * pi / 3)
                + 0.001 * np.cos(100 * 2.0 * np.pi * time + 2 * pi / 3)
                + 0.0009 * np.cos(150 * 2.0 * np.pi * time + 2 * pi / 3)
            )
            delta = 50.0 * 2.0 * np.pi * time

            E_d, E_q, E_h, freqs_d, freqs_q, freqs_h = comp_BEMF_harmonics(
                Phi_A=Phi_A, Phi_B=Phi_B, Phi_C=Phi_C, delta=delta, time=time
            )

            fig, axs = plt.subplots(3)
            axs[0].plot(freqs_d, abs(E_d))
            axs[1].plot(freqs_q, abs(E_q))
            axs[2].plot(freqs_h, abs(E_h))
            plt.show()

        return E_d, E_q, E_h, freqs_d, freqs_q, freqs_h
    def comp_joule_losses(self, out_dict, machine):
        """Compute the electrical Joule losses

        Parameters
        ----------
        self : EEC_PMSM
            an EEC_PMSM object
        out_dict : dict
            Dict containing all magnetic quantities that have been calculated in comp_parameters of EEC
        machine : Machine
            a Machine object

        Returns
        ------
        out_dict : dict
            Dict containing all magnetic quantities that have been calculated in EEC
        """

        qs = machine.stator.winding.qs
        Id, Iq = out_dict["Id"], out_dict["Iq"]
        R1 = self.R1

        # Id and Iq are in RMS
        Pj_losses = qs * R1 * (Id**2 + Iq**2)

        out_dict["Pj_losses"] = Pj_losses

        return out_dict
    def comp_Ld(self):
        """Compute and set the stator winding inductance along d-axis for the EEC

        Parameters
        ----------
        self : EEC_PMSM
            an EEC_PMSM object

        """

        Id = self.OP.get_Id_Iq()["Id"]
        if Id not in [None, 0]:
            if self.Phid is None:
                self.comp_Phidq()
            if self.Phid_mag is None:
                self.comp_Phidq_mag()
            self.Ld = (self.Phid - self.Phid_mag) / Id
        else:
            self.Ld = None
