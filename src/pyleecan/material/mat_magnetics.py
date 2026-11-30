    from numpy import pi


    def get_Hc(self, T_op=None, T_ref=20):
        """Get magnetic excitation coercitivity

        Parameters
        ----------
        self : MatMagnetics
            a MatMagnetics object
        T_op: float
            Material operational temperature [degC]
        T_ref: float
            Material reference temperature [degC]

        Returns
        -------
        Hc: float
            Magnetic excitation coercitivity

        """

        if T_op is None:
            T_op = T_ref

        # Calculate magnetic coercitivity at 20 degC from remanent flux density
        if self.Brm20 is None or self.mur_lin is None:
            raise Exception("Cannot calculate Hc if Brm20 or mur_lin is None")

        # Magnet coercitivity
        Hc20 = self.Brm20 / (4 * pi * 1e-7 * self.mur_lin)

        # Update magnetic coercitivity
        Hc = Hc20 * (1 + self.alpha_Br * (T_op - T_ref))

        return Hc
    from ....Functions.init_fig import init_fig


    def plot_BH(self, fig=None, grid=True, color="r", is_show_fig=True):
        """Plot the curve B(H) at the specified frequency

        Parameters
        ----------
        self : MatMagnetics
            a MatMagnetics object
        fig :
            if None, open a new fig and plot, else add to the gcf (Default value = None)

        Returns
        -------
        None
        """
        (fig, axes, patch_leg, label_leg) = init_fig(fig)

        BH = self.get_BH()

        if BH is not None:
            axes.plot(BH[:, 0], BH[:, 1], color=color)
            axes.grid(visible=True)  # param "b" of grid was removed in MPL 3.7
            axes.set_xlabel("H [A/m]")
            axes.set_ylabel("B [T]")
            axes.set_title("B(H) curve")
            if is_show_fig:
                fig.show()

        return fig
