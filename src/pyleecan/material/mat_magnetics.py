    def get_BH(self):
        """Return the B(H) curve of the material according to the Import object.
        If there is no B(H) curve linear data are computed from mur_lin.

        Parameters
        ----------
        self : MatMagnetics
            a MatMagnetics object

        Returns
        -------
        BH: numpy.ndarray
            B(H) values (two colums matrix: H and B(H))

        """

        if self.BH_curve is not None:
            BH = self.BH_curve.get_data()

            if len(BH.shape) != 2:
                raise BHShapeError(
                    "BH must be a two colums matrix: H and B(H). Return shape: "
                    + str(BH.shape)
                )
            if BH.shape[1] != 2:
                raise BHShapeError(
                    "BH must be a two colums matrix: H and B(H). Return shape: "
                    + str(BH.shape)
                )

            if self.is_BH_extrapolate:
                BH = self.ModelBH.fit_model(BH=BH)

        else:
            BH = self.ModelBH.get_BH()

        if self.mur_lin is None and BH is None:
            raise BHShapeError("There are no BH data availible. Check input data.")

        return BH


    class BHShapeError(Exception):
        """Raised when the BH curve has not the expected shape"""

        pass


    class BHDataMissing(Exception):
        """Raised when there are no BH curve data"""

        pass
    from numpy import pi


    def get_Brm(self, T_op=None, T_ref=20):
        """Get magnetic remanent flux density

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
        Brm: float
            Magnetic remanent flux density

        """

        if T_op is None:
            T_op = T_ref

        # Get magnetic remanent flux density at 20 degC from excitation coercitivity
        if self.Brm20 is None:
            raise Exception("Cannot calculate Brm20 if Hc or mur_lin is None")
        else:
            Brm20 = self.Brm20

        # Update magnetic remanent flux density
        Brm = Brm20 * (1 + self.alpha_Br * (T_op - T_ref))

        return Brm
