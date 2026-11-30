    from numpy import exp


    def rotate(self, angle):
        """Rotate the surface

        Parameters
        ----------
        self : SurfLine
            A SurfLine object

        angle : float
            the angle of rotation [rad]

        Returns
        -------
        None
        """
        if angle == 0:
            return  # Nothing to do
        # Check if the Surface is correct
        self.check()
        # rotation of every line in the Surface
        for line in self.line_list:
            line.rotate(angle)
        if self.point_ref is not None:
            self.point_ref = self.point_ref * exp(1j * angle)
    def scale(self, scale_factor):
        """Scale the coordinates of the lines

        Parameters
        ----------
        self : SurfLine
            A SurfLine Object
        scale_factor : float
            the Scale factor [-]

        Returns
        -------
        None
        """

        for line in self.line_list:
            line.scale(scale_factor)
        self.point_ref = self.point_ref * scale_factor
    def translate(self, Zt):
        """Translate the surface

        Parameters
        ----------
        self : SurfLine
            A SurfLine object

        Zt : complex
            Complex value for translation

        Returns
        -------
        None
        """
        if Zt == 0:
            return  # Nothing to do
        # Check if the Surface is correct
        self.check()

        # Translation  of every line in the Surface
        for line in self.line_list:
            line.translate(Zt)

        if self.point_ref is not None:
            self.point_ref += Zt
