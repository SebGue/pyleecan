    # -*- coding: utf-8 -*-
    from numpy import abs as np_abs, angle as np_angle, exp


    def get_middle(self):
        """Return the point at the middle of the arc

        Parameters
        ----------
        self : Arc2
            An Arc2 object

        Returns
        -------
        Zmid: complex
            Complex coordinates of the middle of the Arc2
        """

        self.check()

        # We use the complex representation of the point
        z1 = self.begin
        zc = self.center

        # Geometric transformation : center is the origine, angle(begin) = 0
        Zstart = (z1 - zc) * exp(-1j * np_angle(z1 - zc))

        # Generation of the point by rotation
        Zmid = Zstart * exp(1j * self.angle / 2.0)

        # Geometric transformation : return to the main axis
        Zmid = Zmid * exp(1j * np_angle(z1 - zc)) + zc

        # Return (0,0) if the point is too close from 0
        if np_abs(Zmid) < 1e-6:
            Zmid = 0

        return Zmid
    def reverse(self):
        """Reverse the begin and end point of the Line

        Parameters
        ----------
        self : Arc2
            An Arc2 object

        Returns
        -------
        """

        self.begin = self.get_end()
        self.angle = -self.angle
    # -*- coding: utf-8 -*-
    from numpy import exp
    from ....Methods.Geometry.Arc2 import AngleRotationArc2Error


    def rotate(self, angle):
        """Rotation of the Arc2 of angle

        Parameters
        ----------
        self : Arc2
            An Arc2 Object

        angle : float
            the angle of rotation [rad]

        Returns
        -------
        None
        """
        if not isinstance(angle, float) and not isinstance(angle, int):
            raise AngleRotationArc2Error("The angle must be a float or int")

        # check if Arc2 is correct"
        self.check()

        # Modification from the rotation  of the object
        self.begin = self.begin * exp(1j * angle)
        self.center = self.center * exp(1j * angle)
    def scale(self, scale_factor):
        """Scale the coordinates of the begin/end

        Parameters
        ----------
        self : Arc2
            An Arc2 Object
        scale_factor : float
            the Scale factor [-]

        Returns
        -------
        None
        """

        self.begin = self.begin * scale_factor
        self.center = self.center * scale_factor
