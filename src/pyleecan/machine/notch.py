    from ....Methods import ParentMissingError


    def get_label(self, is_add_id=True):
        """Return the label of the lamination (Stator-0 for instance)

        Parameters
        ----------
        self : Notch
            a Notch object
        is_add_id : bool
            True to add the "-X" part

        Returns
        -------
        label : str
            Label of the lamination

        """

        if self.parent is not None:
            return self.parent.get_label()
        else:
            raise ParentMissingError("Error: The notch is not inside a Lamination")
    from ....Methods import ParentMissingError


    def get_Rbo(self):
        """Return the parent lamination bore radius
        (to make lam.notch[ii].notch_shape match lam.slot parent)

        Parameters
        ----------
        self : Notch
            A Notch object

        Returns
        -------
        Rbo: float
            The parent lamination bore radius [m]

        """

        if self.parent is not None:
            return self.parent.get_Rbo()
        else:
            raise ParentMissingError("Error: The notch is not inside a Lamination")
    from ....Methods import ParentMissingError


    def get_Ryoke(self):
        """Return the parent lamination yoke radius
        (to make lam.notch[ii].notch_shape match lam.slot parent)

        Parameters
        ----------
        self : Notch
            A Notch object

        Returns
        -------
        Ryoke: float
            The parent lamination yoke radius [m]

        """

        if self.parent is not None:
            return self.parent.get_Ryoke()
        else:
            raise ParentMissingError("Error: The notch is not inside a Lamination")
    def has_key(self):
        """Check if a there is key in the notch

        Parameters
        ----------
        self : Notch
            A Notch object

        Returns
        -------
        has_key : bool
            True if the notch has a key
        """

        return self.key_mat is not None
    # -*- coding: utf-8 -*-

    from ....Methods import ParentMissingError


    def is_outwards(self):
        """Return if the notch is outwards (on an external lamination) or inwards
        (on an internal lamination).
        (to make lam.notch[ii].notch_shape match lam.slot parent)

        Parameters
        ----------
        self : Notch
            A Notch object

        Returns
        -------
        is_outwards: bool
            True if the Lamination is not internal and false if not. For yoke notch,
            result is negated.
        """
        if self.parent is not None:
            return self.parent.is_outwards()
        else:
            raise ParentMissingError("Error: The notch is not inside a Lamination")
