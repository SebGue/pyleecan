    from ....Functions.Load.import_class import import_class


    def convert_to_UD(self):
        """Convert the hole to HoleUD"""
        HoleUD = import_class("pyleecan.Classes", "HoleUD")
        surf_list = self.build_geometry()
        magnet_dict = self.get_magnet_dict()
        magnetization_dict = self.comp_magnetization_dict()

        return HoleUD(
            surf_list=surf_list,
            magnet_dict=magnet_dict,
            Zh=self.Zh,
            mat_void=self.mat_void,
            magnetization_dict_offset=magnetization_dict,
        )
    from ....Methods import ParentMissingError


    def get_is_stator(self):
        """Return True if the parent lamination is stator and False if is a rotor

        Parameters
        ----------
        self : Hole
            A Hole object

        Returns
        -------
        is_stator: bool
            True if the Lamination is a stator and False if not
        """

        if self.parent is not None:
            return self.parent.is_stator
        else:
            raise ParentMissingError("Error: The hole is not inside a Lamination")
