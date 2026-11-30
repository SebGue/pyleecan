from __future__ import annotations

from typing import TYPE_CHECKING, Any, Self, cast

from pyleecan.slot.hole import Hole

if TYPE_CHECKING:
    from pyleecan.machine.lamination import Lamination


class HoleMag(Hole):
    """Hole with magnets for lamination (abstract)

    Attributes
    ----------
    """

    if TYPE_CHECKING:
        # Members of the daughter classes, for the type checkers
        # (not defined at runtime: no field, no method)

        def comp_surface_magnet_id(self, *args: Any, **kwargs: Any) -> float: ...

        def remove_magnet(self, *args: Any, **kwargs: Any) -> None: ...

    # Inlined from Methods.Slot.HoleMag.comp_mass_magnet_id
    def comp_mass_magnet_id(self, index: int, *, lam: Lamination) -> float:
        """Compute the mass of the hole magnet of the corresponding index

        Parameters
        ----------
        self : HoleMag
            A HoleMag object
        index : int
            Index of the magnet to compute the surface
        lam : Lamination
            Lamination of the hole

        Returns
        -------
        Mmag: float
            Mass of the Magnet [m**2]
        """

        mag_list = self.get_magnet_list()
        if mag_list[index] is None:
            return 0
        else:
            if mag_list[index].Lmag is None:
                Lmag = lam.L1
            else:
                Lmag = mag_list[index].Lmag
            return self.comp_surface_magnet_id(index, lam=lam) * Lmag

    # Inlined from Methods.Slot.HoleMag.comp_mass_magnets
    def comp_mass_magnets(self, *, lam: Lamination) -> float:
        """Compute the mass of the hole magnets (some of them may be missing)

        Parameters
        ----------
        self : HoleMag
            A HoleMag object
        lam : Lamination
            Lamination of the hole

        Returns
        -------
        Mmag: float
            mass of the magnets [kg]
        """

        M = 0
        mag_list = self.get_magnet_list()
        for ii, mag in enumerate(mag_list):
            if mag is not None:
                Smag = self.comp_surface_magnet_id(ii, lam=lam)
                if mag.Lmag is None:
                    Lmag = lam.L1
                else:
                    Lmag = mag.Lmag
                # Check material definition
                if mag.mat_type.struct.rho is None:
                    raise Exception(
                        "Error: For magnet material "
                        + str(mag.mat_type.name)
                        + " struct.rho is not set"
                    )
                M += Smag * Lmag * mag.mat_type.struct.rho

        return M

    # Inlined from Methods.Slot.HoleMag.comp_surface_magnets
    def comp_surface_magnets(self, *, lam: Lamination) -> float:
        """Compute the surface of all the magnet(s)

        Parameters
        ----------
        self : HoleMag
            A HoleMag object
        lam : Lamination
            Lamination holding the hole

        Returns
        -------
        Smag: float
            Surface of all the Magnet(s) [m**2]
        """

        mag_list = self.get_magnet_list()
        Smag = 0
        for ii in range(len(mag_list)):
            Smag += self.comp_surface_magnet_id(ii, lam=lam)
        return Smag

    # Inlined from Methods.Slot.HoleMag.comp_volume_magnets
    def comp_volume_magnets(self, *, lam: Lamination) -> float:
        """Compute the volume of the hole magnets (some of them may be missing)

        Parameters
        ----------
        self : HoleMag
            A HoleMag object
        lam : Lamination
            Lamination of the hole

        Returns
        -------
        Vmag: float
            volume of the magnets [m**3]
        """

        V = 0
        mag_list = self.get_magnet_list()
        for ii, mag in enumerate(mag_list):
            if mag is not None:
                Smag = self.comp_surface_magnet_id(ii, lam=lam)
                if mag.Lmag is None:
                    Lmag = lam.L1
                else:
                    Lmag = mag.Lmag
                V += Smag * Lmag

        return V

    def _without_magnet(self, lam: Lamination) -> tuple[Self, Lamination]:
        """Copy of the hole and of its lamination, without the magnets of the hole

        Parameters
        ----------
        self : HoleMag
            A HoleMag object
        lam : Lamination
            Lamination of the hole

        Returns
        -------
        hole, lam : HoleMag, Lamination
            The hole without magnet, in the copy of the lamination
        """
        index = [hole is self for hole in lam.get_hole_list()].index(True)
        lam = lam.model_copy(deep=True)
        hole = cast("Self", lam.get_hole_list()[index])
        hole.remove_magnet()
        return hole, lam

    # Inlined from Methods.Slot.HoleMag.get_magnet_list
    def get_magnet_list(self) -> list:
        """Return the list of magnet (including None)

        Parameters
        ----------
        self : HoleMag
            A HoleMag object

        Returns
        -------
        magnet_list : list
            List of Magnet

        """

        magnet_list = []
        if hasattr(self, "magnet_dict"):
            magnet_list.extend(getattr(self, "magnet_dict").values())
        else:
            mag_id = 0
            while hasattr(self, "magnet_" + str(mag_id)):
                magnet_list.append(getattr(self, "magnet_" + str(mag_id)))
                mag_id += 1
        return magnet_list

    # Inlined from Methods.Slot.HoleMag.has_magnet
    def has_magnet(self) -> bool:
        """Return if the Hole has magnet

        Parameters
        ----------
        self : HoleMag
            A HoleMag object

        Returns
        -------
        has_magnet : bool
            True

        """

        return True
