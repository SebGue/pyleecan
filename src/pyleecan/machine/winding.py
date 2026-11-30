    # -*- coding: utf-8 -*-
    from numpy import zeros


    def reverse_wind_mat(wind_mat):
        """reverse a Winding Matrix along the slot

        Parameters
        ----------
        wind_mat : numpy.ndarray
            A Winding Matrix (Nlay_r, Nlay_theta, Zs, qs)
            (created by comp_connection_mat)

        Returns
        -------
        wind_mat: numpy.ndarray
            The reverse matrix along the Slot

        """
        assert len(wind_mat.shape) == 4, "wind_mat has a wrong shape (dim 4)"

        wind_mat = wind_mat[:, :, ::-1, :]
        if wind_mat.shape[1] == 2:
            wind_mat = wind_mat[:, ::-1, :, :]

        return wind_mat


    def reverse_layer(wind_mat):
        """reverse the Winding Matrix along the layer

        Parameters
        ----------
        wind_mat : numpy.ndarray
            A Winding Matrix (Nlay_r, Nlay_theta, Zs, qs)
            (created by comp_connection_mat)

        Returns
        -------
        wind_mat: numpy.ndarray
            The reverse matrix along the layer

        """
        assert len(wind_mat.shape) == 4, "wind_mat has a wrong shape (dim 4)"

        wind_mat = wind_mat[:, ::-1, :, :]
        wind_mat = wind_mat[::-1, :, :, :]

        return wind_mat


    def change_layer(wind_mat):
        """Change the Winding Matrix along the layer

        Parameters
        ----------
        wind_mat : numpy.ndarray
            A Winding Matrix (Nlay_r, Nlay_theta, Zs, qs)
            (created by comp_connection_mat)

        Returns
        -------
        wind_mat: numpy.ndarray
            The winding matrix with changed layers

        """
        wind_shape = wind_mat.shape
        assert len(wind_shape) == 4, "wind_mat has a wrong shape (dim 4)"

        if wind_shape[0] == 1 and wind_shape[1] != 1:
            wind_mat2 = zeros((wind_shape[1], wind_shape[0], wind_shape[2], wind_shape[3]))
            wind_mat2[:, 0, :, :] = wind_mat[0, :, :, :]
            return wind_mat2
        elif wind_shape[0] != 1 and wind_shape[1] == 1:
            wind_mat2 = zeros((wind_shape[1], wind_shape[0], wind_shape[2], wind_shape[3]))
            wind_mat2[0, :, :, :] = wind_mat[:, 0, :, :]
            return wind_mat2
        else:
            return wind_mat


    def permute_B_C(wind_mat):
        """Permute B & C phases

        Parameters
        ----------
        wind_mat : numpy.ndarray
            A Winding Matrix (Nlay_r, Nlay_theta, Zs, qs)
            (created by comp_connection_mat)

        Returns
        -------
        wind_mat: numpy.ndarray
            The winding matrix with permuted phases

        """
        wind_shape = wind_mat.shape
        assert len(wind_shape) == 4, "wind_mat has a wrong shape (dim 4)"
        assert wind_shape[3] > 2

        wind_mat2 = wind_mat.copy()
        wind_mat2[:, :, :, 1] = wind_mat[:, :, :, 2]
        wind_mat2[:, :, :, 2] = wind_mat[:, :, :, 1]
        return wind_mat2
    # -*- coding: utf-8 -*-
    from numpy import zeros


    def reverse_wind_mat(wind_mat):
        """reverse a Winding Matrix along the slot

        Parameters
        ----------
        wind_mat : numpy.ndarray
            A Winding Matrix (Nlay_r, Nlay_theta, Zs, qs)
            (created by comp_connection_mat)

        Returns
        -------
        wind_mat: numpy.ndarray
            The reverse matrix along the Slot

        """
        assert len(wind_mat.shape) == 4, "wind_mat has a wrong shape (dim 4)"

        wind_mat = wind_mat[:, :, ::-1, :]
        if wind_mat.shape[1] == 2:
            wind_mat = wind_mat[:, ::-1, :, :]

        return wind_mat


    def reverse_layer(wind_mat):
        """reverse the Winding Matrix along the layer

        Parameters
        ----------
        wind_mat : numpy.ndarray
            A Winding Matrix (Nlay_r, Nlay_theta, Zs, qs)
            (created by comp_connection_mat)

        Returns
        -------
        wind_mat: numpy.ndarray
            The reverse matrix along the layer

        """
        assert len(wind_mat.shape) == 4, "wind_mat has a wrong shape (dim 4)"

        wind_mat = wind_mat[:, ::-1, :, :]
        wind_mat = wind_mat[::-1, :, :, :]

        return wind_mat


    def change_layer(wind_mat):
        """Change the Winding Matrix along the layer

        Parameters
        ----------
        wind_mat : numpy.ndarray
            A Winding Matrix (Nlay_r, Nlay_theta, Zs, qs)
            (created by comp_connection_mat)

        Returns
        -------
        wind_mat: numpy.ndarray
            The winding matrix with changed layers

        """
        wind_shape = wind_mat.shape
        assert len(wind_shape) == 4, "wind_mat has a wrong shape (dim 4)"

        if wind_shape[0] == 1 and wind_shape[1] != 1:
            wind_mat2 = zeros((wind_shape[1], wind_shape[0], wind_shape[2], wind_shape[3]))
            wind_mat2[:, 0, :, :] = wind_mat[0, :, :, :]
            return wind_mat2
        elif wind_shape[0] != 1 and wind_shape[1] == 1:
            wind_mat2 = zeros((wind_shape[1], wind_shape[0], wind_shape[2], wind_shape[3]))
            wind_mat2[0, :, :, :] = wind_mat[:, 0, :, :]
            return wind_mat2
        else:
            return wind_mat


    def permute_B_C(wind_mat):
        """Permute B & C phases

        Parameters
        ----------
        wind_mat : numpy.ndarray
            A Winding Matrix (Nlay_r, Nlay_theta, Zs, qs)
            (created by comp_connection_mat)

        Returns
        -------
        wind_mat: numpy.ndarray
            The winding matrix with permuted phases

        """
        wind_shape = wind_mat.shape
        assert len(wind_shape) == 4, "wind_mat has a wrong shape (dim 4)"
        assert wind_shape[3] > 2

        wind_mat2 = wind_mat.copy()
        wind_mat2[:, :, :, 1] = wind_mat[:, :, :, 2]
        wind_mat2[:, :, :, 2] = wind_mat[:, :, :, 1]
        return wind_mat2
    # -*- coding: utf-8 -*-
    from numpy import zeros


    def reverse_wind_mat(wind_mat):
        """reverse a Winding Matrix along the slot

        Parameters
        ----------
        wind_mat : numpy.ndarray
            A Winding Matrix (Nlay_r, Nlay_theta, Zs, qs)
            (created by comp_connection_mat)

        Returns
        -------
        wind_mat: numpy.ndarray
            The reverse matrix along the Slot

        """
        assert len(wind_mat.shape) == 4, "wind_mat has a wrong shape (dim 4)"

        wind_mat = wind_mat[:, :, ::-1, :]
        if wind_mat.shape[1] == 2:
            wind_mat = wind_mat[:, ::-1, :, :]

        return wind_mat


    def reverse_layer(wind_mat):
        """reverse the Winding Matrix along the layer

        Parameters
        ----------
        wind_mat : numpy.ndarray
            A Winding Matrix (Nlay_r, Nlay_theta, Zs, qs)
            (created by comp_connection_mat)

        Returns
        -------
        wind_mat: numpy.ndarray
            The reverse matrix along the layer

        """
        assert len(wind_mat.shape) == 4, "wind_mat has a wrong shape (dim 4)"

        wind_mat = wind_mat[:, ::-1, :, :]
        wind_mat = wind_mat[::-1, :, :, :]

        return wind_mat


    def change_layer(wind_mat):
        """Change the Winding Matrix along the layer

        Parameters
        ----------
        wind_mat : numpy.ndarray
            A Winding Matrix (Nlay_r, Nlay_theta, Zs, qs)
            (created by comp_connection_mat)

        Returns
        -------
        wind_mat: numpy.ndarray
            The winding matrix with changed layers

        """
        wind_shape = wind_mat.shape
        assert len(wind_shape) == 4, "wind_mat has a wrong shape (dim 4)"

        if wind_shape[0] == 1 and wind_shape[1] != 1:
            wind_mat2 = zeros((wind_shape[1], wind_shape[0], wind_shape[2], wind_shape[3]))
            wind_mat2[:, 0, :, :] = wind_mat[0, :, :, :]
            return wind_mat2
        elif wind_shape[0] != 1 and wind_shape[1] == 1:
            wind_mat2 = zeros((wind_shape[1], wind_shape[0], wind_shape[2], wind_shape[3]))
            wind_mat2[0, :, :, :] = wind_mat[:, 0, :, :]
            return wind_mat2
        else:
            return wind_mat


    def permute_B_C(wind_mat):
        """Permute B & C phases

        Parameters
        ----------
        wind_mat : numpy.ndarray
            A Winding Matrix (Nlay_r, Nlay_theta, Zs, qs)
            (created by comp_connection_mat)

        Returns
        -------
        wind_mat: numpy.ndarray
            The winding matrix with permuted phases

        """
        wind_shape = wind_mat.shape
        assert len(wind_shape) == 4, "wind_mat has a wrong shape (dim 4)"
        assert wind_shape[3] > 2

        wind_mat2 = wind_mat.copy()
        wind_mat2[:, :, :, 1] = wind_mat[:, :, :, 2]
        wind_mat2[:, :, :, 2] = wind_mat[:, :, :, 1]
        return wind_mat2
    # -*- coding: utf-8 -*-

    from numpy import roll


    def shift_wind_mat(wind_mat, Nshift):
        """Shift the Winding Matrix of Nshift number of Slot

        Parameters
        ----------
        wind_mat : numpy.ndarray
            A Winding Matrix (Nlay_r, Nlay_theta, Zs,
            qs) (created by comp_connection_mat)
        Nshift : int
            Number of Slot to shift (Integer 0 < Nshift < Zs)

        Returns
        -------
        shift_wind_mat: numpy.ndarray
            The shifted matrix along the Slot

        """
        assert len(wind_mat.shape) == 4, "wind_mat has a wrong shape (dim 4)"
        assert Nshift % 1 == 0, "Nshift must be an integer"

        return roll(wind_mat, shift=Nshift, axis=2)
    # -*- coding: utf-8 -*-
    from ...definitions import config_dict
    from ...Functions.labels import decode_label

    PHASE_COLORS = config_dict["PLOT"]["COLOR_DICT"]["PHASE_COLORS"]


    def find_wind_phase_color(label, wind_mat):
        """Returns Color phase of the Winding surface

        Parameters
        ----------
        label : str
            the label of the surface

        wind_mat : numpy.ndarray
            A matrix [Nrad,Ntan,Zs,qs] representing the winding

        Returns
        -------
        color: str
            Color of the zone

        """
        label_dict = decode_label(label)
        Nrad = label_dict["R_id"]
        Ntan = label_dict["T_id"]
        Zs_id = label_dict["S_id"]
        if wind_mat is not None:
            q_id = get_phase_id(wind_mat, Nrad, Ntan, Zs_id)
            if q_id is None:  # No phase => White
                color = "w"
                sign = None
            else:
                # Looping colors when there are more than 8 phases
                color = PHASE_COLORS[q_id % len(PHASE_COLORS)]
                if wind_mat[Nrad, Ntan, Zs_id, q_id] > 0:
                    sign = "+"
                elif wind_mat[Nrad, Ntan, Zs_id, q_id] < 0:
                    sign = "-"
                else:
                    sign = None
        else:
            color = PHASE_COLORS[0]
            sign = None

        return color, sign


    def get_phase_id(wind_mat, Nrad, Ntan, Zs):
        """Return the id of the corresponding phase for the zone (Nrad,Ntan,Zs)

        Parameters
        ----------
        wind_mat : numpy.ndarray
            A matrix [Nrad,Ntan,Zs,qs] representing the winding
        Nrad : int
            Zone radial coordinate
        Ntan : int
            Zone tagential coordinate
        Zs : int
            Zone slot number coordinate

        Returns
        -------
        q_id: int
            Id of the phase

        """
        A = wind_mat[Nrad, Ntan, Zs, :]
        for zz in range(len(A)):
            if A[zz] != 0:
                return zz
        return None  # If all the phase are at 0 : the zone is empty
    # -*- coding: utf-8 -*-
    from ...definitions import config_dict
    from ...Functions.labels import decode_label

    PHASE_COLORS = config_dict["PLOT"]["COLOR_DICT"]["PHASE_COLORS"]


    def find_wind_phase_color(label, wind_mat):
        """Returns Color phase of the Winding surface

        Parameters
        ----------
        label : str
            the label of the surface

        wind_mat : numpy.ndarray
            A matrix [Nrad,Ntan,Zs,qs] representing the winding

        Returns
        -------
        color: str
            Color of the zone

        """
        label_dict = decode_label(label)
        Nrad = label_dict["R_id"]
        Ntan = label_dict["T_id"]
        Zs_id = label_dict["S_id"]
        if wind_mat is not None:
            q_id = get_phase_id(wind_mat, Nrad, Ntan, Zs_id)
            if q_id is None:  # No phase => White
                color = "w"
                sign = None
            else:
                # Looping colors when there are more than 8 phases
                color = PHASE_COLORS[q_id % len(PHASE_COLORS)]
                if wind_mat[Nrad, Ntan, Zs_id, q_id] > 0:
                    sign = "+"
                elif wind_mat[Nrad, Ntan, Zs_id, q_id] < 0:
                    sign = "-"
                else:
                    sign = None
        else:
            color = PHASE_COLORS[0]
            sign = None

        return color, sign


    def get_phase_id(wind_mat, Nrad, Ntan, Zs):
        """Return the id of the corresponding phase for the zone (Nrad,Ntan,Zs)

        Parameters
        ----------
        wind_mat : numpy.ndarray
            A matrix [Nrad,Ntan,Zs,qs] representing the winding
        Nrad : int
            Zone radial coordinate
        Ntan : int
            Zone tagential coordinate
        Zs : int
            Zone slot number coordinate

        Returns
        -------
        q_id: int
            Id of the phase

        """
        A = wind_mat[Nrad, Ntan, Zs, :]
        for zz in range(len(A)):
            if A[zz] != 0:
                return zz
        return None  # If all the phase are at 0 : the zone is empty
    # -*- coding: utf-8 -*-
    from ...definitions import config_dict
    from ...Functions.labels import decode_label

    PHASE_COLORS = config_dict["PLOT"]["COLOR_DICT"]["PHASE_COLORS"]


    def find_wind_phase_color(label, wind_mat):
        """Returns Color phase of the Winding surface

        Parameters
        ----------
        label : str
            the label of the surface

        wind_mat : numpy.ndarray
            A matrix [Nrad,Ntan,Zs,qs] representing the winding

        Returns
        -------
        color: str
            Color of the zone

        """
        label_dict = decode_label(label)
        Nrad = label_dict["R_id"]
        Ntan = label_dict["T_id"]
        Zs_id = label_dict["S_id"]
        if wind_mat is not None:
            q_id = get_phase_id(wind_mat, Nrad, Ntan, Zs_id)
            if q_id is None:  # No phase => White
                color = "w"
                sign = None
            else:
                # Looping colors when there are more than 8 phases
                color = PHASE_COLORS[q_id % len(PHASE_COLORS)]
                if wind_mat[Nrad, Ntan, Zs_id, q_id] > 0:
                    sign = "+"
                elif wind_mat[Nrad, Ntan, Zs_id, q_id] < 0:
                    sign = "-"
                else:
                    sign = None
        else:
            color = PHASE_COLORS[0]
            sign = None

        return color, sign


    def get_phase_id(wind_mat, Nrad, Ntan, Zs):
        """Return the id of the corresponding phase for the zone (Nrad,Ntan,Zs)

        Parameters
        ----------
        wind_mat : numpy.ndarray
            A matrix [Nrad,Ntan,Zs,qs] representing the winding
        Nrad : int
            Zone radial coordinate
        Ntan : int
            Zone tagential coordinate
        Zs : int
            Zone slot number coordinate

        Returns
        -------
        q_id: int
            Id of the phase

        """
        A = wind_mat[Nrad, Ntan, Zs, :]
        for zz in range(len(A)):
            if A[zz] != 0:
                return zz
        return None  # If all the phase are at 0 : the zone is empty
    # -*- coding: utf-8 -*-
    from ...definitions import config_dict
    from ...Functions.labels import decode_label

    PHASE_COLORS = config_dict["PLOT"]["COLOR_DICT"]["PHASE_COLORS"]


    def find_wind_phase_color(label, wind_mat):
        """Returns Color phase of the Winding surface

        Parameters
        ----------
        label : str
            the label of the surface

        wind_mat : numpy.ndarray
            A matrix [Nrad,Ntan,Zs,qs] representing the winding

        Returns
        -------
        color: str
            Color of the zone

        """
        label_dict = decode_label(label)
        Nrad = label_dict["R_id"]
        Ntan = label_dict["T_id"]
        Zs_id = label_dict["S_id"]
        if wind_mat is not None:
            q_id = get_phase_id(wind_mat, Nrad, Ntan, Zs_id)
            if q_id is None:  # No phase => White
                color = "w"
                sign = None
            else:
                # Looping colors when there are more than 8 phases
                color = PHASE_COLORS[q_id % len(PHASE_COLORS)]
                if wind_mat[Nrad, Ntan, Zs_id, q_id] > 0:
                    sign = "+"
                elif wind_mat[Nrad, Ntan, Zs_id, q_id] < 0:
                    sign = "-"
                else:
                    sign = None
        else:
            color = PHASE_COLORS[0]
            sign = None

        return color, sign


    def get_phase_id(wind_mat, Nrad, Ntan, Zs):
        """Return the id of the corresponding phase for the zone (Nrad,Ntan,Zs)

        Parameters
        ----------
        wind_mat : numpy.ndarray
            A matrix [Nrad,Ntan,Zs,qs] representing the winding
        Nrad : int
            Zone radial coordinate
        Ntan : int
            Zone tagential coordinate
        Zs : int
            Zone slot number coordinate

        Returns
        -------
        q_id: int
            Id of the phase

        """
        A = wind_mat[Nrad, Ntan, Zs, :]
        for zz in range(len(A)):
            if A[zz] != 0:
                return zz
        return None  # If all the phase are at 0 : the zone is empty
