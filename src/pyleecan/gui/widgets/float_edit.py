"""Line edit for floats, and its validator."""

from __future__ import annotations

from typing import TYPE_CHECKING

from re import compile, search

from numpy import pi
from PySide6 import QtGui
from PySide6.QtGui import QDoubleValidator
from PySide6.QtWidgets import QLineEdit

from pyleecan.gui import gui_option

_float_re = compile(r"(([+-]?\d+(\.\d*)?|\.\d+)([eE][+-]?\d+)?)")
"""Pattern of a float in a text"""


class FloatEdit(QLineEdit):
    """A Line Edit Widget optimized to input float."""
    if TYPE_CHECKING:
        # Validator of the constructor, for the type checkers (not defined at runtime)
        def validator(self) -> FloatValidator: ...

    def __init__(self, *args, unit="", **kwargs):
        """Same constructor as QLineEdit + config validator."""
        self.unit = unit
        self.u = gui_option.unit

        # Call the Line Edit constructor
        super(FloatEdit, self).__init__(*args, **kwargs)

        # Setup the validator
        Validator = FloatValidator(-1e18, 1e18, 10)
        Validator.setNotation(QDoubleValidator.Notation.ScientificNotation)
        self.setValidator(Validator)

    def setValue(self, value):
        """Allow to set the containt of the Widget with a float.

        Parameters
        ----------
        self :
            A FloatEdit object
        value : float, optional
            A float value to set the Text
        """
        if value in [None, ""]:
            self.clear()
        else:
            if self.unit == "m":
                self.setText(format(self.u.get_m(value), ".8g"))
            elif self.unit == "deg":  # Value in rad
                self.setText(format(value / pi * 180, ".8g"))
            elif self.unit == "GPa":  # Value in Pa
                self.setText(format(value / 1e9, ".8g"))
            elif self.unit == "%":
                self.setText(format(value * 100, ".8g"))
            else:
                self.setText(format(value, ".8g"))

    def value(self):
        """Return the content of the Widget as a float.

        Parameters
        ----------
        self :
            A FloatEdit object

        Returns
        -------
        value : float or None
            Value in SI unit, None without value
        """
        try:
            self.setText(self.validator().fixup_txt(self.text(), self.u, self.unit))
            if self.text() == "":
                return None
            else:
                value = float(self.text())
            if self.unit == "m":
                return self.u.set_m(value)
            elif self.unit == "deg":
                return value / 180 * pi
            elif self.unit == "GPa":
                return value * 1e9
            elif self.unit == "%":
                return value / 100
            else:
                return value
        except Exception:
            return None


def valid_float_string(string):
    """Check if a text is a float.

    Parameters
    ----------
    string : str
        Text to check

    Returns
    -------
    is_valid : bool
        True if the text is a float
    """
    match = _float_re.search(string)
    return match.groups()[0] == string if match else False


class FloatValidator(QDoubleValidator):
    """DoubleValidator with fixup method to correct the input."""

    def validate(self, string, position):
        """Check a text being typed (Qt validator).

        Parameters
        ----------
        string : str
            Text being typed
        position : int
            Position of the cursor

        Returns
        -------
        state, string, position : tuple
            State of the text (valid, incomplete or wrong), text with "." and position
        """
        string = string.replace(",", ".")

        match = search(r"^[+-]?($|(\d+\.?|\.?(\d+|$))\d*($|([eE][+-]?)?\d*$))", string)
        is_intermediate = True if match else False

        if valid_float_string(string) or string == "":
            state = QtGui.QValidator.State.Acceptable
        elif is_intermediate:
            state = QtGui.QValidator.State.Intermediate
        else:
            state = QtGui.QValidator.State.Invalid
        return (state, string, position)

    def fixup_txt(self, text, gui_unit, val_unit):
        """When the input text is wrong, fixup is called to correct it in
        the field.

        Parameters
        ----------
        self :
            A FloatValidator object
        text : str
            The text to correct
        gui_unit : str
            Current gui unit system
        val_unit : float
            Unit used by the FloatEdit

        Returns
        -------
        text : str
            Corrected text
        """
        if text != "":  # We can't correct an empty text
            # 12,10 can't be converted to float 12.10 can
            text = text.replace(",", ".")
            try:
                top = self.top()
                bottom = self.bottom()
                # Check unit
                if val_unit == "m":
                    top = gui_unit.get_m(top)
                    bottom = gui_unit.get_m(bottom)

                # If the input is too high...
                if float(text) > top:
                    # ... we replace it by the maximum
                    text = str(top)
                # If the input is too low...
                elif float(text) < bottom:
                    # ... we replace it by the minimum
                    text = str(bottom)
            except ValueError:  # Can't convert value to float => not complete
                pass
        return text
