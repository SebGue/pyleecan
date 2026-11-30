from pyleecan._core.incomplete import incomplete_allowed
# -*- coding: utf-8 -*-
import sys

from pyleecan.gui import gui_option

gui_option.unit.unit_m = 0  # Select m as unit
gui_option.unit.unit_m2 = 0  # Select m² as unit

# Disable GUI log
sys.stdout = sys.__stdout__
sys.stderr = sys.__stderr__


def incomplete(cls, **kwargs):
    """Object with empty fields (as in an unfinished machine)"""
    with incomplete_allowed():
        return cls(**kwargs)
