# -*- coding: utf-8 -*-

import sys

from pyleecan.slot.slot_w10 import SlotW10
from pyleecan.machine.lam_slot_wind import LamSlotWind
from pyleecan.machine.notch_even_dist import NotchEvenDist

import pytest


class TestNotch(object):
    """Test that the methods of Notch behave like it should."""

    @pytest.fixture
    def setup(self):
        """Run at the begining of every test to setup the gui."""
        slot_r = SlotW10(Zs=6, W0=40e-3, W1=40e-3, W2=40e-3, H0=0, H1=0, H2=25e-3)
        return NotchEvenDist(notch_shape=slot_r, alpha=0)

    def test_is_outwards(self, setup):
        """The shape of a notch is given the lamination of the notch."""

        test_obj = LamSlotWind(
            Rint=0.2,
            Rext=0.5,
            is_internal=True,
            is_stator=False,
            L1=0.95,
            Nrvd=1,
            Wrvd=0.05,
        )
        test_obj.notch = [setup]
        assert setup.notch_shape.is_outwards(lam=test_obj) == False

    def test_get_Rbo(self, setup):
        """The shape of a notch is given the lamination of the notch."""

        test_obj = LamSlotWind(
            Rint=0.2,
            Rext=0.5,
            is_internal=True,
            is_stator=False,
            L1=0.95,
            Nrvd=1,
            Wrvd=0.05,
        )
        test_obj.notch = [setup]
        assert test_obj.notch[0].notch_shape.get_Rbo(lam=test_obj) == 0.5
