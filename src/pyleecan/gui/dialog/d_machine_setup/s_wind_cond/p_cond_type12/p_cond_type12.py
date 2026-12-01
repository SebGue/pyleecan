from pyleecan.gui.dialog.d_machine_setup.s_wind_cond.cond_page import CondPage, is_single
from pyleecan.gui.dialog.d_machine_setup.s_wind_cond.p_cond_type12.ui_p_cond_type12 import (
    Ui_PCondType12,
)
from pyleecan.machine.cond_type12 import CondType12


class PCondType12(Ui_PCondType12, CondPage):
    """Page to set the Conductor Type 12"""

    # Information for SWindCond combobox
    cond_type = CondType12
    cond_name = "Stranded"
    fields = ("Wwire", "Wins_wire", "Wins_cond")
    strands = {"Nwppc": "Nwpc1"}
    insulation = ("Wins_wire", "Wins_cond")
    image = "Cond12"
    single_image = "Cond12_single"
    strand_labels = {"Wwire": ("Strand diameter", "Conductor diameter")}
    labels = {
        "Nwppc": "Strands per hand",
        "Wins_wire": "Insulator thickness",
        "Wins_cond": "Overall diameter",
        "Lewout": "End winding length",
    }

    def update_page(self):
        """Show the state of the draft"""
        is_single = self.is_single()
        for name in ("in_Wins_cond", "lf_Wins_cond", "unit_Wins_cond"):
            getattr(self, name).setHidden(is_single)
        super().update_page()

    @classmethod
    def needed_insulation(cls, cond):
        """Insulation fields to fill (the conductor has no insulation with a single wire)"""
        return ["Wins_wire"] if is_single(cls, cond) else ["Wins_wire", "Wins_cond"]

    @classmethod
    def check(cls, lam):
        """Message of what is wrong in the conductor (None: valid)"""
        error = super().check(lam)
        cond = lam.winding.conductor
        if error is None and cond.Wins_cond is not None and cond.Wins_cond < cond.Wwire:
            return "Overall diameter must be larger than strand diameter"
        return error
