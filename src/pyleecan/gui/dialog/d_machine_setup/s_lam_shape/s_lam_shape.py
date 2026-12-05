"""Step to define the Lamination Shape and parameters."""


from pyleecan.machine.lam_slot_wind import LamSlotWind
from pyleecan.machine.machine_ipmsm import MachineIPMSM
from pyleecan.machine.machine_wrsm import MachineWRSM
from pyleecan.gui.utils.log_error import log_error
from pyleecan.gui import gui_option
from pyleecan.gui.dialog.d_machine_setup.dav_duct.dav_duct import DAVDuct
from pyleecan.gui.dialog.d_machine_setup.d_bore.d_bore import DBore
from pyleecan.gui.dialog.d_machine_setup.d_notch_tab.d_notch_tab import DNotchTab
from pyleecan.gui.dialog.d_machine_setup.s_lam_shape.ui_s_lam_shape import Ui_SLamShape
from pyleecan.gui.utils.draft import missing_fields, missing_message
from pyleecan.gui.widgets.draft_page import DraftPage
from pyleecan.gui.utils.spin_info import set_help, set_spin_info
from pyleecan._core.incomplete import set_empty
from pyleecan.machine.lamination import Lamination


class SLamShape(Ui_SLamShape, DraftPage):
    """Step to define the Lamination Shape and parameters."""

    # Information for DMachineSetup nav
    step_name = "Lamination"
    """Name of the step in the navigation list"""
    fields = ("L1", "Kf1", "Wrvd")
    """Fields set by the page (widgets lf_X, in_X, unit_X of the .ui file)"""
    direct_fields = ("mat_type", "Nrvd")
    """Fields set in the object of the machine, which the draft follows (materials)"""

    def __init__(self, machine, material_dict, is_stator=False):
        """Initialize the GUI according to machine.

        Parameters
        ----------
        self : SLamShape
            A SLamShape widget
        machine : Machine
            current machine to edit
        material_dict: dict
            Materials dictionary (library + machine)
        is_stator : bool
            To adapt the GUI to set either the stator or the rotor
        """

        # Saving arguments
        self.machine = machine
        self.material_dict = material_dict
        self.is_stator = is_stator
        self.u = gui_option.unit

        # Get the correct object to set
        if self.is_stator:
            self.obj = machine.stator
            if self.obj.Kf1 is None:
                self.obj.Kf1 = 0.95  # Defaut value
        else:  # Rotor use Stator parameters as default
            self.obj = machine.rotor
            if self.obj.L1 is None and machine.stator.L1 is not None:
                # Default value for rotor is the stator one
                self.obj.L1 = machine.stator.L1
                if self.obj.has_magnet():
                    self.obj.set_Lmag(machine.stator.L1)
            if self.obj.Kf1 is None and machine.stator.Kf1 is not None:
                # Default value for rotor is the stator one
                self.obj.Kf1 = machine.stator.Kf1
        self.start(self.obj)

    @classmethod
    def all_fields(cls):
        """Fields set by the user."""
        return ("L1", "Kf1")  # Wrvd: with radial ventilations

    @staticmethod
    def check(lamination):
        """Check that the current machine have all the needed field set.

        Parameters
        ----------
        lamination : Lamination
            Lamination to check

        Returns
        -------
        error : str
            Error message (return None if no error)
        """

        # Check that everything is set
        try:
            missing = missing_fields(lamination, ("L1", "Kf1"))
            if missing:
                return missing_message(missing)
            elif lamination.mat_type is None:
                return "You must set the lamination material !"
        except Exception as e:
            return str(e)

    def check_draft(self):
        """Message of what is wrong in the draft (None: valid)."""
        return self.check(self.draft.obj)

    def comp_output(self):
        """Update the output with the computed values."""
        self.update_lenght()

    def enable_ax_vent(self, is_checked):
        """Clear axial vent value if g_axial is unselected.

        Parameters
        ----------
        self : SLamShape
            A SLamShape object
        is_checked : bool
            State of the g_axial checkbox
        """
        if not is_checked:
            self.obj.axial_vent = list()  # Default empty
            self.update_avd_text()
            self.update_graph()
        # Notify the machine GUI that the machine has changed
        self.saveNeeded.emit()

    def enable_bore(self):
        """Clear bore if g_bore is unselected."""
        if not self.g_bore.isChecked():
            self.obj.bore = None
            self.update_graph()
        # Notify the machine GUI that the machine has changed
        self.saveNeeded.emit()

    def enable_notches(self):
        """Clear notches values if g_notches is unselected."""
        if not self.g_notches.isChecked():
            # remove notches
            self.obj.notch = list()
            self.update_notches_text()
            self.update_graph()
            # Notify the machine GUI that the machine has changed
            self.saveNeeded.emit()

    def enable_rad_vent(self, is_checked):
        """Clear radial vent value if g_radial is unselected.

        Parameters
        ----------
        self : SLamShape
            A SLamShape object
        is_checked : bool
            State of the g_radial checkbox
        """
        if not is_checked:
            self.si_Nrvd.setValue(0)
            self.draft.errors.pop("Wrvd", None)
            self.draft.set("Wrvd", 0)
            self.float_fields["Wrvd"].show_value()
        self.draft_changed()

    def get_object(self):
        """Object of the machine."""
        return self.obj

    def get_out_widget(self):
        """Widget of the output, below the message."""
        return self.g_radial

    def init_page(self):
        """Setup of the other widgets of the page."""
        # Material setup
        self.w_mat.setText("Lamination Material")
        self.w_mat.def_mat = "M400-50A"
        set_help(Lamination, "mat_type", self.w_mat)
        self.w_mat.update_widget(
            self.obj, "mat_type", self.material_dict, machine=self.machine
        )

        # Ventilation setup
        if self.obj.axial_vent is None:
            self.obj.axial_vent = list()
        self.update_avd_text()
        if len(self.obj.axial_vent) > 0 and self.obj.axial_vent[0].Zh > 0:
            self.g_axial.setChecked(True)

        set_spin_info(self.si_Nrvd, Lamination, "Nrvd", self.in_Nrvd)
        self.si_Nrvd.setValue(self.obj.Nrvd or 0)
        self.g_radial.setChecked(bool(self.obj.Nrvd or self.obj.Wrvd))

        # Notches setup
        if isinstance(self.machine, MachineWRSM) and not self.is_stator:
            self.g_notches.hide()
        else:
            if self.obj.notch is None:
                self.obj.notch = list()
            if len(self.obj.notch) > 0:
                self.g_notches.setChecked(True)
            self.update_notches_text()

        # Bore Setup
        if self.obj.bore is not None:
            self.g_bore.setChecked(True)

        # Only for IPMSM rotor
        if not self.is_stator and isinstance(self.machine, MachineIPMSM):
            self.g_bore.show()
        else:
            self.g_bore.hide()

        # Setup Output
        self.update_graph()

        # Connecting the signal
        self.g_radial.toggled.connect(self.enable_rad_vent)
        self.g_axial.toggled.connect(self.enable_ax_vent)
        self.b_axial_duct.clicked.connect(self.set_avd)
        self.g_notches.toggled.connect(self.enable_notches)
        self.b_notch.clicked.connect(self.set_notches)
        self.g_bore.toggled.connect(self.enable_bore)
        self.b_bore.clicked.connect(self.set_bore)
        self.si_Nrvd.valueChanged.connect(self.set_Nrvd)
        self.w_mat.saveNeeded.connect(self.draft_changed)

    def page_needed(self):
        """Fields to fill, according to the widgets too."""
        needed = self.all_fields()
        return (*needed, "Wrvd") if self.g_radial.isChecked() else needed

    def set_avd(self):
        """Open the GUI to allow the edition of the axial ventilation duct.

        Parameters
        ----------
        self : SLamShape
            A SLamShape object
        """
        try:
            self.avd_win = DAVDuct(self.obj)
            self.avd_win.show()
            self.avd_win.accepted.connect(self.validate_avd)
        except Exception as e:
            log_error(self, "Error while opening cooling duct widget:\n" + str(e))

    def set_bore(self):
        """Opens widget to define bore to add to the lamination.

        Parameters
        ----------
        self : SLamShape
            A SLamShape object
        """
        self.bore_win = DBore(self.obj)
        self.bore_win.show()
        self.bore_win.accepted.connect(self.validate_bore)

    def set_notches(self):
        """Opens widget to define notches to add to the lamination.

        Parameters
        ----------
        self : SLamShape
            A SLamShape object
        """
        self.notches_win = DNotchTab(
            self.machine, self.is_stator, material_dict=self.material_dict
        )
        self.notches_win.show()
        self.notches_win.accepted.connect(self.validate_notches)

    def set_Nrvd(self):
        """Signal to update the value of Nrvd according to the spinbox.

        Parameters
        ----------
        self : SLamShape
            A SLamShape object
        """
        self.obj.Nrvd = self.si_Nrvd.value()
        self.draft_changed()

    def set_object(self, obj):
        """Values of the lamination set by the page."""
        is_L1_changed = obj.L1 != self.obj.L1
        for name in self.fields:
            value = getattr(obj, name)
            if value is None:
                set_empty(self.obj, name)
            else:
                setattr(self.obj, name, value)
        if is_L1_changed and obj.L1 is not None and self.obj.has_magnet():
            self.obj.set_Lmag(obj.L1)

    def update_avd_text(self):
        """Update the text with the current number of axial vent.

        Parameters
        ----------
        self : SLamShape
            A SLamShape object
        """
        Nset = 0
        Nduct = 0
        for vent in self.obj.axial_vent:
            Nset += 1
            Nduct += vent.Zh
        self.out_axial_duct.setText(
            self.tr("Axial: ", "Part of Axial: X set (Y ducts)")
            + str(Nset)
            + self.tr(" set (", "Part of Axial: X set (Y ducts)")
            + str(Nduct)
            + self.tr(" ducts)", "Part of Axial: X set (Y ducts)")
        )

    def update_graph(self):
        """Plot the lamination without the winding."""
        self.w_viewer.axes.clear()
        # Winding is not yet defined, but magnets are
        is_lam_only = isinstance(self.obj, LamSlotWind)
        # Plot the lamination in the viewer fig
        try:
            self.obj.plot(
                fig=self.w_viewer.fig,
                ax=self.w_viewer.axes,
                is_show_fig=False,
                is_lam_only=is_lam_only,
                machine=self.machine,
            )
            self.w_viewer.axes.set_axis_off()
            self.w_viewer.axes.axis("equal")
            self.w_viewer.draw()
        except Exception as e:
            if self.obj.is_stator:  # Adapt the text to the current lamination
                err_msg = "Error while plotting machine in Stator Lamination:\n" + str(
                    e
                )
            else:
                err_msg = "Error while plotting machine in Rotor Lamination:\n" + str(e)
            log_error(self, err_msg)

    def update_lenght(self):
        """Update the text of out_length.

        Parameters
        ----------
        self : SLamShape
            A SLamShape object
        """
        if self.obj.is_stator:  # Adapt the text to the current lamination
            lam_txt = self.tr("Stator total length = ")
        else:
            lam_txt = self.tr("Rotor total length = ")

        lam = self.draft.obj
        if lam.L1 is None or lam.Wrvd is None:
            self.out_length.setText(lam_txt + "?")
        else:
            length = format(self.u.get_m(lam.L1 + (lam.Nrvd or 0) * lam.Wrvd), ".4g")
            self.out_length.setText(lam_txt + length + " [" + self.u.get_m_name() + "]")

    def update_notches_text(self):
        """Update the text with the current number of notches.

        Parameters
        ----------
        self : SLamShape
            A SLamShape object
        """
        Nset = len(self.obj.notch)
        Nnotch = 0
        for notch in self.obj.notch:
            Nnotch += notch.notch_shape.Zs
        self.out_notch.setText(str(Nset) + " set (" + str(Nnotch) + " notches)")

    def validate_avd(self):
        """Validate the ventilation.

        Parameters
        ----------
        self : SLamShape
            A SLamShape object
        """
        self.obj.axial_vent = self.avd_win.obj.axial_vent
        self.update_avd_text()
        self.update_graph()
        # Notify the machine GUI that the machine has changed
        self.saveNeeded.emit()

    def validate_bore(self):
        """Validates the bore shape defined by the user.

        Parameters
        ----------
        self : SLamShape
            A SLamShape object
        """
        assert self.bore_win is not None  # called by the bore window
        self.obj.bore = self.bore_win.lam.bore
        self.bore_win = None
        self.update_graph()
        # Notify the machine GUI that the machine has changed
        self.saveNeeded.emit()

    def validate_notches(self):
        """Validates the notches defined by the user.

        Parameters
        ----------
        self : SLamShape
            A SLamShape object
        """
        assert self.notches_win is not None  # called by the notch window
        self.obj.notch = self.notches_win.obj.notch
        self.notches_win = None
        self.update_notches_text()
        self.update_graph()
        # Notify the machine GUI that the machine has changed
        self.saveNeeded.emit()
