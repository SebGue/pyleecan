from __future__ import annotations

from typing import TYPE_CHECKING

from pyleecan.electrical.eec import EEC

if TYPE_CHECKING:
    from pyleecan.output.output import Output


class EEC_LSRPM(EEC):
    """Electrical Equivalent Circuit for LSRPM

    Attributes
    ----------
    """

    # Inlined from Methods.Simulation.EEC_LSRPM.comp_joule_losses
    def comp_joule_losses(  # ty: ignore[invalid-method-override]
        self, output: Output
    ) -> None:
        """Compute the electrical Joule losses

        Parameters
        ----------
        self : Electrical
            an Electrical object
        output : Output
            an Output object
        """

        raise NotImplementedError("EEC_LSRPM is not finished (as in v1)")

    # Inlined from Methods.Simulation.EEC_LSRPM.comp_parameters
    def comp_parameters(  # ty: ignore[invalid-method-override]
        self, output: Output, Tsta=None, Trot=None
    ) -> None:
        """Compute the parameters dict for the equivalent electrical circuit:
        resistance, inductance and back electromotive force
        Parameters
        ----------
        self : EEC_LSRPM
            an EEC_LSRPM object
        output : Output
            an Output object
        """

        raise NotImplementedError("EEC_LSRPM is not finished (as in v1)")

    # Inlined from Methods.Simulation.EEC_LSRPM.solve
    def solve(  # ty: ignore[invalid-method-override]
        self, output: Output
    ) -> None:
        """Compute the parameters dict for the equivalent electrical circuit
          cf PhD thesis of SIJIE NI
          "Damper winding for noise and vibration reductionof Permanent Magnet Synchronous Machine"


           -----R_s--L_dss--------------------------------            -----R_s-----L_qss----------------------------------------------------
          |                                   |           |         |                                                            |         |
        ^ |                                  L_dmu      L_daa     ^ |                                                            |        Lr_qaa
        | |                                   |           |       | |                                                            |         |
        | Uds                                L_dsa      R_a       | Uqs                                                        L_qmu      Rr_a
        | |                                   |           |       | |                                                            |         |
          |                                   |         C_a         |                                                            |         C_a
          |                                   |           |         |                                                            |         |
           --wsL_qssI_qs---wsL_qmu(I_qs-Ir_qa)------------            ---wsPhi_m---wsL_dssI_ds---ws(L_dss+L_dmu)(I_ds-Ir_da)----------------
              <--------   <----------------                              <------   <----------   <-------------------------
              <----------------------------                              <-------------------------------------------------
                      wsPhi_qs                                                wsPhi_ds

          Parameters
          ----------
          self : EEC_LSRPM
              an EEC_LSRPM object
          output : Output
              an Output object
        """

        raise NotImplementedError("EEC_LSRPM is not finished (as in v1)")
