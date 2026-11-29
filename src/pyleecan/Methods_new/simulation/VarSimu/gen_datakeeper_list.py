from ....classes_common.functions import SourceFunction
from ....Classes_pydantic.simulation.data_keeper import DataKeeper


def gen_datakeeper_list(self, ref_simu) -> None:
    """Generate default DataKeepers according the reference simulation type"""
    # Local import: avoids circular imports
    from ....Classes_pydantic.simulation.input_current import InputCurrent

    datakeeper_list = []

    # To avoid adding twice a DataKeeper
    symbol_list = [dk.symbol for dk in self.datakeeper_list]
    # For multi-simulation of multi-simulation (different DataKeepe<r)
    is_multi = ref_simu.var_simu is not None
    # Dynamic import to avoid loop

    # Save speed
    if not is_multi and "N0" not in symbol_list:
        datakeeper_list.append(
            DataKeeper(
                name="Speed",
                symbol="N0",
                unit="rpm",
                keeper=SourceFunction('lambda output: output.elec.OP.get_N0()'),
            )
        )

    # Get default datakeeper
    if ref_simu.elec or isinstance(ref_simu.input, InputCurrent):
        datakeeper_list.extend(self.get_elec_datakeeper(symbol_list, is_multi=is_multi, simu=ref_simu))
    if ref_simu.mag:
        datakeeper_list.extend(self.get_mag_datakeeper(symbol_list, is_multi=is_multi))
    if ref_simu.force:
        datakeeper_list.extend(
            self.get_force_datakeeper(symbol_list, is_multi=is_multi)
        )
    if ref_simu.loss:
        datakeeper_list.extend(self.get_loss_datakeeper(symbol_list, is_multi=is_multi))

    self.datakeeper_list.extend(datakeeper_list)
