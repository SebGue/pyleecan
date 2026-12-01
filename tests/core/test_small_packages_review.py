"""Step 6 review of the small packages: bugs found by ty."""

import mock
import numpy as np
import pandas as pd
import pytest

from pyleecan import load_machine
from pyleecan.interfaces.elmer.section import Section
from pyleecan.import_data.import_data import ImportData
from pyleecan.import_data.import_matrix_val import ImportMatrixVal
from pyleecan.import_data.import_matrix_xls import ImportMatrixXls
from pyleecan.interfaces.elmer.utils.find_binary import find_binary
from pyleecan.interfaces.femm import femm_handler
from pyleecan.interfaces.femm.femm_pyleecan import femm_pyleecan
from pyleecan.machine.utils.labels import YSML_LAB, YSMR_LAB
from pyleecan.material.mat_electrical import MatElectrical
from pyleecan.structural.mode import Mode


def test_section_comment():
    section = Section(section="Body")
    section["a"] = (1, "comment")
    section["b"] = (2,)
    assert section._statements == {"a": 1, "b": 2}
    assert section._comments == {"a": "comment", "b": None}


def test_xls_all_sheets(tmp_path):
    path = (tmp_path / "data.xlsx").as_posix()
    sheets = [np.arange(6.0).reshape(2, 3) + 10 * ii for ii in range(3)]
    with pd.ExcelWriter(path) as writer:
        for ii, values in enumerate(sheets):
            pd.DataFrame(values).to_excel(
                writer, sheet_name=f"S{ii}", header=False, index=False
            )
    obj = ImportMatrixXls(file_path=path, is_allsheets=True)
    data = obj.get_data()
    assert data.shape == (2, 3, 3)
    for ii, values in enumerate(sheets):
        assert np.array_equal(data[..., ii], values)


@pytest.mark.parametrize("is_windows", [True, False])
def test_femm_noeval(is_windows):
    handler = femm_handler._FEMMHandler()
    names = ("callfemm_noeval_Windows", "callfemm_noeval_Linux")
    with (
        mock.patch.object(femm_handler, "is_windows_os", is_windows),
        mock.patch.object(handler, names[0]) as windows,
        mock.patch.object(handler, names[1]) as linux,
    ):
        handler.callfemm_noeval("quit()")
    used, other = (windows, linux) if is_windows else (linux, windows)
    used.assert_called_once_with("quit()")
    other.assert_not_called()


@pytest.mark.parametrize(
    "method, message",
    [
        (ImportData().get_data, "You must set field"),
        (
            lambda: MatElectrical(rho=1, alpha=None).get_resistivity(T_op=50),
            "You must set alpha",
        ),
    ],
)
def test_missing_value(method, message):
    with pytest.raises(ValueError, match=message):
        method()


def test_no_matrix():
    assert ImportMatrixVal().get_data() is None  # Material without B(H) curve


def test_mode():
    with pytest.raises(NotImplementedError):
        Mode().get_shape_xyz()


def test_find_binary_elmer():
    with pytest.raises(FileNotFoundError, match="ElmerNothing"):
        find_binary("ElmerNothing")


def test_plot_winding_many_phases():
    """The colors of the configuration are repeated, and not changed"""
    lam = load_machine("Railway_Traction").stator
    n_colors = len(lam.PHASE_COLORS)
    n_rad, n_tan = lam.winding.get_dim_wind(lam=lam)
    n_phases = n_colors + 2
    wind_mat = np.zeros((n_rad, n_tan, lam.slot.Zs, n_phases))
    for phase in range(n_phases):
        wind_mat[0, 0, phase, phase] = 1
    lam.plot_winding(wind_mat=wind_mat, all_slot=True, is_show_fig=False)
    assert len(lam.PHASE_COLORS) == n_colors


@pytest.mark.parametrize(
    "text, expected",
    [
        ("", []),
        ("[ 1.5 -2 ]", [1.5, -2]),
        ("[ 3 ]", 3),
        ("[ 1e-3 ]", 1e-3),
        ("[ 1+I*2 3 ]", [1 + 2j, 3]),
        ("[]", []),
    ],
)
def test_read_result_femm(text, expected):
    result = femm_handler._read_result(text)
    assert result == expected and type(result) is type(expected)


def test_read_error_femm():
    with pytest.raises(Exception, match="error: no document 1"):
        femm_handler._read_result("error: no document 1")


@pytest.mark.parametrize("sym", [1, 2])
def test_femm_boundary_magnet(sym):
    """Yoke side of the magnets: no condition without symmetry"""
    femm = femm_pyleecan(handler=mock.Mock())
    BC_dict = {"sym": sym, "is_antiper": True}
    label = "Rotor-0_" + YSMR_LAB + "-1"
    femm.create_FEMM_boundary_conditions(label, BC_dict)
    expected = "None" if sym == 1 else "bc_ys_r0_M1"
    assert BC_dict[label] == BC_dict["Rotor-0_" + YSML_LAB + "-1"] == expected
    assert femm.handler.mi_addboundprop.called == (sym != 1)
