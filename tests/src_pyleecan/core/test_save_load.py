# -*- coding: utf-8 -*-

from os import getcwd, remove, listdir
from os.path import isfile, join, isdir

import pytest
from numpy import array, pi
from pyleecan import load_machine
from pyleecan.gui.utils.draft import empty_all
from pyleecan._core.equality import differences
from pyleecan._core.errors import InitUnKnowClassError
from pyleecan.import_data.import_gen_vect_lin import ImportGenVectLin
from pyleecan.import_data.import_matrix_val import ImportMatrixVal
from pyleecan.simulation.input_current import InputCurrent
from pyleecan.machine.lam_slot_mag import LamSlotMag
from pyleecan.machine.lam_slot_wind import LamSlotWind
from pyleecan.machine.machine_sipmsm import MachineSIPMSM
from pyleecan.magnetics.mag_femm import MagFEMM
from pyleecan.output.xoutput import XOutput
from pyleecan.simulation.data_keeper import DataKeeper
from pyleecan.output.output import Output
from pyleecan.post.post_function import PostFunction
from pyleecan.machine.shaft import Shaft
from pyleecan.simulation.simu1 import Simu1
from pyleecan.slot.slot_m11 import SlotM11
from pyleecan.slot.slot_w10 import SlotW10
from pyleecan.slot.slot_ud import SlotUD
from pyleecan.slot.hole_ud import HoleUD
from pyleecan.machine.winding import Winding
from pyleecan.simulation.op_dq import OPdq
from pyleecan._core.io.load import load, load_list
from pyleecan._core.errors import LoadWrongDictClassError, LoadWrongTypeError
from pyleecan._core.errors import LoadMissingFileError
from tests.data import TEST_DATA_DIR
import logging
from pyleecan.definitions import DATA_DIR

logger = logging.getLogger("logtest")
"""Logger of the tests"""

load_file_1 = join(TEST_DATA_DIR, "test_wrong_slot_load_1.json")
load_file_2 = join(TEST_DATA_DIR, "test_wrong_slot_load_2.json")

"""test for save and load functions"""


def test_save_load_machine(tmp_path):
    """Check that you can save and load a machine object."""
    # SetUp
    test_obj = MachineSIPMSM(name="test", desc="test\non\nseveral lines")
    test_obj.stator = LamSlotWind(L1=0.45)
    test_obj.stator.slot = SlotW10(Zs=10, H0=0.21, W0=0.23)
    test_obj.stator.winding = Winding(qs=5, Nlayer=1, p=3)
    test_obj.rotor = LamSlotMag(L1=0.55)
    test_obj.rotor.slot = SlotM11(W0=pi / 4, W1=pi / 4, H1=3)
    test_obj.shaft = Shaft(Lshaft=0.65)
    test_obj.frame = None

    # Save Test
    file_path = join(tmp_path, "test_machine.json")
    assert isfile(file_path) == False
    test_obj.save(file_path)
    assert isfile(file_path)

    # Load Test
    result = load(file_path)
    assert type(result) is MachineSIPMSM
    assert result.name == "test"
    assert result.desc == "test\non\nseveral lines"

    assert type(result.stator) is LamSlotWind
    assert result.stator.L1 == 0.45

    assert type(result.stator.slot) is SlotW10
    assert result.stator.slot.Zs == 10
    assert result.stator.slot.H0 == 0.21
    assert result.stator.slot.W0 == 0.23

    assert type(result.stator.winding) is Winding
    assert result.stator.winding.qs == 5
    assert result.stator.winding.p == 3
    assert result.stator.winding.Nlayer == 1

    assert type(result.rotor) is LamSlotMag
    assert result.rotor.L1 == 0.55

    assert type(result.rotor.slot) is SlotM11
    assert result.rotor.slot.W0 == pi / 4

    assert result.rotor.slot.W1 == pi / 4
    assert result.rotor.slot.H1 == 3

    assert type(result.shaft) is Shaft
    assert result.shaft.Lshaft == 0.65

    assert result.frame == None


@pytest.mark.femm
def test_save_load_folder_path(tmp_path):
    """Save with a folder path."""
    Toyota_Prius = load_machine("Toyota_Prius")
    simu = Simu1(name="test_save_load_folder_path", machine=Toyota_Prius, mech=None)

    # Definition of the enforced output of the electrical module
    N0 = 3000
    Is = ImportMatrixVal(value=array([[2.25353053e02, 2.25353053e02, 2.25353053e02]]))
    time = ImportGenVectLin(start=0, stop=1, num=1, endpoint=True)
    angle = ImportGenVectLin(start=0, stop=2 * pi, num=1024, endpoint=False)

    simu.input = InputCurrent(
        Is=Is,
        Ir=None,  # No winding on the rotor
        OP=OPdq(N0=N0),
        time=time,
        angle=angle,
        rot_dir=-1,
    )

    # Definition of the magnetic simulation (no symmetry)
    simu.mag = MagFEMM(
        type_BH_stator=2, type_BH_rotor=0, is_periodicity_a=True, is_sliding_band=False
    )
    simu.force = None
    simu.mech = None

    post1 = PostFunction(run="lambda x:x+2")
    post2 = PostFunction(run=join(TEST_DATA_DIR, "example_post.py"))
    simu.postproc_list = [post1, post2]

    test_obj = Output(simu=simu)
    test_obj.post.legend_name = "Slotless lamination"

    loc_save_path = join(tmp_path, "FolderSaved")
    file_path = join(loc_save_path, "FolderSaved.json")
    logger.debug(loc_save_path)
    logger.debug(file_path)

    # Check save
    assert isfile(file_path) == False
    test_obj.save(loc_save_path, is_folder=True)
    assert isfile(file_path)
    assert isfile(join(loc_save_path, "MagnetPrius.json"))
    assert isfile(join(loc_save_path, "MagnetPrius_00001.json"))
    assert isfile(join(loc_save_path, "M400-50A.json"))
    assert isfile(join(loc_save_path, "M400-50A_00001.json"))
    assert isfile(join(loc_save_path, "M400-50A_00002.json"))
    assert isfile(join(loc_save_path, "Insulator1.json"))
    assert isfile(join(loc_save_path, "Air.json"))
    assert isfile(join(loc_save_path, "Copper1.json"))
    assert isfile(join(loc_save_path, "Toyota_Prius.json"))
    assert isfile(join(loc_save_path, "test_save_load_folder_path.json"))  # Simu
    assert isfile(join(loc_save_path, "FolderSaved.json"))  # Output
    assert len(listdir(loc_save_path)) == 11
    # Check load
    test_obj2 = load(loc_save_path)
    assert test_obj == test_obj2
    assert callable(test_obj.simu.postproc_list[0].run)
    assert callable(test_obj.simu.postproc_list[1].run)
    # Check that material name are still the same
    assert test_obj2.simu.machine.stator.mat_type.name == "M400-50A"
    assert test_obj2.simu.machine.rotor.mat_type.name == "M400-50A"
    assert test_obj2.simu.machine.shaft.mat_type.name == "M400-50A"

    # Check that the machine can be updated
    test_obj2.simu.machine.stator.L1 = 999
    test_obj2.simu.machine.name = "Toyota2"
    # Check that empty materials are not save in separate file
    empty_all(test_obj2.simu.machine.stator.winding.conductor.ins_mat)

    test_obj2.save(loc_save_path, is_folder=True, type_handle_old=1)
    assert isfile(join(loc_save_path, "MagnetPrius.json"))
    assert isfile(join(loc_save_path, "MagnetPrius_00001.json"))
    assert isfile(join(loc_save_path, "M400-50A.json"))
    assert isfile(join(loc_save_path, "M400-50A_00001.json"))
    assert isfile(join(loc_save_path, "M400-50A_00002.json"))
    assert not isfile(join(loc_save_path, "Insulator1.json"))  # Material removed
    assert not isfile(join(loc_save_path, "Material_00001.json"))  # Material removed
    assert isfile(join(loc_save_path, "Air.json"))
    assert isfile(join(loc_save_path, "Copper1.json"))
    assert isfile(join(loc_save_path, "Toyota2.json"))
    assert not isfile(join(loc_save_path, "Toyota_Prius.json"))
    assert isfile(join(loc_save_path, "test_save_load_folder_path.json"))  # Simu
    assert isfile(join(loc_save_path, "FolderSaved.json"))  # Output
    assert len(listdir(loc_save_path)) == 10
    test_obj3 = load(loc_save_path)

    assert test_obj2.simu.machine.stator.L1 == test_obj3.simu.machine.stator.L1
    assert len(differences(test_obj2, test_obj3)) == 0

    # Check save with backup folder
    test_obj2.save(loc_save_path, is_folder=True, type_handle_old=2)
    assert isfile(join(loc_save_path, "MagnetPrius.json"))
    assert isfile(join(loc_save_path, "MagnetPrius_00001.json"))
    assert isfile(join(loc_save_path, "M400-50A.json"))
    assert isfile(join(loc_save_path, "M400-50A_00001.json"))
    assert isfile(join(loc_save_path, "M400-50A_00002.json"))
    assert isfile(join(loc_save_path, "Air.json"))
    assert isfile(join(loc_save_path, "Copper1.json"))
    assert isfile(join(loc_save_path, "Toyota2.json"))
    assert isfile(join(loc_save_path, "test_save_load_folder_path.json"))  # Simu
    assert isfile(join(loc_save_path, "FolderSaved.json"))  # Output
    assert len(listdir(loc_save_path)) == 11

    back_path = join(loc_save_path, "Backup")
    assert isdir(back_path)
    assert len(listdir(back_path)) == 10


def test_save_load_just_name(tmp_path, monkeypatch):
    """Save in a file and load."""
    monkeypatch.chdir(tmp_path)

    test_obj = SlotW10(Zs=10)

    file_path = join(tmp_path, "test_slot.json")
    test_obj.save("test_slot")
    assert isfile(file_path)

    result = load("test_slot.json")
    assert type(result) is SlotW10
    assert result.Zs == 10


def test_save_load_DXF_flat(tmp_path):
    """Check that you can save/load a machine with dxf slot/hole in flat mode."""
    Prius_DXF = load_machine("Toyota_Prius_DXF")
    save_dir = join(tmp_path, "Toyota_Prius_DXF")
    # Check save
    assert not isdir(save_dir)
    Prius_DXF.save(save_path=save_dir, is_folder=True)
    assert isdir(save_dir)
    file_list = listdir(save_dir)
    assert len(file_list) == 11
    assert "hole.json" in file_list
    assert "slot.json" in file_list
    # Check load
    Prius_2 = load(save_dir)
    assert isinstance(Prius_2.stator.slot, SlotUD)
    assert isinstance(Prius_2.rotor.hole[0], HoleUD)
    assert len(differences(Prius_DXF, Prius_2)) == 0
    # Remove file and check None
    remove(join(save_dir, "hole.json"))
    remove(join(save_dir, "slot.json"))
    Prius_3 = load(save_dir)
    assert Prius_3.stator.slot is None
    assert Prius_3.rotor.hole[0] is None


def test_load_error_missing(tmp_path):
    """Test that the load function can detect missing file."""
    with pytest.raises(LoadMissingFileError):
        load(tmp_path)


def test_load_error_wrong_type():
    """Test that the load function can detect wrong type."""
    with pytest.raises(LoadWrongTypeError):
        load_list(load_file_2)


def test_load_error_missing_class():
    """Test that the load function can detect missing __class__."""
    with pytest.raises(
        LoadWrongDictClassError, match='Key "__class__" missing in loaded file'
    ):
        load(load_file_1)


def test_load_error_wrong_class():
    """Test that the load function can detect wrong __class__."""
    with pytest.raises(
        InitUnKnowClassError, match="Unknow class name SlotDoesntExist when loading"
    ):
        load(load_file_2)


@pytest.mark.parametrize(
    "data",
    [
        {"__class__": "Simu1", "loss": {"__class__": "LossNothing"}},
        {
            "__class__": "Output",
            "simu": {"__class__": "Simu1", "loss": {"__class__": "LossNothing"}},
        },
    ],
)
def test_load_unknown_class_in_union(data):
    """An unknown class in a field typed X | None: named, not a type error (dict given)."""
    with pytest.raises(
        InitUnKnowClassError,
        match=r"Unknow class name LossNothing when loading \(field loss\)",
    ):
        load(data)


@pytest.mark.femm
def test_save_load_simu(tmp_path):
    """Save the results of a simulation."""
    Toyota_Prius = load_machine("Toyota_Prius")
    simu = Simu1(name="test_save_load_simu", machine=Toyota_Prius, mech=None)

    # Definition of the enforced output of the electrical module
    N0 = 3000
    Is = ImportMatrixVal(value=array([[2.25353053e02, 2.25353053e02, 2.25353053e02]]))
    time = ImportGenVectLin(start=0, stop=1, num=1, endpoint=True)
    angle = ImportGenVectLin(start=0, stop=2 * pi, num=1024, endpoint=False)

    simu.input = InputCurrent(
        Is=Is,
        Ir=None,  # No winding on the rotor
        OP=OPdq(N0=N0),
        time=time,
        angle=angle,
        rot_dir=-1,
    )

    # Definition of the magnetic simulation (no symmetry)
    simu.mag = MagFEMM(
        type_BH_stator=2, type_BH_rotor=0, is_periodicity_a=True, is_sliding_band=True
    )
    simu.force = None
    simu.mech = None

    test_obj = Output(simu=simu)
    test_obj.simu.run()
    test_obj.post.legend_name = "Slotless lamination"

    file_path = join(tmp_path, "test_save_simu.json")
    logger.debug(file_path)

    assert isfile(file_path) == False
    test_obj.save(file_path)
    assert isfile(file_path)
    test_obj2 = load(file_path)
    assert test_obj == test_obj2


def test_save_load_slash(tmp_path):
    """Check that str with "/" can be save/load."""
    test_obj = XOutput()
    empty_all(test_obj)
    test_obj.xoutput_dict = {"x/y": DataKeeper(name="x/y")}

    file_path = join(tmp_path, "test_save_slash.json")
    logger.debug(file_path)

    assert not isfile(file_path)
    test_obj.save(file_path)
    assert isfile(file_path)
    test_obj2 = load(file_path)
    assert test_obj2 == test_obj
