"""Errors shared by the classes (public: ``pyleecan.errors``)."""


class AbstractClassError(Exception):
    """An abstract class is used: one of its daughters is needed"""


class AngleArc2Error(Exception):
    """The angle of an Arc2 is null or a full turn"""


class AnglePolarArcError(Exception):
    """The angle of a PolarArc is null"""


class AngleRotationArc1Error(Exception):
    """The angle to rotate an Arc1 is not a number"""


class AngleRotationArc2Error(Exception):
    """The angle to rotate an Arc2 is not a number"""


class AngleRotationArc3Error(Exception):
    """The angle to rotate an Arc3 is not a number"""


class AngleRotationCircleError(Exception):
    """The angle to rotate a Circle is not a number"""


class AngleRotationSegmentError(Exception):
    """The angle to rotate a Segment is not a number"""


class BHShapeError(Exception):
    """Raised when the BH curve has not the expected shape"""


class CheckDimError(Exception):
    """The dimensions of a field and of its axes do not match"""


class CheckError(Exception):
    """Base of the errors of a value refused by a field"""


class CheckMaxError(CheckError):
    """A value is higher than the maximum of its field"""


class CheckMinError(CheckError):
    """A value is lower than the minimum of its field"""


class CheckTypeError(CheckError):
    """A value has not the type of its field"""


class CircleBuildGeometryError(Exception):
    """Wrong parameter of the geometry of a circle"""


class ConvertionError(Exception):
    """A rule of the conversion of a machine fails"""


class DataKeeperError(Exception):
    """A DataKeeper is not complete"""


class DimError(Exception):
    """Raised when the dimension of the field does not match requested operation (3D vs 1D)"""


class ElmerResultsVTUError(Exception):
    """The file of the results of Elmer is not a VTU file"""


class ElmerSectionError(Exception):
    """Missing key of an Elmer section"""


class FEMMError(Exception):
    """Raised when FEMM is not possible to run"""


class FTError(Exception):
    """Raised when there is an error within the Fourier Transform methods (Data Object)"""


class AxisError(FTError):
    """Raised when the axis requested is not available (Data Object)"""


class FieldMissingError(ValueError):
    """A field needed by a method is None"""


class FileError(Exception):
    """Raised when the file does not exists"""


class FormatError(Exception):
    """The format of a file is not read"""


class GMSHInputError(Exception):
    """Wrong input of the GMSH interface"""


class GetOutError(Exception):
    """Raised when an output can't be returned"""


class InitUnKnowClassError(CheckError):
    """There is no class with this name"""


class InputError(Exception):
    """Raised when the input data are incomplete or incorrect"""


class KeyInputError(Exception):
    """Wrong key of a lamination"""


class LabelInputError(Exception):
    """There is no lamination with this label"""


class LoadMissingFileError(Exception):
    """The file to load does not exist"""


class LoadMissingFolderError(Exception):
    """The folder to load does not exist"""


class LoadSwitchError(Exception):
    """The type of the loaded object can not be found"""


class LoadWrongDictClassError(Exception):
    """The loaded data have no "__class__" key"""


class LoadWrongTypeError(Exception):
    """The loaded data have not the expected type"""


class MachineCheckError(Exception):
    """Base of the errors of the check of a machine"""


class LaminationCheckError(MachineCheckError):
    """Base of the errors of the check of a lamination"""


class LC_RadiusError(LaminationCheckError):
    """The internal radius is greater than the external one"""


class LC_VentYokeIn(LaminationCheckError):
    """The ventilation ducts cross the yoke internal radius"""


class LC_VentYokeOut(LaminationCheckError):
    """The ventilation ducts cross the yoke external radius"""


class LMC_SlotTooLong(LaminationCheckError):
    """The Slot is too long for the lamination (HYoke <0)"""


class LamSlotMultiAlphaError(LaminationCheckError):
    """The angles of a LamSlotMulti do not match its slots"""


class Lam_SlotCheckError(LaminationCheckError):
    """Base of the errors of the check of a lamination with slots"""


class LSC_SlotTooLong(Lam_SlotCheckError):
    """The Slot is too long for the lamination (HYoke <0)"""


class Lam_WindCheckError(LaminationCheckError):
    """Base of the errors of the check of a lamination with a winding"""


class CondCheckError(Lam_WindCheckError):
    """Base of the errors of the check of a conductor"""


class Cond12CheckError(CondCheckError):
    """Base of the errors of the check of a CondType12"""


class C12_WireDontFit(Cond12CheckError):
    """The wire is too big to fit in the conductor"""


class LWC_SlotTooLong(Lam_WindCheckError):
    """The Slot is too long for the lamination (HYoke <0)"""


class M1C_RingTooLarge(MachineCheckError):
    """The Ring is larger than the stator internal radius"""


class M1C_SquirrelCagePError(MachineCheckError):
    """

    Parameters
    ----------

    Returns
    -------

    Raises
    ------
    winding
        have a different p value as the rotor one

    """


class M1C_WrongRotor(MachineCheckError):
    """The Rotor of a MachineSCIM must be a LamSquirrelCage"""


class M1C_WrongStator(MachineCheckError):
    """

    Parameters
    ----------

    Returns
    -------

    Raises
    ------
    with
        Winding

    """


class M2C_MagnetTooLarge(MachineCheckError):
    """The airgap is too small for the magnet"""


class M2C_PError(MachineCheckError):
    """

    Parameters
    ----------

    Returns
    -------

    Raises
    ------
    values


    """


class M2C_WrongRotor(MachineCheckError):
    """

    Parameters
    ----------

    Returns
    -------

    Raises
    ------
    Magnet


    """


class M2C_WrongStator(MachineCheckError):
    """

    Parameters
    ----------

    Returns
    -------

    Raises
    ------
    with
        Winding

    """


class M3C_PError(MachineCheckError):
    """

    Parameters
    ----------

    Returns
    -------

    Raises
    ------
    values


    """


class M3C_WrongRotor(MachineCheckError):
    """

    Parameters
    ----------

    Returns
    -------

    Raises
    ------
    with
        Magnet

    """


class M3C_WrongStator(MachineCheckError):
    """

    Parameters
    ----------

    Returns
    -------

    Raises
    ------
    with
        Winding

    """


class M4C_PError(MachineCheckError):
    """

    Parameters
    ----------

    Returns
    -------

    Raises
    ------
    different
        p value

    """


class M4C_WrongRotor(MachineCheckError):
    """

    Parameters
    ----------

    Returns
    -------

    Raises
    ------
    with
        Winding

    """


class M4C_WrongStator(MachineCheckError):
    """

    Parameters
    ----------

    Returns
    -------

    Raises
    ------
    with
        Winding

    """


class MC_AbstractError(MachineCheckError):
    """Machine is an abstract class"""


class MC_BothExternal(MachineCheckError):
    """The rotor and the stator are both external"""


class MC_BothInternal(MachineCheckError):
    """The rotor and the stator are both internal"""


class MC_MecAirgapError(MachineCheckError):
    """The Stator and the rotor don't fit because of magnet or short circuit ring"""


class MC_RotorDontFit(MachineCheckError):
    """

    Parameters
    ----------

    Returns
    -------

    Raises
    ------
    stator


    """


class MC_RotorIsStator(MachineCheckError):
    """The rotor is defined as a stator"""


class MC_ShaftTooBig(MachineCheckError):
    """

    Parameters
    ----------

    Returns
    -------

    Raises
    ------
    rotor


    """


class MC_ShaftTooSmall(MachineCheckError):
    """

    Parameters
    ----------

    Returns
    -------

    Raises
    ------
    rotor


    """


class MC_StatorDontFit(MachineCheckError):
    """

    Parameters
    ----------

    Returns
    -------

    Raises
    ------
    rotor


    """


class MC_StatorNotStator(MachineCheckError):
    """The stator is defined as a rotor"""


class MSy_PError(MachineCheckError):
    """

    Parameters
    ----------

    Returns
    -------

    Raises
    ------
    values


    """


class MSy_WrongRotor(MachineCheckError):
    """

    Parameters
    ----------

    Returns
    -------

    Raises
    ------
    with
        Magnet

    """


class MSy_WrongStator(MachineCheckError):
    """

    Parameters
    ----------

    Returns
    -------

    Raises
    ------
    with
        Winding

    """


class MagnetIndexError(Exception):
    """Raise when trying to access a non existing magnet"""


class NbPointArc1DError(Exception):
    """The number of points to discretize an Arc1 is not a positive integer"""


class NbPointArc2DError(Exception):
    """The number of points to discretize an Arc2 is not a positive integer"""


class NbPointArc3DError(Exception):
    """The number of points to discretize an Arc3 is not a positive integer"""


class NbPointPolarArcError(Exception):
    """The number of points to discretize a PolarArc is not a positive integer"""


class NbPointSegmentDError(Exception):
    """The number of points to discretize a Segment is not a positive integer"""


class NormError(FTError):
    """Raised when the normalization cannot be applied (Data Object)"""


class NotADictError(CheckError):
    """A dict is expected"""


class NotImplementedYetError(Exception):
    """NotImplementedYetError"""


class NotPlotableError(Exception):
    """The conductor can not be plotted (Nwppc > 4)"""


class NotchError(Exception):
    """Raised when notch are coliding"""


class OPMatrixException(Exception):
    """Raise when OP_matrix was wrongly defined"""


class OptimizationAttributeError(Exception):
    """Class to Raise an error"""

    def __init__(self, message) -> None:
        self.message = message


class ParamExplorerError(Exception):
    """A ParamExplorer is not complete"""


class ParentMissingError(Exception):
    """ParentMissingError"""


class PathImportError(Exception):
    """Raised when the path could not be imported"""


class PlotError(Exception):
    """Unknown type of plot"""


class PointArc1Error(Exception):
    """The begin and end points of an Arc1 are the same"""


class PointArc2Error(Exception):
    """The begin point of an Arc2 is its center"""


class PointArc3Error(Exception):
    """The begin and end points of an Arc3 are the same"""


class PointSegmentError(Exception):
    """The begin and end points of a Segment are the same"""


class PointTranslateArc1Error(Exception):
    """The vector to translate an Arc1 is not a number"""


class PointTranslateArc2Error(Exception):
    """The vector to translate an Arc2 is not a number"""


class PointTranslateArc3Error(Exception):
    """The vector to translate an Arc3 is not a number"""


class PointTranslateCircleError(Exception):
    """The vector to translate a Circle is not a number"""


class PointTranslateSegmentError(Exception):
    """The vector to translate a Segment is not a number"""


class PolarArcBuildGeometryError(Exception):
    """Wrong parameter of the geometry of a polar arc"""


class PyleecanImportError(Exception):
    """Raised when the data import or generation is not possible"""


class GenSinDimError(PyleecanImportError):
    """Raised when the ImportGenVectSin of the sin_list has different size (N)"""


class GenSinEmptyError(PyleecanImportError):
    """Raised when the sin_list is empty"""


class GenSinTransposeError(PyleecanImportError):
    """Raised when the ImportGenVectSin of the sin_list has different is_transpose"""


class InitSinMatDimError(PyleecanImportError):
    """Raised when the init_vector is called with wrong arguments"""


class MatFileError(PyleecanImportError):
    """Raised when the file_path is wrong or the variable is missing"""


class RadiusArc1Error(Exception):
    """The radius of an Arc1 is null"""


class RadiusCircleError(Exception):
    """The radius of a Circle is negative"""


class RetroCompatibilityError(Exception):
    """A file of an older version can not be converted"""


class SRM_WrongRotor(MachineCheckError):
    """The Rotor of a MachineSRM must be a LamSlot"""


class SRM_WrongStator(MachineCheckError):
    """The Stator of a MachineSRM must be a LamSlotWind"""


class Slot26_H1(Exception):
    """SlotW26: R2 has no solution, H1 is not consistent with the other dimensions"""


class SlotCheckError(LaminationCheckError):
    """Base of the errors of the check of a slot or of a hole"""


class H54_R1CheckError(SlotCheckError):
    """HoleM54: you must have H0 < R1"""


class H54_W0CheckError(SlotCheckError):
    """HoleM54: you must have W0 < 2*pi/Zh"""


class S10_H1rCheckError(SlotCheckError):
    """SlotW10: with H1 in radian, you must have H1 < pi/2"""


class S10_W01CheckError(SlotCheckError):
    """SlotW10: you must have W0 <= W1"""


class S10_W02CheckError(SlotCheckError):
    """SlotW10: you must have W0 <= W2"""


class S11_2_H1rCheckError(SlotCheckError):
    """SlotW112: with H1 in radian, you must have H1 < pi/2"""


class S11_2_R1CheckError(SlotCheckError):
    """SlotW112: you must have R1 > 0"""


class S11_2_RHCheckError(SlotCheckError):
    """SlotW112: you must have R1 <= H2"""


class S11_2_RWCheckError(SlotCheckError):
    """SlotW112: you must have 2*R1 <= W2"""


class S11_2_W01CheckError(SlotCheckError):
    """SlotW112: you must have W0 <= W1"""


class S11_H1rCheckError(SlotCheckError):
    """SlotW11: with H1 in radian, you must have H1 < pi/2"""


class S11_R1CheckError(SlotCheckError):
    """SlotW11: you must have R1 > 0"""


class S11_RHCheckError(SlotCheckError):
    """SlotW11: you must have R1 <= H2"""


class S11_RWCheckError(SlotCheckError):
    """SlotW11: you must have 2*R1 <= W2"""


class S11_W01CheckError(SlotCheckError):
    """SlotW11: you must have W0 <= W1"""


class S12_R20CheckError(SlotCheckError):
    """SlotW12: you must have R2 > 0"""


class S12_RboCheckError(SlotCheckError):
    """SlotW12: you must have R2 < Rbo"""


class S13_H1rCheckError(SlotCheckError):
    """SlotW13: with H1 in radian, you must have H1 < pi/2"""


class S13_W01CheckError(SlotCheckError):
    """SlotW13: you must have W0 <= W1"""


class S13_W12CheckError(SlotCheckError):
    """SlotW13: you must have W2 <= W1"""


class S14_Rbo0CheckError(SlotCheckError):
    """SlotW14: you must have W0/2 < Rbo"""


class S14_Rbo1CheckError(SlotCheckError):
    """SlotW14: W3 is too high comparing to the lamination bore radius (Rbo)"""


class S15InnerError(SlotCheckError):
    """SlotW15 can not be used on an inner lamination"""


class S16AlphaT(SlotCheckError):
    """SlotW16: Tooth is larger than the slot pitch angle: reduce W3, H2 or Zs"""


class S16OutterError(SlotCheckError):
    """SlotW16 can not be used on an outer lamination"""


class S16_W01CheckError(SlotCheckError):
    """SlotM16: you must have W0 < W1"""


class S19_W1CheckError(SlotCheckError):
    """Slot19: W1 must be larger than zero"""


class S21_H1rCheckError(SlotCheckError):
    """SlotW21: with H1 in radian, you must have H1 < pi/2"""


class S21_W01CheckError(SlotCheckError):
    """SlotW21: you must have W0 <= W1"""


class S22_A02CheckError(SlotCheckError):
    """SlotW22: you must have W0 <= W2"""


class S22_SpCheckError(SlotCheckError):
    """SlotW22: you must have W2 < 2*pi/Zs"""


class S23_H1rCheckError(SlotCheckError):
    """SlotW23: with H1 in radian, you must have H1 < pi/2"""


class S23_W01CheckError(SlotCheckError):
    """SlotW23: you must have W0 <= W1"""


class S24_HWCheckError(SlotCheckError):
    """SlotW24: the teeth are too wide, reduce Zs, H2 or W3"""


class S24_W3CheckError(SlotCheckError):
    """SlotW24: the teeth are too wide, reduce Zs or W3"""


class S25_HWCheckError(SlotCheckError):
    """SlotW25: the teeth are too wide, reduce Zs, H2 or W3"""


class S25_W4CheckError(SlotCheckError):
    """SlotW25: you must have H1 > 0 and H2 > 0 (SlotW24 otherwise)"""


class S26_WCheckError(SlotCheckError):
    """SlotW26: you must have W0 < 2*R1"""


class S27_W01CheckError(SlotCheckError):
    """SlotW27: you must have W0 <= W1"""


class S27_W03CheckError(SlotCheckError):
    """SlotW27: you must have W0 <= W3"""


class S27_W12CheckError(SlotCheckError):
    """SlotW27: you must have W1 <= W2"""


class S28_R1R1CheckError(SlotCheckError):
    """SlotW28: R1 is too high comparing to the lamination bore radius (Rbo)"""


class S28_R1W3CheckError(SlotCheckError):
    """SlotW28: W3 is too high comparing to the lamination bore radius (Rbo)"""


class S28_RboW0CheckError(SlotCheckError):
    """SlotW28: you must have W0/2 < Rbo"""


class S28_ZsCheckError(SlotCheckError):
    """SlotW28: there are too many slots to match W3 and R1"""


class S29_H2CheckError(SlotCheckError):
    """SlotW29: you must have H2 > 0"""


class S29_W01CheckError(SlotCheckError):
    """SlotW29: you must have W0 <= W1"""


class S30_R1Error(SlotCheckError):
    """SlotW30: R1 is too high"""


class S30_R2Error(SlotCheckError):
    """SlotW30: R2 is too high"""


class S30_W0Error(SlotCheckError):
    """SlotW30: W0 is null or too high"""


class S30_W3Error(SlotCheckError):
    """SlotW30: W3 is too high"""


class S50_H01CheckError(SlotCheckError):
    """HoleM50: you must have H1 < H0"""


class S50_H23CheckError(SlotCheckError):
    """HoleM50: you must have H2 < H3"""


class S50_NoneError(SlotCheckError):
    """Raised when a propery of HoleM50 is None"""


class S50_SpCheckError(SlotCheckError):
    """HoleM50: slot pitch too small for the slot, reduce Zh, W3 or W0"""


class S50_W01CheckError(SlotCheckError):
    """HoleM50: you must have W1 < W0"""


class S50_W3CheckError(SlotCheckError):
    """HoleM50: the points collide, W3 is too small"""


class S50_W5CheckError(SlotCheckError):
    """HoleM50: you must have W5 >=0"""


class S51_AlphaCheckError(SlotCheckError):
    """HoleM51: you must have alpha < pi/2"""


class S51_NoneError(SlotCheckError):
    """Raised when a propery of HoleM51 is None"""


class S51_RHCheckError(SlotCheckError):
    """HoleM51: you must have H0+H2 < Rext"""


class S51_WCheckError(SlotCheckError):
    """HoleM51: you must have W2+W3 < W0"""


class S52R_H12CheckError(SlotCheckError):
    """HoleM52R: you must have H2 < H1"""


class S52R_NoneError(SlotCheckError):
    """Raised when a propery of HoleM52R is None"""


class S52R_R0CheckError(SlotCheckError):
    """HoleM52R: you must have R0 < H1"""


class S52R_widthCheckError(SlotCheckError):
    """HoleM52R: the hole is too wide for the lamination (reduce W1, H0 or W0)"""


class S52_H12CheckError(SlotCheckError):
    """HoleM52: you must have H2 < H1"""


class S52_NoneError(SlotCheckError):
    """Raised when a propery of HoleM52 is None"""


class S52_W1CheckError(SlotCheckError):
    """HoleM52: W1 is <=0, you must reduce W0 or W3"""


class S52_alphaCheckError(SlotCheckError):
    """HoleM52: the teeth are too wide for the lamination (reduce W3 or H0)"""


class S53_NoneError(SlotCheckError):
    """Raised when a propery of HoleM53 is None"""


class S53_Rext0CheckError(SlotCheckError):
    """HoleM53: you must have H0 < Rext"""


class S53_Rext1CheckError(SlotCheckError):
    """HoleM53: you must have H1 < Rext"""


class S53_W4CheckError(SlotCheckError):
    """HoleM53: you must have W4 < pi/2"""


class S53_W5CheckError(SlotCheckError):
    """HoleM53: you must have W5 >= 0 and H3 < H2"""


class S54_NoneError(SlotCheckError):
    """Raised when a propery of HoleM54 is None"""


class S57_NoneError(SlotCheckError):
    """Raised when a propery of HoleM57 is None"""


class S58_NoneError(SlotCheckError):
    """Raised when a propery of HoleM58 is None"""


class S58_WCheckError(SlotCheckError):
    """HoleM58: you must have W1+W2 <= W0"""


class S60_InnerCheckError(SlotCheckError):
    """SlotW60: slot 60 is for inner lamination only"""


class S60_NoneError(SlotCheckError):
    """Raised when a propery of HoleM58 is None"""


class S60_RCheckError(SlotCheckError):
    """SlotW60: you must have R1 <= Rbo"""


class S60_W21CheckError(SlotCheckError):
    """SlotW60: you must have W2 < W1"""


class S60_WCheckError(SlotCheckError):
    """HoleM60: you must have (W1 + H0) <= W2"""


class S60_WindError(SlotCheckError):
    """

    Parameters
    ----------

    Returns
    -------

    Raises
    ------
    winding


    """


class S60_WindHError(SlotCheckError):
    """SlotW60: you must have W3+W4 < H2"""


class S60_WindWError(SlotCheckError):
    """SlotW60: you must have W3 < (W1-W2)/2"""


class S61_InnerCheckError(SlotCheckError):
    """SlotW61: slot 61 is for inner lamination only"""


class S61_NoneError(SlotCheckError):
    """Raised when a propery of HoleM58 is None"""


class S61_W21CheckError(SlotCheckError):
    """SlotW61: you must have W2 < W1"""


class S61_WCheckError(SlotCheckError):
    """HoleM61: you must have H1 < H0 and H2 < H0"""


class S61_WindError(SlotCheckError):
    """

    Parameters
    ----------

    Returns
    -------

    Raises
    ------
    winding


    """


class S61_WindHError(SlotCheckError):
    """SlotW61: you must have W3+W4 < H2"""


class S61_WindWError(SlotCheckError):
    """SlotW61: you must have W3 < (W1-W2)/2"""


class S62_H1Error(SlotCheckError):
    """SlotW62: you must have H1 > 0"""


class S62_H2Error(SlotCheckError):
    """SlotW62: you must have H2 > 0"""


class S62_InnerCheckError(SlotCheckError):
    """SlotW62: slot 62 is for inner lamination only"""


class S62_NoneError(SlotCheckError):
    """Raised when a propery of HoleM62 is None"""


class S62_W0Error(SlotCheckError):
    """SlotW62: you must have W0 > 0"""


class S62_W1Error(SlotCheckError):
    """SlotW62: you must have W1 > 0"""


class S62_W2Error(SlotCheckError):
    """SlotW62: you must have W2 > 0"""


class S62_WindError(SlotCheckError):
    """SlotW62: slot 62 can use only for winding with Nrad=1 and Ntan=2"""


class S62_WindHError(SlotCheckError):
    """SlotW62: you must have H3+H2 < H0"""


class S63_H0CheckError(SlotCheckError):
    """SlotW63: you must have H0 > 0"""


class S63_InnerCheckError(SlotCheckError):
    """SlotW63: slot 63 is for inner lamination only"""


class S63_NoneError(SlotCheckError):
    """Raised when a propery of HoleM63 is None"""


class S63_W0CheckError(SlotCheckError):
    """SlotW63: you must have 0 < W0 < W1"""


class S63_WindError(SlotCheckError):
    """

    Parameters
    ----------

    Returns
    -------

    Raises
    ------
    winding


    """


class SLSRPMOutterError(SlotCheckError):
    """SlotWLSRPM can not be used on an inner lamination"""


class SLSRPM_NoneError(SlotCheckError):
    """Raised when a propery of HoleM52 is None"""


class Slot53InterError(SlotCheckError):
    """HoleM53: the points of the hole can not be found"""


class SquirrelCageCheckError(Lam_WindCheckError):
    """Error of the check of a squirrel cage"""


class SCC_NotARotor(SquirrelCageCheckError):
    """A LamSquirrelCage Lamination can't be a stator"""


class SCC_WrongCond(SquirrelCageCheckError):
    """A LamSquirrelCage's conductor must be a type 2_1 or 2_2"""


class SurfaceError(Exception):
    """Wrong surface"""


class TrapezeBuildGeometryError(Exception):
    """raised when the parameter have not good type"""


class TrapezeError(Exception):
    """Wrong dimension of a Trapeze"""


class UnitError(FTError):
    """Raised when the unit requested is not available or does not match the existing one (Data Object)"""


class UnknowInitDictKeyError(CheckError):
    """Unknown field in the data of an object"""


class VarOptiConstraintError(Exception):
    """A constraint of the optimization is not complete"""


class VarOptiDataKeeperError(Exception):
    """A DataKeeper of the optimization is not complete"""


class VarOptiDesignVarError(Exception):
    """A design variable of the optimization is not complete"""


class VarOptiError(Exception):
    """The optimization is not complete"""


class VarOptiObjectiveError(Exception):
    """An objective of the optimization is not complete"""


class VarOptiSolverError(Exception):
    """The optimization has no solver, or a wrong one"""


class VarSimuError(Exception):
    """A multi-simulation is not complete"""


class VentilationCircInstanceError(Exception):
    """Wrong type of a dimension of a VentilationCirc"""


class VentilationPolarInstanceError(Exception):
    """Wrong type of a dimension of a VentilationPolar"""


class VentilationTrapInstanceError(Exception):
    """Raised when a Ventilation Trap parameter is not int or float"""


class WindingError(Exception):
    """The winding can not be computed"""


class WindingDefMsError(WindingError):
    """Wrong winding: Zs/2/p/qs must be an integer"""


class WindingT10DefQsError(WindingError):
    """Wrong winding: qs must be equal to Zs"""


class WindingT1DefMsError(WindingError):
    """

    Parameters
    ----------

    Returns
    -------

    Raises
    ------
    must
        be 0

    """


class WindingT2DefNtError(WindingError):
    """

    Parameters
    ----------

    Returns
    -------

    Raises
    ------
    must
        be 0

    """


class WindingT5DefMsError(WindingError):
    """

    Parameters
    ----------

    Returns
    -------

    Raises
    ------
    must
        be 0

    """


class XOutputError(Exception):
    """Unknown symbol in a XOutput"""


class XlsFileError(PyleecanImportError):
    """Raised when the file_path is wrong"""
