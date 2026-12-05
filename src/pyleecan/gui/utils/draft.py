"""Draft of an object edited by a page: the only object of the GUI with empty fields."""

from pyleecan._core.errors import CheckError, CheckMaxError, CheckMinError
from pyleecan._core.incomplete import incomplete_object, required_fields, set_empty
from pyleecan._core.pyleecan_model import PyleecanModel


class Draft:
    """Copy of an object, whose fields can be empty until the user fills them.

    The copy is shallow: the objects in its fields (materials) are the ones of the
    original.
    """

    def __init__(self, obj, fields):
        """Copy the object.

        Parameters
        ----------
        obj : PyleecanModel
            Object to edit, which can be incomplete (unfinished machine)
        fields : iterable of str
            Fields the user fills; the other ones take their default value if they are
            empty and required
        """
        self.obj = obj.model_copy()
        self.needed = tuple(fields)
        """Fields to fill, optional or not (the page updates them)"""
        self.errors = {}
        """Message of each field whose last value was refused"""
        self.labels = {}
        """Name of the fields for the user, when it is not the one of the class"""
        self.is_edited = False
        others = required_fields(type(obj)).difference(self.needed)
        for name in missing_fields(obj, others):
            info = type(obj).model_fields[name]
            if not info.is_required():  # The ones without default value stay empty
                setattr(self.obj, name, info.get_default(call_default_factory=True))

    @property
    def error_message(self):
        """Message of the errors (None if there is none)."""
        return "\n".join(self.errors.values()) or None

    @property
    def missing(self):
        """Fields to fill, without the ones having an error."""
        names = missing_fields(self.obj, self.needed)
        return [name for name in names if name not in self.errors]

    def result(self):
        """Object to put in the machine."""
        return self.obj.model_copy()

    def set(self, name, value):
        """Set a field: None empties it, a value refused by the class too (``errors``)."""
        self.is_edited = True
        self.errors.pop(name, None)
        if value is None and name in required_fields(type(self.obj)):
            set_empty(self.obj, name)
            return
        try:
            setattr(self.obj, name, value)
        except CheckError as error:
            message = str(error)
            if isinstance(error, (CheckMinError, CheckMaxError)):
                # "W0 must be >= 0, -0.001 given": the user typed -1, in mm
                message = message.rpartition(", ")[0]
            self.set_error(name, message)

    def set_error(self, name, message):
        """Empty a field whose text is not a value of the field."""
        self.is_edited = True
        set_empty(self.obj, name)
        self.errors[name] = message.replace(name, self.labels.get(name, name))


def missing_fields(obj, names):
    """Names of the empty fields of an object."""
    return [name for name in names if getattr(obj, name) is None]


def missing_message(names):
    """Message for empty fields (None if there is none)."""
    return f"You must set {', '.join(names)} !" if names else None


def empty_object(cls, names):
    """New object with empty fields, the ones the user has to fill."""
    obj = incomplete_object(cls)
    for name in names:
        set_empty(obj, name)
    return obj


def empty_all(obj):
    """Empty every field of an object and of its objects (machine or material to fill)."""
    for name in type(obj).model_fields:
        value = getattr(obj, name)
        if isinstance(value, PyleecanModel):
            empty_all(value)
        elif name not in type(obj)._none_is_default:  # Else None is the default
            set_empty(obj, name)
    return obj


class DirectDraft(Draft):
    """Draft which is the object itself: a simulation or a copy of a material, used when
    it is valid only."""

    def __init__(self, obj, needed=(), links=()):
        """Edit the object.

        Parameters
        ----------
        obj : PyleecanModel
            Object to edit
        needed : iterable of str
            Fields to fill
        links : iterable of str
            Fields with the same value as the one which is set (isotropic material)
        """
        self.obj = obj
        self.needed = tuple(needed)
        self.links = tuple(links)
        self.errors = {}
        self.labels = {}
        self.is_edited = False

    def set(self, name, value):
        """Set a value of the draft and of its linked fields."""
        super().set(name, value)
        for link in self.links:
            setattr(self.obj, link, getattr(self.obj, name))
