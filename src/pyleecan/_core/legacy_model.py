"""v1 serialization of the Pyleecan classes (``as_dict``, ``from_dict``).

Until the file format of v2 (Phase 2 Step 8); ``_set_None`` is used by the GUI until
Step 6.
"""

from pydantic import ValidationError

from pyleecan._core.field_values import is_complex_annotation
from pyleecan._core.incomplete import incomplete_allowed
from pyleecan._core.legacy_dump import legacy_field
from pyleecan._core.loading import loading
from pyleecan._core.pyleecan_model import PyleecanModel
from pyleecan._core.validation_errors import check_error


class LegacyModel(PyleecanModel):
    """Base of the classes with the v1 serialization."""

    @classmethod
    def from_dict(cls, data, *, base_path=None):
        """Build an object from its as_dict serialization.

        base_path: folder of the objects saved in separate files (folder mode).
        """
        try:
            with loading(base_path):
                return cls.model_validate(data)
        except ValidationError as error:
            raise check_error(cls, error) from error

    def as_dict(self, type_handle_ndarray=0, keep_function=False, **kwargs):
        """Serialize the object in the legacy dictionary format.

        type_handle_ndarray: 0 ndarray as list, 1 copy of the ndarray, 2 ndarray.
        Complex values are str, as the legacy setters stored them.
        """
        if type_handle_ndarray not in (0, 1, 2):
            raise ValueError(f"Unknown type_handle_ndarray: {type_handle_ndarray}")
        values = {}
        for name, info in type(self).model_fields.items():
            extra = (
                info.json_schema_extra
                if isinstance(info.json_schema_extra, dict)
                else {}
            )
            values[info.alias or name] = legacy_field(  # Legacy name of a renamed field
                getattr(self, name),
                is_complex_annotation(info.annotation),
                extra.get("as_dict"),
                type_handle_ndarray,
                keep_function,
                kwargs,
            )
        values["__class__"] = type(self).__name__
        return values

    def _set_None(self):
        """Set the fields to None, recursively clearing the nested objects."""
        with incomplete_allowed():
            for name in type(self).model_fields:
                value = getattr(self, name)
                if isinstance(value, PyleecanModel):
                    value._set_None()
                else:
                    setattr(self, name, None)
