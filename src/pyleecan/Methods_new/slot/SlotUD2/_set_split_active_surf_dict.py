from ....Classes_pydantic._import import import_class
from ....classes_common.check import check_var


def _set_split_active_surf_dict(self, value) -> None:
    """setter of split_active_surf_dict"""
    if type(value) is dict:
        for key, obj_list in value.items():
            if type(obj_list) is list:
                for ii, obj in enumerate(obj_list):
                    if isinstance(obj, dict) and "__class__" in obj:
                        class_obj = import_class(obj['__class__'], 'split_active_surf_dict')
                        value[key][ii] = class_obj(init_dict=obj)
    if value == -1:
        value = dict()
    check_var("split_active_surf_dict", value, "dict")
    self.split_active_surf_dict = value
