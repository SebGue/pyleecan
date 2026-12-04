"""Sections of the NumPy docstrings of the classes, read at run time.

The Attributes section of a class docstring is written from the fields by
``tools/docs/write_attributes.py`` (``attributes_section`` of ``class_info``): for each field, a
line ``name : type``, the description on the next line, then a line with the unit, the
default and the limits. The field descriptions are read from it (``PyleecanModel``), so they
are known without the source of the modules (executables). A class of a user without this
section: the docstrings below its fields, read from its source.
"""

import ast
import re
from inspect import cleandoc, getsource
from textwrap import dedent

DETAILS = re.compile(r"^(Unit|Default|Minimum|Maximum): ")
"""Start of the line of the unit, default and limits of a field"""

FIELD = re.compile(r"^(\w+) : ")
"""Line of the name and type of a field"""


def section_span(lines, title):
    """(first line, line after the last one) of a NumPy section, (None, None) if absent.

    Parameters
    ----------
    lines : list[str]
        Lines of a docstring, without its indentation
    title : str
        Title of the section

    Returns
    -------
    start : int or None
        Index of the title line
    end : int or None
        Index of the title of the next section, or the number of lines
    """

    def is_header(index):
        return (
            index + 1 < len(lines)
            and bool(lines[index].strip())
            and not lines[index].startswith(" ")
            and len(lines[index + 1].strip()) >= 3
            and set(lines[index + 1].strip()) == {"-"}
        )

    for start in range(len(lines)):
        if lines[start].strip() == title and is_header(start):
            end = start + 2
            while end < len(lines) and not is_header(end):
                end += 1
            return start, end
    return None, None


def attribute_descriptions(doc):
    """{field name: description} of the Attributes section of a class docstring.

    Parameters
    ----------
    doc : str or None
        Docstring of the class

    Returns
    -------
    descriptions : dict[str, str]
        Description of each field of the section ("" when it has none)
    """
    if not doc:
        return {}
    lines = cleandoc(doc).splitlines()
    start, end = section_span(lines, "Attributes")
    if start is None:
        return {}
    descriptions = {}
    name = None
    for line in lines[start + 2 : end]:
        field = FIELD.match(line)
        if field:
            name = field.group(1)
            descriptions[name] = ""
        elif name is not None and line.strip() and not descriptions[name]:
            text = line.strip()
            if not DETAILS.match(text):
                descriptions[name] = text
    return descriptions


def source_attribute_docstrings(cls):
    """{field name: docstring below it} read from the source of a class (classes of the users).

    The classes of pyleecan have an Attributes section; a class of a user may only have the
    docstrings below its fields. Empty without the source.

    Parameters
    ----------
    cls : type
        Class

    Returns
    -------
    descriptions : dict[str, str]
        Docstring of each field followed by one
    """
    try:
        tree = ast.parse(dedent(getsource(cls)))
    except (OSError, TypeError, SyntaxError):  # No source (executable, exec...)
        return {}
    body = (
        tree.body[0].body
        if tree.body and isinstance(tree.body[0], ast.ClassDef)
        else []
    )
    descriptions = {}
    for node, next_node in zip(body, body[1:]):
        if (
            isinstance(node, ast.AnnAssign)
            and isinstance(node.target, ast.Name)
            and isinstance(next_node, ast.Expr)
            and isinstance(next_node.value, ast.Constant)
            and isinstance(next_node.value.value, str)
        ):
            descriptions[node.target.id] = " ".join(next_node.value.value.split())
    return descriptions
