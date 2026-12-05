"""Sections of the NumPy docstrings of the classes, read at run time.

The fields of a class are described in the Attributes section of its docstring: for each field,
a line with the name, the type, the default and the limits (written by
``tools/docs/write_attributes.py`` from the field: ``W0 : float, minimum 0``), then the description
written by hand on the next lines, ending with the unit in brackets when the field has one
(``Slot isthmus width [m]``; the editors show it when hovering the field). The field descriptions
are read from it
(``PyleecanModel``), so they are known without the source of the modules (executables). A class
of a user without this section: the docstrings below its fields, read from its source.
"""

import ast
import re
from inspect import cleandoc, getsource
from itertools import pairwise
from textwrap import dedent

DETAILS = re.compile(r"^(Unit|Default|Minimum|Maximum): ")
"""Start of a line of the unit, default and limits of a field, in the former format (not a description)"""

FIELD = re.compile(r"^(\w+) : ")
"""Line of the name and type of a field"""

UNIT = re.compile(r"(?:^|\s)\[([^\[\]]+)\]$")
"""Unit at the end of the description of a field: ``Slot isthmus width [m]``"""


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
    parts = {}
    name = None
    for line in lines[start + 2 : end]:
        field = FIELD.match(line)
        if field:
            name = field.group(1)
            parts[name] = []
        elif name is not None and line.strip() and not DETAILS.match(line.strip()):
            parts[name].append(line.strip())
    return {name: " ".join(text) for name, text in parts.items()}


def description_unit(description):
    """Unit of a field, at the end of its description in brackets (``Slot isthmus width [m]``).

    Parameters
    ----------
    description : str or None
        Description of the field

    Returns
    -------
    unit : str
        Unit of the field ("m", "m or rad" for a length or an angle chosen by a boolean field),
        "" when the field has none
    """
    match = UNIT.search((description or "").strip())
    return match.group(1) if match else ""


def description_text(description):
    """Description of a field without its unit (``Slot isthmus width``), for the GUI which shows the
    unit apart, in the unit chosen by the user.

    Parameters
    ----------
    description : str or None
        Description of the field

    Returns
    -------
    text : str
        Description without the unit in brackets at its end
    """
    text = (description or "").strip()
    match = UNIT.search(text)
    return text[: match.start()].rstrip() if match else text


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
    for node, next_node in pairwise(body):
        if (
            isinstance(node, ast.AnnAssign)
            and isinstance(node.target, ast.Name)
            and isinstance(next_node, ast.Expr)
            and isinstance(next_node.value, ast.Constant)
            and isinstance(next_node.value.value, str)
        ):
            descriptions[node.target.id] = " ".join(next_node.value.value.split())
    return descriptions
