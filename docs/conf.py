"""Configuration of the documentation (Sphinx).

uv run --group docs sphinx-build docs docs/_build/html

The API pages are generated from the docstrings (``autosummary``, ``docs/_build`` and
``docs/api``, not versioned); the pages written by hand are in Markdown (MyST).
"""

import pyleecan
from pyleecan._core.class_info import attributes_section

project = "pyleecan"
"""Name of the project"""
author = "Pyleecan Developers"
"""Authors"""
copyright = "2018-2026, Pyleecan Developers"  # noqa: A001 (name read by Sphinx)
"""Copyright line of the pages"""
release = pyleecan.__version__
"""Version shown"""

extensions = [
    "sphinx.ext.autodoc",
    "sphinx.ext.autosummary",
    "sphinx.ext.napoleon",
    "sphinx.ext.mathjax",
    "sphinx.ext.viewcode",
    "myst_parser",
]
"""Extensions: API from the docstrings, numpy docstrings, Markdown pages"""
source_suffix = {".rst": "restructuredtext", ".md": "markdown"}
"""Kinds of pages"""
exclude_patterns = ["_build", "v2"]
"""Not pages of the site: the plan of v2 (docs/v2)"""
templates_path = ["_templates"]
"""Templates of the generated API pages"""

autosummary_generate = True
"""API pages written at each build"""
autosummary_imported_members = False
"""A class is documented in its module only"""
autodoc_default_options = {"members": True, "show-inheritance": True}
"""Every documented member of a class or module"""
autodoc_member_order = "bysource"
"""Fields in the order of the class"""
autodoc_typehints = "description"
"""Types in the descriptions, not in the long signatures of the models"""
autodoc_typehints_description_target = "documented"
"""Types of the parameters described only (not the ones of the constructors of the models)"""
napoleon_google_docstring = False
"""Docstrings in numpy style only"""
napoleon_use_rtype = False
"""Return types inline"""
napoleon_use_ivar = True
"""Attributes section of a class: a list (the fields have their own entries, from their docstrings)"""
napoleon_preprocess_types = True
"""Types of the docstrings as links"""
napoleon_type_aliases = {"function": "callable"}
"""Types which are not a class of pyleecan (``function``: not the fields named so)"""

suppress_warnings = ["myst.xref_missing"]
"""Links of the Markdown files included (CHANGELOG.md) to files of the repository which are not pages"""

myst_enable_extensions = ["colon_fence", "dollarmath"]
"""Markdown: ::: blocks, $math$"""
myst_heading_anchors = 3
"""Links to the headings of the Markdown pages"""

html_theme = "pydata_sphinx_theme"
"""Theme of the site"""
html_title = f"pyleecan {release}"
"""Title of the pages"""
html_logo = "../src/pyleecan/gui/resources/images/icon/pyleecan_64.png"
"""Logo of the header"""
html_theme_options = {
    "github_url": "https://github.com/Eomys/pyleecan",
    "navigation_depth": 2,
    "show_toc_level": 2,
}
"""Link to the repository, depth of the menus"""


def remember_class(app, what, name, obj, options, lines):
    """Class being documented: its members come next (``skip_field``)"""
    if what == "class":
        app.env.temp_data["pyleecan_class"] = obj


def add_attributes(app, what, name, obj, options, lines):
    """Attributes section of a model built from its fields (description, type, unit, default, limits)

    Replaces the section written in the class docstring, if any; runs before napoleon.
    """
    if what != "class" or not isinstance(getattr(obj, "model_fields", None), dict):
        return
    section = attributes_section(obj)
    if not section:
        return
    start, end = _section_span(lines, "Attributes")
    if start is None:
        start = end = len(lines)
        section = ["", *section]
    lines[start:end] = [*section, ""] if end < len(lines) else section


def _section_span(lines, title):
    """(first line, line after the last one) of a NumPy section, (None, None) if absent"""

    def is_header(index):
        return (
            index + 1 < len(lines)
            and lines[index].strip()
            and not lines[index].startswith(" ")
            and set(lines[index + 1].strip()) == {"-"}
        )

    for start in range(len(lines)):
        if lines[start].strip() == title and is_header(start):
            end = start + 2
            while end < len(lines) and not is_header(end):
                end += 1
            return start, end
    return None, None


def skip_field(app, what, name, obj, skip, options):
    """Fields of a model: in its Attributes section (``add_attributes``)"""
    cls = app.env.temp_data.get("pyleecan_class")
    if what == "class" and (
        name == "model_config" or name in getattr(cls, "model_fields", ())
    ):
        return True
    return None


def setup(app):
    """Hooks of autodoc"""
    app.connect("autodoc-process-docstring", remember_class)
    app.connect(
        "autodoc-process-docstring", add_attributes, priority=400
    )  # Before napoleon (500)
    app.connect("autodoc-skip-member", skip_field)
