"""Write the Attributes section of the class docstrings from the fields of the classes.

    uv run python tools/docs/write_attributes.py           # rewrite the outdated sections
    uv run python tools/docs/write_attributes.py --check   # list them, exit code 1 if any

A field is described once, by the docstring below it; its type, unit, default and limits are in its
annotation and ``Field``. The section of the class docstring (shown by the editors on a class, by
``help`` and by the documentation) is written from them by ``attributes_section`` (``_core/class_info.py``).
``tests/conventions/test_attributes_sections.py`` checks that every section is up to date.
"""

import argparse
import ast
import sys
from inspect import cleandoc, getsourcefile
from pathlib import Path

from pyleecan._core.class_info import ClassInfo, attributes_section

INDENT = "    "
"""Indentation of the docstring of a class of a module"""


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


def updated_doc(cls, doc):
    """Docstring of a class (``cleandoc`` form) with its Attributes section written from its fields."""
    lines = cleandoc(doc).splitlines()
    start, end = section_span(lines, "Attributes")
    if start is None:
        head, tail = lines, []
    else:
        head, tail = lines[:start], lines[end:]
    while head and not head[-1].strip():
        head.pop()
    section = attributes_section(cls)
    new = list(head)
    if section:
        new += ["", *section]
    if tail:
        new += ["", *tail]
    return "\n".join(new)


def render(doc, prefix):
    """Source of a docstring at the indentation of a class body."""
    lines = doc.splitlines()
    if len(lines) == 1:
        return f'{INDENT}{prefix}"""{lines[0]}"""\n'
    body = [f'{INDENT}{prefix}"""{lines[0]}\n']
    body += [(INDENT + line).rstrip() + "\n" for line in lines[1:]]
    body.append(f'{INDENT}"""\n')
    return "".join(body)


def outdated_docstrings():
    """{path: [(class name, first line, last line, new source)]} of the docstrings to rewrite."""
    by_file = {}
    for name, info in ClassInfo().get_dict().items():
        by_file.setdefault(getsourcefile(info["class"]), {})[name] = info["class"]
    edits = {}
    for path, classes in sorted(by_file.items()):
        source = Path(path).read_text(encoding="utf-8")
        lines = source.splitlines(keepends=True)
        for node in ast.parse(source).body:
            if not (isinstance(node, ast.ClassDef) and node.name in classes):
                continue
            cls = classes[node.name]
            first = node.body[0]
            is_doc = (
                isinstance(first, ast.Expr)
                and isinstance(first.value, ast.Constant)
                and isinstance(first.value.value, str)
            )
            doc = first.value.value if is_doc else node.name
            new = updated_doc(cls, doc)
            if is_doc and new == cleandoc(doc):
                continue
            if is_doc:
                start, end = first.lineno - 1, first.end_lineno
                old_source = "".join(lines[start:end]).lstrip()
                prefix = "r" if old_source[:1] in "rR" else ""
                if "\\" in "".join(lines[start:end]) and not prefix:
                    raise ValueError(
                        f"{path}: {node.name}: escape in the docstring, edit it by hand"
                    )
            else:  # No docstring: one before the first statement
                start = end = first.lineno - 1
                prefix = ""
            edits.setdefault(path, []).append(
                (node.name, start, end, render(new, prefix))
            )
    return edits


def write(edits):
    """Rewrite the docstrings in their modules."""
    for path, items in edits.items():
        lines = Path(path).read_text(encoding="utf-8").splitlines(keepends=True)
        for _, start, end, new in sorted(items, key=lambda item: item[1], reverse=True):
            lines[start:end] = [new]
        Path(path).write_text("".join(lines), encoding="utf-8")


def main(argv=None):
    """Command line: rewrite the outdated sections, or list them (``--check``)."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument(
        "--check", action="store_true", help="list the outdated sections only"
    )
    args = parser.parse_args(argv)
    edits = outdated_docstrings()
    names = sorted(name for items in edits.values() for name, *_ in items)
    if args.check:
        for name in names:
            print(name)
        return 1 if names else 0
    write(edits)
    print(f"{len(names)} docstrings rewritten")
    return 0


if __name__ == "__main__":
    sys.exit(main())
