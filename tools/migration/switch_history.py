"""History of the switch to the v2 layout (Phase 2 Step 4).

Writes the commits of the switch on a new branch, from the last commit, with git
plumbing: the working tree, the index and the current branch are not touched.

    uv run python tools/migration/switch_history.py <branch> [--check]

Git finds the renames commit by commit: renames and content changes are separate.

- Legacy side: branch k renames the k-th legacy file of every v2 file (methods of a
  class, functions gathered in a module; only k=0 for the files kept one to one), then a
  commit changes the white space only (indentation of the methods, line endings); these
  branches are merged two by two, with the files of each module put together.
- Migration side: the files of the branch renamed, then a marker line in the files with a
  legacy counterpart (a parent identical to the result takes the whole blame).
- Merge of both sides with the final tree (``switch_tree.py``), the white space commits
  being listed in ``.git-blame-ignore-revs``.
- Merge of all this into the branch (``git bisect --first-parent`` skips the commits
  of the sides, which do not import). Never squash it.

``--check`` prints the part of the lines that git blame gives to the legacy commits, to
the commits of the migration and to the switch.
"""

import argparse
import os
import random
import re
import tempfile
from collections import defaultdict
from pathlib import Path

from switch_tree import ROOT, git, list_tree, read_blobs, rows, write_tree

IGNORE_REVS = ".git-blame-ignore-revs"
MARKER = {".py": "# v2\n", ".ui": "<!-- v2 -->\n"}
GROUP = 2
"""Number of branches merged together"""
TRAILER = os.environ.get("SWITCH_TRAILER", "")


class History:
    """Commits built from {path: blob} trees, in the object database of a repository."""

    def __init__(self, cwd=ROOT):
        self.cwd = cwd
        self.base = git("rev-parse", "HEAD", cwd=cwd).decode().strip()
        self.tree = list_tree(self.base, cwd)
        self.content = read_blobs(self.tree.values(), cwd)
        self.index = Path(tempfile.mkdtemp()) / "index"
        self.env = dict(os.environ, GIT_INDEX_FILE=str(self.index))

    def git(self, *args, data=None):
        return git(*args, data=data, cwd=self.cwd, env=self.env)

    def blob(self, content):
        blob = self.git("hash-object", "-w", "--stdin", data=content).decode().strip()
        self.content[blob] = content
        return blob

    def blobs(self, paths):
        """Blobs of files of the disk, as they are."""
        data = "\n".join(str(path) for path in paths).encode() + b"\n"
        out = self.git("hash-object", "-w", "--no-filters", "--stdin-paths", data=data)
        return out.decode().split()

    def commit(self, tree, parents, message):
        self.git("read-tree", "--empty")
        entries = "".join(f"100644 {blob}\t{path}\0" for path, blob in tree.items())
        self.git("update-index", "-z", "--index-info", data=entries.encode("utf-8"))
        written = self.git("write-tree").decode().strip()
        args = [arg for parent in parents for arg in ("-p", parent)]
        message = f"{message}\n\n{TRAILER}".strip()
        return self.git("commit-tree", written, *args, "-m", message).decode().strip()


def legacy_sources(table, final):
    """{final path: [(legacy path, indented)]}, in the order of the final file."""
    found = defaultdict(list)
    for row in table:
        target = row["final"]
        if not target or not row["legacy"] or row["action"] in ("replace", "delete"):
            continue
        if target not in final:
            continue
        text = None
        for number, legacy in enumerate(row["legacy"].split(" + ")):
            if legacy == target:
                continue  # Same path: no rename
            position, indented = (0, number), row["action"] == "inline"
            if row["action"] in ("inline", "merge"):
                text = text or final[target].decode("utf-8")
                name = Path(legacy).stem
                if row["action"] == "inline" and row["current"]:
                    name = Path(row["current"]).stem
                pattern = rf"^( *)(?:def|class) {re.escape(name)}\b"
                match = re.search(pattern, text, re.M)
                position = (match.start() if match else len(text), number)
                indented = indented or bool(match and match.group(1))
            found[target].append((position, legacy, indented))
    return {
        target: [(legacy, indented) for _, legacy, indented in sorted(sources)]
        for target, sources in found.items()
    }


def white_space(content, indented):
    """Content with the line endings and the indentation of the final file."""
    content = content.replace(b"\r\n", b"\n")
    if not indented:
        return content
    return b"".join(
        b"    " + line if line.strip() else line for line in content.splitlines(True)
    )


def legacy_side(history, sources):
    """Octopus merge of the renamed legacy files, white space commits."""
    tree, base = history.tree, history.base
    in_the_way = [path for path in sources if path in tree]
    if in_the_way:
        tree = {path: blob for path, blob in tree.items() if path not in in_the_way}
        message = "v2 layout: files existing under their v2 name set aside"
        base = history.commit(tree, [base], message)
    branches, ignored = [], []
    count = max(map(len, sources.values()))
    for rank in range(count):
        renamed, edits = dict(tree), {}
        for target, files in sources.items():
            if rank < len(files):
                legacy, indented = files[rank]
                blob = tree[legacy]  # A legacy file can go to several files
                renamed.pop(legacy, None)
                renamed[target] = blob
                content = history.content[blob]
                if legacy.endswith(tuple(MARKER)):
                    edited = white_space(content, indented)
                    if edited != content:
                        edits[target] = history.blob(edited)
        message = f"v2 layout: legacy files renamed ({rank + 1}/{count})"
        commit = history.commit(renamed, [base], message)
        if edits:
            message = f"v2 layout: white space ({rank + 1}/{count})"
            commit = history.commit({**renamed, **edits}, [commit], message)
            ignored.append(commit)
        branches.append(commit)
    # Files put together by small groups: compared to a whole class, the lines of one
    # method are not all found by the default diff of git blame
    nodes = [(rank, rank + 1, commit) for rank, commit in enumerate(branches)]
    while len(nodes) > 1:
        groups = [nodes[n : n + GROUP] for n in range(0, len(nodes), GROUP)]
        nodes = []
        for group in groups:
            start, stop = group[0][0], group[-1][1]
            commit = group[0][2]
            if len(group) > 1:
                merged = put_together(history, tree, sources, start, stop)
                message = "v2 layout: legacy files put together"
                parents = [parent for _, _, parent in group]
                commit = history.commit(merged, parents, message)
            nodes.append((start, stop, commit))
    return nodes[0][2], ignored


def put_together(history, tree, sources, start, stop):
    """Tree with the files of the ranks [start, stop[ of every module put together."""
    merged = dict(tree)
    for target, files in sources.items():
        parts = []
        for legacy, indented in files[start:stop]:
            content = history.content[tree[legacy]]
            merged.pop(legacy, None)
            if legacy.endswith(tuple(MARKER)):
                content = white_space(content, indented)
            parts.append(content)
        if parts:
            merged[target] = history.blob(b"".join(parts))
    return merged


def migration_side(history, table, sources):
    """Files of the branch renamed, then marked."""
    tree = dict(history.tree)
    moved = [
        (row["current"], row["final"])
        for row in table
        if row["final"]
        and row["current"]
        and row["current"] != row["final"]
        and row["action"] in ("rename", "replace", "new", "merge")
    ]
    blobs = {final: tree.pop(current) for current, final in moved}
    tree.update(blobs)
    commit = history.commit(
        tree, [history.base], "v2 layout: files of the branch renamed"
    )
    same_path = [
        (row["final"], row["final"])  # Vendored code
        for row in table
        if row["action"] == "keep" and row["final"] in sources and row["final"] in tree
    ]
    for current, final in moved + same_path:
        suffix = Path(final).suffix
        if (
            final in sources
            and suffix in MARKER
            and (current, False) not in sources[final]
        ):
            content = history.content[tree[final]].replace(b"\r\n", b"\n")
            marker = MARKER[suffix].encode()
            if suffix == ".ui":  # After the XML declaration
                head, _, rest = content.partition(b"\n")
                content = head + b"\n" + marker + rest
            else:
                content = marker + content
            tree[final] = history.blob(content)
    return history.commit(
        tree, [commit], "v2 layout: files with a legacy source marked"
    )


def build(branch, cwd=ROOT):
    """Write the branch, return its last commit and the files of the final tree."""
    history = History(cwd)
    table = rows()
    with tempfile.TemporaryDirectory() as folder:
        paths = sorted(write_tree(folder))
        blobs = history.blobs([Path(folder) / path for path in paths])
        final = {path: (Path(folder) / path).read_bytes() for path in paths}
    tree = dict(zip(paths, blobs, strict=True))
    sources = legacy_sources(table, final)
    legacy, ignored = legacy_side(history, sources)
    migration = migration_side(history, table, sources)
    text = "# White space of the switch to the v2 layout\n" + "\n".join(ignored) + "\n"
    tree[IGNORE_REVS] = history.blob(text.encode())
    message = (
        "v2 layout: final files\n\nMerge of the history of the legacy files and of the"
        " pydantic migration (tools/migration/switch_history.py)."
    )
    commit = history.commit(tree, [legacy, migration], message)
    message = (
        "Switch to the v2 layout\n\nOld and new paths: tools/migration/name_map.csv."
    )
    merge = history.commit(tree, [history.base, commit], message)
    history.git("update-ref", f"refs/heads/{branch}", merge)
    return history, merge, sources, tree


def blame(history, revision, path, *options):
    """(legacy, migration, switch) numbers of not empty lines."""
    out = history.git("blame", "--line-porcelain", *options, revision, "--", path)
    commit, counts = None, [0, 0, 0]
    for line in out.decode("utf-8", errors="replace").split("\n"):
        if re.match(r"[0-9a-f]{40} ", line):
            commit = line[:40]
        elif line.startswith("\t") and line.strip():
            counts[
                0 if commit in history.legacy else 1 if commit in history.known else 2
            ] += 1
    return counts


def check(history, revision, sources, tree, size=30):
    """Print the part of the lines given to each side, for samples of the files."""
    # The first commit with the new classes ends the legacy part of the branch
    first = history.git(
        "log",
        "--reverse",
        "--format=%H",
        "--diff-filter=A",
        "--",
        "src/pyleecan/Classes_new",
    )
    first = first.decode().split()[0]
    history.legacy = set(history.git("rev-list", first + "^").decode().split())
    history.known = set(history.git("rev-list", history.base).decode().split())
    revs = Path(tempfile.mkdtemp()) / "revs"
    revs.write_bytes(history.content[tree[IGNORE_REVS]])
    groups = defaultdict(list)
    for path in sources:
        if path.endswith((".py", ".ui")):
            parts = path.split("/")
            if parts[0] != "src":
                group = parts[0]
            elif any(indented for _, indented in sources[path]) and len(parts) == 4:
                group = "classes"
            else:
                group = parts[2] if parts[2] in ("_vendor", "gui") else "functions"
            groups[group].append(path)
    sample = random.Random(1)
    for group, paths in sorted(groups.items()):
        chosen = sample.sample(sorted(paths), min(size, len(paths)))
        for options in ((), ("--ignore-revs-file", str(revs))):
            counts = [blame(history, revision, path, *options) for path in chosen]
            total = [sum(values) for values in zip(*counts, strict=True)]
            shares = [f"{value / max(sum(total), 1):4.0%}" for value in total]
            print(
                f"{group:10} {len(chosen):3} files  legacy, migration, switch:",
                *shares,
                "(ignore-revs)" if options else "",
            )


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("branch", help="branch to write (not the current one)")
    parser.add_argument("--check", action="store_true", help="measure git blame")
    args = parser.parse_args()
    current = git("rev-parse", "--abbrev-ref", "HEAD").decode().strip()
    if args.branch == current:
        parser.error("give a new branch")
    history, merge, sources, tree = build(args.branch)
    print(f"{args.branch}: {merge}, {len(tree)} files")
    if args.check:
        check(history, merge, sources, tree)


if __name__ == "__main__":
    main()
