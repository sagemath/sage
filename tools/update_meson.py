#!/usr/bin/env python3
# /// script
# requires-python = ">=3.12"
# dependencies = [
#     "meson",
# ]
# ///
# See README.md for more details

import argparse
import os
from pathlib import Path
from typing import Any, cast

from mesonbuild import mformat, mlog
from mesonbuild.ast import (
    AstPrinter,
    AstVisitor,
)
from mesonbuild.ast.interpreter import MethodNode
from mesonbuild.mparser import (
    AssignmentNode,
    BaseNode,
    DictNode,
    IdNode,
    SymbolNode,
)
from mesonbuild.rewriter import (
    ArgumentNode,
    ArrayNode,
    FunctionNode,
    Rewriter,
    StringNode,
    Token,
)

# Get target directory from command line arguments
parser = argparse.ArgumentParser()
parser.add_argument(
    "sourcedir", help="Source directory", nargs="?", default=".", type=Path
)
options = parser.parse_args()


class AstPython(AstVisitor):
    install_sources_calls: list[MethodNode] = []
    extension_data: list[AssignmentNode] = []
    doc_sources: list[AssignmentNode] = []

    def visit_MethodNode(self, node: MethodNode) -> None:
        if node.name.value == "install_sources":
            self.install_sources_calls += [node]
        return super().visit_MethodNode(node)

    def visit_AssignmentNode(self, node: AssignmentNode) -> None:
        if node.var_name.value in ["extension_data", "extension_data_cpp"]:
            self.extension_data += [node]
        elif node.var_name.value == "doc_sources":
            self.doc_sources += [node]
        return super().visit_AssignmentNode(node)


# Utility function to get a list of the sources from a node
def arg_list_from_node(n: BaseNode) -> list[BaseNode]:
    args: list[BaseNode] = []
    if isinstance(n, FunctionNode) or isinstance(n, MethodNode):
        args = list(n.args.arguments)
    # if 'func_name' in n and n.func_name.value in BUILD_TARGET_FUNCTIONS:
    #     args.pop(0)
    elif isinstance(n, ArrayNode):
        args = n.args.arguments
    elif isinstance(n, ArgumentNode):
        args = n.arguments
    return args


def _token(tid: str, filename: str, value: str) -> Token[str]:
    return Token(tid, filename, 0, 0, 0, (0, 0), value)


def _symbol(val: str) -> SymbolNode:
    return SymbolNode(_token("", "", val))


def _id(val: str) -> IdNode:
    return IdNode(_token("id", "", val))


def update_python_sources(self: Rewriter, visitor: AstPython) -> None:
    for target in visitor.install_sources_calls:
        # Generate the current source list
        python_sources: list[str] = []
        for arg in arg_list_from_node(target):
            if isinstance(arg, StringNode):
                python_sources += [arg.value]

        folder = Path(target.filename).parent
        python_files = sorted(
            list(folder.glob("*.py"))
            + list(folder.glob('*.pxd'))
            + list(folder.glob('*.pxi'))
            + list(folder.glob('*.pyx'))
            + list(folder.glob('*.pyi'))
        )  # + list(folder.glob('*.pxd')) + list(folder.glob('*.h')))

        to_append: list[StringNode] = []
        for file in python_files:
            file_name = file.name
            if file_name in python_sources:
                continue
            token = _token("string", target.filename, file_name)
            to_append += [StringNode(token)]

        # Get all deleted files
        to_remove = []
        for src in python_sources:
            if not folder.joinpath(src).exists():
                to_remove += [src]

        if not to_append and not to_remove:
            continue

        # Update the source list
        target.args.arguments = sorted(
            [
                arg
                for arg in target.args.arguments
                if not (isinstance(arg, StringNode) and arg.value in to_remove)
            ]
            + to_append,
            key=lambda x: cast("StringNode", x).value,
        )

        # Mark the node as modified
        if target not in self.modified_nodes:
            self.modified_nodes += [target]

    ext_data: dict[Path, list[str]] = {}
    for target in visitor.extension_data:
        folder = Path(target.filename).parent
        # Generate the current source dict
        extension_sources_by_name: dict[str, BaseNode] = {}
        if isinstance(target.value, DictNode):
            extension_sources_by_name.update(
                {
                    cast("StringNode", key).value: value
                    for key, value in target.value.args.kwargs.items()
                }
            )
        ext_data.setdefault(folder, [])
        ext_data[folder] += extension_sources_by_name.keys()

    for target in visitor.extension_data:
        if target.var_name.value != "extension_data":
            continue
        if not isinstance(target.value, DictNode):
            continue
        folder = Path(target.filename).parent
        extension_sources = ext_data[folder]

        cython_files = sorted(folder.glob("*.pyx"))
        # Some cython files are compiled in a special way, so we don't want to add them
        special_cython_files = {
            "bliss.pyx",
            "mcqd.pyx",
            "tdlib.pyx",
        }
        cython_files = [x for x in cython_files if x.name not in special_cython_files]
        # Add all cython files that are not in the source list
        for file in cython_files:
            file_name = file.stem
            if file_name in extension_sources:
                continue
            token = _token("string", target.filename, file_name)
            arg = ArgumentNode(_token("", target.filename, "[]"))
            arg.append(StringNode(_token("string", target.filename, file.name)))
            func = FunctionNode(_id("files"), _symbol("("), arg, _symbol(")"))
            target.value.args.kwargs.update({StringNode(token): func})
            if target not in self.modified_nodes:
                self.modified_nodes += [target]


def update_doc_sources(self: Rewriter, visitor: AstPython) -> None:
    doc_sources: dict[Path, list[str]] = {}
    ignored_files = {'bootstrap', 'Makefile', 'meson.build'}
    ignored_folders = {'__pycache__', 'sage'}
    for target in visitor.doc_sources:
        folder = Path(target.filename).parent
        # Generate the current source dict
        src_list: list[BaseNode] = []
        if isinstance(target.value, ArrayNode):
            src_list.extend(target.value.args.arguments)
        doc_sources.setdefault(folder, [])
        doc_sources[folder] += [
            source.value for source in src_list if isinstance(source, StringNode)
        ]

    for target in visitor.doc_sources:
        if target.var_name.value != "doc_sources":
            continue
        if not isinstance(target.value, ArrayNode):
            continue
        folder = Path(target.filename).parent
        existing_sources: list[str] = doc_sources[folder]
        # Add all files that are not in the source list
        for file in folder.glob("*.*"):
            file_name: str = file.name
            if file_name in existing_sources:
                continue
            if file_name in ignored_files or file.suffix == ".pyc":
                continue
            existing_sources.append(file_name)
            token = _token("string", target.filename, file_name)
            target.value.args.arguments.append(StringNode(token))
            if target not in self.modified_nodes:
                self.modified_nodes += [target]
        # Remove all files that are no longer existing
        for file in existing_sources:
            if not (folder / file).exists():
                existing_sources.remove(file)
                token = next(
                    (
                        x
                        for x in target.value.args.arguments
                        if getattr(x, "value", None) == file
                    ),
                    None,
                )
                if token is not None:
                    target.value.args.arguments.remove(token)
                    if target not in self.modified_nodes:
                        self.modified_nodes += [target]

    # Add all missing meson files in the src/doc folder
    doc_folder = Path(options.sourcedir) / "src" / "doc"
    # Delete all totally empty folders as pre-processing step
    for folder, dirs, files in doc_folder.walk(top_down=False):
        if not dirs and not files:
            folder.rmdir()

    for folder, dirs, files in doc_folder.walk():
        if folder.name in ignored_folders or folder == doc_folder:
            continue
        files_to_add = {}
        for file in files:
            if file in ignored_files or file in doc_sources.get(folder, set()):
                continue
            files_to_add[file] = folder
        if files_to_add or any(dir not in ignored_folders for dir in dirs):
            # Create meson.build file
            meson_build = Path(folder) / "meson.build"
            if meson_build.exists():
                continue
            with open(meson_build, "w", encoding="utf-8") as f:
                if files_to_add:
                    f.write("doc_sources = [\n")
                    for file in sorted(files_to_add):
                        f.write(f"    '{file}',\n")
                    f.write("]\n")
                    f.write("\n")
                    f.write("foreach file : doc_sources\n")
                    f.write("    doc_src += fs.copyfile(file)\n")
                    f.write("endforeach\n")
                    f.write("\n")
                for dir in dirs:
                    if dir in ignored_folders:
                        continue
                    f.write(f"subdir('{dir}')\n")


def apply_changes(self: Rewriter) -> None:
    assert all(
        hasattr(x, "lineno") and hasattr(x, "colno") and hasattr(x, "filename")
        for x in self.modified_nodes
    )
    assert all(
        hasattr(x, "lineno") and hasattr(x, "colno") and hasattr(x, "filename")
        for x in self.to_remove_nodes
    )
    assert all(
        isinstance(x, (ArrayNode, FunctionNode, MethodNode, AssignmentNode))
        for x in self.modified_nodes
    )
    assert all(
        isinstance(x, (ArrayNode, AssignmentNode, FunctionNode))
        for x in self.to_remove_nodes
    )
    # Sort based on line and column in reversed order
    work_nodes = [{"node": x, "action": "modify"} for x in self.modified_nodes]
    work_nodes += [{"node": x, "action": "rm"} for x in self.to_remove_nodes]
    work_nodes = sorted(
        work_nodes,
        key=lambda x: (
            cast("BaseNode", x["node"]).lineno,
            cast("BaseNode", x["node"]).colno,
        ),
        reverse=True,
    )
    work_nodes += [{"node": x, "action": "add"} for x in self.to_add_nodes]

    # Generating the new replacement string
    str_list = []
    for i in work_nodes:
        new_data = ""
        if i["action"] == "modify" or i["action"] == "add":
            printer = AstPrinter()
            cast("BaseNode", i["node"]).accept(printer)
            printer.post_process()
            new_data = printer.result.strip()
        data = {
            "file": cast("BaseNode", i["node"]).filename,
            "str": new_data,
            "node": i["node"],
            "action": i["action"],
        }
        str_list += [data]

    # Load build files
    files: dict[str, Any] = {}
    for i in str_list:
        if i["file"] in files:
            continue
        fpath = os.path.realpath(os.path.join(self.sourcedir, i["file"]))
        fdata = ""
        # Create an empty file if it does not exist
        if not os.path.exists(fpath):
            with open(fpath, "w", encoding="utf-8"):
                pass
        with open(fpath, encoding="utf-8") as fp:
            fdata = fp.read()

        # Generate line offsets numbers
        m_lines = fdata.splitlines(True)
        offset = 0
        line_offsets = []
        for j in m_lines:
            line_offsets += [offset]
            offset += len(j)

        files[i["file"]] = {"path": fpath, "raw": fdata, "offsets": line_offsets}

    # Replace in source code
    def remove_node(i: dict[str, Any]) -> None:
        offsets = files[i["file"]]["offsets"]
        raw = files[i["file"]]["raw"]
        node = i["node"]
        line = node.lineno - 1
        col = node.colno
        if isinstance(node, MethodNode):
            # The new data contains the source object as well
            col = node.source_object.colno
        elif isinstance(node, AssignmentNode):
            col = node.var_name.colno
        start = offsets[line] + col
        end = start
        if isinstance(node, (ArrayNode, FunctionNode, MethodNode)):
            end = offsets[node.end_lineno - 1] + node.end_colno
        elif isinstance(node, AssignmentNode):
            end = offsets[node.value.end_lineno - 1] + node.value.end_colno

        # Only removal is supported for assignments
        elif isinstance(node, AssignmentNode) and i["action"] == "rm":
            if isinstance(node.value, (ArrayNode, FunctionNode, MethodNode)):
                remove_node(
                    {"file": i["file"], "str": "", "node": node.value, "action": "rm"}
                )
                raw = files[i["file"]]["raw"]
            while raw[end] != "=":
                end += 1
            end += 1  # Handle the '='
            while raw[end] in {" ", "\n", "\t"}:
                end += 1

        files[i["file"]]["raw"] = raw[:start] + i["str"] + raw[end:]

    for i in str_list:
        if i["action"] in {"modify", "rm"}:
            remove_node(i)
        elif i["action"] == "add":
            files[i["file"]]["raw"] += i["str"] + "\n"

    # Write the files back
    for key, val in files.items():
        mlog.log("Rewriting", mlog.yellow(key))
        with open(val["path"], "w", encoding="utf-8") as fp:
            fp.write(val["raw"])


# Monkey patch the apply_changes method until https://github.com/mesonbuild/meson/pull/12899 is merged
Rewriter.apply_changes = apply_changes
# Monkey patch the update_python_sources method until this is upstreamed
setattr(Rewriter, "process_update_python_sources", update_python_sources)
setattr(Rewriter, "process_update_doc_sources", update_doc_sources)

rewriter = Rewriter(options.sourcedir)
visitor = AstPython()
rewriter.interpreter.visitors += [visitor]
rewriter.analyze_meson()
update_python_sources(rewriter, visitor)
update_doc_sources(rewriter, visitor)
rewriter.apply_changes()
rewriter.print_info()

# Run meson format
meson_format_parser = argparse.ArgumentParser()
mformat.add_arguments(meson_format_parser)
meson_format_options = meson_format_parser.parse_args(
    [
        "--inplace",
        "--recursive",
        "--configuration",
        str(options.sourcedir / "meson.format"),
        str(options.sourcedir),
    ]
)
mformat.run(meson_format_options)
