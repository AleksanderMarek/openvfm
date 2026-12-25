"""The API reference of `vfm_rust` as one Markdown page.

Signatures and types come from the stub `__init__.pyi` in `python/package/vfm_rust`, the
docstrings from the compiled module (the `///` comments of `python/src`), or from the stub
where the module has none. The enums come from `_enums.py` next to the stub. A name, or an
argument, which only one of the stub and the module has is an error.

To look at the page alone: uv run --project python python scripts/docs/api.py
"""

import ast
import inspect
import re
from pathlib import Path

PACKAGE = Path(__file__).resolve().parents[2] / "python" / "package" / "vfm_rust"
STUB = PACKAGE / "__init__.pyi"


def _public(names):
    return {name for name in names if not name.startswith("_")}


def _same(what, stub, module):
    if stub != module:
        raise ValueError(
            f"{what}: only in __init__.pyi {sorted(stub - module)}, "
            f"only in the module {sorted(module - stub)}"
        )


def _arguments(function, method):
    """The arguments of a stub function as text, and their names."""
    a = function.args
    positional = [*a.posonlyargs, *a.args]
    defaults = [None] * (len(positional) - len(a.defaults)) + a.defaults
    pairs = list(zip(positional, defaults))[1 if method else 0 :]
    if a.kwonlyargs:
        pairs += [(None, None), *zip(a.kwonlyargs, a.kw_defaults)]
    texts, names = [], []
    for arg, default in pairs:
        if arg is None:
            texts.append("*")
            continue
        names.append(arg.arg)
        text = f"{arg.arg}: {ast.unparse(arg.annotation)}"
        texts.append(text if default is None else f"{text} = {ast.unparse(default)}")
    return texts, names


def _signature(call, texts, returns):
    end = f" -> {returns}" if returns else ""
    line = f"{call}({', '.join(texts)}){end}"
    if len(line) > 80:
        line = f"{call}(\n" + "".join(f"    {t},\n" for t in texts) + f"){end}"
    return f"```python\n{line}\n```"


def _prose(doc, arguments=()):
    """A plain docstring as Markdown: each argument which it describes becomes a list item."""
    if not doc:
        return ""
    one = "|".join(map(re.escape, arguments)) or r"(?!)"
    described = re.compile(rf"((?:{one})(?:, (?:{one}))*): (.*)")
    named = re.compile(rf"({one})\b(.*)")
    out, previous, in_list = [], "", False
    for line in inspect.cleandoc(doc).split("\n"):
        if line.startswith("    "):
            if previous and not previous.startswith("    "):
                out.append("")
            out.append(line)
        elif not line:
            out.append(line)
            in_list = False
        else:
            match = described.match(line)
            colon = ":" if match else ""
            if not match and (not previous or previous.endswith(".")):
                match = named.match(line)
            if match:
                if not in_list:
                    out.append("")
                rest = f" {match[2]}" if colon else match[2]
                out.append(f"- **{match[1]}**{colon}{rest}")
                in_list = True
            else:
                out.append(f"    {line}" if in_list else line)
        previous = line
    return "\n".join(out)


def _runtime_arguments(function, method):
    names = list(inspect.signature(function).parameters)
    return set(names[1 if method else 0 :])


def _member(owner, node, runtime):
    """One method or property of a class."""
    decorators = {ast.unparse(d) for d in node.decorator_list}
    value = inspect.getattr_static(runtime, node.name)
    title = f"### {owner}.{node.name}"
    instance = owner.lower()
    if "property" in decorators:
        kind = ast.unparse(node.returns)
        code = f"```python\n{instance}.{node.name}: {kind}\n```"
        return [title, code, _prose(value.__doc__ or ast.get_docstring(node))]
    static = "staticmethod" in decorators
    function = getattr(runtime, node.name)
    texts, names = _arguments(node, method=not static)
    _same(f"{owner}.{node.name}", set(names), _runtime_arguments(function, not static))
    call = f"{owner if static else instance}.{node.name}"
    return [
        title,
        _signature(call, texts, ast.unparse(node.returns)),
        _prose(function.__doc__ or ast.get_docstring(node), names),
    ]


def _enum(node, runtime):
    """An enum: its members with their values and docstrings, the string below each."""
    members = [
        f"- **{node.name}.{member.targets[0].id}** (`{ast.unparse(member.value)}`): "
        + " ".join(after.value.value.split())
        for member, after in zip(node.body, node.body[1:])
        if isinstance(member, ast.Assign)
    ]
    _same(node.name, {m.targets[0].id for m in node.body if isinstance(m, ast.Assign)},
          set(runtime.__members__))
    return [f"## {node.name}", _prose(runtime.__doc__), "\n".join(members)]


def _class(node, runtime):
    out = [f"## {node.name}"]
    members = [n for n in node.body if isinstance(n, ast.FunctionDef)]
    names = []
    for constructor in members:
        if constructor.name == "__new__":
            texts, names = _arguments(constructor, method=True)
            _same(node.name, set(names), _runtime_arguments(runtime, method=False))
            out.append(_signature(node.name, texts, None))
    if bases := ", ".join(map(ast.unparse, node.bases)):
        out.append(f"A subclass of `{bases}`.")
    out.append(_prose(runtime.__doc__ or ast.get_docstring(node), names))
    members = [n for n in members if not n.name.startswith("_")]
    own = _public(vars(runtime)) if not issubclass(runtime, BaseException) else set()
    _same(node.name, {n.name for n in members}, own)
    for member in members:
        out += _member(node.name, member, runtime)
    return out


def page():
    import vfm_rust

    tree = ast.parse(STUB.read_text(encoding="utf-8"))
    functions = [n for n in tree.body if isinstance(n, ast.FunctionDef)]
    classes = [n for n in tree.body if isinstance(n, ast.ClassDef)]
    source = ast.parse((PACKAGE / "_enums.py").read_text(encoding="utf-8"))
    enums = [n for n in source.body if isinstance(n, ast.ClassDef)]
    imported = {
        alias.name
        for n in tree.body
        if isinstance(n, ast.ImportFrom) and n.module == "_enums"
        for alias in n.names
    }
    _same("enums", imported, {n.name for n in enums})
    _same(
        "vfm_rust",
        {n.name for n in [*functions, *enums, *classes]},
        _public(vfm_rust.__all__),
    )

    out = [
        "# Python API",
        "`import vfm_rust`. Made from the stub and the docstrings of `python/`.",
        _prose(vfm_rust.__doc__),
    ]
    for node in functions:
        function = getattr(vfm_rust, node.name)
        texts, names = _arguments(node, method=False)
        _same(node.name, set(names), _runtime_arguments(function, method=False))
        out += [
            f"## {node.name}()",
            _signature(f"vfm_rust.{node.name}", texts, ast.unparse(node.returns)),
            _prose(function.__doc__ or ast.get_docstring(node), names),
        ]
    for node in enums:
        out += _enum(node, getattr(vfm_rust, node.name))
    for node in classes:
        out += _class(node, getattr(vfm_rust, node.name))

    out.append("## Types used above")
    for node, after in zip(tree.body, [*tree.body[1:], None]):
        if isinstance(node, ast.TypeAlias):
            out.append(f"```python\n{ast.unparse(node)}\n```")
            if isinstance(after, ast.Expr) and isinstance(after.value, ast.Constant):
                out.append(_prose(after.value.value))
    return "\n\n".join(part for part in out if part) + "\n"


if __name__ == "__main__":
    print(page())
