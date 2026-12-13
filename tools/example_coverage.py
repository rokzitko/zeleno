"""Map public operations to example programs. Run with CPython 3.12+, Eigen and h5py."""
import argparse
import ast
from collections import defaultdict
from contextlib import chdir, redirect_stdout
from io import StringIO
import inspect
from pathlib import Path
import re
import runpy
import sys

import zeleno as z

root = Path(__file__).resolve().parents[1]
examples = root/"examples"
parser = argparse.ArgumentParser()
parser.add_argument("--write", action="store_true", help="regenerate examples/operations.md")
args = parser.parse_args()
if not hasattr(z, "MatrixSpectrum"):
    parser.error("install Zeleno with Eigen enabled")
if not hasattr(sys, "monitoring"):
    parser.error("run the coverage check with CPython 3.12 or later")


def direct_calls(script):
    """Observe calls made by the script itself, including bound nanobind methods."""
    seen = set()

    def record(code, offset, fn, arg):
        if code.co_filename == str(script) and str(getattr(fn, "__module__", "")).startswith("zeleno."):
            seen.add(getattr(fn, "__qualname__", type(fn).__name__+".__call__"))

    monitor = sys.monitoring
    tool = monitor.COVERAGE_ID
    monitor.use_tool_id(tool, "zeleno examples")
    try:
        monitor.register_callback(tool, monitor.events.CALL, record)
        monitor.set_events(tool, monitor.events.CALL)
        with chdir(script.parent), redirect_stdout(StringIO()):
            runpy.run_path(str(script), run_name="__main__")
    finally:
        monitor.set_events(tool, 0)
        monitor.register_callback(tool, monitor.events.CALL, None)
        monitor.free_tool_id(tool)
    return seen


def cpp_operations():
    # Follow the layout of our headers: free functions in column zero, public
    # members indented by two spaces. Accessors are properties in Python.
    functions, methods = set(), set()
    for header in (root/"include/zeleno").glob("*.hpp"):
        source = re.sub(r"namespace detail \{.*?\} // namespace detail", "", header.read_text(), flags=re.S)
        functions.update(re.findall(r"^(?:inline |Jackknife ).*?(?<!:)\b(\w+)\(", source, re.M))
        for kind, cls, body in re.findall(r"^(class|struct) (\w+) \{(.*?)^\};", source, re.M | re.S):
            if kind == "class":
                body = body.partition("public:")[2]
            body = body.partition("\nprivate:")[0]
            for name in re.findall(r"^  (?:static )?(?:const )?[\w:<>]+ &?(\w+)\(", body, re.M):
                if name == cls or isinstance(getattr(getattr(z, cls, None), name, None), property):
                    continue
                methods.add(cls+"."+("__call__" if name == "operator" else name))
    return functions, methods


def native_calls(source):
    """Index explicit calls on named, typed objects; no C++ type inference."""
    text = re.sub(r'//[^\n]*|/\*.*?\*/|"(?:\\.|[^"\\])*"', "", source.read_text(), flags=re.S)
    calls = set(re.findall(r"\bzeleno::(\w+)(?:<[\w, ]+>)?\s*\(", text)) & cpp
    calls.update(f"{cls}.{m}" for cls,m in re.findall(r"\bzeleno::(\w+)::(\w+)\(", text)
                 if f"{cls}.{m}" in cpp_methods)
    for decl in re.finditer(r"\bzeleno::(\w+)\s+&?(\w+)\b", text):
        cls, variable = decl.groups()
        # Skip the declaration itself so Type x(...) is not a call to x().
        for method in re.findall(rf"(?<![.\w]){variable}(?:\.(\w+))?\s*\(", text[decl.end():]):
            key = cls+"."+(method or "__call__")
            if key in cpp_methods:
                calls.add(key)
    return calls


def check(label, expected, found):
    print(f"{label}: {len(expected & found)}/{len(expected)}")
    if expected - found:
        raise SystemExit("Missing: "+", ".join(sorted(expected-found)))


functions = {n for n, obj in vars(z).items() if n[0].islower() and callable(obj)}
classes = {n: obj for n, obj in vars(z).items() if n[0].isupper() and inspect.isclass(obj)}
methods = {name+"."+n for name, cls in classes.items()
           for n in vars(cls) if (n == "__call__" or not n.startswith("_")) and callable(getattr(cls, n))}
cpp, cpp_methods = cpp_operations()
# Deprecated spellings are covered by compatibility tests, not taught in examples.
for inventory in (methods, cpp_methods):
    inventory.discard("TransformPlan.kk")
# TRIQS has its own environment and CI job. Index its explicit imports and calls
# without requiring the optional stack in a numerical-library build.
triqs = {node.name for node in ast.parse((root/"python/zeleno/triqs.py").read_text()).body
         if isinstance(node, ast.FunctionDef) and not node.name.startswith("_")}
py_calls, cpp_calls = defaultdict(list), defaultdict(list)
for script in sorted(examples.glob("*/example.py")):
    directory = script.parent
    name = directory.name
    if name == "triqs":
        calls = {node.func.id for node in ast.walk(ast.parse(script.read_text()))
                 if isinstance(node, ast.Call) and isinstance(node.func, ast.Name)} & triqs
    else:
        calls = direct_calls(script) & (functions | methods)
    for call in calls:
        py_calls[call].append(name)
    source = directory/"example.cpp"
    if source.exists():
        for call in native_calls(source):
            cpp_calls[call].append(name)

check("Python functions", functions, py_calls.keys())
check("Python methods", methods, py_calls.keys())
check("TRIQS functions in source", triqs, py_calls.keys())
check("C++ free functions in source", cpp, cpp_calls.keys())
check("C++ computational methods in source", cpp_methods, cpp_calls.keys())
chapters = "\n".join(p.read_text() for p in (root/"docs").glob("*.md"))
code = re.findall(r"`([^`\n]+)`", chapters) + re.findall(r"```[^\n]*\n(.*?)```", chapters, re.S)
words = set(re.findall(r"\w+", "\n".join(code)))
check("Function names in reference chapters", functions | triqs | cpp, words)
check("Python type names in reference chapters", set(classes), words)
check("Named methods in reference chapters", {m.split(".")[1] for m in methods | cpp_methods
                                              if not m.endswith(".__call__")}, words)


def links(names):
    return ", ".join(f"[{name}]({name}/)" for name in names) or "—"


index = ["""# Operation index

The tables list the calculations that use each routine in C++ and Python.
Each link leads to the physical model, derivation and numerical results.
`Type()` denotes evaluation of a callable object. A dash indicates that no
direct call was identified in that language. The index includes calls used
for numerical checks but excludes constructors, accessors and individual options.

`tools/example_coverage.py` records Python calls during execution and identifies
explicit C++ calls on named, typed objects and optional TRIQS calls in the source.
`examples/check.py` compares the calculated observables with reference values.
"""]
for section, names in [("Functions", functions | triqs | cpp), ("Methods", methods | cpp_methods)]:
    index.extend([f"## {section}", "", "| Operation | C++ | Python |",
                  "|------------------------------------|---------------------------|---------------------------|"])
    for key in sorted(names):
        label = key.replace(".__call__", "()")
        index.append(f"| `{label}` | {links(cpp_calls[key])} | {links(py_calls[key])} |")
    index.append("")
target = examples/"operations.md"
text = "\n".join(index)
if args.write:
    target.write_text(text)
elif not target.exists() or target.read_text() != text:
    raise SystemExit("Regenerate the operation index: python tools/example_coverage.py --write")
