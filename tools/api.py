"""Build the API chapter from an installed Eigen build, public headers and example calls."""
import argparse
import ast
from collections import defaultdict
from enum import Enum
import inspect
from pathlib import Path
import re

import zeleno as z
from worked import calculations, examples

root = examples.parent
parser = argparse.ArgumentParser()
parser.add_argument("--write", action="store_true")
args = parser.parse_args()
if not z.build_info["eigen"]:
    parser.error("install the Eigen build first")

intro = """# API reference

Use `import zeleno as z` in Python and `zeleno::` in C++. The signatures below are generated from the installed Eigen build and the public headers. Examples use local variables from the linked calculation. Use `z.build_info` for the installed capabilities and `z.__version__` for the version. Matrix operations and `fit_tail` require Eigen. Import archive operations from `zeleno.triqs` with TRIQS 4 installed.

## Reading the signatures

- Choose one energy unit. Frequencies, temperature, widths on a linear mesh, self-energy and hybridization have energy units. Times and beta have inverse energy units. Integer indices are zero-based. Relative tolerances, condition estimates and cancellation factors are dimensionless. Absolute tolerances and floors have the units of the tested quantity.
- For a normalized fermion, spectral densities and frequency-domain propagators have inverse energy units, time-domain values and pole weights are dimensionless, and moment n has energy to power n. A bath pole has weight in energy squared. Exterior coefficient k multiplies the signed power E to minus k; it is not a moment.
- `Seq[T]` denotes a sequence of T, normally a one-dimensional array. `Array[T]` is a NumPy vector. `Matrix` denotes a complex square array in the given orbital order. Use complex128, C-contiguous independent vectors for preallocated buffers. Numerical meshes are finite and increasing with one value per point; output probes need not be sorted. Paired bins share the first axis and require at least two bins.
- C++ `Complex` is `std::complex<double>`. A vector binds to a matching read-only span. Enumeration choices use `::` instead of a dot; `Status.passed` and `Status.failed` are `Status::pass` and `Status::fail`. `Report` is a vector of `Finding`. Optional values use `std::optional` or Python `None`.
- Wrong dimensions, inconsistent meshes and invalid parameters normally raise `std::invalid_argument` (Python `ValueError`); incompatible Python types raise `TypeError`. Singular evaluations may raise `std::domain_error` (`ValueError`); failed convergence or file access may raise `std::runtime_error` (`RuntimeError`). Python file readers also propagate I/O and format errors. Physical diagnostics return findings, including inconclusive tests. Inspect them before accepting a result.

See the [operation index](../examples/operations.md) for all programs using each call. The C++ signatures omit `inline`, namespace qualification and function bodies.
"""

headers, prototypes = {}, defaultdict(list)


def register(header, key, declaration):
    headers[key] = header.name
    prototypes[key].append(" ".join(declaration.split()).removeprefix("inline "))


for header in sorted((root/"include/zeleno").glob("*.hpp")):
    source = re.sub(r"namespace detail \{.*?\} // namespace detail", "", header.read_text(), flags=re.S)
    for name in re.findall(r"^(?:enum class|struct|class|using) (\w+)", source, re.M):
        headers[name] = header.name
    for m in re.finditer(r"^(?:inline |Jackknife )[^\n(]*?(?<!:)\b(\w+)\([^;]*?\)\s*(?=\{)", source, re.M):
        register(header, m[1], m[0])
    for kind, cls, body in re.findall(r"^(class|struct) (\w+)(?: : [^\n{]+)? \{(.*?)^\};", source, re.M | re.S):
        public = body.partition("public:")[2].partition("\nprivate:")[0] if kind == "class" else body
        for m in re.finditer(rf"^  (?:explicit )?{cls}\([^;]*?\)(?=\s*[:{{])", public, re.M):
            register(header, cls, m[0].replace("vector<T>", "vector<double>"))
        for m in re.finditer(r"^  (?:static )?(?:const )?[\w:<>]+ &?(\w+(?:\(\))?)\([^;]*?\)(?: const)?\s*(?=[{;])",
                             public, re.M):
            name = "__call__" if m[1] == "operator()" else m[1]
            register(header, cls+"."+name, m[0].replace("vector<T>", "vector<double>"))
headers.update(MatrixReconstruction="matrix_reconstruction.hpp", MatrixCompletedTransform="matrix_spectrum.hpp")
prototypes["read_table"][0] = "template<class... Columns> "+prototypes["read_table"][0]
prototypes["jackknife"][0] = "template<class Estimator> "+prototypes["jackknife"][0]
for name in ("write_spectrum", "read_spectrum"):
    default = " = Spectrum" if name == "read_spectrum" else ""
    prototypes[name] = [f"template<class Measure{default}> "+s for s in prototypes[name]]

titles = {name:title for title,name in calculations()}
calls = {}
for line in (examples/"operations.md").read_text().splitlines():
    if line.startswith("| `"):
        _, key, cpp, py, _ = line.split("|")
        key = key.strip(" `").replace("()", ".__call__")
        dirs = re.findall(r"\]\(([\w-]+)/\)", py if "](" in py else cpp)
        calls[key] = min(dirs, key=list(titles).index)


def usage(key, directory):
    explicit = {
        "read_table": 'zeleno::read_table<double,double,double>("input.dat")',
        "band_root": "zeleno::band_root(z,D)",
        "Keldysh.__call__": "full.real(z.Component.lesser,n,0)",
        "TwoTime.__call__": "r(n,0)",
        "Spectrum.__call__": "t(.5)", "MatrixSpectrum.__call__": "fermion(1j)",
        "KramersKronigPlan.evaluate": "signed.evaluate(w[eta == 0])",
        "RelativeTime.transform": "r.wigner_trace(end/2).transform(0.)",
        "MatsubaraGF.dyson": "g0.dyson(z.MatsubaraGF(iw.imag,.25/iw,8))",
        "RealFrequencyGF.self_energy": "bare.self_energy(g)",
        "PowerBand.__call__": "edge(.25)", "TransformPlan.__call__": "plan(1j)",
    }
    if key in explicit:
        return explicit[key]
    tree = ast.parse((examples/directory/"example.py").read_text())
    target = key.split(".")[-1]
    candidates = [ast.unparse(n) for n in ast.walk(tree) if isinstance(n,ast.Call)
                  and ast.unparse(n.func).split(".")[-1] == target]
    if not candidates:
        raise ValueError(f"No call for {key} in {directory}")
    return min(candidates,key=len)


def clean(text):
    text = text.replace("Spectrum(bands=[], poles=[])", "Spectrum()")
    text = re.sub(r"(?:zeleno\.(?:_core|uncertainty|io|samples)\.|collections\.abc\.|os\.)", "", text)
    text = text.replace("Sequence[","Seq[").replace("numpy.ndarray","Array")
    text = re.sub(r"Array\[dtype=complex128, shape=\(\*, \*\).*?\]", "Matrix", text)
    text = re.sub(r"Array\[dtype=(\w+).*?\]", r"Array[\1]", text)
    text = re.sub(r"<(\w+\.\w+): \d+>", r"\1", text)
    return text.replace("(self, ", "(").replace("(self)", "()")


def describe(fn, label):
    if hasattr(fn, "__nb_signature__"):
        signatures, _, doc = fn.__doc__.partition("\n\n")
        return [clean(label+line[line.index("("):]) for line in signatures.splitlines()], doc
    return [clean(label+str(inspect.signature(fn)))], inspect.getdoc(fn)


def entry(key, signatures, doc, fields=()):
    if not doc:
        raise ValueError(f"Missing documentation: {key}")
    title = key.replace(".__call__", " evaluation")
    doc = re.sub(r"(\S+\*\*[\w()-]+)", r"`\1`", doc)
    text = f"### {title}\n\n{doc}\n"
    if fields:
        text += "\n"+", ".join(f"`{field}`" for field in fields)+".\n"
    cpp = headers.get(key, headers.get(key.split(".")[0]))
    lines = signatures.copy()
    if cpp:
        lines += [f"<zeleno/{cpp}>"] + prototypes[key]
    if lines:
        text += "\n```text\n"+"\n".join(lines)+"\n```\n"
    if key in calls:
        directory = calls[key]
        text += f"\n[{titles[directory]}](../examples/{directory}/): `{usage(key, directory)}`.\n"
    return text


sections = [intro, "## Types and methods\n"]
done = set()
public = {k:v for k,v in vars(z).items() if not k.startswith("_") and callable(v)}
for name, cls in sorted(public.items()):
    if not inspect.isclass(cls):
        continue
    fields = [k for k,v in vars(cls).items() if isinstance(v, property)]
    signatures = []
    if issubclass(cls, Enum):
        fields = list(cls.__members__)
    elif hasattr(cls.__init__, "__nb_signature__"):
        signatures, _ = describe(cls.__init__, name)
        signatures = [sig.removesuffix(" -> None") for sig in signatures]
    elif cls.__module__ != "zeleno._core" and not issubclass(cls, Warning):
        signatures, _ = describe(cls,name)
    sections.append(entry(name, signatures, inspect.getdoc(cls), fields))
    for key in sorted(k for k in calls if k.startswith(name+".")):
        fn = getattr(cls,key.split(".")[1])
        sections.append(entry(key,*describe(fn,key.replace(".__call__"," instance"))))
        done.add(key)

sections.append("## Functions\n")
for name, fn in sorted(public.items()):
    if not inspect.isclass(fn):
        sections.append(entry(name,*describe(fn,name)))
        done.add(name)
sections.append("## C++ utilities\n")
for name, doc in [
    ("read_table", "Read one tuple per nonempty line. Declare arithmetic column types as template arguments. Comments start with #. A missing, extra or nonfinite field reports the file and row."),
    ("band_root", "Evaluate the branch of the square root of z squared minus D squared asymptotic to z. The half-bandwidth D must be positive."),
]:
    sections.append(entry(name,[],doc))
    done.add(name)
sections.append("## TRIQS exchange\n")
tree = ast.parse((root/"python/zeleno/triqs.py").read_text())
for node in tree.body:
    if isinstance(node,ast.ClassDef) and node.name == "Samples":
        sections.append(entry(node.name,['Samples(mesh, data: Array, name: str = "")'],
                              ast.get_docstring(node),["mesh","data","name","points"]))
    if isinstance(node,ast.FunctionDef) and not node.name.startswith("_"):
        sections.append(entry(node.name,[f"{node.name}({ast.unparse(node.args)})"],ast.get_docstring(node)))
        done.add(node.name)
if calls.keys() - done:
    raise ValueError(f"Missing API entries: {calls.keys()-done}")
text = "\n".join(sections)
target = root/"docs/api.md"
if args.write:
    target.write_text(text)
elif target.read_text() != text:
    raise SystemExit("Regenerate docs/api.md with python tools/api.py --write")
print(f"{len(public)} public symbols; {len(done)} documented operations")
