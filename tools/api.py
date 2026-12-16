"""Build the API chapter from an installed Eigen build, public headers and example calls."""
import argparse
import ast
from collections import defaultdict
from enum import Enum
import inspect
from pathlib import Path
import re

import zeleno as z
from worked import calculations, examples, public_headers

root = examples.parent
parser = argparse.ArgumentParser()
parser.add_argument("--write", action="store_true")
args = parser.parse_args()
if not z.build_info["eigen"]:
    parser.error("install the Eigen build first")

intro = r"""# API reference

The Python examples assume `import zeleno as z`. The corresponding C++ functions and types belong to the namespace `zeleno::`. The signatures are generated from the public headers and the Python interface built with Eigen. Each example uses the notation of the linked calculation.

Matrix operations and `fit_tail` require Eigen. The archive functions in `zeleno.triqs` require TRIQS 4. The installed configuration and version are given by `z.build_info` and `z.__version__`, respectively.

## Units and conventions

With $\hbar=k_{\rm B}=1$, frequencies, temperature, linear broadening widths, self-energy and hybridization function are expressed in the same energy unit. Times and inverse temperature $\beta$ have units of inverse energy. Relative tolerances, condition estimates and cancellation factors are dimensionless. Absolute tolerances and lower bounds on the damping have the units of the corresponding observable.

For a canonical fermion, the spectral density and the frequency-domain Green's function have dimensions of inverse energy. The time-domain Green's function and the pole residues are dimensionless, and the moment $M_n$ has dimensions of energy to the power $n$. A pole of the hybridization function has a residue with dimensions of energy squared. The coefficient $c_k$ of an exterior density multiplies $E^{-k}$ with the sign of $E$ retained; it is distinct from a spectral moment.

## Argument and return types

- `Seq[T]` denotes a sequence of elements of type `T`, normally a one-dimensional array. `Array[T]` is a NumPy vector. `Matrix` is a complex square array in the specified orbital basis. Preallocated vectors must be C-contiguous with type `complex128`. Input meshes are finite and increasing, with one value per point. Evaluation frequencies need not be ordered. The first array axis indexes the paired statistical bins, of which at least two are required.
- C++ `Complex` is `std::complex<double>`. A vector binds to a matching read-only span. Enumeration choices use `::` instead of a dot; `Status.passed` and `Status.failed` are `Status::pass` and `Status::fail`. `Report` is a vector of `Finding`. Optional values use `std::optional` or Python `None`.
- Incorrect dimensions, inconsistent meshes and invalid parameters normally raise `std::invalid_argument` (Python `ValueError`); incompatible Python types raise `TypeError`. Singular evaluations may raise `std::domain_error` (`ValueError`); failed convergence or file access may raise `std::runtime_error` (`RuntimeError`). Python file readers also propagate I/O and format errors. Physical consistency tests return diagnostic findings, including inconclusive results.

The [operation index](../examples/operations.md) lists the worked calculations that use each routine. The C++ signatures omit `inline`, namespace qualification and function bodies. Integer indices start at zero.
"""

headers, prototypes = {}, defaultdict(list)


def register(header, key, declaration):
    headers[key] = header.name
    prototypes[key].append(" ".join(declaration.split()).removeprefix("inline "))


for header, source in public_headers():
    for name in re.findall(r"^(?:enum class|struct|class|using) (\w+)", source, re.M):
        headers[name] = header.name
    for m in re.finditer(r"^(?:inline |Jackknife )[^\n(]*?(?<!:)\b(\w+)\([^;]*?\)\s*(?=\{)", source, re.M):
        register(header, m[1], m[0])
    for kind, cls, body in re.findall(r"^(class|struct) (\w+)(?: : [^\n{]+)? \{(.*?)^\};", source, re.M | re.S):
        public = body.partition("public:")[2].partition("\nprivate:")[0] if kind == "class" else body
        for m in re.finditer(rf"^  (?:explicit )?{cls}\([^;]*?\)(?=\s*[:{{])", public, re.M):
            register(header, cls, m[0].replace("vector<T>", "vector<double>"))
        for m in re.finditer(r"^  (?:static )?(?:const )?[\w:<>,]+ &?(\w+(?:\(\))?)\([^;]*?\)(?: const)?\s*(?=[{;])",
                             public, re.M):
            name = "__call__" if m[1] == "operator()" else m[1]
            register(header, cls+"."+name, m[0].replace("vector<T>", "vector<double>"))
headers.update(MatrixReconstruction="matrix_reconstruction.hpp", MatrixCompletedTransform="matrix_spectrum.hpp")
prototypes["read_table"][0] = "template<class... Columns> "+prototypes["read_table"][0]
prototypes["jackknife"][0] = "template<class Estimator> "+prototypes["jackknife"][0]
for name in ("Spectrum.integrate", "Spectrum.reweight", "MatrixSpectrum.integrate"):
    prototypes[name][0] = "template<class Kernel> "+prototypes[name][0]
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
        "GF.__call__": "G(1j*np.pi/8)", "MatrixGF.__call__": "G(iw)",
        "JacobiChain.__call__": "chain(1j)",
        "BlockChain.__call__": "chain(w)", "MatrixStar.__call__": "star(w)",
        "BlockChain.spectrum": "chain.spectrum()",
        "GF.adjoint": "d.adjoint()", "GF.reflected": "d.reflected()",
        "MatrixGF.derivative": "g.derivative(w)", "MatrixGF.divided_difference": "g.divided_difference(w,v)",
        "RealFrequencyGF.inverse": "bare.inverse()", "MatsubaraGF.inverse": "gi.inverse()",
        "read_table": 'zeleno::read_table<double,double,double>("input.dat")',
        "band_root": "zeleno::band_root(z,D)",
        "Keldysh.__call__": "full.real(z.Component.lesser,n,0)",
        "TwoTime.__call__": "r(n,0)",
        "Spectrum.__call__": "s(v)", "MatrixSpectrum.__call__": "d(w)",
        "KramersKronigPlan.evaluate": "signed.evaluate(w[eta == 0])",
        "RelativeTime.transform": "r.wigner_trace(end/2).transform(0.)",
        "MatsubaraGF.dyson": "g0.dyson(z.MatsubaraGF(iw.imag,.25/iw,8,conventions=c))",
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
    text = re.sub(r"Array\[dtype=complex128, shape=\(\*, \*, \*\).*?\]", "Array[Matrix]", text)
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
    ("read_table", "Read one tuple per data row, with the numerical column types specified by template arguments. Comments begin with `#`. A missing, extra or nonfinite field is reported with the filename and line number."),
    ("band_root", r"Evaluate the branch of $\sqrt{z^2-D^2}$ asymptotic to $z$ at infinity, for a positive half-bandwidth $D$."),
]:
    sections.append(entry(name,[],doc))
    done.add(name)
sections.append("## TRIQS exchange\n")
tree = ast.parse((root/"python/zeleno/triqs.py").read_text())
for node in tree.body:
    if isinstance(node,ast.ClassDef) and node.name == "Samples":
        sections.append(entry(node.name,['Samples(mesh, data: Array, name: str = "", conventions: Conventions | None = None)'],
                              ast.get_docstring(node),["mesh","data","name","points","conventions"]))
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
