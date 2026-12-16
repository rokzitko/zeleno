"""Explicit input conventions for NRG Ljubljana and portable diagnostic records."""
from dataclasses import dataclass
import json
from os import PathLike
from pathlib import Path

import numpy as np

from . import _core
from ._core import AdaptivePole, AdaptiveRun, Conventions, Pole, Quench, Spectrum, Transition


def _metadata(labels):
    if not isinstance(labels, dict) or not all(isinstance(s, str) for pair in labels.items() for s in pair):
        raise ValueError("Spectrum metadata must be a dictionary of strings")
    return labels


def write_spectrum(path: str | PathLike, spectrum, *, metadata: dict[str, str] | Conventions | None = None) -> None:
    """Write all bands, edge powers, logarithm orders, active windows, poles and optional physical labels.
    Pass Conventions for validated labels or a dictionary for arbitrary string metadata.
    Use .h5 or .hdf5 for native HDF5 datasets (requires h5py); other paths use portable text."""
    path = Path(path)
    if isinstance(metadata, Conventions):
        metadata = metadata.labels
    labels = _metadata({} if metadata is None else metadata)
    if path.suffix.lower() not in (".h5", ".hdf5"):
        path.write_text(_core._spectrum_text(spectrum, labels), encoding="utf-8")
        return
    import h5py
    if not isinstance(spectrum, (Spectrum, getattr(_core, "MatrixSpectrum", ()))):
        raise TypeError("Expected a spectral measure")
    matrix = not isinstance(spectrum, Spectrum)
    d = spectrum.dimension if matrix else 1
    components = spectrum.bands
    logs = any(b.left_log or b.right_log for b in components)
    with h5py.File(path, "w") as f:
        f.attrs.update(format="zeleno-spectrum-v2" if logs else "zeleno-spectrum-v1", kind="matrix" if matrix else "scalar",
                       dimension=d, metadata=json.dumps(labels))
        bands = f.create_group("bands")
        for i, b in enumerate(components):
            g = bands.create_group(str(i))
            g.attrs.update(left_power=b.left_power, right_power=b.right_power,
                           interpolation=b.interpolation.name, window=b.window)
            if logs:
                g.attrs.update(left_log=b.left_log, right_log=b.right_log)
            g["energy"] = b.grid
            g["density"] = np.asarray(b.density, complex)
        p = f.create_group("poles")
        entries = spectrum.poles
        p["energy"] = np.asarray([v.energy for v in entries], float)
        shape = (len(entries), d, d) if matrix else (len(entries),)
        p["weight"] = np.asarray([v.weight for v in entries], complex).reshape(shape)


def _read_hdf5_spectrum(path):
    import h5py
    with h5py.File(path, "r") as f:
        version = f.attrs["format"]
        if version not in ("zeleno-spectrum-v1", "zeleno-spectrum-v2") or f.attrs["kind"] not in ("matrix", "scalar"):
            raise ValueError("Invalid HDF5 spectrum header")
        matrix = f.attrs["kind"] == "matrix"
        if matrix and not hasattr(_core, "MatrixSpectrum"):
            raise ImportError("Matrix spectra require Eigen")
        d = f.attrs["dimension"]
        if not isinstance(d, (int, np.integer)) or d < 1 or (not matrix and d != 1):
            raise ValueError("Invalid spectral dimension")
        bands = []
        for i in range(len(f["bands"])):
            g = f[f"bands/{i}"]
            x, y = g["energy"][:], g["density"][:]
            args = dict(left_power=g.attrs["left_power"], right_power=g.attrs["right_power"],
                        window=tuple(g.attrs["window"]))
            if version == "zeleno-spectrum-v2":
                args.update(left_log=g.attrs["left_log"], right_log=g.attrs["right_log"])
            method = g.attrs["interpolation"]
            if method == "linear":
                bands.append((_core.MatrixBand if matrix else _core.Band)(x, y, **args))
            elif not matrix and method == "steffen":
                bands.append(_core.Band(x, y, interpolation=_core.Interpolation.steffen, **args))
            else:
                raise ValueError("Invalid band interpolation")
        x, y = f["poles/energy"][:], f["poles/weight"][:]
        if x.ndim != 1 or y.shape != ((len(x), d, d) if matrix else x.shape):
            raise ValueError("Invalid pole table")
        pole = _core.MatrixPole if matrix else Pole
        poles = [pole(e, w) for e, w in zip(x, y)]
        s = _core.MatrixSpectrum.from_bands(bands, poles, int(d)) if matrix else Spectrum.from_bands(bands, poles)
        return s, _metadata(json.loads(f.attrs["metadata"]))


def read_spectrum(path: str | PathLike, *, with_metadata: bool = False, expected: Conventions | None = None):
    """Read an entire scalar or matrix spectral measure, optionally returning (spectrum, metadata).
    If expected is given, require the stored labels to match those conventions exactly.
    Paths ending in .h5 or .hdf5 use HDF5; all others use the C++ text format."""
    path = Path(path)
    if path.suffix.lower() in (".h5", ".hdf5"):
        result = _read_hdf5_spectrum(path)
    else:
        text = path.read_text(encoding="utf-8")
        header = text.split(maxsplit=2)[:2]
        if header in (["zeleno-spectrum-v1", "matrix"], ["zeleno-spectrum-v2", "matrix"]):
            if not hasattr(_core, "_read_matrix_spectrum"):
                raise ImportError("Matrix spectra require Eigen")
            result = _core._read_matrix_spectrum(text)
        else:
            result = _core._read_spectrum(text)
    if expected is not None:
        expected.require_compatible(Conventions(result[1]))
    return result if with_metadata else result[0]


def read_tdnrg(path: str | PathLike) -> Quench:
    """Read the six-column text file tdnrg_spec_<name>.bin, preserving both quadratures."""
    data = np.loadtxt(path, ndmin=2)
    if data.shape[1] != 6 or not np.isfinite(data).all() or (data[:, 1] < 0).any():
        raise ValueError("Expected finite x, |Omega|, ac, as, bs, bc")
    terms = []
    for x, omega, ac, a_s, bs, bc in data:
        # R(t) = a(t) - i b(t); decompose into exp(-i Omega t) and exp(+i Omega t).
        terms.append(Transition(x, omega, complex(ac+bs, a_s-bc)/2))
        terms.append(Transition(x, -omega, complex(ac-bs, -a_s-bc)/2))
    return Quench(terms)


def _check_quantity(conventions, quantity):
    if conventions is not None:
        labels = conventions.labels
        if labels.get("quantity",quantity) != quantity or labels.get("frequency","angular") != "angular":
            raise ValueError(f"Expected {quantity} on an energy axis")


def read_bins(path: str | PathLike, *, complex_weights: bool = False, conventions: Conventions | None = None) -> Spectrum:
    """Read native double pairs or triples (energy, Re weight[, Im weight]). The quantity must be residue."""
    _check_quantity(conventions,"residue")
    columns = 3 if complex_weights else 2
    path = Path(path)
    if path.stat().st_size % (8*columns):
        raise ValueError("Incomplete spectral record")
    data = np.fromfile(path, dtype=np.float64).reshape(-1, columns)
    return Spectrum(poles=[Pole(row[0], complex(*row[1:])) for row in data])


@dataclass(frozen=True)
class NRGSpectrum:
    """Alternative ordinary and adaptive views of the same NRG spectral weight."""
    name: str
    averaged_runs: int
    imaginary: bool
    run: tuple[float, float, float, float] | None
    ordinary: Spectrum
    adaptive: AdaptiveRun | None


def read_nrg_h5(path: str | PathLike) -> NRGSpectrum:
    """Read an NRG Ljubljana version-1 HDF5 spectrum, including both quadratures."""
    import h5py

    with h5py.File(path, "r") as f:
        def dataset(key):
            ds = f.get(key)
            if not isinstance(ds, h5py.Dataset):
                raise ValueError(f"{path}: missing dataset /{key}")
            return ds

        def integer(key):
            ds = dataset(key)
            if ds.shape != (1,) or ds.dtype.kind not in "iu":
                raise ValueError(f"{path}: expected one integer in /{key}")
            return int(ds[0])

        def numbers(key, shape):
            ds = dataset(key)
            if (ds.dtype.kind not in "fiu" or ds.ndim != len(shape)
                    or any(n is not None and n != m for n, m in zip(shape, ds.shape))):
                raise ValueError(f"{path}: invalid layout in /{key}")
            values = np.asarray(ds, dtype=np.float64)
            if not np.isfinite(values).all():
                raise ValueError(f"{path}: nonfinite value in /{key}")
            return values

        if integer("spectrum_version") != 1:
            raise ValueError(f"{path}: unsupported NRG spectrum version")
        adaptive, imaginary, count = integer("adaptive"), integer("imaginary"), integer("averaged_runs")
        if adaptive not in (0, 1) or imaginary not in (0, 1) or count < 1:
            raise ValueError(f"{path}: invalid flags or averaging count")
        label = dataset("spectrum")
        if label.shape != () or label.dtype.kind != "S" or label.dtype.itemsize > 4096:
            raise ValueError(f"{path}: expected a fixed-length spectrum identifier")
        name = label[()].decode("utf-8")
        if not name or "\0" in name:
            raise ValueError(f"{path}: invalid spectrum identifier")
        run = tuple(map(float, numbers("run", (4,)))) if "run" in f else None
        rows = numbers("bins", (None, 2+imaginary))
        ordinary = Spectrum(poles=[Pole(row[0], complex(*row[1:])) for row in rows])
        joint = None
        if adaptive:
            if run is None or count != 1:
                raise ValueError(f"{path}: adaptive data require individual run metadata")
            rows = numbers("sensitivity/bins", (None, 3+imaginary))
            elastic = complex(*numbers("sensitivity/elastic", (1+imaginary,)))
            bins = [AdaptivePole(row[0], row[1], complex(*row[2:])) for row in rows]
            joint = AdaptiveRun(*run, name, bool(imaginary), bins, elastic)
            joint.validate()
        return NRGSpectrum(name, count, bool(imaginary), run, ordinary, joint)


def read_density(path: str | PathLike, *, conventions: Conventions | None = None) -> Spectrum:
    """Read an energy and a real or complex density. Reject a different declared quantity, e.g. damping."""
    _check_quantity(conventions,"density")
    data = np.loadtxt(path, ndmin=2)
    if data.shape[1] not in (2, 3):
        raise ValueError("Expected energy, Re density[, Im density]")
    y = data[:, 1] if data.shape[1] == 2 else data[:, 1] + 1j*data[:, 2]
    return Spectrum(data[:, 0], y)


def report_dict(report) -> dict:
    """Return a JSON-serializable record including unavailable tests."""
    return {"schema": 1, "findings": [
        dict(test=f.test, status=f.status.name, value=f.value, expected=f.expected,
             frequency=f.frequency, note=f.note) for f in report
    ]}


def format_report(report) -> str:
    """Format the numerical findings as a Markdown table."""
    lines = ["| Test | Result | Value | Reference | Frequency | Note |",
             "|---|---|---:|---:|---:|---|"]
    for f in report:
        cells = ["—" if v is None else f"{v:.12g}" for v in (f.value, f.expected, f.frequency)]
        lines.append("| " + " | ".join([f.test, f.status.name, *cells, f.note]) + " |")
    return "\n".join(lines)
