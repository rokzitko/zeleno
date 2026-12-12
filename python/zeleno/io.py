"""Explicit input conventions for NRG Ljubljana and portable diagnostic records."""
from dataclasses import dataclass
from os import PathLike

import numpy as np

from ._core import AdaptivePole, AdaptiveRun, Pole, Quench, Spectrum, Transition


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


def read_bins(path: str | PathLike, *, complex_weights: bool = False) -> Spectrum:
    """Read native double pairs or triples (energy, Re weight[, Im weight])."""
    from pathlib import Path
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


def read_density(path: str | PathLike) -> Spectrum:
    """Read an energy and a real or complex density, never the imaginary part of G."""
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
