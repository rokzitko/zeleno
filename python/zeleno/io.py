"""Explicit input conventions for NRG Ljubljana and portable diagnostic records."""
import numpy as np

from ._core import Pole, Quench, Spectrum, Transition


def read_tdnrg(path):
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


def read_bins(path, *, complex_weights=False):
    """Read native double pairs or triples (energy, Re weight[, Im weight])."""
    from pathlib import Path
    columns = 3 if complex_weights else 2
    path = Path(path)
    if path.stat().st_size % (8*columns):
        raise ValueError("Incomplete spectral record")
    data = np.fromfile(path, dtype=np.float64).reshape(-1, columns)
    return Spectrum(poles=[Pole(row[0], complex(*row[1:])) for row in data])


def read_density(path):
    """Read an energy and a real or complex density, never the imaginary part of G."""
    data = np.loadtxt(path, ndmin=2)
    if data.shape[1] not in (2, 3):
        raise ValueError("Expected energy, Re density[, Im density]")
    y = data[:, 1] if data.shape[1] == 2 else data[:, 1] + 1j*data[:, 2]
    return Spectrum(data[:, 0], y)


def report_dict(report):
    """Return a JSON-serializable record including unavailable tests."""
    return {"schema": 1, "findings": [
        dict(test=f.test, status=f.status.name, value=f.value, expected=f.expected,
             frequency=f.frequency, note=f.note) for f in report
    ]}


def format_report(report):
    """Format the numerical findings as a Markdown table."""
    lines = ["| Test | Result | Value | Reference | Frequency | Note |",
             "|---|---|---:|---:|---:|---|"]
    for f in report:
        cells = ["—" if v is None else f"{v:.12g}" for v in (f.value, f.expected, f.frequency)]
        lines.append("| " + " | ".join([f.test, f.status.name, *cells, f.note]) + " |")
    return "\n".join(lines)
