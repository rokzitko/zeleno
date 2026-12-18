"""Rebuild the tabulated spectra with Python, NumPy and SciPy. D=1 on Bethe."""

import json
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.signal import fftconvolve
from scipy.special import ellipkm1


def ipt(u, insulating, n=16384):
    """Zero-temperature, half-filled, paramagnetic real-axis IPT.

    At T=0 the positive part of the second-order spectral measure is
    U^2 times the triple convolution of the particle part of the Weiss
    spectrum. A zero-energy Weiss pole contributes half to each part.
    Keep it analytically separate from the sampled continuum in Dyson.
    """
    x = np.linspace(0, 10, n + 1)
    h = x[1]
    t2 = 0.25
    if insulating:
        # R = U² Z₀³ / 4 and Z₀ = R / (R + t²) for the insulating fixed point.
        z0 = brentq(lambda z: z * z * (1 - z) - 4 * t2 / u**2, 2 / 3, 1)
    else:
        z0 = 0.0
    residue = u * u * z0**3 / 4
    bath = 2 / np.pi * np.sqrt(np.maximum(0, 1 - x * x)) * (1 - z0)
    k = np.arange(-2 * n - 1, 2 * n + 2)
    kernel = np.diff(k * np.log(np.maximum(1, abs(k))), 2)
    c = 3 * u * u * (z0 / 2) ** 2
    for iteration in range(1, 251):
        particle = bath * h
        particle[0] = (particle[0] + z0) / 2
        rho = (
            u * u * fftconvolve(fftconvolve(particle, particle), particle)[: n + 1] / h
        )
        rho[0] = 0  # pole treated separately; regular part vanishes at zero
        rho[rho < 2e-13] = 0
        rest = np.maximum(0, rho - c * bath)
        full = np.r_[rest[:0:-1], rest]
        # Exact Hilbert kernel of a linear hat on the uniform grid.
        re = fftconvolve(full, kernel)[3 * n : 4 * n + 1]
        w = x[1:]
        q = w + (c * z0 - residue) / w - re[1:] + 1j * np.pi * rest[1:]
        if insulating:
            # Treat the term with two zero-energy lines implicitly. With b
            # the Weiss field, G=1/(q-c*b-t²G) and b=1/(w-t²G).
            companion = np.zeros((n, 3, 3), complex)
            companion[:, 1, 0] = companion[:, 2, 1] = 1
            companion[:, 0, :] = (
                np.column_stack((c - t2 + w * (q - w), 2 * w - q, -np.ones(n)))
                / (w * c)[:, None]
            )
            target = np.r_[0, -np.linalg.eigvals(companion).imag.min(axis=1) / np.pi]
            target[target < 2e-12] = 0
        else:
            g = 2 / (q + np.sqrt(q - 1) * np.sqrt(q + 1))
            target = np.r_[2 / np.pi, -np.imag(1 / (w - t2 * g)) / np.pi]
        defect = np.max(abs(target - bath))
        if defect < 1e-8:
            break
        bath = 0.6 * bath + 0.4 * target
    assert defect < 1e-8 and abs(2 * np.trapezoid(bath, x) + z0 - 1) < 0.002
    mass = 2 * np.trapezoid(rho, x) + residue
    assert abs(mass - u * u / 4) < 0.003
    print("IPT", u, "steps", iteration, "defect", defect, "mass", mass, "pole", residue)
    # Export an adaptively simplified linear interpolant on the positive axis.
    keep = {0, n}
    stack = [(0, n)]
    while stack:
        i, j = stack.pop()
        r = abs(rho[i : j + 1] - np.linspace(rho[i], rho[j], j - i + 1))
        k = i + int(r.argmax())
        if r[k - i] > 1e-5 and i < k < j:
            keep.add(k)
            stack.extend([(i, k), (k, j)])
    ids = sorted(keep)
    return {
        "u": u,
        "pole": residue,
        "power": 0,
        "xy": rows(x[ids], rho[ids]),
        "iterations": iteration,
        "residual": float(defect),
        "mass": float(mass),
    }


def rows(x, y):
    return [[round(float(a), 12), round(float(b), 12)] for a, b in zip(x, y)]


def fk(u):
    """Physical root of the Bethe Falicov–Kimball cubic. Split off Σ's pole."""
    a2, t2 = (u / 2) ** 2, 0.25
    q2 = a2 + t2 / 2 + np.array([-1, 1]) * np.sqrt(t2 * t2 + 8 * t2 * a2) / 2
    edges = [np.sqrt(s) * (1 + t2 / (s - a2)) if s > 1e-14 else 0 for s in q2]
    x = edges[0] + np.diff(edges)[0] * (1 - np.cos(np.linspace(0, np.pi, 385))) / 2
    q = [max(np.roots([1, -e, t2 - a2, e * a2]), key=lambda v: v.imag) for e in x[1:-1]]
    b = -np.imag(a2 / np.array(q)) / np.pi
    power = -1 / 3 if u == 1 else 0.5 if u > 1 else 0
    f = b / ((x[1:-1] - x[0]) ** power * np.sqrt(x[-1] - x[1:-1]))
    return {
        "u": u,
        "pole": max(0, a2 - t2),
        "power": power,
        "xy": rows(x, np.r_[f[0], f, f[-1]]),
    }


def cubic():
    # Simple cubic = convolution of square lattice and nearest-neighbor chain.
    def density(e):
        if e == 6:
            return 0.0
        lo = np.arccos(min(1, (4 - e) / 2))
        pts = [np.arccos(-e / 2)] if e < 2 else []

        def integrand(k):
            return ellipkm1(((e + 2 * np.cos(k)) / 4) ** 2) / (2 * np.pi**3)

        return quad(integrand, lo, np.pi, points=pts, epsabs=1e-10)[0]

    x = np.unique(
        np.r_[
            1 - np.cos(np.linspace(0, np.pi, 201)),
            4 - 2 * np.cos(np.linspace(0, np.pi, 301)),
        ]
    )
    return rows(x, map(density, x))


def triangular():
    # E/t = -2(cos k1 + cos k2 + cos(k1-k2)). Integrating k2 first
    # leaves a quartic with roots 0, x-, 1, x+ in x=cos²(k1/2).
    def density(e):
        b = (np.sqrt(3 - e) - 1) ** 2 / 4
        c, d = sorted([1.0, (np.sqrt(3 - e) + 1) ** 2 / 4])
        return ellipkm1(b * (d - c) / (c * (d - b))) / (
            2 * np.pi**2 * np.sqrt(c * (d - b))
        )

    x = np.r_[
        np.linspace(-6, 1.8, 301),
        2 - np.geomspace(0.19, 1.0e-5, 90),
        2 + np.geomspace(1.0e-5, 0.19, 90),
        np.linspace(2.2, 3, 121),
    ]
    return rows(x, map(density, x))


if __name__ == "__main__":
    data = {
        "metal": ipt(1.5, False),
        "insulator": ipt(4.0, True),
        "fkMetal": fk(0.6),
        "fkCritical": fk(1.0),
        "fkInsulator": fk(1.4),
        "cubic": cubic(),
        "triangular": triangular(),
    }
    (Path(__file__).parents[1] / "src" / "presets.json").write_text(
        json.dumps(data, separators=(",", ":")) + "\n"
    )
